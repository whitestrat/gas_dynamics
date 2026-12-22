#include "solver_intf.hpp"
#include <cmath>
#include <chrono>

#include "lib/initialization/point_w.hpp"

class MacCormackSolver : public Solver{
    Mesh mesh;
    W w;
    EOS* EoS;

    Writer* writer;
    TimeManager* tm;

    BC1d* bc_left;
    BC1d* bc_right;

    Container q_c, w_c;
    Q q;
    vec mesh_data;

    Container conserv_predictor;
    Container conserv_new;
    Q q_pred;
    Q q_new;

    Container flows;
    F f;

    vec a, p, eps;

    size_t N;

    std::vector<WriterColumn> time_layer;

    bool backward_first, alternate, use_viscosity;
    double k;

public:
    MacCormackSolver() : Solver(/*order*/1){}
    void init(const vec x0, const vec rho0, const vec u0, const vec P0,
              EOS* _EoS, RiemannSolver*,
              BC1d* _bc_left, BC1d* _bc_right,
              Writer* _writer, TimeManager* _tm,
              std::unordered_map<std::string, std::string>& options) override {

            size_t order = get_order();
            N = x0.size()-1+2*order;

            EoS = _EoS; writer = _writer; tm = _tm;
            bc_left = _bc_left; bc_right = _bc_right;

            //Задаём сетку с фиктивными ячейками
            mesh_data.resize(x0.size()+2*order);
            mesh = {mesh_data.data(), mesh_data.size()};
            for(size_t i = order; i < N+1-order; i++){
                mesh.x[i] = x0[i-order];
            }

            //Заполняем значения в центрах ячеек
            w_c.alocate(N); w.link(w_c);
            q_c.alocate(N); q.link(q_c);
            init_states(rho0, u0, P0, w.shift(order));
            EoS->to_conservative(w.shift(order), q.shift(order));

            bc_left->fill_left(mesh, w, order);
            bc_right->fill_right(mesh, w, order);

            size_t Np = N-2*order;
            time_layer = std::vector<WriterColumn>{
                WriterColumn{"density", w.rho+order, Np},
                WriterColumn{"velocity", w.u+order, Np},
                WriterColumn{"pressure", w.P+order, Np}
            };
            vec centers(Np);
            for(size_t i = 0; i < Np; i++){
                centers[i] = 0.5*(x0[i+1] + x0[i]);
            }
            writer->write_space(Np, {{"x", centers.data(), Np}});
            write(0.0);


            backward_first = false;
            alternate = false;
            if(options.contains("pattern")){
                if(options["pattern"] == "backward_forward"){
                    backward_first = true;
                    alternate = false;
                }
                else if(options["pattern"] == "forward_backward"){
                    backward_first = false;
                    alternate = false;
                }
                else if(options["pattern"] == "alternating"){
                    backward_first = false;
                    alternate = true;
                }
                else{
                    throw std::runtime_error("unknown MacCormack pattern");
                }
            }
            use_viscosity = false;
            if(options.contains("viscosity")){
                if(options["viscosity"] == "None"){
                    use_viscosity = false;
                }
                else{
                    use_viscosity = true;
                    k = std::stod(options["viscosity"]);
                }
            }

            //Выделяем память под вспомогательные массивы

            a = vec(Np);

            conserv_predictor.alocate(N);
            q_pred.link(conserv_predictor);

            flows.alocate(N);
            f.link(flows);

            p = vec(N);
            if(use_viscosity){
                eps = vec(N);
                conserv_new.alocate(N);
                q_new.link(conserv_new);
            }
            else{
                q_new.link(w_c);
            }


        }

    void flux(Q state, F fluxes){
        EoS->pressure_by_conservative(state, p.data());
        for(size_t i = 0; i < state.N; i++){
            const double u = state.rho_u[i] / state.rho[i];
            fluxes.F_m[i] = state.rho_u[i];
            fluxes.F_imp[i] = state.rho_u[i]*u + p[i];
            fluxes.F_e[i] = (state.rho_e[i] + p[i])*u;
        }
    }

    void viscosity(){
        if(N < 4) return;
        EoS->pressure_by_conservative(q, p.data());
        double dxr = mesh.x[3] - mesh.x[1];
        double dxl = mesh.x[2] - mesh.x[0];
        double dx = 0.5*(dxr + dxl);

        double s_prev = dx*std::abs((p[2] - p[1])/dxr - (p[1] - p[0])/dxl)
                                /(p[2]+2.0*p[1]+p[0]);
        double s_next;
        for(size_t i = 2; i < N-1; i++){

            dxr = (mesh.x[i+2] - mesh.x[i]);
            dx = 0.5*(dxr + dxl);

            s_next = dx*std::abs((p[i+1] - p[i])/dxr - (p[i] - p[i-1])/dxl)
                                /(p[i+1]+2.0*p[i]+p[i-1]);
            eps[i] = std::min(k*std::max(s_prev, s_next), 0.25);

            s_prev = s_next;
            dxl = dxr;
        }
        eps[1] = 0.0;
        eps[N-1] = 0.0;
    }

    void advance(double CFL) override {
        const auto order = get_order();
        EoS->sound_speed(q.shift(order), a.data());
        double dt = tm->dt(q.shift(order), a, mesh.shift(order), CFL);

        auto t0 = tm->now();
        //Применяем граничные условия
        bc_left->fill_left(mesh, q, order);
        bc_right->fill_right(mesh, q, order);

        //Выбираем способ прохода
        size_t dir; //
        if(alternate){
            backward_first = !backward_first;
        }
        if(backward_first){
            dir = 1;
        }
        else{
            dir = 0;
        }
        //Предиктор

        //Посчитать потоки по значению
        flux(q, f);
        //Получить значение предиктора
        for(size_t j = 0; j < 3; j++){
            for(size_t i = 1; i < N-1; i++){
                q_pred[j][i] = q[j][i] -
                        dt*2.0/(mesh.x[i+2-dir] - mesh.x[i-dir])*(f[j][i+1-dir] - f[j][i-dir]);
            }
        }
        //Посчитать потоки по значениям предиктора
        bc_left->fill_left(mesh, q_pred, order);
        bc_right->fill_right(mesh, q_pred, order);
        flux(q_pred, f);
        //Корректор
        for(size_t j = 0; j < 3; j++){
            for(size_t i = 1; i < N-1; i++){
            q_new[j][i] = 0.5*(q[j][i] + q_pred[j][i] -
                        dt*2.0/(mesh.x[i+1+dir] - mesh.x[i-1+dir])*(f[j][i+dir] - f[j][i-1+dir]));
            }
        }
        //Вязкость
        if(use_viscosity){
            viscosity();
            for(size_t j = 0; j < 3; j++){
                double d_left = eps[1]*(q[j][1] - q[j][0]);
                double d_right;
                for(size_t i = 1; i < N-1; i++){
                    d_right = eps[i+1]*(q[j][i+1] - q[j][i]);
                    q[j][i] = q_new[j][i] + d_right - d_left;
                    d_left = d_right;
                }
            }
        }
        check();
        auto t1 = tm->now();
        if(tm->should_write()){
            write(tm->to_ms(t1-t0));
        }

    }
    //Проверка на разрушение расчёта
    void check(){
        const auto order = get_order();
        for(size_t i = order; i < N-order; i++){
            if(!std::isfinite(q.rho[i]) || q.rho[i] <= 0.0){
                //Выдаём исключения
                throw std::runtime_error("invalid value in cell: "+ std::to_string(i));
            }
        }
        //С nullptr чисто проверит все значения
        EoS->pressure_by_conservative(q.shift(order), nullptr);
    }

    void write(double step_time){
        size_t order = get_order();
        EoS->to_primitive(q.shift(order), w.shift(order));
        writer->remember(tm->time(),{
                    {"riem_time", step_time}
                });
        writer->write_layer(w.N-2*get_order(), time_layer);
    }
};

extern "C"{
    Solver* create_solver() noexcept {
        return new MacCormackSolver();
    }

    void destroy_solver(Solver* sol) noexcept {
        delete sol;
    }
};
