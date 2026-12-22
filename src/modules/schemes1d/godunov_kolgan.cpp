#include "solver_intf.hpp"
#include <cmath>
#include "lib/initialization/mean_q.hpp"
#include "lib/reconstruction/linear_reconstruction.hpp"


class GodunovKolganSolver : public Solver{

    Mesh mesh;
    EOS* EoS;
    RiemannSolver* Riem;

    slopes_f slopes;

    bool use_max_recon = false;
    max_recon_f max_recon;


    Writer* writer;
    TimeManager* tm;

    BC1d* bc_left;
    BC1d* bc_right;

    vec delta_x;

    Container slopes_container;
    W sl;

    Container left_states;
    W wl;

    Container right_states;
    W wr;

    Container q_c, w_c;
    Q q; W w;
    vec mesh_data;

    Container flows;
    F f;
    vec a;

    std::vector<WriterColumn> time_layer;

    size_t N;

    
public:
    GodunovKolganSolver(): Solver(/*order*/2){}

    void init(const vec x0, const vec rho0, const vec u0, const vec P0,
              EOS* _EoS, RiemannSolver* _Riem,
              BC1d* _bc_left, BC1d* _bc_right,
              Writer* _writer, TimeManager* _tm,
              std::unordered_map<std::string, std::string>& options) override {


            size_t order = get_order();
            N = x0.size()-1+2*order;

            EoS = _EoS; Riem = _Riem; writer = _writer; tm = _tm;
            bc_left = _bc_left; bc_right = _bc_right;

            //Задаём сетку с фиктивными ячейками
            mesh_data.resize(x0.size()+2*order);
            mesh = {mesh_data.data(), mesh_data.size()};
            for(size_t i = order; i < N+1-order; i++){
                mesh.x[i] = x0[i-order];
            }

            //Заполняем средние значения в консервативных переменных
            q_c.alocate(N); q.link(q_c);
            init_states(rho0, u0, P0, q.shift(order), EoS);
            w_c.alocate(N); w.link(w_c);
            EoS->to_primitive(q.shift(order), w.shift(order));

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
            write(0.0, 0.0, 0.0, 0);

            choose_slopes_f(options, slopes);
            use_max_recon = choose_max_recon_f(options, max_recon);

            //Выделяем память под вспомогательные массивы
            a = vec(Np);

            slopes_container.alocate(N);
            sl.link(slopes_container);

            left_states.alocate(N);
            wl.link(left_states);

            right_states.alocate(N);
            wr.link(right_states);
            
            flows.alocate(Np+1);
            f.link(flows);

            //Вычисляем то, что можно посчитать один раз
            if(mesh.N != w.N + 1){
                throw std::runtime_error("Mesh and states data size mismatch");
            }
            delta_x = vec(N);
            for(size_t i = 0; i < N; i++){
                delta_x[i]  = mesh.x[i+1] - mesh.x[i];
            }
        }

    void advance(double CFL) override {
        size_t order = get_order();
        EoS->sound_speed(w.shift(order), a.data());
        double dt = tm->dt(w.shift(order), a, mesh.shift(order), CFL);

        //Применяем граничные условия
        bc_left->fill_left(mesh, w, order);
        bc_right->fill_right(mesh, w, order);

        auto t0 = tm->now();

        //Линейная реконструкция
        slopes(w, mesh, sl);
        size_t recon_iter = 0;
        if(use_max_recon){
            recon_iter = max_recon(w, mesh, sl);
        }
        reconstruct_values(w, sl, mesh, wl, wr);
        auto t1 = tm->now();
        //Потоки
        W left = wl.shift(order-1);
        W right = wr.shift(order-1);
        if(use_max_recon && bc_left->is_periodic() && bc_right->is_periodic()){
            match_periodic_faces(left, right);
        }
        Riem->flux_S0(right-1, left+1, f);

        auto t2 = tm->now();

        //Обновляем состояния через консервативные переменные
        Q physical_q = q.shift(order);
        EoS->to_conservative(w.shift(order), physical_q);
        
        for(size_t i = 0; i < N-2*order; i++){
            for(size_t j = 0; j < 3; j++){
                physical_q[j][i] += dt/delta_x[i+order]*(f[j][i] - f[j][i+1]);
            }
        }
        EoS->to_primitive(physical_q, w.shift(order));

        auto t3 = tm->now();
        double reconstruct_time = tm->to_ms(t1 - t0);
        double riem_time = tm->to_ms(t2 - t1);
        double update_time = tm->to_ms(t3 - t2);

        if(tm->should_write()){
            write(reconstruct_time, riem_time, update_time, recon_iter);
        }
        check();
    }

    void check(){
        const auto order = get_order();
        for(size_t i = order; i < N-order; i++){
            if(!std::isfinite(w.rho[i]) || w.rho[i] <= 0.0 || 
                !std::isfinite(w.P[i]) || w.P[i] <= 0.0){ 
                //Выдаём исключения
                throw std::runtime_error("invalid value in cell: "+ std::to_string(i));
            }
        }
    }

    void write(double reconstruct_time, double riem_time, double update_time, double recon_iter){
        writer->remember(tm->time(),
                {{"reconstruct_time", reconstruct_time},
                {"riem_time", riem_time},
                {"update_time", update_time},
                {"recon_iter", recon_iter}
            });
        writer->write_layer(w.N-2*get_order(), time_layer);
    }
};

extern "C"{
    Solver* create_solver() noexcept {
        return new GodunovKolganSolver();
    }

    void destroy_solver(Solver* sol) noexcept {
        delete sol;
    }
};
