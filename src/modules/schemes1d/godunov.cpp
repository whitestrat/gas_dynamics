#include "solver_intf.hpp"
#include "lib/initialization/mean_q.hpp"
#include <cmath>
#include <chrono>

// CHECK: GODUNOV_STEP
class GodunovSolver : public Solver{
    Mesh mesh;
    EOS* EoS;
    RiemannSolver* Riem;

    Writer* writer;
    TimeManager* tm;

    BC1d* bc_left;
    BC1d* bc_right;

    vec delta_x;

    Container q_c, w_c;
    Q q; W w;
    vec mesh_data;

    Container flows;
    F f;

    vec a;

    size_t N;

    std::vector<WriterColumn> time_layer;

public:
    GodunovSolver() : Solver(/*order*/1){}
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

            size_t Np = N-2*order;
            time_layer = std::vector<WriterColumn>{
                WriterColumn{"density", w.rho+order}, 
                WriterColumn{"velocity", w.u+order},
                WriterColumn{"pressure", w.P+order}
            };
            vec centers(Np);
            for(size_t i = 0; i < Np; i++){
                centers[i] = 0.5*(x0[i+1] + x0[i]);
            }
            writer->write_space(Np, {{"x", centers.data()}});
            write(0.0, 0.0);

            //Выделяем память под вспомогательные массивы
            a = vec(Np);

            flows.alocate(N+1);
            f.link(flows);

            //Вычисляем то, что можно посчитать один раз
            bc_left->fill_left(mesh, w, order);
            bc_right->fill_right(mesh, w, order);
            delta_x = vec(N);
            for(size_t i = 0; i < N; i++){
                delta_x[i]  = mesh.x[i+1] - mesh.x[i];
            }
        }

    void advance(double CFL) override {
        const auto order = get_order();
        EoS->sound_speed(w.shift(order), a.data());
        double dt = tm->dt(w.shift(order), a, mesh.shift(order), CFL);
       
        
        //Применяем граничные условия
        bc_left->fill_left(mesh, w, order);
        bc_right->fill_right(mesh, w, order);
        auto t_0 = tm->now();
        //Без реконструкции сразу в Римана и получаем потоки
        Riem->flux_S0(w-1, w+1, f.shift(order));

        auto t_riem = tm->now();

        //Обновляем состояния через консервативные переменные
        EoS->to_conservative(w.shift(order), q.shift(order));
        
        for(size_t i = order; i < N-order; i++){
            q.rho[i] += dt/delta_x[i]*(f.F_m[i]-f.F_m[i+1]);
            q.rho_u[i] += dt/delta_x[i]*(f.F_imp[i]-f.F_imp[i+1]);
            q.rho_e[i] += dt/delta_x[i]*(f.F_e[i]-f.F_e[i+1]);
        }

        EoS->to_primitive(q.shift(order), w.shift(order));

        auto t_end = tm->now();
        const double riem_time = tm->to_ms(t_riem - t_0);
        const double update_time = tm->to_ms(t_end - t_riem);

        

        if(tm->should_write()){
            write(riem_time, update_time);
        }

        //Проверка
        check();
    }
    //Проверка на разрушение расчёта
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

    void write(double riem_time, double update_time){
        writer->remember(tm->time(), {
                    {"riem_time", riem_time},
                    {"update_time", update_time}
                });
        writer->write_layer(w.N-2*get_order(), time_layer);
    }
};
    
extern "C"{
    Solver* create_solver() noexcept {
        return new GodunovSolver();
    }

    void destroy_solver(Solver* sol) noexcept {
        delete sol;
    }
};