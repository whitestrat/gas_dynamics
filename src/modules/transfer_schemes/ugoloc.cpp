#include "transfer_schemes_intf.hpp"
#include "lib/data_init.hpp"
#include <cmath>
#include <chrono>

class UgolockSolver : public Solver{

    Writer* writer;
    TimeManager* tm;

    BC1d* bc_left;
    BC1d* bc_right;

    vec u, x, u_new, delta_x;
    double a;
    double dt0;

    size_t N;

    std::vector<WriterColumn> time_layer;

public:
    UgolockSolver() : Solver(/*order*/1){}
    void init(vec x_0, vec u_0, double _a, double CFL,
              BC1d* _bc_left, BC1d* _bc_right, Writer* _writer, TimeManager* _tm,
              std::unordered_map<std::string, std::string>& options) override {
            
            tm = _tm;
            auto t_start = tm->now();
            size_t order = get_order();
            init_mesh(x_0, x, order);
            init_state(x_0, u_0, u, order);
            
            a = _a;
            dt0 = CFL*(x_0[1] - x_0[0])/a;
            
            for(size_t i = 1; i < u_0.size(); i++){
                double tmp = CFL*(x_0[i+1] - x_0[i])/a;
                if(tmp < dt0){
                    dt0 = tmp;
                }
            }

            writer = _writer; 
            bc_left = _bc_left; bc_right = _bc_right;

            N = u.size();

            size_t Np = N-2*order;
            u_new.resize(N-2*order);

            time_layer = std::vector<WriterColumn>{
                WriterColumn{"u", u.data()+order, Np}
            };

            delta_x.resize(Np);
            for(size_t i = 0; i < Np; i++){
                delta_x[i] = 0.5*(x[i+2] - x[i]);
            }

            auto t_end = tm->now();
            write(tm->to_ms(t_start - t_end));
        }

    void advance() override {
        const auto order = get_order();
        double dt = tm->choose_dt(dt0);
       
        auto t_start = tm->now();
        //Применяем граничные условия
        bc_left->fill_left(x, u, order);
        //bc_right->fill_right(x, u, order);

        for(size_t i = order; i < N-order; i++){
            u_new[i] = u[i] - dt*a/delta_x[i]*(u[i] - u[i-1]);
        }
        for(size_t i = 0; i < N-2*order; i++){
            u[i+order] = u_new[i];
        }
        
        auto t_end = tm->now();
        if(tm->should_write()){
            write(tm->to_ms(t_end - t_start));
        }
        //Проверка
        check();
    }
    //Проверка на разрушение расчёта
    void check(){
        const auto order = get_order();
        for(size_t i = order; i < N-order; i++){
            if(!std::isfinite(u[i])){
                throw std::runtime_error("invalid value in cell: "+ std::to_string(i));
            }
        }
    }

    void write(double step_time){
        writer->remember(tm->time(), {
                    {"step_time", step_time}
                });
        writer->write_layer(N-2*get_order(), time_layer);
    }
};
    
extern "C"{
    Solver* create_solver() noexcept {
        return new UgolockSolver();
    }

    void destroy_solver(Solver* sol) noexcept {
        delete sol;
    }
};