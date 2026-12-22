#include "transfer_schemes_intf.hpp"
#include "lib/data_init.hpp"
#include "lib/limiters.hpp"
#include <cmath>

// CHECK: TVD_LIMITER
class TVDSolver : public Solver{

    Writer* writer;
    TimeManager* tm;

    BC1d* bc_left;
    BC1d* bc_right;

    vec u, x;
    vec f;

    double a;
    double dt0;

    size_t N;
    double h;

    std::vector<WriterColumn> time_layer;

    using limiter_f = double (*)(double);
    limiter_f limiter;

public:
    TVDSolver() : Solver(/*order*/2){}

    void init(vec x_0, vec u_0, double _a, double CFL,
              BC1d* _bc_left, BC1d* _bc_right,
              Writer* _writer, TimeManager* _tm,
              std::unordered_map<std::string, std::string>& options) override {

        if(options["limiter"] == "minmod"){
            limiter = &minmod;
        }
        else if(options["limiter"] == "vanLeer"){
            limiter = &vanLeer;
        }
        else if(options["limiter"] == "superbee"){
            limiter = &superbee;
        }
        else if(options["limiter"] == "MC"){
            limiter = &MC;
        }
        else{
            throw std::runtime_error("unknown limiter");
        }

        tm = _tm;

        auto t_start = tm->now();

        size_t order = get_order();

        if(u_0.size() < order || x_0.size() != u_0.size()+1){
            throw std::runtime_error(
                "Invalid mesh or initial state size"
            );
        }

        h = init_mesh(x_0, x, order);

        if(!std::isfinite(h) || h <= 0 ||
           !std::isfinite(_a) || _a <= 0 ||
           !std::isfinite(CFL) || CFL <= 0){

            throw std::runtime_error(
                "Positive mesh spacing, velocity and CFL required"
            );
        }

        init_state(x_0, u_0, u, order);

        a = _a;
        dt0 = CFL*h/std::abs(a);

        writer = _writer;

        bc_left = _bc_left;
        bc_right = _bc_right;

        bc_left->fill_left(x, u, order);
        bc_right->fill_right(x, u, order);

        N = u.size();

        init_statistics(u);

        size_t Np = N-2*order;

        f.resize(Np+1);

        time_layer = std::vector<WriterColumn>{
            WriterColumn{"u", u.data()+order, Np}
        };

        vec centers(Np);

        for(size_t i = 0; i < Np; i++){
            centers[i] = 0.5*(x_0[i+1] + x_0[i]);
        }

        writer->write_space(Np, {
            {"x", centers.data(), Np}
        });

        auto t_end = tm->now();

        write(tm->to_ms(t_end - t_start));
    }

    void advance() override {

        auto cpu_start = std::clock();

        const auto order = get_order();

        double dt = tm->choose_dt(dt0);

        auto t_start = tm->now();

        //Применяем граничные условия
        bc_left->fill_left(x, u, order);
        bc_right->fill_right(x, u, order);

        double C = dt*a/h;

        //Вычисляем потоки с помощью ограничителя
        for(size_t i = order; i <= N-order; i++){

            f[i-order] = a*u[i-1];

            if(u[i] - u[i-1] != 0.0){

                double theta =
                    (u[i-1] - u[i-2])/(u[i] - u[i-1]);

                f[i-order] +=
                    0.5*a*(1.0 - C)*limiter(theta)*(u[i] - u[i-1]);
            }
        }

        double dt_h = dt/h;

        for(size_t i = order; i < N-order; i++){

            u[i] += dt_h*(f[i-order] - f[i-order+1]);
        }

        auto t_end = tm->now();

        check();

        update_statistics(u, std::clock() - cpu_start);

        if(tm->should_write()){
            write(tm->to_ms(t_end - t_start));
        }
    }

    //Проверка на разрушение расчёта
    void check(){

        const auto order = get_order();

        for(size_t i = order; i < N-order; i++){

            if(!std::isfinite(u[i])){
                throw std::runtime_error(
                    "invalid value in cell: " + std::to_string(i)
                );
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
        return new TVDSolver();
    }

    void destroy_solver(Solver* sol) noexcept {
        delete sol;
    }
};