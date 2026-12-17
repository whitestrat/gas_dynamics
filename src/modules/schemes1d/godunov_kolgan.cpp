#include "solver_intf.hpp"
#include <cmath>
<<<<<<< HEAD
#include "minmod.hpp"
#include "semenov.hpp"
#include "linear_reconstruction.hpp"
=======
#include "lib/reconstruction/minmod.hpp"
#include "lib/reconstruction/linear_reconstruction.hpp"
>>>>>>> cb4652c2accf9aaf4f59dd523c3eab98982404c2


class GodunovKolganSolver : public Solver{
    Mesh mesh;
    W w;
    EOS* EoS;
    RiemannSolver* Riem;

    slopes_f slopes;

    Writer* writer;
    TimeManager* tm;

    BC1d* bc_left;
    BC1d* bc_right;

    vec delta_x;
    vec delta_centers;

    Container slopes_container;
    W sl;

    Container left_states;
    W wl;

    Container right_states;
    W wr;

    Container conserv;
    Q q;

    Container flows;
    F f;
    vec a;

    std::vector<WriterColumn> time_layer;

    size_t N;

    
public:
    GodunovKolganSolver(): Solver(/*order*/2){}

    void init(Mesh _mesh, W _state, EOS* _EoS, RiemannSolver* _Riem, 
        BC1d* _bc_left, BC1d* _bc_right, Writer* _writer, TimeManager* _tm,
        std::unordered_map<std::string, std::string>& options) override {

            mesh = _mesh; w = _state;
            EoS = _EoS; Riem = _Riem; writer = _writer; tm = _tm;
            bc_left = _bc_left; bc_right = _bc_right;
            N = w.N;
            const auto order = get_order();
            const auto rows = N-2*order;

            //Определяем тип реконструкции
            slopes = slopes_minmod;
            if(options.contains("reconstruction")){
                if(options["reconstruction"] == "minmod"){
                    slopes = slopes_minmod;
                }
                else{
                    throw std::runtime_error("unknown reconstruction type" + options["reconstruction"]);
                }
            }
            time_layer = std::vector<WriterColumn>{
                WriterColumn{"density", w.rho+order, rows}, 
                WriterColumn{"velicity", w.u+order, rows},
                WriterColumn{"pressure", w.P+order, rows}
            };

            //Выделяем память под вспомогательные массивы
            a = vec(rows);

            slopes_container.alocate(N-2*(order-1));
            sl.link(slopes_container);

            left_states.alocate(N-2*(order-1));
            wl.link(left_states);

            right_states.alocate(N-2*(order-1));
            wr.link(right_states);

            conserv.alocate(N-2*order);
            q.link(conserv);
            
            flows.alocate(N-2*order+1);
            f.link(flows);

            //Вычисляем то, что можно посчитать один раз
            if(mesh.N != w.N + 1){
                throw std::runtime_error("Mesh and states data size mismatch");
            }
            delta_x = vec(N);
            for(size_t i = 0; i < N; i++){
                delta_x[i]  = mesh.x[i+1] - mesh.x[i];
            }
            delta_centers = vec(N-1);
            for(size_t i = 0; i < N-1; i++){
                delta_centers[i] = 0.5*(mesh.x[i+2] - mesh.x[i]);
            }
        }

    void advance(double CFL) override {
        const auto order = get_order();
        EoS->sound_speed(w.shift(order), a.data());
        double dt = tm->dt(w.shift(order), a, mesh.shift(order), CFL);

        //Применяем граничные условия
        bc_left->fill_left(mesh, w, order);
        bc_right->fill_right(mesh, w, order);

        auto t0 = tm->now();

        //Линейная реконструкция
        slopes(w, mesh, sl);
        reconstruct_values(w.shift(1), sl, delta_x.data()+1, wl, wr);
        auto t1 = tm->now();
        //Потоки
        Riem->flux_S0(wr-1, wl+1, f);

        auto t2 = tm->now();

        //Обновляем состояния через консервативные переменные
        EoS->to_conservative(w.shift(order), q);
        
        for(size_t i = 0; i < N-2*order; i++){
            for(size_t j = 0; j < 3; j++){
                q[j][i] += dt/delta_x[i+order]*(f[j][i] - f[j][i+1]);
            }
        }
        EoS->to_primitive(q, w.shift(order));

        auto t3 = tm->now();
        const double reconstruct_time = tm->to_ms(t1 - t0);
        const double riem_time = tm->to_ms(t2 - t1);
        const double update_time = tm->to_ms(t3 - t2);

        check(reconstruct_time, riem_time, update_time);
        
        if(tm->should_write()){
            write(reconstruct_time, riem_time, update_time);
        }
    }

    void check(double reconstruct_time, double riem_time, double update_time){
        const auto order = get_order();
        for(size_t i = order; i < N-order; i++){
            if(!std::isfinite(w.rho[i]) || w.rho[i] <= 0.0 || 
                !std::isfinite(w.P[i]) || w.P[i] <= 0.0){ 
                //Записываем то, что есть
                write(reconstruct_time, riem_time, update_time);
                //Выдаём исключения
                throw std::runtime_error("invalid value in cell: "+ std::to_string(i));
            }
        }
    }

    void write(double reconstruct_time, double riem_time, double update_time){
        writer->remember(tm->time(), {
                {"reconstruct_time", reconstruct_time},
                {"riem_time", riem_time},
                {"update_time", update_time}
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