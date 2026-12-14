#include "solver_intf.hpp"
#include <cmath>
#include "lib/linear_reconstruction.hpp"

class GodunovKolganSolver : public Solver{
    Mesh mesh;
    W w;
    EOS* EoS;
    RiemannSolver* Riem;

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
    size_t order; 
    void init(Mesh _mesh, W _state, EOS* _EoS, RiemannSolver* _Riem, 
        BC1d* _bc_left, BC1d* _bc_right, Writer* _writer, TimeManager* _tm) override {

            double init_t_start;
            mesh = _mesh; w = _state;
            EoS = _EoS; Riem = _Riem; writer = _writer; tm = _tm;
            bc_left = _bc_left; bc_right = _bc_right;
            N = w.N; order = 2;

            time_layer = std::vector<WriterColumn>{
                WriterColumn{"density", w.rho+order}, 
                WriterColumn{"velicity", w.u+order},
                WriterColumn{"pressure", w.P+order}
            };

            //Выделяем память под вспомогательные массивы
            a = vec(N-2*order);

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
            double init_t_finish;
            info.init_t(init_t_finish-init_t_start);
        }

    void advance(double CFL) override {

        EoS->sound_speed(w.shift(order), a);
        double dt = tm->dt(w.shift(order), a, mesh.shift(order), CFL);

        //Применяем граничные условия
        double step_t_start;
        bc_left->fill(mesh, w, order);
        bc_right->fill(mesh, w, order);

        auto t0 = tm->now();

        //Линейная реконструкция
        slopes(w, delta_centers, sl);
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

        //Проверка
        for(size_t i = order; i < N-order; i++){
            if(!std::isfinite(w.rho[i]) || w.rho[i] <= 0.0){
                throw std::runtime_error("invalid density value in cell: "+ std::to_string(i));
            }
            if(!std::isfinite(w.P[i]) || w.P[i] <= 0.0){
                throw std::runtime_error("invalid pressure value in cell: " + std::to_string(i));
            }
        }
        
        if(tm->should_write()){
            std::vector<WriterValue> f_t{
                {"reconstruct_time", tm->to_ms(t1 - t0)},
                {"riem_time", tm->to_ms(t2 - t1)},
                {"update_time", tm->to_ms(t3-t2)}
            };
            writer->remember(tm->time(), f_t);
            writer->write_layer(w.N-2*order, time_layer);
        }
    }
};