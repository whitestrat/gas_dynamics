#include "solver_intf.hpp"
#include <cmath>
#include "lib/linear_reconstruction.hpp"

class GKRSolver : public Solver{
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

    Container tilde_w_container;
    W tilde_w;

    vec a;

    std::vector<WriterColumn> time_layer;

    size_t N;
public:
    GKRSolver() { order = 2; }
    void init(Mesh _mesh, W _state, EOS* _EoS, RiemannSolver* _Riem,
        BC1d* _bc_left, BC1d* _bc_right, Writer* _writer, TimeManager* _tm) override {
            mesh = _mesh; w = _state;
            EoS = _EoS; Riem = _Riem; writer = _writer; tm = _tm;
            bc_left = _bc_left; bc_right = _bc_right;
            N = w.N;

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

            conserv.alocate(N-2*(order-1));
            q.link(conserv);

            flows.alocate(N-2*order+1);
            f.link(flows);

            tilde_w_container.alocate(N-2*(order-1));
            tilde_w.link(tilde_w_container);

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
        const auto started = tm->now();
        bc_left->fill_left(mesh, w, order);
        bc_right->fill_right(mesh, w, order);

        W physical = w.shift(order);
        if (EoS->sound_speed(&physical, a.data()) != 0) {
            throw NumericalBreakdown("Не удалось вычислить скорость звука.");
        }
        const double dt = tm->dt(physical, a, mesh.shift(order), CFL);

        //Линейная реконструкция
        auto t0 = tm->now();
        slopes(w, delta_centers, sl);
        reconstruct_values(w.shift(1), sl, delta_x.data()+1, wl, wr);
        auto t1 = tm->now();

        //Потоки через значения на границах
        vec Er(N-2*(order-1));
        vec El(N-2*(order-1));
        EoS->total_energy(&wr, Er.data());
        EoS->total_energy(&wl, El.data());

        //Обновляем состояния через консервативные переменные
        W predictor_cells = w.shift(order - 1);
        EoS->to_conservative(&predictor_cells, &q);
        for(size_t i = 0; i < N-2*(order-1); i++){
            double dt_dx = dt/delta_x[i+1];
            q.rho[i] += dt_dx*(wl.rho[i]*wl.u[i] - wr.rho[i]*wr.u[i]);
            q.rho_u[i] += dt_dx*(wl.rho[i]*wl.u[i]*wl.u[i] + wl.P[i]
                            - wr.rho[i]*wr.u[i]*wr.u[i] - wr.P[i]);
            q.rho_e[i] += dt_dx*((wl.P[i] + wl.rho[i] * El[i])*wl.u[i]
                            - (wr.P[i] + wr.rho[i] * Er[i])*wr.u[i]);
        }
        EoS->to_primitive(&q, &tilde_w);

        //Получаем состоние на полушаге
        for(size_t i = 0; i < N-2*(order-1); i++){
            for(size_t j = 0; j < 3; j++){
                tilde_w[j][i] = 0.5*(tilde_w[j][i] + w[j][i+1]);
            }
        }
        auto t2 = tm->now();
        reconstruct_values(tilde_w, sl, delta_x.data()+1, wl, wr);
        //Потоки
        W left = wr - 1;
        W right = wl + 1;
        fallbacks += replace_invalid_faces(left, right, w, order);
        auto t3 = tm->now();
        if (Riem->flux_S0(&left, &right, &f) != 0) {
            throw NumericalBreakdown("Не удалось вычислить поток Римана.");
        }
        auto t4 = tm->now();
        //Обновление только физических ячеек
        EoS->to_conservative(&predictor_cells, &q);
        Q q_tmp = q.shift(1);
        for(size_t i = 0; i < N-2*order; i++){
            for(size_t j = 0; j < 3; j++){
                q_tmp[j][i] += dt/delta_x[i+2]*(f[j][i] - f[j][i+1]);
            }
        }
        EoS->to_primitive(&q_tmp, &physical);
        //Проверка
        for(size_t i = order; i < N-order; i++){
            if(!std::isfinite(w.u[i])){
                throw NumericalBreakdown("invalid velocity value in cell: " + std::to_string(i));
            }
            if(!std::isfinite(w.rho[i]) || w.rho[i] <= 0.0){
                throw NumericalBreakdown("invalid density value in cell: "+ std::to_string(i));
            }
            if(!std::isfinite(w.P[i]) || w.P[i] <= 0.0){
                throw NumericalBreakdown("invalid pressure value in cell: " + std::to_string(i));
            }
        }
        record_step(writer, tm, physical.N, time_layer, {
            tm->to_ms(t0 - started),
            tm->to_ms(t1 - t0) + tm->to_ms(t3 - t2),
            tm->to_ms(t2 - t1),
            tm->to_ms(t4 - t3),
            tm->to_ms(tm->now() - t4),
        });
    }
};

extern "C"{
    Solver* create_solver() noexcept {
        return new GKRSolver();
    }

    void destroy_solver(Solver* sol) noexcept {
        delete sol;
    }
}
