#include "scheme_intf.hpp"
#include <cmath>
#include "lib/linear_reconstruction.hpp"

class GodunovKolganSolver : public Solver{
    Mesh mesh;
    W w;
    EOS* EoS;
    RiemannSolver* Riem;

    OperationInfo* info;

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

    size_t N;
public:
    size_t order; 
    void init(Mesh _mesh, W _state, EOS* _EoS, RiemannSolver* _Riem, 
        BC1d* _bc_left, BC1d* _bc_right, OperationInfo* _info) override {

            double init_t_start;
            mesh = _mesh; w = _state;
            EoS = _EoS; Riem = _Riem; info = _info;
            bc_left = _bc_left; bc_right = _bc_right;
            N = w.N; order = 2;

            //Выделяем память под вспомогательные массивы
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
            double init_t_finish;
            info.init_t(init_t_finish-init_t_start);
        }

    void advance(double dt) override {
        //Применяем граничные условия
        double step_t_start;
        bc_left->fill(mesh, w, order);
        bc_right->fill(mesh, w, order);
        //Линейная реконструкция
        slopes(w, delta_centers, sl);
        reconstruct_values(w.shift(1), sl, delta_x.data()+1, wl, wr);

        //Потоки через значения на границах
        vec Er(N-2*(order-1));
        vec El(N-2*(order-1));
        EoS -> total_energy(wr, Er.data());
        EoS -> total_energy(wl, El.data());

        //Обновляем состояния через консервативные переменные
        EoS->to_conservative(w.shift(order-1), q);
        for(size_t i = 0; i < N-2*(order-1); i++){
            double dt_dx = dt/delta_x[i+1];
            q.rho[i] += dt_dx*(wl.rho[i]*wl.u[i] - wr.rho[i]*wr.u[i]);
            q.rho_u[i] += dt_dx*(wl.rho[i]*wl.u[i]*wl.u[i] + wl.P[i]
                            - wr.rho[i]*wr.u[i]*wr.u[i] - wr.P[i]);
            q.rho_e[i] += dt_dx*((wl.P[i] + wl.rho[i] * El[i])*wl.u[i] 
                            - (wr.P[i] + wr.rho[i] * Er[i])*wr.u[i]);
        }
        EoS->to_primitive(q, tilde_w);
        //Получаем состоние на полушаге
        for(size_t i = 0; i < N-2*(order-1); i++){
            for(size_t j = 0; j < 3; j++){
                tilde_w[j][i] = 0.5*(tilde_w[j][i] + w[j][i+1]);
            }
        }
        reconstruct_values(tilde_w, sl, delta_x.data()+1, wl, wr);

        //Потоки
        Riem -> flux_S0(wr-1, wl+1, f)

        //Обновление только физических ячеек
        EoS->to_conservative(w.shift(order-1), q);
        Q q_tmp = q.shift(1);
        for(size_t i = 0; i < N-2*order; i++){
            for(size_t j = 0; j < 3; j++){
                q_tmp[j][i] += dt/delta_x[i+2]*(f[j][i] - f[j][i+1]);
            }
        }
        EoS->to_primitive(q_tmp, w.shift(order));

        //Проверка
        for(size_t i = order; i < N-order; i++){
            if(!std::isfinite(w.rho[i]) || w.rho[i] <= 0.0){
                throw std::runtime_error("invalid density value in cell: "+ std::to_string(i));
            }
            if(!std::isfinite(w.P[i]) || w.P[i] <= 0.0){
                throw std::runtime_error("invalid pressure value in cell: " + std::to_string(i));
            }
        }
        double step_t_finish;
        info.step_time(step_t_finish - step_t_start);
    }
};