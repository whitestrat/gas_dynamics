#include "solver_intf.hpp"
#include <cmath>
#include <chrono>

class GodunovSolver : public Solver{
    Mesh mesh;
    W w;
    EOS* EoS;
    RiemannSolver* Riem;

    Writer* writer;
    TimeManager* tm;

    BC1d* bc_left;
    BC1d* bc_right;

    vec delta_x;

    Container conserv;
    Q q;

    Container flows;
    F f;

    vec a;

    size_t N;

    std::vector<WriterColumn> time_layer;

public:
    GodunovSolver() { order = 1; }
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

            conserv.alocate(N);
            q.link(conserv);

            flows.alocate(N+1);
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
        const auto started = tm->now();
        bc_left->fill_left(mesh, w, order);
        bc_right->fill_right(mesh, w, order);

        W physical = w.shift(order);
        if (EoS->sound_speed(&physical, a.data()) != 0) {
            throw NumericalBreakdown("Не удалось вычислить скорость звука.");
        }
        const double dt = tm->dt(physical, a, mesh.shift(order), CFL);


        auto t_0 = tm->now();
        //Без реконструкции сразу в Римана и получаем потоки
        W left = w - 1;
        W right = w + 1;
        F face_flows = f.shift(order);
        if (Riem->flux_S0(&left, &right, &face_flows) != 0) {
            throw NumericalBreakdown("Не удалось вычислить поток Римана.");
        }

        auto t_riem = tm->now();

        //Обновляем состояния через консервативные переменные
        Q physical_q = q.shift(order);
        EoS->to_conservative(&physical, &physical_q);

        for(size_t i = order; i < N-order; i++){
            q.rho[i] += dt/delta_x[i]*(f.F_m[i]-f.F_m[i+1]);
            q.rho_u[i] += dt/delta_x[i]*(f.F_imp[i]-f.F_imp[i+1]);
            q.rho_e[i] += dt/delta_x[i]*(f.F_e[i]-f.F_e[i+1]);
        }

        EoS->to_primitive(&physical_q, &physical);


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
            tm->to_ms(t_0 - started),
            0.0,
            0.0,
            tm->to_ms(t_riem - t_0),
            tm->to_ms(tm->now() - t_riem),
        });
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
