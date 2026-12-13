#include "scheme_intf.hpp"
#include <cmath>

class GodunovSolver : public Solver{
    Mesh mesh;
    W w;
    EOS* EoS;
    RiemannSolver* Riem;

    OperationInfo* info;

    BC1d* bc_left;
    BC1d* bc_right;

    vec delta_x;

    Container conserv;
    Q q;

    Container flows;
    F f;

    size_t order; size_t N;
public:
    void init(Mesh _mesh, W _state, EOS* _EoS, RiemannSolver* _Riem, 
        BC1d* _bc_left, BC1d* _bc_right, OperationInfo* _info) override {

            double init_t_start;
            mesh = _mesh; w = _state;
            EoS = _EoS; Riem = _Riem; info = _info;
            bc_left = _bc_left; bc_right = _bc_right;
            N = w.N; order = 1;

            //Выделяем память под вспомогательные массивы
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
            double init_t_finish;
            info.init_t(init_t_finish-init_t_start);
        }

    void advance(double dt) override {
        //Применяем граничные условия
        double step_t_start;
        bc_left->fill(mesh, w, order);
        bc_right->fill(mesh, w, order);
        //Без реконструкции сразу в Римана и получаем потоки
        Riem->flux_S0(w-1, w+1, f.shift(order));

        //Обновляем состояния через консервативные переменные
        EoS->to_conservative(w.shift(order), q.shift(order));
        
        for(size_t i = order; i < N-order; i++){
            q.rho[i] += dt/delta_x[i]*(f.F_m[i]-f.F_m[i+1]);
            q.rho_u[i] += dt/delta_x[i]*(f.F_imp[i]-f.F_imp[i+1]);
            q.rho_e[i] += dt/delta_x[i]*(f.F_e[i]-f.F_e[i+1]);
        }

        EoS->to_primitive(q.shift(order), w.shift(order));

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

class GodunovInfo : public OperationInfo{
public:
    void init() = 0;
    virtual void write_info() = 0;
};

extern "C"{
    Solver* create_solver() noexcept {
        return new GodunovSolver();
    }

    void destroy_solver(Solver* sol) noexcept {
        delete sol;
    }
};