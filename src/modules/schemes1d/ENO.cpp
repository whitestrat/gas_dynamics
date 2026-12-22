#include "solver_intf.hpp"
#include <cmath>
#include <chrono>
#include "lib/reconstruction/ENO.hpp"
#include "lib/initialization/mean_q.hpp"
#include <memory>
#include <algorithm>
#include <stdexcept>
#include <string>

bool is_close(double a, double b, double rtol = 1e-6, double atol = 1e-10){
    if (a == b) return true;
    return std::abs(a - b) <= std::max(atol, rtol * std::max(std::abs(a), std::abs(b)));
}

class ENOSolver : public Solver{
    Mesh mesh;
    EOS* EoS;
    RiemannSolver* Riem;
    std::unique_ptr<Reconstruction> Rec;

    Writer* writer;
    TimeManager* tm;

    BC1d* bc_left;
    BC1d* bc_right;

    vec delta_x;

    Container right_container, left_container, tmp_q_c;
    Q left, right, tmp_q;

    Container q_c, w_c;
    Q q; W w;
    vec mesh_data;

    Container left_w_c, right_w_c;
    W left_w, right_w;

    Container flows;
    F f;

    vec a;

    size_t N;

    std::vector<WriterColumn> time_layer;

    bool use_haracter = true;
    double h = 0.0;

public:
    ENOSolver() : Solver(/*order*/3){}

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
            write(0.0, 0.0, 0.0);
            
            if(options.contains("reconstruction_variables")){
                if(options["reconstruction_variables"] == "characteristic"){
                    use_haracter = true;
                }
                if(options["reconstruction_variables"] == "conservative"){
                    use_haracter = false;
                }
            }

            if(options.contains("weighted")){
                if(options["weighted"] == "true"){
                    Rec = std::make_unique<WENO>(EoS, use_haracter);
                }
                else if(options["weighted"] == "false"){
                    Rec = std::make_unique<ENO>(EoS, use_haracter);
                }
                else{
                    throw std::runtime_error("use weighted: true for WENO or false for ENO");
                }
                
            }
            else{
                Rec = std::make_unique<ENO>(EoS, use_haracter);
            }
            //Проверка сетки на равномерность
            h = mesh.x[order+1] - mesh.x[order];
            for(size_t i = order+1; i < w.N-order; i++){
                if(!is_close(mesh.x[i+1] - mesh.x[i], h)){
                    throw std::runtime_error("ENO/WENO needs unoform mesh");
                }
            }

            //Выделяем память под вспомогательные массивы
            a = vec(Np);

            EoS->to_conservative(w, q);

            tmp_q_c.alocate(N);
            tmp_q.link(tmp_q_c);

            left_container.alocate(N-2*order+1);
            left.link(left_container);

            right_container.alocate(N-2*order+1);
            right.link(right_container);

            left_w_c.alocate(N-2*order+1);
            left_w.link(left_w_c);

            right_w_c.alocate(N-2*order+1);
            right_w.link(right_w_c);

            flows.alocate(N+1);
            f.link(flows);
        }
   

    void advance(double CFL) override {

        size_t order = get_order();
        EoS->sound_speed(q.shift(order), a.data());
        double dt = tm->dt(q.shift(order), a, mesh.shift(order), CFL);
        double dt_dx = dt/h;
       
        //Запускаем Рунге-Кутту


        //Первый шаг
        //граничные условия
        bc_left->fill_left(mesh, q, order);
        bc_right->fill_right(mesh, q, order);
        //реконструкция - только для физических ячеек
        //left и right размера под все ячейки ==> значения только в физических
        auto t_11 = tm->now();
        Rec->reconstruct(q, left, right);
        auto t_12 = tm->now();
        //Потоки
        EoS->to_primitive(right, right_w);
        EoS->to_primitive(left, left_w);
        Riem -> flux_S0(left_w, right_w, f.shift(order));
        auto t_13 = tm->now();
        //Обновление
        for(size_t j = 0; j < 3; j++){
            for(size_t i = order; i < N-order; i++){
                tmp_q[j][i] = q[j][i] + dt_dx*(f[j][i]-f[j][i+1]);
            }
        }
        auto t_14 = tm->now();
        //Второй шаг
        bc_left->fill_left(mesh, tmp_q, order);
        bc_right->fill_right(mesh, tmp_q, order);
        //Реконструкция
        auto t_21 = tm->now();
        Rec->reconstruct(tmp_q, left, right);
        auto t_22 = tm->now();
        //Потоки
        EoS->to_primitive(right, right_w);
        EoS->to_primitive(left, left_w);
        Riem -> flux_S0(left_w, right_w, f.shift(order));
        auto t_23 = tm->now();
        //Обновление
        for(size_t j = 0; j < 3; j++){
            for(size_t i = order; i < N-order; i++){
                tmp_q[j][i] = 0.75*q[j][i] + 0.25*(tmp_q[j][i] + dt_dx*(f[j][i]-f[j][i+1]));
            }
        }
        auto t_24 = tm->now();
        //Третий шаг
        bc_left->fill_left(mesh, tmp_q, order);
        bc_right->fill_right(mesh, tmp_q, order);
        //Реконструкция
        auto t_31 = tm->now();
        Rec->reconstruct(tmp_q, left, right);
        //Потоки
        auto t_32 = tm->now();
        EoS->to_primitive(right, right_w);
        EoS->to_primitive(left, left_w);
        Riem -> flux_S0(left_w, right_w, f.shift(order));
        auto t_33 = tm->now();
        //Обновление
        for(size_t j = 0; j < 3; j++){
            for(size_t i = order; i < N-order; i++){
                q[j][i] = 1.0/3.0*q[j][i] + 
                                2.0/3.0*(tmp_q[j][i] + dt_dx*(f[j][i]-f[j][i+1]));
            }
        }
        auto t_34 = tm->now();

        if(tm->should_write()){
            double reconstruction_time = tm->to_ms(t_12-t_11) +tm->to_ms(t_22-t_21) + tm->to_ms(t_32-t_31);
            double riemann_time = tm->to_ms(t_13-t_12) +tm->to_ms(t_23-t_22) + tm->to_ms(t_33-t_32);
            double update_time = tm->to_ms(t_14-t_13) +tm->to_ms(t_24-t_23) + tm->to_ms(t_34-t_33);
            write(reconstruction_time, riemann_time, update_time);
        }

        //Проверка
        //EoS->check(q);
        check();
    }
    //Проверка на разрушение расчёта
    void check(){
        const auto order = get_order();
        for(size_t i = order; i < N-order; i++){
            if(!std::isfinite(q.rho[i]) || q.rho[i] <= 0.0){
                //Выдаём исключения
                throw std::runtime_error("invalid value in cell: "+ std::to_string(i));
            }
        }
    }

    void write(double rec_time, double riem_time, double update_time){
        size_t order = get_order();
        EoS -> to_primitive(q.shift(order), w.shift(order));
        writer->remember(tm->time(), {
                    {"rec_time", rec_time},
                    {"riem_time", riem_time},
                    {"update_time", update_time}
                });
        writer->write_layer(w.N-2*get_order(), time_layer);
    }
};
    
extern "C"{
    Solver* create_solver() noexcept {
        return new ENOSolver();
    }

    void destroy_solver(Solver* sol) noexcept {
        delete sol;
    }
};
