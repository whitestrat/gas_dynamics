#pragma once
#include "data_struct.hpp"
#include <stdexcept>
#include <chrono>

constexpr const double BIG_NUMBER = 1e20;

class TimeManager{

    double t = 0.0;
    std::size_t step = 0;
    bool _should_write = false;
    bool out_by_time = false;
    bool out_by_step = true;
    std::size_t step_interval = 1;
    std::size_t step_counter = 0;
    double t_end;
    double time_interval;
    double time_counter = 0.0;

public:
     //Задан интервал по времени
    void init(double _t_end, double _out_interval){
        if(_t_end <= 0.0){
            throw std::runtime_error("Invalid t_end");
        }
        if(_out_interval <= 0.0){
            throw std::runtime_error("Invalid out interval");
        }
        t_end = _t_end;
        time_interval = _out_interval;
        out_by_time = true;
        out_by_step = false;
    }
    //Задан интервал по шагам
    void init(double _t_end, size_t _step_interval){
        if(_t_end <= 0.0){
            throw std::runtime_error("Invalid t_end");
        }
        if(_step_interval <= 0){
            throw std::runtime_error("Invalid out interval");
        }

        t_end = _t_end;
        step_interval = _step_interval;
        out_by_step = true;
        out_by_time = false;
    };

    double dt_CFL(W w, vec& a, Mesh mesh, double CFL){
        double dt = BIG_NUMBER;
        double probe = 0.0;
        for(size_t i = 0; i < w.N; i++){
            probe = (mesh.x[i+1] - mesh.x[i])/(std::abs(w.u[i]) + a[i]);
            if(probe < dt){
                dt = probe;
            }
        }
        return dt*CFL;
    }
    // CHECK: CFL_DT
    double dt_CFL(Q q, vec& a, Mesh mesh, double CFL){
        double dt = BIG_NUMBER;
        double probe = 0.0;
        for(size_t i = 0; i < q.N; i++){
            probe = (mesh.x[i+1] - mesh.x[i])/(std::abs(q.rho_u[i]/q.rho[i]) + a[i]);
            if(probe < dt){
                dt = probe;
            }
        }
        return dt*CFL;
    }

    //Выбирает шаг по времени исходя их условий для записи и конечного времени
    double choose_dt(double dt){
        if(t_end - t - dt <= 1e-12*t_end){
            _should_write = true;
            dt = t_end - t;
        }
        if(out_by_time){
            if(time_counter+dt >= time_interval){
                dt = time_interval - time_counter;
                _should_write = true;
                time_counter = 0.0;
                t += dt;
                return dt;
            }
            else{
                time_counter += dt;
                t += dt;
                return dt;
            }
        }
        if(out_by_step){
            step_counter++;
            if(step_counter >= step_interval){
                _should_write = true;
                step_counter = 0;
            }
            t += dt;
            return dt;
        }
        throw std::runtime_error("Indefinite out step");
    }
    //Выбор шага по времени
    template<typename T>
    double dt(T state, vec& a, Mesh mesh, double CFL){
        double dt = dt_CFL(state, a, mesh, CFL);
        return choose_dt(dt);
    }

    bool continue_calc(){
        return t < t_end;
    }

    double time() const{return t;}

    bool should_write(){ //Можно вызвать один раз за шаг
        bool tmp = _should_write;
        _should_write = false;
        return tmp;
    }

    auto now(){
        return std::chrono::steady_clock::now();
    }
    template<typename D>
    double to_ms(D diff){
        return std::chrono::duration<double, std::milli>(diff).count();
    }
};