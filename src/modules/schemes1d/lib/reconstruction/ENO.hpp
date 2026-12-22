#pragma once
#include "../../../../lib/data_struct.hpp"
#include "../../../eos/eos_intf.hpp"
#include <cmath>
#include <algorithm>

constexpr double koefs[3][3] = {{1.0/3.0, - 7.0/6.0, 11.0/6.0},
                                {-1.0/6.0, 5.0/6.0, 1.0/3.0},
                                {1.0/3.0, 5.0/6.0, -1.0/6.0}};
constexpr double eps = 1e-6;
constexpr double d[2][3] = {{0.3, 0.6, 0.1},{0.1, 0.6, 0.3}};

class Reconstruction{
    EOS* EoS;
    virtual void left_face(Q q, size_t i, Q left, size_t k) = 0;
    virtual void right_face(Q q, size_t i, Q right, size_t k) = 0;

    using reconstruct_f = void (Reconstruction::*)(Q, Q, Q);
    reconstruct_f reconstruct_method;

    void Rou(Q q, vec& u, vec& H, vec& c){
        //Посчитать давление и энтальпию
        size_t n = q.N;
        double * p = H.data();
        EoS -> pressure_by_conservative(q, p);
        //Средние по Роу
        double sq_rho_l = std::sqrt(q.rho[0]);
        double sq_rho_r;
        double denom;
        double u_l = q.rho_u[0]/sq_rho_l;
        double u_r; 
        double h_l = (q.rho_e[0]+p[0])/sq_rho_l;
        double h_r;
        for(size_t i = 0; i < n-1; i++){
            sq_rho_r = std::sqrt(q.rho[i+1]);
            u_r = q.rho_u[i+1]/sq_rho_r;
            h_r = (q.rho_e[i+1]+p[i+1])/sq_rho_r;
            denom = 1.0/(sq_rho_l + sq_rho_r);
            
            u[i] = (u_l + u_r)*denom;
            H[i] = (h_l + h_r)*denom;

            sq_rho_l = sq_rho_r;
            u_l = u_r;
            h_l = h_r;
        }
        //Скорость звука
        H.resize(n-1);
        EoS -> sound_speed(H, u, c);
    }

    void cons_to_har(Q q, size_t i, Q h,  size_t j,
                        double u, double H, double c){
        double sum20 = (q.rho_e[i] - u *q.rho_u[i] + 0.5*u*u*q.rho[i])/(H - 0.5*u*u);
        double diff20 = (q.rho_u[i] - q.rho[i]*u)/c;
        h[1][j] = q.rho[i] - sum20;
        h[0][j] = 0.5*(sum20 - diff20);
        h[2][j] = 0.5*(sum20 + diff20);
    }

    void har_to_cons(Q h, size_t i, Q q,  size_t j,
                    double u, double H, double c){
        q.rho[j] = h[0][i] + h[1][i] + h[2][i];
        q.rho_u[j] = u*q.rho[j] + c*(h[2][i] - h[0][i]);
        q.rho_e[j] = H*(h[2][i] + h[0][i]) + 0.5*u*u*h[1][i] + u*c*(h[2][i] - h[0][i]);           
    }
public:
    Reconstruction(EOS* _EoS, bool use_haract){
        EoS = _EoS;
        if(use_haract){
            reconstruct_method = &Reconstruction::haract_reconstruction;
        }
        else{
            reconstruct_method = &Reconstruction::conserv_reconstruction;
        }
    }
    virtual ~Reconstruction() = default;
    void reconstruct(Q q, Q left, Q right) {
        (this->*reconstruct_method)(q, left, right);
    }
    //Реконструкция в консервативных переменных
    void conserv_reconstruction(Q q, Q left, Q right){
        //Это просто - нужно только в это поверить
        //left - значение слева, т.е. на правой грани предыдущей ячейки
        //right - значени справа, т.е. на левой грани этой ячеки
        size_t n = q.N;
        for(size_t i = 3; i < n-2; i++){
            right_face(q, i-1, left, i-3);
            left_face(q, i, right, i-3);
        }
    }

    // CHECK: CHAR_VARS
    //Реконструкция в характеристических переменных
    void haract_reconstruction(Q q, Q left, Q right){
        size_t n = q.N;
        vec u(n-1); vec H(n); vec c(n-1);
        Rou(q, u, H, c);

        Container haract_container; haract_container.alocate(5);
        Q h; h.link(haract_container);
        Container tmp_container; tmp_container.alocate(5);
        Q tmp; tmp.link(tmp_container);

        //Заполняем left - правые значения на предыдущей грани
        for(size_t i = 2; i < n-3; i++){
            for(size_t j = 0; j < 5; j++){
                cons_to_har(q, i+j-2, h, j, u[i], H[i], c[i]);
            }
            right_face(h, 2, tmp, 0);
            har_to_cons(tmp, 0, left, i-2, u[i], H[i], c[i]);
        }
        //Заполняем right - левые значения на текущей грани
        for(size_t i = 3; i < n-2; i++){
            for(size_t j = 0; j < 5; j++){
                cons_to_har(q, i+j-2, h, j, u[i-1], H[i-1], c[i-1]);
            }
            left_face(h, 2, tmp, 0);
            har_to_cons(tmp, 0, right, i-3, u[i-1], H[i-1], c[i-1]);
        }
    }
};

// CHECK: ENO3_RECON
class ENO : public Reconstruction{
    //выбор шаблона
     size_t eno_template(Q q, size_t i, size_t j){
        size_t s;
            //первая разность
            double dl = std::abs(q[j][i] - q[j][i-1]);
            double dr = std::abs(q[j][i+1] - q[j][i]);
            if(dl < dr){
                //вторая разность
                double dl2 = std::abs(q[j][i] - 2.0*q[j][i-1] + q[j][i-2]);
                double dr2 = std::abs(q[j][i+1] - 2.0*q[j][i] + q[j][i-1]);
                if(dl2 < dr2){
                    s = 0;
                }
                else{
                    s = 1;
                }
            }
            else{
                //вторая разность
                double dl2 = std::abs(q[j][i+1] - 2.0*q[j][i] + q[j][i-1]);
                double dr2 = std::abs(q[j][i+2] - 2.0*q[j][i+1] + q[j][i]);
                if(dl2 < dr2){
                    s = 1;
                }
                else{
                    s = 2;
                }
            }
        return s;
    }
    //Значение на левой грани
    void left_face(Q q, size_t i, Q left, size_t k) override {
        for(size_t j = 0; j < 3; j++){
            size_t s = eno_template(q, i, j);
            left[j][k] = koefs[2-s][2]*q[j][i-2+s] + koefs[2-s][1]*q[j][i-1+s] + koefs[2-s][0]*q[j][i+s];
        }
    }

    //Значение на правой грани
    void right_face(Q q, size_t i, Q right, size_t k) override {
        for(size_t j = 0; j < 3; j++){
            size_t s = eno_template(q, i, j);
            right[j][k] = koefs[s][0]*q[j][i-2+s] + koefs[s][1]*q[j][i-1+s] + koefs[s][2]*q[j][i+s];
        }
    }
public:
    using Reconstruction::Reconstruction;
};

// CHECK: WENO5_WEIGHTS
class WENO : public Reconstruction{
    //side = 0 - левая, side = 1 - правая
    vec weno_weights(Q q, size_t i, size_t j, size_t side){ 
        vec w(3);
        //так называемая beta
        double* u = q[j];
        w[0] = 13.0/12.0*std::pow((u[i-2] - 2.0*u[i-1] + u[i]), 2) +
                0.25*std::pow((u[i-2] - 4.0*u[i-1] + 3.0*u[i]), 2);
        w[1] = 13.0/12.0*std::pow((u[i-1] - 2.0*u[i] + u[i+1]), 2) +
                0.25*std::pow((u[i-1] - u[i+1]), 2);
        w[2] = 13.0/12.0*std::pow((u[i] - 2.0*u[i+1] + u[i+2]), 2) +
                0.25*std::pow((3.0*u[i] - 4.0*u[i+1] + u[i+2]), 2);

        //так называемые alpha
        for(size_t k = 0; k < 3; k++){
            w[k] = d[side][k]/std::pow((eps + w[k]), 2);
        }
        double denom = w[0] + w[1] + w[2];

        for(size_t k = 0; k < 3; k++){
            w[k] /= denom;
        }
        return w;
    }

    //Значение на левой грани
    void left_face(Q q, size_t i, Q left, size_t k) override {
        for(size_t j = 0; j < 3; j++){
            auto w = weno_weights(q, i, j, 0);
            left[j][k] = 0.0;
            for(size_t s = 0; s < 3; s++){
               left[j][k] += w[s]*(koefs[2-s][2]*q[j][i-2+s] 
                                 + koefs[2-s][1]*q[j][i-1+s]
                                 + koefs[2-s][0]*q[j][i+s]);
            }
        }
    }

    //Значение на правой грани
    void right_face(Q q, size_t i, Q right, size_t k) override {
        for(size_t j = 0; j < 3; j++){
            auto w = weno_weights(q, i, j, 1);
            right[j][k] = 0.0;
            for(size_t s = 0; s < 3; s++){
               right[j][k] += w[s]*(koefs[s][0]*q[j][i-2+s] 
                                  + koefs[s][1]*q[j][i-1+s]
                                  + koefs[s][2]*q[j][i+s]);
            }
        }
    }

public:
    using Reconstruction::Reconstruction;
};