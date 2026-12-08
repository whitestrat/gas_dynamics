//Линейная реконструкция + прердиктор/корректор
//Линейная реконструкция
//Потоки из решателя Римана
#include "../../lib/data_struct.hpp"
#include "../eos/eos_intf.hpp"
#include "../riemann/riemann_intf.hpp"

#include <cmath>
#include <vector>

namespace {
std::size_t fallback_count = 0;

bool valid_face(double rho, double u, double p) {
    return std::isfinite(rho) && rho > 0.0 && std::isfinite(u) &&
           std::isfinite(p) && p > 0.0;
}
}

double minmod(double a, double b){
    if (a*b <= 0.0){
        return 0.0;
    }
    if(a < 0.0){
        if(b > a){
            return b;
        }
        else{
            return a;
        }
    }
    if(a > 0.0){
        if(b > a){
            return a;
        }
        else{
            return b;
        }
    }
    return 0.0;
}

std::vector<double> slope_minmod(double* u, size_t N, std::vector<double>& delta){
    double tmp1; double tmp2;
    std::vector<double> result(N);
    tmp1 = (u[1]-u[0])/delta[0];
    for(size_t i = 1; i < N-1; i++){
        tmp2 = (u[i+1] - u[i])/delta[i];
        result[i] = minmod(tmp1, tmp2);
        tmp1 = tmp2;
    }
    return result;
}

std::vector<double> left_value(double* u, const double* mesh, std::vector<double>& slope){
    std::vector<double> result(slope.size());
    for(size_t i = 1; i < slope.size()-1; i++){
        result[i] = u[i] - slope[i]*0.5*(mesh[i+1] - mesh[i]);
    }
    return result;
}

std::vector<double> right_value(double* u, const double* mesh, std::vector<double>& slope){
    std::vector<double> result(slope.size());
    for(size_t i = 1; i < slope.size()-1; i++){
        result[i] = u[i] + slope[i]*0.5*(mesh[i+1] - mesh[i]);
    }
    return result;
}

extern "C"{

    std::size_t reconstruction_fallbacks() {
        return fallback_count;
    }

    int order(){ //Порядок по пространству
        return 2;
    }

    int flows(const double* mesh, const W* w, F* flows, RiemannSolver* riemann, EOS* EoS, double dt){
        //Посчитать реконструкцию - для каждой ячейки по левому и правому значению
        //Через эти значения посчитать потоки и обновить значения, получить предварительные значения
        //Посчитать среднее для оценки на половинном шаге
        //Через ту же реконструкцию получаем значения для з.Римана
        //Считаем потоки через Римана и отдаём их
        size_t N;
        if(w->N < 6){
            return -1;
        }
        
        N = w->N; //Количество ячеек вместе с фиктивными
        size_t n_fict = order(); //Число фиктивных ячеек
        size_t Np = N - 2*n_fict; //Количество ячеек без фиктивных

        std::vector<double> delta_center(N-1);//Расстояния между центрами ячеек
        for(size_t i = 0; i < N-1; i++){
            delta_center[i] = 0.5*(mesh[i+2] - mesh[i]);
        }

        //Выбрать наклоны для каждой из ячеек
        std::vector<double> slope_rho = slope_minmod(w->rho, N, delta_center);
        std::vector<double> slope_u = slope_minmod(w->u, N, delta_center);
        std::vector<double> slope_P = slope_minmod(w->P, N, delta_center);
        //Получить значения на границах
        std::vector<double> rho_L = left_value(w->rho, mesh, slope_rho);
        std::vector<double> rho_R = right_value(w->rho, mesh, slope_rho);

        std::vector<double> u_L = left_value(w->u, mesh, slope_u);
        std::vector<double> u_R = right_value(w->u, mesh, slope_u);

        std::vector<double> P_L = left_value(w->P, mesh, slope_P);
        std::vector<double> P_R = right_value(w->P, mesh, slope_P);

        std::vector<double> E_L(N); std::vector<double> E_R(N);
        W w_L = {rho_L.data()+1, u_L.data()+1, P_L.data()+1, N-2};
        EoS -> total_energy(&w_L, E_L.data()+1);
        W w_R = {rho_R.data()+1, u_R.data()+1, P_R.data()+1, N-2};
        EoS -> total_energy(&w_R, E_R.data()+1);
        //Посчитать потоки на левых и правых границах
        std::vector<double> f_m_L(N); std::vector<double> f_m_R(N);
        std::vector<double> f_imp_L(N); std::vector<double> f_imp_R(N);
        std::vector<double> f_e_L(N); std::vector<double> f_e_R(N);

        for(size_t i = 1; i < N-1; i++){
            f_m_L[i] = rho_L[i] *  u_L[i];
            f_m_R[i] = rho_R[i] *  u_R[i];

            f_imp_L[i] = f_m_L[i]*u_L[i] + P_L[i];
            f_imp_R[i] = f_m_R[i]*u_R[i] + P_R[i];

            f_e_L[i] = (P_L[i] + rho_L[i] * E_L[i])*u_L[i];
            f_e_R[i] = (P_R[i] + rho_R[i] * E_R[i])*u_R[i];
        }

        //Обновить в консервативных и перевести назад к примитивным, как среднее найти половинный шаг
        std::vector<double> q1(N);
        std::vector<double> q2(N);
        std::vector<double> q3(N);

        Q q{q1.data(), q2.data(), q3.data(), N};
        EoS -> to_conservative(w, &q);

        for(size_t i = 1; i < N-1; i++){
            double d_t_dx = dt/(mesh[i+1]-mesh[i]);
            q1[i] += d_t_dx*(f_m_L[i] - f_m_R[i]);
            q2[i] += d_t_dx*(f_imp_L[i] - f_imp_R[i]);
            q3[i] += d_t_dx*(f_e_L[i] - f_e_R[i]);
        }

        std::vector<double> rho(N);
        std::vector<double> u(N);
        std::vector<double> P(N);

        W w_tilde{rho.data(), u.data(), P.data(), N};
        EoS -> to_primitive(&q, &w_tilde);

        for(size_t i = 1; i < N-1; i++){
            rho[i] = 0.5*(rho[i] + w->rho[i]);
            u[i] = 0.5*(u[i] + w->u[i]);
            P[i] = 0.5*(P[i] + w->P[i]);
        }
        //Восстанавливаем реконструкцию
        rho_L = left_value(rho.data(), mesh, slope_rho);
        u_L = left_value(u.data(), mesh, slope_u);
        P_L = left_value(P.data(), mesh, slope_P);

        rho_R = right_value(rho.data(), mesh, slope_rho);
        u_R = right_value(u.data(), mesh, slope_u);
        P_R = right_value(P.data(), mesh, slope_P);

        // Если реконструкция дала недопустимое состояние, берём средние соседних ячеек.
        for (size_t i = 1; i <= Np + 1; i++) {
            size_t j = i + 1;
            if (valid_face(rho_R[i], u_R[i], P_R[i]) && valid_face(rho_L[j], u_L[j], P_L[j])) {
                continue;
            }
            rho_R[i] = w->rho[i];
            u_R[i] = w->u[i];
            P_R[i] = w->P[i];
            rho_L[j] = w->rho[j];
            u_L[j] = w->u[j];
            P_L[j] = w->P[j];
            ++fallback_count;
        }

        //Считаем потоки
        W riemann_L{rho_R.data()+1, u_R.data()+1, P_R.data()+1, N-3};
        W riemann_R{rho_L.data()+2, u_L.data()+2, P_L.data()+2, N-3};
        int code = riemann -> flux_S0(&riemann_L, &riemann_R, flows);
        return code;
    }
}