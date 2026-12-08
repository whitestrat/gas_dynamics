//Линейная реконструкция
//Потоки из решателя Римана
#include "../../lib/data_struct.hpp"
#include "../riemann/riemann_intf.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

namespace {

std::size_t fallback_count = 0;

double minmod(double a, double b) {
    if (a * b <= 0.0) {
        return 0.0;
    }
    return a > 0.0 ? std::min(a, b) : std::max(a, b);
}

bool valid_face(double rho, double u, double p) {
    return std::isfinite(rho) && rho > 0.0 &&
           std::isfinite(p) && p > 0.0 && std::isfinite(u);
}

} // namespace

std::vector<double> left_values(
    const double* u, const size_t Np,
    std::vector<double>& delta_u, std::vector<double>& delta_center, const double* mesh
    ){
    std::vector<double> u_L(Np+1);
    for(size_t i = 0; i <= Np; i++){
        //Первая физическая с индексом 2, смотрим  слева
        u_L[i] = u[i+1] + 
        minmod(delta_u[i]/delta_center[i], delta_u[i+1]/delta_center[i+1])*
        0.5*(mesh[i+2]-mesh[i+1]);
    }
    return u_L;
}

std::vector<double> right_values(
    const double* u, const size_t Np,
    std::vector<double>& delta_u, std::vector<double>& delta_center, const double* mesh
    ){
    std::vector<double> u_R(Np+1);
    for(size_t i = 0; i <= Np; i++){
        //Первая физическая с индексом 2, смотрим  справа
        u_R[i] = u[i+2] - 
        minmod(delta_u[i+1]/delta_center[i+1], delta_u[i+2]/delta_center[i+2])*
        0.5*(mesh[i+3]-mesh[i+2]);
    }
    return u_R;
}

extern "C"{

    std::size_t reconstruction_fallbacks() {
        return fallback_count;
    }

    int order(){
        return 2;
    }

    int flows(const double* mesh, const W* cell_walues, F* flows, RiemannSolver* riemann, EOS*, double){
        size_t N;
        if(cell_walues->N < 6){
            return -1;
        }
        N = cell_walues->N; //Количество ячеек вместе с фиктивными
        size_t n_fict = order(); //Число фиктивных ячеек
        size_t Np = N - 2*n_fict; //Количество ячеек без фиктивных

        std::vector<double> delta_center(N-1);//Расстояния между центрами ячеек

        std::vector<double> delta_rho(N-1);
        std::vector<double> delta_u(N-1);
        std::vector<double> delta_P(N-1);

        for(size_t i = 0; i < N-1; i++){
            delta_center[i] = 0.5*(mesh[i+2] - mesh[i]);
            delta_rho[i] = cell_walues->rho[i+1] - cell_walues->rho[i];
            delta_u[i] = cell_walues->u[i+1] - cell_walues->u[i];
            delta_P[i] = cell_walues->P[i+1] - cell_walues->P[i];
        }
        std::vector<double> rho_L = left_values(cell_walues->rho, Np, delta_rho, delta_center, mesh); 
        std::vector<double> rho_R = right_values(cell_walues->rho, Np, delta_rho, delta_center, mesh); 

        std::vector<double> u_L = left_values(cell_walues->u, Np, delta_u, delta_center, mesh); 
        std::vector<double> u_R = right_values(cell_walues->u, Np, delta_u, delta_center, mesh); 

        std::vector<double> P_L = left_values(cell_walues->P, Np, delta_P, delta_center, mesh); 
        std::vector<double> P_R = right_values(cell_walues->P, Np, delta_P, delta_center, mesh);

        // Если реконструкция недопустима, берём средние обеих ячеек.
        for (std::size_t i = 0; i <= Np; ++i) {
            if (valid_face(rho_L[i], u_L[i], P_L[i]) &&
                valid_face(rho_R[i], u_R[i], P_R[i])) {
                continue;
            }

            const std::size_t left_cell = i + n_fict - 1;
            const std::size_t right_cell = left_cell + 1;
            rho_L[i] = cell_walues->rho[left_cell];
            u_L[i] = cell_walues->u[left_cell];
            P_L[i] = cell_walues->P[left_cell];
            rho_R[i] = cell_walues->rho[right_cell];
            u_R[i] = cell_walues->u[right_cell];
            P_R[i] = cell_walues->P[right_cell];
            ++fallback_count;
        }

        //Значения на границах
        W left{rho_L.data(), u_L.data(), P_L.data(), Np+1};
        W right{rho_R.data(), u_R.data(), P_R.data(), rho_R.size()};
        int code = riemann -> flux_S0(&left, &right, flows);
        return code;
    }
}