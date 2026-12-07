//Линейная реконструкция
//Потоки из решателя Римана
#include "../../lib/data_struct.hpp"
#include "../riemann/riemann_intf.hpp"

#include <vector>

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
}

std::vector<double> left_values(
    const double* u, const size_t N,
    std::vector<double>& delta_u, std::vector<double>& delta_center, const double* mesh
    ){
    std::vector<double> u_L(N-1);
    u_L[0] = u[0] + delta_u[0]/delta_center[0]*0.5*(mesh[1]-mesh[0]);
    for(size_t i = 1; i < N-1; i++){
        u_L[i] = u[i] + 
        minmod(delta_u[i-1]/delta_center[i-1], delta_u[i]/delta_center[i])*
        0.5*(mesh[i+1]-mesh[i]);
    }
    return u_L;
}

std::vector<double> right_values(
    const double* u, const size_t N,
    std::vector<double>& delta_u, std::vector<double>& delta_center, const double* mesh
    ){
    std::vector<double> u_R(N-1);
    for(size_t i = 0; i < N-2; i++){
        u_R[i] = u[i+1] - 
        minmod(delta_u[i]/delta_center[i], delta_u[i+1]/delta_center[i+1])*
        0.5*(mesh[i+2]-mesh[i+1]);
    }
    u_R[N-2] = u[N-1] - delta_u[N-2]/delta_center[N-2]*0.5*(mesh[N]-mesh[N-1]);
    return u_R;
}

extern "C"{

    int order(){
        return 2;
    }

    int flows(const double* mesh, const W* cell_walues, F* flows, RiemannSolver* riemann){
        size_t N;
        if(cell_walues->N < 2){
            return -1;
        }
        N = cell_walues->N; //Количество ячеек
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
        std::vector<double> rho_L = left_values(cell_walues->rho, N, delta_rho, delta_center, mesh); 
        std::vector<double> rho_R = right_values(cell_walues->rho, N, delta_rho, delta_center, mesh); 

        std::vector<double> u_L = left_values(cell_walues->u, N, delta_u, delta_center, mesh); 
        std::vector<double> u_R = right_values(cell_walues->u, N, delta_u, delta_center, mesh); 

        std::vector<double> P_L = left_values(cell_walues->P, N, delta_P, delta_center, mesh); 
        std::vector<double> P_R = right_values(cell_walues->P, N, delta_P, delta_center, mesh);

        //Значения на границах
        W left{rho_L.data(), u_L.data(), P_L.data(), rho_L.size()};
        W right{rho_R.data(), u_R.data(), P_R.data(), rho_R.size()};
        int code = riemann -> flux_S0(&left, &right, flows);
        return code;
    }
}