#include "../../lib/data_struct.hpp"
#include <cstddef>

extern "C"{
    int boundary_left(double* mesh, W* w, 
        int order, const double* params, std::size_t n){
        //Фиктивные ячейки размером как граничные
        double delta_x = mesh[order+1] - mesh[order];
        mesh[order-1] = mesh[order] - delta_x;
        for(int i = order-1; i > 0; i--){
            mesh[i-1] = mesh[i] - delta_x;
        }
        //Значения в фиктивных ячейках как в граничной
        for(int i = 0; i < order; i++){
            w->rho[i] = w->rho[order];
            w->u[i] = w->u[order];
            w->P[i] = w->P[order];
        }
        return 0;
    }

    int boundary_right(double* mesh, W* w, 
        int order, const double* params, std::size_t n){
        std::size_t N = w->N; //Число ячеек вместе с фиктивыми
        //Фиктивные ячейки размером как граничные
        double delta_x = mesh[N-order] - mesh[N-order-1];
        mesh[N-order+1] = mesh[N - order] + delta_x;
        for(int i = N-order+2; i < N+1; i++){
            mesh[i] = mesh[i-1] + delta_x;
        }
        //Значения в фиктивных ячейках как в граничной
        for(int i = N-order; i < N; i++){
            w->rho[i] = w->rho[N-order-1];
            w->u[i] = w->u[N-order-1];
            w->P[i] = w->P[N-order-1];
        }
        return 0;
    }
}