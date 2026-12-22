#pragma once
#include "../../../../lib/data_struct.hpp"
#include "../../../eos/eos_intf.hpp"

constexpr double k[3] = {5.0/18.0, 8.0/18.0, 5.0/18.0};

void init_states(const vec& rho, const vec& u, const vec& P, Q q, EOS* EoS){
    size_t N = (rho.size() - 1)/4;
    Container q_point_c; q_point_c.alocate(3*N);
    Container w_point_c; w_point_c.alocate(3*N);
    W w_point; w_point.link(w_point_c);
    Q q_point; q_point.link(q_point_c);
    
    for (size_t i = 0; i < N; i++) {
        for (size_t j = 0; j < 3; j++) {
            w_point.rho[3*i + j] = rho[4*i + j + 1];
            w_point.u[3*i + j]   = u[4*i + j + 1];
            w_point.P[3*i + j]   = P[4*i + j + 1];
        }
    }
    EoS->to_conservative(w_point, q_point);
    //Усредняем
    for(size_t j = 0; j < 3; j++){
        for (size_t i = 0; i < N; i++) {
            q[j][i] = k[0]*q_point[j][3*i+1] + k[1]*q_point[j][3*i+1] + k[2]*q_point[j][3*i+2];
        }
    }
}