#pragma once
#include "../../../../lib/data_struct.hpp"
#include <exception>

void init_states(const vec& rho, const vec& u, const vec& P, W w){
    if((rho.size() != u.size()) || (u.size() != P.size())){
        throw std::runtime_error("Initial state size mismatch");
    }
    size_t N = (rho.size() - 1)/4;
    for (size_t i = 0; i < N; i++) {
        w.rho[i] = rho[4*i+2];
        w.u[i]   = u[4*i+2];
        w.P[i]   = P[4*i+2];
    }
}
