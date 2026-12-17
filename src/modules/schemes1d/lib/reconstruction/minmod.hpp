#pragma once
#include "../../../../lib/data_struct.hpp"
#include <cmath>

inline double minmod(double a, double b) noexcept {
    if (std::signbit(a) != std::signbit(b)) return 0.0;
    return (std::fabs(a) < std::fabs(b)) ? a : b;
}

void slopes_minmod(W w, const Mesh mesh, W result){
    double tmp1[3]; double tmp2[3];
    for(size_t j = 0; j < 3; j++){
            tmp1[j] = (w[j][1]-w[j][0])*2.0/(mesh.x[2] - mesh.x[0]);
    }
    for(size_t i = 0; i < w.N-2; i++){
        for(size_t j = 0; j < 3; j++){
            tmp2[j] = (w[j][i+2]-w[j][i+1])*2.0/(mesh.x[i+2] - mesh.x[i]);
            result[j][i] = minmod(tmp1[j], tmp2[j]);
            tmp1[j] = tmp2[j];
        }
    }
}

