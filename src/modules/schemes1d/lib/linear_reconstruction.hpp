#pragma once
#include "../../../lib/data_struct.hpp"
#include "minmod.hpp"
#include <cmath>

inline void slopes(W w, const vec& delta_centers, W result){
    double tmp1[3]; double tmp2[3];
    for(size_t j = 0; j < 3; j++){
            tmp1[j] = (w[j][1]-w[j][0])/delta_centers[0];
    }
    for(size_t i = 0; i < w.N-2; i++){
        for(size_t j = 0; j < 3; j++){
            tmp2[j] = (w[j][i+2]-w[j][i+1])/delta_centers[i+1];
            result[j][i] = minmod(tmp1[j], tmp2[j]);
            tmp1[j] = tmp2[j];
        }
    }
}

inline void reconstruct_values(W w, W slopes, double* delta_x, W left, W right){
    for(size_t i = 0; i < w.N; i++){
        for(size_t j = 0; j < 3; j++){
            left[j][i] = w[j][i] - slopes[j][i]*0.5*delta_x[i];
            right[j][i] = w[j][i] + slopes[j][i]*0.5*delta_x[i];
        }
    }
}

inline std::size_t replace_invalid_faces(W left, W right, W cells, std::size_t order) {
    std::size_t replacements = 0;
    for (std::size_t i = 0; i < left.N; ++i) {
        if (left.rho[i] > 0.0 && left.P[i] > 0.0 && std::isfinite(left.rho[i]) &&
            std::isfinite(left.u[i]) && std::isfinite(left.P[i]) &&
            right.rho[i] > 0.0 && right.P[i] > 0.0 && std::isfinite(right.rho[i]) &&
            std::isfinite(right.u[i]) && std::isfinite(right.P[i])) {
            continue;
        }
        for (std::size_t j = 0; j < 3; ++j) {
            left[j][i] = cells[j][i + order - 1];
            right[j][i] = cells[j][i + order];
        }
        ++replacements;
    }
    return replacements;
}
