#pragma once
#include "../../../../lib/data_struct.hpp"

using slopes_f = void(*)(W w, const vec& delta_centers, W result);

void reconstruct_values(W w, W slopes, double* delta_x, W left, W right){
    for(size_t i = 0; i < w.N; i++){
        for(size_t j = 1; j < 3; j++){
            left[j][i] = w[j][i] - slopes[j][i]*0.5*delta_x[i];
            right[j][i] = w[j][i] + slopes[j][i]*0.5*delta_x[i];
        }
    }
}