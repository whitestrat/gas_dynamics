#pragma once
#include "../../../../lib/data_struct.hpp"

#include "minmod.hpp"
#include "semenov.hpp"
#include <string>
#include <unordered_map>

using slopes_f = void(*)(W w, Mesh mesh, W result);

using max_recon_f = size_t(*)(W w, const Mesh& mesh, W& result);

inline void zero_slopes(W, Mesh, W result){
    for(size_t j = 0; j < 3; j++){
        for(size_t i = 0; i < result.N; i++){
            result[j][i] = 0.0;
        }
    }
}

inline void slopes_vanLeer(W w, Mesh mesh, W result){
    for(size_t j = 0; j < 3; j++){
        for(size_t i = 1; i + 1 < w.N; i++){
            double dx_left = 0.5*(mesh.x[i+1] - mesh.x[i-1]);
            double dx_right = 0.5*(mesh.x[i+2] - mesh.x[i]);
            double left = 2.0*(w[j][i] - w[j][i-1])/dx_left;
            double right = 2.0*(w[j][i+1] - w[j][i])/dx_right;
            double central = (w[j][i+1] - w[j][i-1])/(dx_left+dx_right);
            result[j][i-1] = minmod(central, minmod(left, right));
        }
    }
}

inline slopes_f choose_slopes_f(const std::unordered_map<std::string, std::string>& options){
    auto type = options.find("reconstruction");
    if (type == options.end() || type->second == "minmod") return slopes_minmod;
    if (type->second == "vanLeer") return slopes_vanLeer;
    if (type->second == "godunov") return zero_slopes;
    throw std::runtime_error("unknown reconstruction type: " + type->second);
}

inline max_recon_f choose_max_recon_f(const std::unordered_map<std::string, std::string>& options){
    auto type = options.find("use_max_reconstruction");
    if (type == options.end() || type->second == "None") return nullptr;
    if (type->second == "semenov") return semenov;
    if (type->second == "simultaneous_tilt") return simultaneous_tilt;
    throw std::runtime_error("unknown max reconstruction type: " + type->second);
}

void reconstruct_values(W w, W slopes, double* delta_x, W left, W right){
    for(size_t i = 0; i < w.N; i++){
        for(size_t j = 0; j < 3; j++){
            left[j][i] = w[j][i] - slopes[j][i]*0.5*delta_x[i];
            right[j][i] = w[j][i] + slopes[j][i]*0.5*delta_x[i];
        }
    }
}

// На периодическом стыке обе граничные грани имеют одни и те же состояния.
inline void match_periodic_faces(W left, W right){
    const size_t last = left.N - 1;
    for (size_t j = 0; j < 3; ++j) {
        left[j][last] = left[j][1];
        right[j][0] = right[j][last-1];
    }
}
