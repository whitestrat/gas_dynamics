#pragma once
#include "../../../../lib/data_struct.hpp"
#include <cmath>
#include <algorithm>

using slopes_f = void(*)(const W& w, const Mesh& mesh, W& result);
using max_recon_f = size_t(*)(const W& w, const Mesh& mesh, W& result);

inline double minmod(double a, double b) noexcept {
    if (std::signbit(a) != std::signbit(b)) return 0.0;
    return (std::fabs(a) < std::fabs(b)) ? a : b;
}

void slopes_minmod(const W& w, const Mesh& mesh, W& result){
    double tmp1; double tmp2;
    for(size_t j = 0; j < 3; j++){
        result[j][0] = (w[j][1]-w[j][0])*2.0/(mesh.x[2] - mesh.x[0]);
        result[j][w.N-1] = (w[j][w.N-1]-w[j][w.N-2])*2.0/(mesh.x[w.N] - mesh.x[w.N-2]);
        tmp1 = (w[j][1]-w[j][0])*2.0/(mesh.x[2] - mesh.x[0]);
        for(size_t i = 1; i < w.N-1; i++){
            tmp2 = (w[j][i+1]-w[j][i])*2.0/(mesh.x[i+2] - mesh.x[i]);
            result[j][i] = minmod(tmp1, tmp2);
            tmp1 = tmp2;
        }
    }
}

void zero_slopes(const W& w, const Mesh& mesh, W& result){
    for(size_t j = 0; j < 3; j++){
        for(size_t i = 0; i < w.N; i++){
            result[j][i] = 0.0;
        }
    }
}

void slopes_vanLeer(const W& w, const Mesh& mesh, W& result){
    double left; double central; double right;
    
    for(size_t j = 0; j < 3; j++){
        result[j][0] = (w[j][1]-w[j][0])*2.0/(mesh.x[1] - mesh.x[0]);; 
        result[j][w.N-1] = (w[j][w.N-1]-w[j][w.N-2])*2.0/(mesh.x[w.N] - mesh.x[w.N-1]);
        for(size_t i = 1; i < w.N-1; i++){
            left = (w[j][i]-w[j][i-1])*2.0/(mesh.x[i+1] - mesh.x[i]);
            right = (w[j][i+1]-w[j][i])*2.0/(mesh.x[i+1] - mesh.x[i]);
            central = (w[j][i+1]-w[j][i-1])*2.0/(mesh.x[i+2] + mesh.x[i+1] - mesh.x[i] - mesh.x[i-1]) ;
            
            result[j][i] = minmod(central, minmod(left, right));
        }
    }
}

bool is_close(double a, double b, double rtol = 1e-14, double atol = 1e-30){
    if (a == b) return true;
    return std::abs(a - b) <= std::max(atol, rtol * std::max(std::abs(a), std::abs(b)));
}

// CHECK: SEMENOV_LIMIT
size_t semenov(const W& w, const Mesh& mesh, W& result){
    //Проходим и увеличиваем наклоны где это возможно
    size_t iter_number = 0;
    for(size_t j = 0; j < 3; j++){
        std::vector<bool> to_op(w.N, true);
        bool cont = true;
        while(cont){
            if (++iter_number > std::max<size_t>(1000, 10*w.N)) {
                throw std::runtime_error("invalid value in cell: реконструкция Семёнова не сошлась");
            }
            cont = false;
        for(size_t i = 1; i < w.N-1; i++){ //Первую и последнюю ячейку не меняем
            if(!to_op[i]){continue;}
            double new_s;
            double d_l = w[j][i]- w[j][i-1];
            double d_r = w[j][i+1]- w[j][i];
            if(d_l * d_r > 0){
                //Приращения из-за наклона в соседних ячейках
                double s_l =  0.5*result[j][i-1]*(mesh.x[i] - mesh.x[i-1]);
                double s_r =  0.5*result[j][i+1]*(mesh.x[i+2] - mesh.x[i+1]);
                //Максимальная доступная для поворота разность
                double m = std::min(std::abs(d_l) - std::abs(s_l),
                    std::abs(d_r) - std::abs(s_r));
                //Новый наклон
                new_s = 2.0*std::copysign(std::max(0.0, m), d_r) / (mesh.x[i+1] - mesh.x[i]);

                
            }
            else{
                new_s = 0.0;
            }
            to_op[i] = false;
            if(!is_close(result[j][i], new_s)){
                    result[j][i] = new_s;
                    to_op[i-1] = true;
                    to_op[i+1] = true;
                    cont = true;
            }
        }
        }
    }
    return iter_number;
}

size_t simultaneous_tilt(const W& w, const Mesh& mesh, W& result){
    size_t iter_number = 0;
    const size_t N = w.N;

    for(size_t j = 0; j < 3; j++){
        std::vector<double>  new_slope(N);
        bool cont = true;
        while(cont){
            cont = false;
            if (++iter_number > std::max<size_t>(1000, 10*w.N)) {
                throw std::runtime_error("invalid value in cell: реконструкция Семёнова не сошлась");
            }

            new_slope[0] = result[j][0];
            new_slope[N-1] = result[j][N-1];

            for(size_t i = 1; i < N-1; i++){
                double d_l = w[j][i]   - w[j][i-1];
                double d_r = w[j][i+1] - w[j][i];

                if(d_l * d_r > 0.0){
                    double s_l = 0.5 * result[j][i-1] * (mesh.x[i]   - mesh.x[i-1]);
                    double s_r = 0.5 * result[j][i+1] * (mesh.x[i+2] - mesh.x[i+1]);

                    double m = std::min(std::abs(d_l) - std::abs(s_l),
                                        std::abs(d_r) - std::abs(s_r));

                    new_slope[i] = 2.0 * std::copysign(std::max(0.0, m), d_r)
                        / (mesh.x[i+1] - mesh.x[i]);
                }
                else{
                    new_slope[i] = 0;
                }
            }
            for(size_t i = 1; i + 1 < N; ++i){
                double slope = result[j][i] + 0.5 * (new_slope[i] - result[j][i]);
                if(!is_close(result[j][i], slope)){
                    cont = true;
                }
                result[j][i] = slope;
            }
        }
    }
    return iter_number;
}

//Получить значения по имеющимся приращениям
void reconstruct_values(const W w, const W slopes, const Mesh mesh, W left, W right){
    for(size_t j = 0; j < 3; j++){
        for(size_t i = 0; i < w.N; i++){
                left[j][i] = w[j][i] - slopes[j][i]*0.5*(mesh.x[i+1] - mesh.x[i]);
                right[j][i] = w[j][i] + slopes[j][i]*0.5*(mesh.x[i+1] - mesh.x[i]);
        }
    }
}

//Определяем тип реконструкции
void choose_slopes_f(std::unordered_map<std::string, std::string>& options, slopes_f& func){
    func = slopes_minmod;
    if(options.contains("reconstruction")){
        if(options["reconstruction"] == "minmod"){
            func = slopes_minmod;
        }
        else if(options["reconstruction"] == "vanLeer"){
            func = slopes_vanLeer;
        }
        else if(options["reconstruction"] == "godunov"){
            func = zero_slopes;
        }
        else{
            throw std::runtime_error("unknown reconstruction type" + options["reconstruction"]);
        }
    }
}
bool choose_max_recon_f(std::unordered_map<std::string, std::string>& options, max_recon_f& func){
    if(options.contains("use_max_reconstruction")){
        if(options["use_max_reconstruction"] == "semenov"){
            func = semenov;
            return true;
        }
        else if(options["use_max_reconstruction"] == "simultaneous_tilt"){
            func = simultaneous_tilt;
            return true;
        }
        else if(options["use_max_reconstruction"] == "None"){
            func = nullptr;
            return false;
        }
        else{
            throw std::runtime_error("unknown max reconstruction type" + options["reconstruction"]);
        }
    }
    func = nullptr;
    return false;
}
inline void match_periodic_faces(W left, W right){
    const size_t last = left.N - 1;
    for(size_t j = 0; j < 3; j++){
        left[j][last] = left[j][1];
        right[j][0] = right[j][last-1];
    }
}
