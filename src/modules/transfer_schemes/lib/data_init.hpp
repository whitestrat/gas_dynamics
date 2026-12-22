#pragma once

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>

bool is_close(double a, double b, double rtol = 1e-6, double atol = 1e-10){
    if (a == b) return true;
    return std::abs(a - b) <= std::max(atol, rtol * std::max(std::abs(a), std::abs(b)));
}

using vec = std::vector<double>;
//Функция задания начальных условий по сетке
void init_state(vec& x_0, vec& u_0, vec& u, std::size_t order){
    if(u_0.size() < order || x_0.size() != u_0.size()+1 ||
       !std::all_of(u_0.begin(), u_0.end(), [](double value){ return std::isfinite(value); })){
        throw std::runtime_error("Mesh and states data size mismatch");
    }
    u.resize(u_0.size() + 2*order);
    for(std::size_t i = 0; i < u_0.size(); i++){
        u[i+order] = u_0[i];
    }
}
//Функция задания сетки с фиктиными ячейками
double init_mesh(vec& x_0, vec& x, std::size_t order){

    //Проверка сетки на равномерность
    if(x_0.size() < order+1){
        throw std::runtime_error("transfer schemes need at least order cells");
    }
    double h = x_0[1] - x_0[0];
    if(!std::isfinite(h) || h <= 0.0){
        throw std::runtime_error("transfer schemes need an increasing mesh");
    }
    for(size_t i = 1; i < x_0.size()-1; i++){
        if(!std::isfinite(x_0[i+1]) || x_0[i+1] <= x_0[i] || !is_close(x_0[i+1] - x_0[i], h)){
            throw std::runtime_error("transfer schemes need uniform mesh");
        }
    }

    x.resize(x_0.size() + 2*order);
    for(std::size_t i = 0; i < x_0.size(); i++){
        x[i+order] = x_0[i];
    }

    for(std::size_t i = order; i != 0; i--){
        x[i-1] = x[i] - h;
    }
    for(std::size_t i = x_0.size() + order; i < x.size(); i++){
        x[i] = x[i-1] + h;
    }

    return h;
}