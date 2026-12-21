#pragma once

#include <vector>

using vec = std::vector<double>;
//Функция задания начальных условий по сетке
void init_state(vec& x_0, vec& u_0, vec& u, std::size_t order){
    if(x_0.size() != u_0.size()+1){
        throw std::runtime_error("Mesh and states data size mismatch");
    }
    u.resize(u_0.size() + 2*order);
    for(std::size_t i = 0; i < u_0.size(); i++){
        u[i+order] = u_0[i];
    }
}
//Функция задания сетки с фиктиными ячейками
void init_mesh(vec& x_0, vec& x, std::size_t order){
    x.resize(x_0.size() + 2*order);
    for(std::size_t i = 0; i < x_0.size(); i++){
        x[i+order] = x_0[i];
    }
}