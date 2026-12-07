#pragma once
#include <cstddef>

struct W{ //Примитивные переменные
    double* rho;
    double* u;
    double* P;
    std::size_t N;
};

struct Q{ //Консервативные переменные
    double* rho;
    double* rho_u;
    double* rho_e;
    std::size_t N;
};

struct F {
    double*     F_m;
    double*     F_imp;
    double*     F_e;
    std::size_t N;   // число ГРАНЕЙ, а не ячеек
};