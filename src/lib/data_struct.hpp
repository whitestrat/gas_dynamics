#pragma once
#include <cstddef>
#include <vector>
using vec = std::vector<double>;

struct Mesh{
    double* x = nullptr;
    std::size_t N; //Число граней

    Mesh shift(size_t n) const {
        return Mesh{x+n, N-2*n};
    }
};

struct Container{
    size_t N;
    vec data1; vec data2; vec data3;
    void alocate(size_t _N){
        N = _N;
        data1 = vec(N);
        data2 = vec(N);
        data3 = vec(N);
    }
};

struct W{ //Примитивные переменные
    double* rho = nullptr;
    double* u = nullptr;
    double* P = nullptr;
    std::size_t N;

    double* arr[3] = {rho, u, P};

    void link(Container& cont){
        rho = cont.data1.data();
        u = cont.data2.data();
        P = cont.data3.data();
        N = cont.N;
        arr[0] = rho; arr[1] = u; arr[2] = P;
    }

    W shift(size_t n) const {
        return W{rho+n, u+n, P+n, N-2*n};
    }

    W operator+(size_t n) const {
        return W{rho+n, u+n, P+n, N-n};
    }

    W operator-(size_t n) const {
        return W{rho, u, P, N-n};
    }

    double* operator[](size_t n){
        return arr[n];
    }
    const double* operator[](size_t n)  const  {
        return arr[n];
    }
};

struct Q{ //Консервативные переменные
    double* rho = nullptr;
    double* rho_u = nullptr;
    double* rho_e = nullptr;
    std::size_t N;
    double* arr[3] = {rho, rho_u, rho_e};
    Q shift(size_t n) const {
        return Q{rho+n, rho_u+n, rho_e+n, N-2*n};
    }

    Q operator+(size_t n) const {
        return Q{rho+n, rho_u+n, rho_e+n, N-n};
    }

    Q operator-(size_t n) const {
        return Q{rho, rho_u, rho_e, N-n};
    }

    double* operator[](size_t n){
        return arr[n];
    }

    void link(Container& cont){
        rho = cont.data1.data();
        rho_u = cont.data2.data();
        rho_e = cont.data3.data();
        N = cont.N;
        arr[0] = rho; arr[1] = rho_u; arr[2] = rho_e;
    }
};

struct F {
    double*     F_m = nullptr;
    double*     F_imp = nullptr;
    double*     F_e = nullptr;
    std::size_t N;   // число граней
    double* arr[3] = {F_m, F_imp, F_e};

    F operator+(size_t n) const {
        return F{F_m+n, F_imp+n, F_e+n, N-n};
    }

    F operator-(size_t n) const {
        return F{F_m, F_imp, F_e, N-n};
    }

    F shift(size_t n) const {
        return F{F_m+n, F_imp+n, F_e+n, N-2*n};
    }

    double* operator[](size_t n){
        return arr[n];
    }

    void link(Container& cont){
        F_m = cont.data1.data();
        F_imp = cont.data2.data();
        F_e = cont.data3.data();
        N = cont.N;
        arr[0] = F_m; arr[1] = F_imp; arr[2] = F_e;
    }
};