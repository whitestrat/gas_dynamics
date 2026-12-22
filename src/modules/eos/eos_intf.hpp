#pragma once
#include <cstddef>
#include "lib/data_struct.hpp"   // W, Q, F

// Пакет входных данных для GUESSP: пары L/R состояний на каждой грани
// Все массивы длины n (n - число граней, а не ячеек)
struct GuessInput {
    const double* rho_L;
    const double* rho_R;
    const double* u_L;
    const double* u_R;
    const double* P_L;
    const double* P_R;
    const double* a_L;
    const double* a_R;
    std::size_t n;
};

class EOS {
public:
    virtual ~EOS() = default;
    
    virtual void init(const double* params, std::size_t n) = 0;

    virtual double gamma() const = 0;

    // Функции состояния
    virtual void internal_energy(const W w, double* result) const = 0;
    virtual void internal_energy(const Q q, double* result) const = 0;

    virtual void total_energy(const W w, double* result) const = 0;
    virtual void total_energy(const Q q, double* result) const = 0;

    virtual void sound_speed(const W w, double* result) const = 0;
    virtual void sound_speed(const Q q, double* result) const = 0;

    virtual void entropy_function(const W w, double* result) const = 0;
    virtual void entropy_function(const Q q, double* result) const = 0;


    // Давление
    virtual void pressure(const W w, double* result) const = 0;
    virtual void pressure(const Q q, double* result) const = 0;

    // Переходы между переменными
    virtual void to_conservative(const W w, Q result) const = 0;
    virtual void to_primitive   (const Q q, W result) const = 0;

    // Функция потоков по значению
    virtual void flows(const Q q, F result, const std::size_t* face_ind = nullptr) const = 0;
    virtual void flows(const W w, F result, const std::size_t* face_ind = nullptr) const  = 0;

    // Функции точного Римана переехали в private RiemannExact в exact.cpp
};

namespace eos_intf{
    using Class = EOS;
    constexpr const char* create_f_name = "create_eos";
    constexpr const char* delete_f_name = "destroy_eos";
}
