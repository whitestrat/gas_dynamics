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
    virtual double gamma() const = 0;

    // Функции состояния
    virtual int internal_energy (W w, double* result) const = 0;
    virtual int total_energy    (W w, double* result) const = 0;
    virtual int sound_speed     (W w, double* result) const = 0;
    virtual void sound_speed    (Q q, double* result) const = 0;
    virtual void sound_speed    (const vec& H, const vec& u, vec& c) const = 0;
    virtual int entropy_function(W w, double* result) const = 0;

    virtual int pressure(const double* rho, const double* e, double* result, std::size_t n) const = 0;
    virtual void pressure(Q q, double* result) const = 0;
    virtual void flows(W w, F result, const std::size_t* face_indices = nullptr) const = 0;
    virtual void flows_by_conservative(Q q, F result) const = 0;

    virtual void pressure_by_conservative(Q q, double* result) const = 0;

    // Переходы между переменными
    virtual int to_conservative(W w, Q result) const = 0;
    virtual int to_primitive   (Q q, W result) const = 0;



    // Функции для точной задачи Римана

    // Функция Римана и ее производная для метода Ньютона
    virtual int riemann_f(const double* rho, const double* P, const double* p,
                          double* f, double* df, std::size_t n) const = 0;

    // Плотность в звездной области
    virtual int star_density(const double* rho, const double* P, const double* p_star,
                             double* rho_star, std::size_t n) const = 0;

    // Скорость УВ
    virtual int shock_speed(const double* u, const double* P, const double* a,
                            const double* p_star, int side, double* S, std::size_t n) const = 0;

    // Скорость хвоста ВР
    virtual int rarefaction_tail(const double* P, const double* a,
                                       const double* u_star, const double* p_star, int side,
                                       double* S_tail, std::size_t n) const = 0;

    // Состояние внутри веера ВР в точке S
    // side = +1 — левый веер, side = -1 — правый веер
    virtual int rarefaction_fan(const double* rho, const double* u, const double* P,
                                   const double* a, double S, int side,
                                   double* rho_out, double* u_out, double* P_out,
                                   std::size_t n) const = 0;

    // GUESSP: 3 типовых + общая
    virtual int guess_linear(const GuessInput* in, double* p_lin) const = 0;
    virtual int guess_two_shocks(const GuessInput* in, const double* p_lin, double* p_out) const = 0;
    virtual int guess_two_rarefactions(const GuessInput* in, double* p_out) const = 0;
    virtual int guess_pressure(const GuessInput* in, double* p_out) const = 0;
};

namespace eos_intf{
    using Class = EOS;
    constexpr const char* create_f_name = "create_eos";
    constexpr const char* delete_f_name = "destroy_eos";
}
