#include "eos_intf.hpp"

#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

// Создание безопасного NaN
constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();

// Функции для проверки корректности значений
inline bool ok(double v)       { return std::isfinite(v); }
inline bool positive(double v) { return std::isfinite(v) && v > 0.0; }


// Внутри класса все функции записывают результат действия по указателю
// На выходе из функции код ошибки: 0-проблем нет; 1-где-то косякнулся расчет; -1-ошибка на входе
class IdealGas : public EOS {
    double gamma_;

public:
    double gamma() const override { return gamma_; }

    // Проверка корректности входных параметров
    IdealGas(const double* params, std::size_t n) {
        if (!params || n < 1) throw std::invalid_argument("IdealGas: empty params");
        gamma_ = params[0];
        if (!ok(gamma_) || gamma_ <= 1.0)
            throw std::invalid_argument("IdealGas: gamma must be finite and > 1");
    }


    // Проверка внутренней энергии
    int internal_energy(W w, double* result) const override {
        // Ошибка пустых входных (код -1)
        if (!result || !w.rho || !w.P) {
            return -1;
        }

        int err = 0; // Все норм (код 0)
        for (std::size_t i = 0; i < w.N; ++i) {
            const double r = w.rho[i], p = w.P[i];

            // Ошибка значения плотности/давления (код 1)
            if (!positive(r) || !positive(p)) {
                result[i] = kNaN;
                err = 1;
                continue;
            }

            const double e = p / ((gamma_ - 1.0) * r);
            // Ошибка значения энергии (код 1)
            if (positive(e)) {
                result[i] = e;
            } else {
                err = 1;
                result[i] = kNaN;
            }
        }

        return err;
    }

    // Проверка полной энергии
    int total_energy(W w, double* result) const override {
        // Ошибка пустых входных (код -1)
        if (!result || !w.rho || !w.u || !w.P) {
            return -1;
        }

        int err = 0; // Все норм (код 0)
        for (std::size_t i = 0; i < w.N; ++i) {
            const double r = w.rho[i], u = w.u[i], p = w.P[i];

            // Ошибка значения плотности/давления/скорости (код 1)
            if (!positive(r) || !positive(p) || !ok(u)) {
                result[i] = kNaN; 
                err = 1;
                continue;
            }

            const double e = p / ((gamma_ - 1.0) * r);
            const double E = e + 0.5 * u * u;
            // Ошибка значения энергии (код 1)
            if (positive(E)) {
                result[i] = E;
            } else { 
                err = 1;
                result[i] = kNaN;
            }
        }

        return err;
    }

    // Проверка скорости звука
    int sound_speed(W w, double* result) const override {
        // Ошибка пустых входных (код -1)
        if (!result || !w.rho || !w.P) {
            return -1;
        }

        int err = 0; // Все норм (код 0)
        for (std::size_t i = 0; i < w.N; ++i) {
            const double r = w.rho[i], p = w.P[i];
            // Ошибка значения плотности/давления (код 1)
            if (!positive(r) || !positive(p)) {
                result[i] = kNaN;
                err = 1;
                continue;
            }

            const double a = std::sqrt(gamma_ * p / r);
            // Ошибка значения скорости звука (код 1)
            if (positive(a)) {
                result[i] = a;
            } else {
                err = 1;
                result[i] = kNaN;
            }
        }

        return err;
    }

    void sound_speed(Q q, double* result) const override {
        pressure_by_conservative(q, result);
        for (std::size_t i = 0; i < q.N; ++i) {
            result[i] = std::sqrt(gamma_ * result[i] / q.rho[i]);
        }
    }

    void sound_speed(const vec& H, const vec& u, vec& c) const override {
        for (std::size_t i = 0; i < H.size(); ++i) {
            const double c2 = (gamma_ - 1.0) * (H[i] - 0.5 * u[i] * u[i]);
            if (!positive(c2)) {
                throw std::runtime_error("invalid value in cell: Roe sound speed at face " + std::to_string(i));
            }
            c[i] = std::sqrt(c2);
        }
    }


    // Проверка энтропийной функции
    int entropy_function(W w, double* result) const override {
        // Ошибка пустых входных (код -1)
        if (!result || !w.rho || !w.P) {
            return -1;
        }

        int err = 0; // Все норм (код 0)
        for (std::size_t i = 0; i < w.N; ++i) {
            const double r = w.rho[i], p = w.P[i];
            // Ошибка значения плотности/давления (код 1)
            if (!positive(r) || !positive(p)) {
                result[i] = kNaN;
                err = 1;
                continue;
            }

            const double s = p / std::pow(r, gamma_);
            // Ошибка значения энтропийной функции (код 1)
            if (positive(s)) {
                result[i] = s;
            } else {
                err = 1;
                result[i] = kNaN;
            }
        }

        return err;
    }

    // Проверка давления
    int pressure(const double* rho, const double* e, double* result, std::size_t n) const override {
        // Ошибка пустых входных (код -1)
        if (!rho || !e || !result) {
            return -1;
        }

        int err = 0; // Все норм (код 0)
        for (std::size_t i = 0; i < n; ++i) {
            const double r = rho[i], ei = e[i];
            // Ошибка значения плотности/энергии (код 1)
            if (!positive(r) || !positive(ei)) {
                result[i] = kNaN;
                err = 1;
                continue;
            }

            const double p = ei * r * (gamma_ - 1.0);
            // Ошибка значения давления (код 1)
            if (positive(p)) {
                result[i] = p;
            } else {
                err = 1;
                result[i] = kNaN;
            }
        }
        return err;
    }



    void pressure(Q q, double* result) const override {
        pressure_by_conservative(q, result);
    }

    void flows(W w, F result, const std::size_t* face_indices) const override {
        for (std::size_t i = 0; i < w.N; ++i) {
            const std::size_t face = face_indices ? face_indices[i] : i;
            if (face >= result.N) {
                throw std::invalid_argument("Flux array is too small");
            }
            const double rho = w.rho[i];
            const double u = w.u[i];
            const double p = w.P[i];
            if (!positive(rho) || !positive(p) || !ok(u)) {
                throw std::runtime_error("invalid value in cell: flux at face " + std::to_string(face));
            }

            const double mass = rho * u;
            const double energy = p / (gamma_ - 1.0) + 0.5 * mass * u;
            result.F_m[face] = mass;
            result.F_imp[face] = mass * u + p;
            result.F_e[face] = (energy + p) * u;
        }
    }

    void flows_by_conservative(Q q, F result) const override {
        if (result.N < q.N) {
            throw std::invalid_argument("Flux array is too small");
        }

        // До вычисления потока импульса храним в его массиве давление.
        pressure_by_conservative(q, result.F_imp);
        for (std::size_t i = 0; i < q.N; ++i) {
            const double u = q.rho_u[i] / q.rho[i];
            const double p = result.F_imp[i];
            result.F_m[i] = q.rho_u[i];
            result.F_imp[i] = q.rho_u[i] * u + p;
            result.F_e[i] = (q.rho_e[i] + p) * u;
        }
    }

    void pressure_by_conservative(Q q, double* result) const override {
        for (std::size_t i = 0; i < q.N; ++i) {
            const double r = q.rho[i];
            if (!positive(r)) {
                throw std::runtime_error("invalid value in cell: density at " + std::to_string(i));
            }

            const double ru = q.rho_u[i];
            const double p = (gamma_ - 1.0) * (q.rho_e[i] - 0.5 * ru * (ru / r));
            if (!positive(p)) {
                throw std::runtime_error("invalid value in cell: pressure at " + std::to_string(i));
            }
            if (result) {
                result[i] = p;
            }
        }
    }


    // Переход от примитивных к консервативным
    int to_conservative(W w, Q result) const override {
        // Ошибка пустых входных (код -1)
        if (w.N != result.N ||
            !w.rho || !w.u || !w.P ||
            !result.rho || !result.rho_u || !result.rho_e) {
            
            return -1;
        }

        int err = 0; // Все норм (код 0)
        for (std::size_t i = 0; i < w.N; ++i) {
            const double r = w.rho[i], u = w.u[i], p = w.P[i];
            // Ошибка плотности/скорости/давления (код 1)
            if (!positive(r) || !positive(p) || !ok(u)) {
                result.rho[i] = result.rho_u[i] = result.rho_e[i] = kNaN;
                err = 1; 
                continue;
            }

            const double e = p / ((gamma_ - 1.0) * r);
            const double E = e + 0.5 * u * u;
            result.rho[i] = r;
            result.rho_u[i] = r * u;
            result.rho_e[i] = r * E;
        }

        return err;
    }


    // Переход от консервативных к примитивным
    int to_primitive(Q q, W result) const override {
        // Ошибка пустых входных (код -1)
        if (q.N != result.N ||
            !q.rho || !q.rho_u || !q.rho_e ||
            !result.rho || !result.u || !result.P) {

            return -1;
        }

        int err = 0; // Все норм (код 0)
        for (std::size_t i = 0; i < q.N; ++i) {
            const double r = q.rho[i], ru = q.rho_u[i], rE = q.rho_e[i];
            // Ошибка понятно чего (код 1)
            if (!positive(r) || !ok(ru) || !ok(rE)) {
                result.rho[i] = result.u[i] = result.P[i] = kNaN;
                err = 1;
                continue;
            }

            const double u = ru / r;
            const double e = rE / r - 0.5 * u * u;
            // Ошибка внутренней энергии (код 1)
            if (!positive(e)) {
                result.rho[i] = result.u[i] = result.P[i] = kNaN;
                err = 1;
                continue;
            }
            result.rho[i] = r;
            result.u[i] = u;
            result.P[i] = e * r * (gamma_ - 1.0);
        }

        return err;
    }



    // Фнукции для точной задачи Римана

    // Значение функции Римана и ее производной
    int riemann_f(const double* rho, const double* P, const double* p_star,
                  double* f, double* df, std::size_t n) const override {
        // Ошибка пустых входных (код -1) 
        if (!rho || !P || !p_star || !f || !df) {
            return -1;
        }

        const double g  = gamma_;

        int err = 0; // Все норм (код 0)
        for (std::size_t i = 0; i < n; ++i) {
            const double r = rho[i], Pk = P[i], pi = p_star[i];
            // Ошибка значения плотности/давления в области/давления в звездной области (код 1)
            if (!positive(r) || !positive(Pk) || !positive(pi)) {
                f[i] = df[i] = kNaN;
                err = 1;
                continue;
            }

            if (pi > Pk) {// Ударная волна
                const double A = 2.0 / ((g + 1.0) * r);
                const double B = (g - 1.0) / (g + 1.0) * Pk;

                f[i]  = (pi - Pk) * std::sqrt(A / (pi + B));
                df[i] = std::sqrt(A / (pi + B)) * (1.0 - (pi - Pk) / (2.0 * (pi + B)));
            } else {// Волна разрежения
                const double a = std::sqrt(g * Pk / r);

                f[i]  = 2.0 * a / (g - 1.0) * (std::pow(pi / Pk, (g - 1.0) / (2.0 * g)) - 1.0);
                df[i] = std::pow(pi / Pk, -(g + 1.0) / (2.0 * g)) / (r * a);
            }
        }

        return err;
    }

    // Плтность в звездной области
    int star_density(const double* rho, const double* P, const double* p_star,
                           double* rho_star, std::size_t n) const override {
        // Ошибка пустых входных (код -1)
        if (!rho || !P || !p_star || !rho_star) {
            return -1;
        }

        const double g = gamma_;

        int err = 0; // Все норм (код 0)
        for (std::size_t i = 0; i < n; ++i) {
            const double r = rho[i], Pk = P[i], pi = p_star[i];
            // Ошибка значений плотности/давления/давления в звездной области (код 1)
            if (!positive(r) || !positive(Pk) || !positive(pi)) {
                rho_star[i] = kNaN;
                err = 1;
                continue;
            }

            if (pi > Pk) { // Ударная волна
                rho_star[i] = r * ((g + 1.0) * pi + (g - 1.0) * Pk) / ((g - 1.0) * pi + (g + 1.0) * Pk);
            } else { // Волна разрежения
                rho_star[i] = r * std::pow(pi / Pk, 1.0 / g);
            }
        }

        return err;
    }

    // Скорость УВ
    int shock_speed(const double* u, const double* P, const double* a, const double* p_star,
                          int side, double* S, std::size_t n) const override {
        // Ошибка пустых входных (код -1)
        if (!u || !P || !a || !p_star || !S) {
            return -1;
        }

        const double g  = gamma_;
        const double sgn = static_cast<double>(side);   // +1 левая, -1 правая


        int err = 0; // Все норм
        for (std::size_t i = 0; i < n; ++i) {
            const double Pk = P[i], pi = p_star[i];
            // Ошибка скорости/давления/скорости звука/давления в звезд.обл.
            if (!ok(u[i]) || !positive(Pk) || !positive(a[i]) || !positive(pi)) {
                S[i] = kNaN;
                err = 1;
                continue;
            }

            if (pi <= Pk) { // не УВ — NaN, не ошибка
                S[i] = kNaN;
                continue;
            }

            S[i] = u[i] - sgn * a[i] * std::sqrt((g + 1.0) * pi / (2.0 * g * Pk) + (g - 1.0) / (2.0 * g));
        }

        return err;
    }

    // Скорость хвоста ВР
    int rarefaction_tail(const double* P, const double* a, const double* u_star, const double* p_star,
                               int side, double* S_tail, std::size_t n) const override {
        // Ошибка пустых входных (код -1)
        if (!P || !a || !u_star || !p_star || !S_tail) {
            return -1;
        }

        const double g  = gamma_;
        const double sgn = static_cast<double>(side);   // +1 левая, -1 правая

        int err = 0; // Все норм (код 0)
        for (std::size_t i = 0; i < n; ++i) {
            const double Pk = P[i], pi = p_star[i];
            // Ошибка значений понятно чего (код 1)
            if (!positive(Pk) || !positive(a[i]) || !ok(u_star[i]) || !positive(pi)) {
                S_tail[i] = kNaN;
                err = 1;
                continue;
            }
            if (pi > Pk) { // Не ВР
                S_tail[i] = kNaN;
                continue;
            }

            S_tail[i] = u_star[i] - sgn * a[i] * std::pow(pi / Pk, (g - 1.0) / (2.0 * g));
        }
        return err;
    }

    // Скорость внутри веера ВР
    int rarefaction_fan(const double* rho, const double* u, const double* P,
                           const double* a, double S, int side,
                           double* rho_out, double* u_out, double* P_out,
                           std::size_t n) const override {
        // ОШибка пустых входных (код -1)
        if (!rho || !u || !P || !a || !rho_out || !u_out || !P_out) {
            return -1;
        }

        const double g  = gamma_;
        const double sgn = static_cast<double>(side);   // +1 левая, -1 правая

        int err = 0; // Все норм (код 0)
        for (std::size_t i = 0; i < n; ++i) {
            const double r = rho[i], ui = u[i], Pk = P[i], ai = a[i];
            if (!positive(r) || !ok(ui) || !positive(Pk) || !positive(ai)) {
                rho_out[i] = u_out[i] = P_out[i] = kNaN;
                err = 1;
                continue;
            }
            const double c = 2.0 / (g + 1.0)
                           + sgn * (g - 1.0) * (ui - S) / ((g + 1.0) * ai);
            if (!(c > 0.0)) {
                rho_out[i] = u_out[i] = P_out[i] = kNaN;
                err = 1;
                continue;
            }

            rho_out[i] = r * std::pow(c, 2.0 / (g - 1.0));
            u_out[i]   = 2.0 / (g + 1.0) * (sgn * ai + (g - 1.0) * ui / 2.0 + S);
            P_out[i]   = Pk * std::pow(c, 2.0 * g / (g - 1.0));
        }

        return err;
    }
    // Скорость головы считается сразу внутри Римана (формула простая)


    // GUESSP функции
    int guess_linear(const GuessInput* in, double* p_lin) const override {
        // Ошибка пустых входных (код -1)
        if (!in || !p_lin ||
            !in->rho_L || !in->rho_R || !in->u_L || !in->u_R ||
            !in->P_L || !in->P_R || !in->a_L || !in->a_R) {
                return -1;
        }

        int err = 0; // Все норм (код 0)
        for (std::size_t i = 0; i < in->n; ++i) {
            const double rL = in->rho_L[i], rR = in->rho_R[i];
            const double P_L = in->P_L[i], P_R = in->P_R[i];
            const double a_L = in->a_L[i], a_R = in->a_R[i];
            const double u_L = in->u_L[i], u_R = in->u_R[i];
            // Ошибка плотности/давления/скорости звука/скорости слева или справа (код 1)
            if (!positive(rL) || !positive(rR) || !positive(P_L) || !positive(P_R) ||
                !positive(a_L) || !positive(a_R) || !ok(u_L) || !ok(u_R)) {
                p_lin[i] = kNaN;
                err = 1;
                continue;
            }

            p_lin[i] = (rR * a_R * P_L + rL * a_L * P_R + rL * a_L * rR * a_R * (u_L - u_R)) /
                       (rL * a_L + rR * a_R);
        }

        return err;
    }

    int guess_two_rarefactions(const GuessInput* in, double* p_out) const override {
        // Ошибка пустых входных (код -1)
        if (!in || !p_out) {
            return -1;
        }

        const double g  = gamma_;
        const double z  = (g - 1.0) / (2.0 * g);

        int err = 0;
        for (std::size_t i = 0; i < in->n; ++i) {
            const double P_L = in->P_L[i], P_R = in->P_R[i];
            const double a_L = in->a_L[i], a_R = in->a_R[i];
            const double u_L = in->u_L[i], u_R = in->u_R[i];
            // Ошибка значений параметров (код 1)
            if (!positive(P_L) || !positive(P_R) || !positive(a_L) || !positive(a_R) ||
                !ok(u_L) || !ok(u_R)) {
                p_out[i] = kNaN;
                err = 1;
                continue;
            }

            const double num = a_L + a_R - (g - 1.0) * (u_R - u_L) / 2.0;
            const double den = a_L / std::pow(P_L, z) + a_R / std::pow(P_R, z);
            // Ошибка значения давления
            if (!(den > 0.0) || !(num > 0.0)) {
                p_out[i] = kNaN;
                err = 1;
                continue;
            }

            p_out[i] = std::pow(num / den, 1.0 / z);
        }

        return err;
    }

    int guess_two_shocks(const GuessInput* in, const double* p_lin,
                         double* p_out) const override {
        // Ошибка пустых входных (код -1)
        if (!in || !p_lin || !p_out) {
            return -1;
        }

        const double g  = gamma_;

        int err = 0;
        for (std::size_t i = 0; i < in->n; ++i) {
            const double rL = in->rho_L[i], rR = in->rho_R[i];
            const double P_L = in->P_L[i], P_R = in->P_R[i];
            const double u_L = in->u_L[i], u_R = in->u_R[i];
            const double p_hat = p_lin[i];
            // Ошибка значений параметров (код 1)
            if (!positive(rL) || !positive(rR) || !positive(P_L) || !positive(P_R) ||
                !ok(u_L) || !ok(u_R) || !positive(p_hat)) {
                p_out[i] = kNaN;
                err = 1;
                continue;
            }

            const double mL = std::sqrt(rL * ((g + 1.0) * p_hat + (g - 1.0) * P_L) / 2.0);
            const double mR = std::sqrt(rR * ((g + 1.0) * p_hat + (g - 1.0) * P_R) / 2.0);
            p_out[i] = (mL * mR * (u_L - u_R) + mR * P_L + mL * P_R) / (mL + mR);
        }

        return err;
    }


    // Непосредственно GUESSP
    int guess_pressure(const GuessInput* in, double* p_out) const override {
        // Ошибка пустых входных (код -1)
        if (!in || !p_out) {
            return -1;
        }

        const std::size_t n = in->n;
        std::vector<double> p_lin(n);

        // Ошибка p_lin (критическая => код -1)
        // if (guess_linear(in, p_lin.data()) < 0) {
        //     return -1;
        // }


        // Создаем векторы для 2-х волн ударных и разрежения
        std::vector<double> p_2s(n), p_2r(n);
        guess_two_shocks(in, p_lin.data(), p_2s.data());
        guess_two_rarefactions(in, p_2r.data());

        int err = 0; // Все норм (код 0)
        for (std::size_t i = 0; i < n; ++i) {
            const double P_L = in->P_L[i], P_R = in->P_R[i];
            const double plin  = p_lin[i];
            // Ошибка значений давления (код 1)
            if (!positive(P_L) || !positive(P_R)) {
                p_out[i] = kNaN;
                err = 1;
                continue;
            }

            const double pmin = std::fmin(P_L, P_R);
            const double pmax = std::fmax(P_L, P_R);
            
            // Отбор по правилу GUESSP
            if (pmax / pmin <= 2.0 && pmin <= plin && plin <= pmax) { // лин.прибл.
                p_out[i] = plin;
            } else if (plin < pmin) { // 2 волны разрежения
                // Ошибка значения давления (код 1)
                if (!positive(p_2r[i])) {
                    p_out[i] = kNaN;
                    err = 1;
                } else {
                    p_out[i] = p_2r[i];
                }
            } else { // 2 ударных волны
                // Ошибка значения давления (код 1)
                if (!positive(p_2s[i])) {
                    p_out[i] = kNaN;
                    err = 1;
                } else {
                    p_out[i] = p_2s[i];
                }
            }
        }

        return err;
    }

};

}



extern "C" {

EOS* create_eos(const double* params, std::size_t n) noexcept {
    try { return new IdealGas(params, n); }
    catch (...) { return nullptr; }
}

void destroy_eos(EOS* eos) noexcept {
    delete eos;
}

}