#include "eos_intf.hpp"

#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <vector>

namespace {

constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();

inline bool ok(double v)       { return std::isfinite(v); }
inline bool positive(double v) { return std::isfinite(v) && v > 0.0; }

class IdealGas : public EOS {
    double gamma_;

public:
    IdealGas(const double* params, std::size_t n) {
        if (!params || n < 1) throw std::invalid_argument("IdealGas: empty params");
        gamma_ = params[0];
        if (!std::isfinite(gamma_) || gamma_ <= 1.0)
            throw std::invalid_argument("IdealGas: gamma must be finite and > 1");
    }

    // ===== Батч-примитивы =====

    int internal_energy(const W* w, double* result) const override {
        if (!w || !result || !w->rho || !w->P) return -1;
        const double g1 = gamma_ - 1.0;
        int err = 0;
        for (std::size_t i = 0; i < w->N; ++i) {
            const double r = w->rho[i], p = w->P[i];
            if (!positive(r) || !positive(p)) { result[i] = kNaN; err = 1; continue; }
            const double e = p / (g1 * r);
            result[i] = positive(e) ? e : (err = 1, kNaN);
        }
        return err;
    }

    int total_energy(const W* w, double* result) const override {
        if (!w || !result || !w->rho || !w->u || !w->P) return -1;
        const double g1 = gamma_ - 1.0;
        int err = 0;
        for (std::size_t i = 0; i < w->N; ++i) {
            const double r = w->rho[i], u = w->u[i], p = w->P[i];
            if (!positive(r) || !positive(p) || !ok(u)) { result[i] = kNaN; err = 1; continue; }
            const double e = p / (g1 * r);
            const double E = e + 0.5 * u * u;
            result[i] = positive(E) ? E : (err = 1, kNaN);
        }
        return err;
    }

    int sound_speed(const W* w, double* result) const override {
        if (!w || !result || !w->rho || !w->P) return -1;
        int err = 0;
        for (std::size_t i = 0; i < w->N; ++i) {
            const double r = w->rho[i], p = w->P[i];
            if (!positive(r) || !positive(p)) { result[i] = kNaN; err = 1; continue; }
            const double a = std::sqrt(gamma_ * p / r);
            result[i] = positive(a) ? a : (err = 1, kNaN);
        }
        return err;
    }

    int entropy_function(const W* w, double* result) const override {
        if (!w || !result || !w->rho || !w->P) return -1;
        int err = 0;
        for (std::size_t i = 0; i < w->N; ++i) {
            const double r = w->rho[i], p = w->P[i];
            if (!positive(r) || !positive(p)) { result[i] = kNaN; err = 1; continue; }
            const double s = p / std::pow(r, gamma_);
            result[i] = positive(s) ? s : (err = 1, kNaN);
        }
        return err;
    }

    int pressure(const double* rho, const double* e,
                 double* result, std::size_t n) const override {
        if (!rho || !e || !result) return -1;
        const double g1 = gamma_ - 1.0;
        int err = 0;
        for (std::size_t i = 0; i < n; ++i) {
            const double r = rho[i], ei = e[i];
            if (!positive(r) || !positive(ei)) { result[i] = kNaN; err = 1; continue; }
            const double p = ei * r * g1;
            result[i] = positive(p) ? p : (err = 1, kNaN);
        }
        return err;
    }

    int to_conservative(const W* w, Q* result) const override {
        if (!w || !result) return -1;
        if (!w->rho || !w->u || !w->P) return -1;
        if (!result->rho || !result->rho_u || !result->rho_e) return -1;
        if (w->N != result->N) return -1;
        const double g1 = gamma_ - 1.0;
        int err = 0;
        for (std::size_t i = 0; i < w->N; ++i) {
            const double r = w->rho[i], u = w->u[i], p = w->P[i];
            if (!positive(r) || !positive(p) || !ok(u)) {
                result->rho[i] = result->rho_u[i] = result->rho_e[i] = kNaN;
                err = 1; continue;
            }
            const double e = p / (g1 * r);
            const double E = e + 0.5 * u * u;
            result->rho[i]   = r;
            result->rho_u[i] = r * u;
            result->rho_e[i] = r * E;
        }
        return err;
    }

    int to_primitive(const Q* q, W* result) const override {
        if (!q || !result) return -1;
        if (!q->rho || !q->rho_u || !q->rho_e) return -1;
        if (!result->rho || !result->u || !result->P) return -1;
        if (q->N != result->N) return -1;
        const double g1 = gamma_ - 1.0;
        int err = 0;
        for (std::size_t i = 0; i < q->N; ++i) {
            const double r = q->rho[i], ru = q->rho_u[i], rE = q->rho_e[i];
            if (!positive(r) || !ok(ru) || !ok(rE)) {
                result->rho[i] = result->u[i] = result->P[i] = kNaN;
                err = 1; continue;
            }
            const double u = ru / r;
            const double e = rE / r - 0.5 * u * u;
            if (!positive(e)) {
                result->rho[i] = result->u[i] = result->P[i] = kNaN;
                err = 1; continue;
            }
            result->rho[i] = r;
            result->u[i]   = u;
            result->P[i]   = e * r * g1;
        }
        return err;
    }

    // ===== Примитивы Римана =====

    int riemann_f(const double* rho, const double* P, const double* p,
                  double* f, double* df, std::size_t n) const override {
        if (!rho || !P || !p || !f || !df) return -1;
        const double g  = gamma_;
        const double g1 = g - 1.0;
        const double z  = g1 / (2.0 * g);
        const double z2 = (g + 1.0) / (2.0 * g);
        int err = 0;
        for (std::size_t i = 0; i < n; ++i) {
            const double r = rho[i], Pk = P[i], pi = p[i];
            if (!positive(r) || !positive(Pk) || !positive(pi)) {
                f[i] = df[i] = kNaN; err = 1; continue;
            }
            if (pi > Pk) {
                // ударная волна
                const double A = 2.0 / ((g + 1.0) * r);
                const double B = g1 / (g + 1.0) * Pk;
                const double F = std::sqrt(A / (pi + B));
                f[i]  = (pi - Pk) * F;
                df[i] = F * (1.0 - (pi - Pk) / (2.0 * (pi + B)));
            } else {
                // волна разрежения (включая вырожденный случай pi == Pk: q=1, f=0)
                const double a = std::sqrt(g * Pk / r);
                const double q = std::pow(pi / Pk, z);
                f[i]  = 2.0 * a / g1 * (q - 1.0);
                df[i] = std::pow(pi / Pk, -z2) / (r * a);
            }
        }
        return err;
    }

    int star_density(const double* rho, const double* P, const double* p_star,
                     double* rho_star, std::size_t n) const override {
        if (!rho || !P || !p_star || !rho_star) return -1;
        const double g = gamma_;
        int err = 0;
        for (std::size_t i = 0; i < n; ++i) {
            const double r = rho[i], Pk = P[i], pi = p_star[i];
            if (!positive(r) || !positive(Pk) || !positive(pi)) {
                rho_star[i] = kNaN; err = 1; continue;
            }
            if (pi > Pk) {
                rho_star[i] = r * ((g + 1.0) * pi + (g - 1.0) * Pk)
                                / ((g - 1.0) * pi + (g + 1.0) * Pk);
            } else {
                // при pi == Pk: pow(1, 1/g) = 1 → rho_star = r (вырожденный случай)
                rho_star[i] = r * std::pow(pi / Pk, 1.0 / g);
            }
        }
        return err;
    }

    // Скорость УВ. NaN — только там, где волна НЕ ударная (pi < Pk).
    // При pi == Pk формула даёт звуковую скорость (u - a) — вырожденный предел.
    int shock_speed(const double* u, const double* P, const double* a,
                    const double* p_star, double* S, std::size_t n) const override {
        if (!u || !P || !a || !p_star || !S) return -1;
        const double g  = gamma_;
        const double g1 = g - 1.0;
        int err = 0;
        for (std::size_t i = 0; i < n; ++i) {
            const double Pk = P[i], pi = p_star[i];
            if (!ok(u[i]) || !positive(Pk) || !positive(a[i]) || !positive(pi)) {
                S[i] = kNaN; err = 1; continue;
            }
            if (pi < Pk) { S[i] = kNaN; continue; }   // ← ФИКС: строгое <
            const double ratio = (g + 1.0) * pi / (2.0 * g * Pk) + g1 / (2.0 * g);
            S[i] = u[i] - a[i] * std::sqrt(ratio);
        }
        return err;
    }

    // Скорость хвоста ВР. NaN — только там, где волна НЕ разреженная (pi > Pk).
    // При pi == Pk формула даёт u_star - a (голова ВР) — вырожденный предел.
    int rarefaction_tail_speed(const double* P, const double* a,
                               const double* u_star, const double* p_star,
                               double* S_tail, std::size_t n) const override {
        if (!P || !a || !u_star || !p_star || !S_tail) return -1;
        const double g = gamma_;
        const double z = (g - 1.0) / (2.0 * g);
        int err = 0;
        for (std::size_t i = 0; i < n; ++i) {
            const double Pk = P[i], pi = p_star[i];
            if (!positive(Pk) || !positive(a[i]) || !ok(u_star[i]) || !positive(pi)) {
                S_tail[i] = kNaN; err = 1; continue;
            }
            if (pi > Pk) { S_tail[i] = kNaN; continue; }   // ← ФИКС: строгое >
            S_tail[i] = u_star[i] - a[i] * std::pow(pi / Pk, z);
        }
        return err;
    }

    int rarefaction_sample(const double* rho, const double* u, const double* P,
                           const double* a, double S, int side,
                           double* rho_out, double* u_out, double* P_out,
                           std::size_t n) const override {
        if (!rho || !u || !P || !a || !rho_out || !u_out || !P_out) return -1;
        const double g  = gamma_;
        const double g1 = g - 1.0;
        const double sg = static_cast<double>(side);   // +1 left, -1 right
        int err = 0;
        for (std::size_t i = 0; i < n; ++i) {
            const double r = rho[i], ui = u[i], Pk = P[i], ai = a[i];
            if (!positive(r) || !ok(ui) || !positive(Pk) || !positive(ai)) {
                rho_out[i] = u_out[i] = P_out[i] = kNaN; err = 1; continue;
            }
            const double c = 2.0 / (g + 1.0)
                           + sg * g1 * (ui - S) / ((g + 1.0) * ai);
            if (!(c > 0.0)) { rho_out[i] = u_out[i] = P_out[i] = kNaN; err = 1; continue; }
            rho_out[i] = r * std::pow(c, 2.0 / g1);
            u_out[i]   = 2.0 / (g + 1.0) * (sg * ai + g1 * ui / 2.0 + S);
            P_out[i]   = Pk * std::pow(c, 2.0 * g / g1);
        }
        return err;
    }

    // ===== GUESSP =====

    int guess_linear(const GuessInput* in, double* p_lin) const override {
        if (!in || !p_lin) return -1;
        if (!in->rho_L || !in->rho_R || !in->u_L || !in->u_R) return -1;
        if (!in->P_L || !in->P_R || !in->a_L || !in->a_R) return -1;
        int err = 0;
        for (std::size_t i = 0; i < in->n; ++i) {
            const double rL = in->rho_L[i], rR = in->rho_R[i];
            const double P_L = in->P_L[i], P_R = in->P_R[i];
            const double a_L = in->a_L[i], a_R = in->a_R[i];
            if (!positive(rL) || !positive(rR) || !positive(P_L) || !positive(P_R) ||
                !positive(a_L) || !positive(a_R) || !ok(in->u_L[i]) || !ok(in->u_R[i])) {
                p_lin[i] = kNaN; err = 1; continue;
            }
            const double Z_L = rL * a_L, Z_R = rR * a_R;
            if (!(Z_L + Z_R > 0.0)) { p_lin[i] = kNaN; err = 1; continue; }
            p_lin[i] = (Z_R * P_L + Z_L * P_R + Z_L * Z_R * (in->u_L[i] - in->u_R[i]))
                       / (Z_L + Z_R);
        }
        return err;
    }

    int guess_two_shocks(const GuessInput* in, const double* p_lin,
                         double* p_out) const override {
        if (!in || !p_lin || !p_out) return -1;
        const double g  = gamma_;
        const double g1 = g - 1.0;
        const double gp = g + 1.0;
        int err = 0;
        for (std::size_t i = 0; i < in->n; ++i) {
            const double rL = in->rho_L[i], rR = in->rho_R[i];
            const double P_L = in->P_L[i], P_R = in->P_R[i];
            const double p_hat = p_lin[i];
            if (!positive(rL) || !positive(rR) || !positive(P_L) || !positive(P_R) ||
                !positive(p_hat)) {
                p_out[i] = kNaN; err = 1; continue;
            }
            const double mL = std::sqrt(rL * (gp * p_hat + g1 * P_L) / 2.0);
            const double mR = std::sqrt(rR * (gp * p_hat + g1 * P_R) / 2.0);
            if (!(mL + mR > 0.0)) { p_out[i] = kNaN; err = 1; continue; }
            p_out[i] = (mL * mR * (in->u_L[i] - in->u_R[i]) + mR * P_L + mL * P_R)
                       / (mL + mR);
        }
        return err;
    }

    int guess_two_rarefactions(const GuessInput* in, double* p_out) const override {
        if (!in || !p_out) return -1;
        const double g  = gamma_;
        const double g1 = g - 1.0;
        const double z  = g1 / (2.0 * g);
        int err = 0;
        for (std::size_t i = 0; i < in->n; ++i) {
            const double P_L = in->P_L[i], P_R = in->P_R[i];
            const double a_L = in->a_L[i], a_R = in->a_R[i];
            if (!positive(P_L) || !positive(P_R) || !positive(a_L) || !positive(a_R) ||
                !ok(in->u_L[i]) || !ok(in->u_R[i])) {
                p_out[i] = kNaN; err = 1; continue;
            }
            const double num = a_L + a_R - g1 * (in->u_R[i] - in->u_L[i]) / 2.0;
            const double den = a_L / std::pow(P_L, z) + a_R / std::pow(P_R, z);
            if (!(den > 0.0) || !(num > 0.0)) { p_out[i] = kNaN; err = 1; continue; }
            p_out[i] = std::pow(num / den, 1.0 / z);
        }
        return err;
    }

    int guess_pressure(const GuessInput* in, double* p_out) const override {
        if (!in || !p_out) return -1;
        const std::size_t n = in->n;

        std::vector<double> p_lin(n);
        if (guess_linear(in, p_lin.data()) < 0) return -1;

        std::vector<double> p_ts(n), p_tr(n);
        std::vector<char> need_ts(n, 0), need_tr(n, 0);

        int err = 0;
        for (std::size_t i = 0; i < n; ++i) {
            const double P_L = in->P_L[i], P_R = in->P_R[i];
            const double pl  = p_lin[i];
            if (!std::isfinite(pl) || pl <= 0.0 || !positive(P_L) || !positive(P_R)) {
                p_out[i] = kNaN; err = 1; continue;
            }
            const double pmin = std::fmin(P_L, P_R);
            const double pmax = std::fmax(P_L, P_R);
            if (pmax / pmin <= 2.0 && pmin <= pl && pl <= pmax) {
                p_out[i] = pl;
            } else if (pl < pmin) {
                need_tr[i] = 1;
            } else {
                need_ts[i] = 1;
            }
        }

        guess_two_shocks(in, p_lin.data(), p_ts.data());
        guess_two_rarefactions(in, p_tr.data());

        for (std::size_t i = 0; i < n; ++i) {
            if (need_ts[i]) {
                if (!std::isfinite(p_ts[i]) || p_ts[i] <= 0.0) {
                    p_out[i] = kNaN; err = 1;
                } else {
                    p_out[i] = p_ts[i];
                }
            } else if (need_tr[i]) {
                if (!std::isfinite(p_tr[i]) || p_tr[i] <= 0.0) {
                    p_out[i] = kNaN; err = 1;
                } else {
                    p_out[i] = p_tr[i];
                }
            }
        }
        return err;
    }
};

} // namespace

extern "C" {

EOS* create_eos(const double* params, std::size_t n) noexcept {
    try { return new IdealGas(params, n); }
    catch (...) { return nullptr; }
}

void destroy_eos(EOS* eos) noexcept {
    delete eos;
}

} // extern "C"