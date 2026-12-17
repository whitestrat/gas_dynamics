#include "riemann_intf.hpp"
#include "modules/eos/eos_intf.hpp"

#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <vector>

namespace {

// Создание безопасного NaN
constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();

class RiemannExact : public RiemannSolver {
    const EOS* eos_;
    double eps_;
    int max_iter_;

public:
    RiemannExact(const EOS* eos, const double* params, std::size_t n) {
        if (!eos) {
            throw std::invalid_argument("RiemannExact: eos is null");
        }
        if (!params || n < 2) { 
            throw std::invalid_argument("RiemannExact: need {eps, max_iter}");
        }

        eps_ = params[0];
        max_iter_ = static_cast<int>(params[1]);
        if (!std::isfinite(eps_) || eps_ <= 0.0 || eps_ >= 1.0)
            throw std::invalid_argument("RiemannExact: eps must be in (0,1)");
        if (max_iter_ <= 0)
            throw std::invalid_argument("RiemannExact: max_iter must be > 0");
        eos_ = eos;
    }

    int flux_S0(W wL, W wR, F result) const override {
        // Ошибка пустых/кривых входных (код -1)
        if (!wL.rho || !wL.u || !wL.P ||
            !wR.rho || !wR.u || !wR.P ||
            !result.F_m || !result.F_imp || !result.F_e ||
            wL.N != wR.N || wL.N != result.N || wL.N == 0) {
            return -1;
        }


        // ПРОВЕРКА ГЛАДКОСТИ (не нужно решать распад)!!!
        // if ((wL.rho == wR.rho) && (wL.u == wR.u) && (wL.P == wR.P)) {

        //     result.F_m[i] = w * u;
        //     result.F_imp[i] = r * u * u + p_;
        //     result.F_e[i] = (r * e_ + p_) * u;

        //     return 0;
        // }


        const std::size_t nf = wL.N; // число граней

        // Ошибка корости звука для левых и правых состояний (код -1)
        std::vector<double> aL(nf), aR(nf);
        if (eos_->sound_speed(wL, aL.data()) < 0 ||
            eos_->sound_speed(wR, aR.data()) < 0) {
            return -1;
        }


        // GUESSP на гранях
        GuessInput gi{wL.rho, wR.rho, wL.u, wR.u, wL.P, wR.P, aL.data(), aR.data(), nf};
        std::vector<double> p(nf);
        if (eos_->guess_pressure(&gi, p.data()) < 0) {
            return -1;
        }


        // Метод Ньютона
        std::vector<double> fL(nf), dfL(nf), fR(nf), dfR(nf);
        std::vector<char> conv(nf, 0); // Идентификатор окончания расчета на грани
        std::size_t active = nf; // Счетчик граней в процесе расчета

        int err = 0;
        for (int it = 0; it < max_iter_ && active > 0; ++it) {
            if (eos_->riemann_f(wL.rho, wL.P, p.data(), fL.data(), dfL.data(), nf) < 0 ||
                eos_->riemann_f(wR.rho, wR.P, p.data(), fR.data(), dfR.data(), nf) < 0) {
                return -1;
            }

            for (std::size_t i = 0; i < nf; ++i) {
                if (conv[i]) continue;
                const double delta = fL[i] + fR[i] - (wL.u[i] - wR.u[i]);
                const double df = dfL[i] + dfR[i];
                if (!std::isfinite(delta) || !std::isfinite(df) || df <= 0.0) {
                    p[i] = kNaN;
                    conv[i] = 1;
                    --active;
                    err = 1;
                    continue;
                }
                double pn = p[i] - delta / df;
                if (pn <= 0.0) {
                    pn = p[i] / 2.0;
                }
                if (pn <= 0.0) {
                    p[i] = kNaN;
                    conv[i] = 1;
                    --active;
                    err = 1;
                    continue;
                }
                const double rel = 2.0 * std::fabs(pn - p[i]) / (pn + p[i]);
                p[i] = pn;
                if (rel < eps_) {
                    conv[i] = 1; 
                    --active;
                }
            }
        }
        for (std::size_t i = 0; i < nf; ++i) {
            if (!conv[i]) {
                p[i] = kNaN;
                err = 1;
            }
        }


        // Скорость в звездной области
        if (eos_->riemann_f(wL.rho, wL.P, p.data(), fL.data(), dfL.data(), nf) < 0 ||
            eos_->riemann_f(wR.rho, wR.P, p.data(), fR.data(), dfR.data(), nf) < 0) {
            return -1;
        }
        std::vector<double> u_star(nf);
        for (std::size_t i = 0; i < nf; ++i) {
            if (std::isfinite(fL[i]) && std::isfinite(fR[i])) {
                u_star[i] = (wL.u[i] + wR.u[i] + fR[i] - fL[i]) / 2.0;
            } else {
                u_star[i] = kNaN;
            }
        }


        // Плотности в звездной области
        std::vector<double> rhoL_s(nf), rhoR_s(nf);
        if (eos_->star_density(wL.rho, wL.P, p.data(), rhoL_s.data(), nf) < 0 ||
            eos_->star_density(wR.rho, wR.P, p.data(), rhoR_s.data(), nf) < 0) {
            return -1;
        }


        // Скорости УВ и ВР
        std::vector<double> S_L(nf), S_TL(nf), S_R(nf), S_TR(nf);
        if (eos_->shock_speed(wL.u, wL.P, aL.data(), p.data(), +1, S_L.data(), nf) < 0 ||
            eos_->shock_speed(wR.u, wR.P, aR.data(), p.data(), -1, S_R.data(), nf) < 0) {
            return -1;
        }

        if (eos_->rarefaction_tail(wL.P, aL.data(), u_star.data(), p.data(),
                                          1, S_TL.data(), nf) < 0) {
            return -1;
        }
        if (eos_->rarefaction_tail(wR.P, aR.data(), u_star.data(), p.data(),
                                          -1, S_TR.data(), nf) < 0) {
            return -1;
        }

        std::vector<double> rhoL_f(nf), uL_f(nf), PL_f(nf);
        std::vector<double> rhoR_f(nf), uR_f(nf), PR_f(nf);
        if (eos_->rarefaction_fan(wL.rho, wL.u, wL.P, aL.data(), 0.0, 1,
                                      rhoL_f.data(), uL_f.data(), PL_f.data(), nf) < 0) {
            return -1;
        }
        if (eos_->rarefaction_fan(wR.rho, wR.u, wR.P, aR.data(), 0.0, -1,
                                  rhoR_f.data(), uR_f.data(), PR_f.data(), nf) < 0) {
            return -1;
        }


        // W(S=0) на каждой грани
        std::vector<double> rho0(nf), u0(nf), P0(nf);
        for (std::size_t i = 0; i < nf; ++i) {
            if (!std::isfinite(u_star[i]) || !std::isfinite(p[i])) {
                rho0[i] = u0[i] = P0[i] = kNaN;
                err = 1;
                continue;
            }
            if (0.0 < u_star[i]) { // Левая волна
                if (p[i] > wL.P[i]) { // УВ
                    if (0.0 < S_L[i])     // левая обл.
                        { rho0[i] = wL.rho[i]; u0[i] = wL.u[i]; P0[i] = wL.P[i]; }
                    else                  // звезд.обл.
                        { rho0[i] = rhoL_s[i];  u0[i] = u_star[i]; P0[i] = p[i]; }
                } else {               // ВР
                    const double S_HL = wL.u[i] - aL[i];
                    if (0.0 < S_HL)       // левая обл. 
                        { rho0[i] = wL.rho[i]; u0[i] = wL.u[i]; P0[i] = wL.P[i]; }
                    else if (0.0 > S_TL[i]) // звезд.обл.
                        { rho0[i] = rhoL_s[i];  u0[i] = u_star[i]; P0[i] = p[i]; }
                    else                  // внутри веера
                        { rho0[i] = rhoL_f[i];  u0[i] = uL_f[i];   P0[i] = PL_f[i]; }
                }
            } else {               // Правая волна
                if (p[i] > wR.P[i]) { // УВ
                    if (0.0 > S_R[i])     // левая обл.
                        { rho0[i] = wR.rho[i]; u0[i] = wR.u[i]; P0[i] = wR.P[i]; }
                    else                  // звезд.обл.
                        { rho0[i] = rhoR_s[i];  u0[i] = u_star[i]; P0[i] = p[i]; }
                } else {               // ВР
                    const double S_HR = wR.u[i] + aR[i];
                    if (0.0 > S_HR)       // левая обл.
                        { rho0[i] = wR.rho[i]; u0[i] = wR.u[i]; P0[i] = wR.P[i]; }
                    else if (0.0 < S_TR[i]) // звезд.обл.
                        { rho0[i] = rhoR_s[i];  u0[i] = u_star[i]; P0[i] = p[i]; }
                    else                  // внутри веера
                        { rho0[i] = rhoR_f[i];  u0[i] = uR_f[i];   P0[i] = PR_f[i]; }
                }
            }
        }


        // Полная энерргия
        W w0{ rho0.data(), u0.data(), P0.data(), nf };
        std::vector<double> E(nf);
        if (eos_->total_energy(w0, E.data()) < 0) {
            return -1;
        }


        // Потоки через грани
        for (std::size_t i = 0; i < nf; ++i) {
            const double r = rho0[i], u = u0[i], p_ = P0[i], e_ = E[i];
            if (!std::isfinite(r) || !std::isfinite(u) || !std::isfinite(p_) || !std::isfinite(e_)) {
                result.F_m[i] = result.F_imp[i] = result.F_e[i] = kNaN;
                err = 1;
                continue;
            }
            result.F_m[i] = r * u;
            result.F_imp[i] = r * u * u + p_;
            result.F_e[i] = (r * e_ + p_) * u;
        }

        return err;
    }
};

}



extern "C" {

RiemannSolver* create_riemann_solver(const EOS* eos, const double* params, std::size_t n) noexcept {
    try { return new RiemannExact(eos, params, n); }
    catch (...) { return nullptr; }
}

void destroy_riemann_solver(RiemannSolver* s) noexcept {
    delete s;
}

}

// ошибки +- по одной логике везде, в моменте лень стало прописывать коды
