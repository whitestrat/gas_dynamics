#include "riemann_intf.hpp"
#include "modules/eos/eos_intf.hpp"

#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

// Функции для проверки корректности значений
inline bool ok(double v)       { return std::isfinite(v); }
inline bool positive(double v) { return std::isfinite(v) && v > 0.0; }

// При разрушении расчета выбрасывается соответствующая ошибка
void calc_error(const char* message, std::size_t i) {
    throw std::runtime_error(std::string("RiemannHLLC:: ") + message + " at index " + std::to_string(i));
}


class RiemannHLLC : public RiemannSolver {
    const EOS* eos_ = nullptr;
    double gamma_ = 0.0;
    double speed_method_ = 1.0;

public:
    void init(const EOS* eos, const double* params, std::size_t n) override {
        if (!eos) {
            throw std::invalid_argument("RiemannHLLC: empty eos");
        }

        // По умолчанию оценка по средним Роу
        double method = 1.0;
        if (n != 0) {
            if (!params || n != 1) {
                throw std::invalid_argument("RiemannHLLC:: invalid params");
            }
            method = params[0];
            if (method != 1.0 && method != 2.0) {
                throw std::invalid_argument("RiemannHLLC:: method must be 1 or 2");
            }
        }

        eos_ = eos;
        gamma_ = eos->gamma();
        speed_method_ = method;
    }

    // Возвращает число граней, где считается поток HLLС
    std::size_t flux_S0(W wL, W wR, F result) const override {
        if (!eos_) {
            throw std::invalid_argument("RiemannHLLC: empty eos");
        }

        // Ошибка пустых/кривых входных
        if (!wL.rho || !wL.u || !wL.P ||
            !wR.rho || !wR.u || !wR.P ||
            !result.F_m || !result.F_imp || !result.F_e ||
            wL.N != wR.N || wL.N != result.N || wL.N == 0) {
            throw std::invalid_argument("RiemannHLLC: empty wL/wR/result or different size");
        }


        const std::size_t nf = wL.N; // Число граней
        std::vector<std::size_t> hllс_faces; // Грани с разрывом
        for (std::size_t i = 0; i < nf; ++i) {
            if (wL.rho[i] != wR.rho[i] || wL.u[i] != wR.u[i] || wL.P[i] != wR.P[i]) {
                hllс_faces.push_back(i); // Записывает индекс в конец вектора
            }
        }

        const std::size_t count = hllс_faces.size(); // Количество граней с разрывом
        if (count == 0) { // Нет разрыва
            standart_flux(wL, result);
            return 0;
        }
        if (count == nf) { // Поток HLLC на всех гранях
            solve_hllc(wL, wR, result);
            return count;
        }


        // Собираем состояния и сохраняем исходные индексы граней
        Container left_data, right_data, smooth_data;
        left_data.alocate(count);
        right_data.alocate(count);
        smooth_data.alocate(nf - count);

        W left{}, right{}, smooth{};
        left.link(left_data);
        right.link(right_data);
        smooth.link(smooth_data);

        std::vector<std::size_t> smooth_faces(nf - count); // Гладкие грани (без разрыва)
        std::size_t j = 0;
        std::size_t k = 0;
        for (std::size_t i = 0; i < nf; ++i) {
            if (j < count && i == hllс_faces[j]) {
                left.rho[j] = wL.rho[i];
                left.u[j] = wL.u[i];
                left.P[j] = wL.P[i];
                right.rho[j] = wR.rho[i];
                right.u[j] = wR.u[i];
                right.P[j] = wR.P[i];
                ++j;
            } else {
                smooth.rho[k] = wL.rho[i];
                smooth.u[k] = wL.u[i];
                smooth.P[k] = wL.P[i];
                smooth_faces[k] = i;
                ++k;
            }
        }

        standart_flux(smooth, result, smooth_faces.data());
        solve_hllc(left, right, result, hllс_faces.data());
        return count;
    }



private:
    // Оценка Эйнфельдта (по средним Роу)
    void speeds_einfeldt(W wL, W wR, const double* aL, const double* aR,
                         double* S_L, double* S_R, const std::size_t* face_ind) const {

        const std::size_t nf = wL.N; // Число граней
        std::vector<double> EL(nf), ER(nf);

        // Значения полной энергии слева и справа от граней
        eos_->total_energy(wL, EL.data());
        eos_->total_energy(wR, ER.data());

        for (std::size_t i = 0; i < nf; ++i) {
            std::size_t face = i;
            if (face_ind != nullptr) {
                face = face_ind[i];
            }

            double rL = wL.rho[i], rR = wR.rho[i];
            double uL = wL.u[i], uR = wR.u[i];
            double pL = wL.P[i], pR = wR.P[i];
            if (!positive(rL) || !positive(rR) || !ok(uL) || !ok(uR) ||
                !positive(pL) || !positive(pR)) {
                calc_error("speeds_einfeldt: invalid input rho/u/P", face);
            }

            // Энтальпия
            double HL = EL[i] + pL / rL;
            double HR = ER[i] + pR / rR;

            // Средние значения
            double u_av = (std::sqrt(rL) * uL + std::sqrt(rR) * uR) / (std::sqrt(rL) + std::sqrt(rR));
            double H_av = (std::sqrt(rL) * HL + std::sqrt(rR) * HR) / (std::sqrt(rL) + std::sqrt(rR));
            double a2 = (gamma_ - 1.0) * (H_av - 0.5 * u_av * u_av);

            if (!ok(u_av) || !positive(H_av) || !positive(a2)) {
                calc_error("speeds_einfeldt: destruction rho/u/H/a2", face);
            }

            double a_av = std::sqrt(a2);

            S_L[i] = std::fmin(wL.u[i] - aL[i], u_av - a_av);
            S_R[i] = std::fmax(wR.u[i] + aR[i], u_av + a_av);
        }

    }


    // Оценка по давлению
    void speeds_pressure(W wL, W wR, const double* aL, const double* aR,
                         double* S_L, double* S_R, const std::size_t* face_ind) const {

        GuessInput in{wL.rho, wR.rho, wL.u, wR.u, wL.P, wR.P, aL, aR, wL.N};

        const std::size_t nf = wL.N; // Число граней

        std::vector<double> p_star(nf); // Приближение давления
        guess_pressure(in, p_star.data());

        for (std::size_t i = 0; i < nf; ++i) {
            std::size_t face = i;
            if (face_ind != nullptr) {
                face = face_ind[i];
            }

            S_L[i] = wL.u[i] - aL[i];
            S_R[i] = wR.u[i] + aR[i];

            if (p_star[i] > wL.P[i]) {
                S_L[i] = wL.u[i] - aL[i] *
                                   std::sqrt(1 + 0.5 * (gamma_ + 1) / gamma_ * (p_star[i] / wL.P[i] - 1));
            }
            if (p_star[i] > wR.P[i]) {
                S_R[i] = wR.u[i] + aR[i] *
                                   std::sqrt(1 + 0.5 * (gamma_ + 1) / gamma_ * (p_star[i] / wR.P[i] - 1));
            }
        }      
    }


    // Стандартный поток (нет разрыва)
    void standart_flux(W w, F result, const std::size_t* face_ind = nullptr) const {
        if (!result.F_m || !result.F_imp || !result.F_e) {
            throw std::invalid_argument("RiemannHLLC:: standart_flux: empty result");
        }

        std::vector<double> E(w.N);
        eos_->total_energy(w, E.data());

        for (std::size_t i = 0; i < w.N; ++i) {
            std::size_t face = i;
            if (face_ind != nullptr) {
                face = face_ind[i];
            }

            double rho = w.rho[i], u = w.u[i], p = w.P[i];
            double F_m = rho * u;
            double F_imp = rho * u * u + p;
            double F_e = (rho * E[i] + p) * u;

            if (!ok(F_m) || !ok(F_imp) || !ok(F_e)) {
                calc_error("standart_flux: destruction flux", face);
            }

            result.F_m[face] = F_m;
            result.F_imp[face] = F_imp;
            result.F_e[face] = F_e;
        }
    }


    // Поток HLLC через грани (разрыв)
    void solve_hllc(W wL, W wR, F result, const std::size_t* face_ind = nullptr) const {
        const std::size_t nf = wL.N;
        Container QL_data, QR_data, FL_data, FR_data;
        QL_data.alocate(nf);
        QR_data.alocate(nf);
        FL_data.alocate(nf);
        FR_data.alocate(nf);

        Q QL{}, QR{};
        F FL{}, FR{};
        QL.link(QL_data);
        QR.link(QR_data);
        FL.link(FL_data);
        FR.link(FR_data);

        // Консервативные переменные и стандартные потоки с обеих сторон
        eos_->to_conservative(wL, QL);
        eos_->to_conservative(wR, QR);
        standart_flux(wL, FL);
        standart_flux(wR, FR);

        // Скорости звука, энергии и выбор оценки крайних волн
        std::vector<double> aL(nf), aR(nf), EL(nf), ER(nf), S_L(nf), S_R(nf);
        eos_->sound_speed(wL, aL.data());
        eos_->sound_speed(wR, aR.data());
        eos_->total_energy(wL, EL.data());
        eos_->total_energy(wR, ER.data());

        if (speed_method_ == 1.0) {
            speeds_einfeldt(wL, wR, aL.data(), aR.data(), S_L.data(), S_R.data(), face_ind);
        } else {
            speeds_pressure(wL, wR, aL.data(), aR.data(), S_L.data(), S_R.data(), face_ind);
        }


        for (std::size_t i = 0; i < nf; ++i) {
            std::size_t face = i;
            if (face_ind != nullptr) {
                face = face_ind[i];
            }

            if (!ok(S_L[i]) || !ok(S_R[i]) || !positive(S_R[i] - S_L[i])) {
                calc_error("solve_hll: destruction S_L/S_R", face);
            }


            double mL = wL.rho[i] * (S_L[i] - wL.u[i]);
            double mR = wR.rho[i] * (S_R[i] - wR.u[i]);
            double S_star = (wR.P[i] - wL.P[i] + mL * wL.u[i] - mR * wR.u[i]) / (mL - mR);

            double flux[3];
            double Q_star[3];
            if (S_L[i] >= 0.0) {
                flux[0] = FL.F_m[i];
                flux[1] = FL.F_imp[i];
                flux[2] = FL.F_e[i];
            } else if (S_R[i] <= 0.0) {
                flux[0] = FR.F_m[i];
                flux[1] = FR.F_imp[i];
                flux[2] = FR.F_e[i];
            } else if (S_star >= 0.0) {
                Q_star[0] = wL.rho[i] * (S_L[i] - wL.u[i]) / (S_L[i] - S_star);
                Q_star[1] = Q_star[0] * S_star;
                Q_star[2] = Q_star[0] * (EL[i] + (S_star - wL.u[i]) *
                                                 (S_star + wL.P[i] / (wL.rho[i] * (S_L[i] - wL.u[i]))));

                flux[0] = FL.F_m[i] + S_L[i] * (Q_star[0] - QL.rho[i]);
                flux[1] = FL.F_imp[i] + S_L[i] * (Q_star[1] - QL.rho_u[i]);
                flux[2] = FL.F_e[i] + S_L[i] * (Q_star[2] - QL.rho_e[i]);
            } else {
                Q_star[0] = wR.rho[i] * (S_R[i] - wR.u[i]) / (S_R[i] - S_star);
                Q_star[1] = Q_star[0] * S_star;
                Q_star[2] = Q_star[0] * (ER[i] + (S_star - wR.u[i]) *
                                                 (S_star + wR.P[i] / (wR.rho[i] * (S_R[i] - wR.u[i]))));

                flux[0] = FR.F_m[i] + S_R[i] * (Q_star[0] - QR.rho[i]);
                flux[1] = FR.F_imp[i] + S_R[i] * (Q_star[1] - QR.rho_u[i]);
                flux[2] = FR.F_e[i] + S_R[i] * (Q_star[2] - QR.rho_e[i]);
            }

            if (!ok(flux[0]) || !ok(flux[1]) || !ok(flux[2])) {
                calc_error("solve_hllс: destruction flux", face);
            }

            result.F_m[face] = flux[0];
            result.F_imp[face] = flux[1];
            result.F_e[face] = flux[2];
        }
    }


    //НИЖЕ GUESSP взятый из exact, чтобы посчитать приближение по давлению (по лекции ниче не ясно как правильно)
    // GUESSP функции
    void guess_linear(GuessInput in, double* p_lin) const {
        // Ошибка пустых входных
        if (!p_lin ||
            !in.rho_L || !in.rho_R || !in.u_L || !in.u_R ||
            !in.P_L || !in.P_R || !in.a_L || !in.a_R) {
                throw std::invalid_argument("RiemannHLLC:: guess_linear: empty input");
        }

        for (std::size_t i = 0; i < in.n; ++i) {
            double rL = in.rho_L[i], rR = in.rho_R[i];
            double P_L = in.P_L[i], P_R = in.P_R[i];
            double a_L = in.a_L[i], a_R = in.a_R[i];
            double u_L = in.u_L[i], u_R = in.u_R[i];
            // Ошибка плотности/давления/скорости звука/скорости слева или справа
            if (!positive(rL) || !positive(rR) || !positive(P_L) || !positive(P_R) ||
                !positive(a_L) || !positive(a_R) || !ok(u_L) || !ok(u_R)) {
                calc_error("guess_linear: invalid input rho/p/a/u", i);
            }

            p_lin[i] = (rR * a_R * P_L + rL * a_L * P_R + rL * a_L * rR * a_R * (u_L - u_R)) /
                       (rL * a_L + rR * a_R);
        }
    }

    void guess_two_rarefactions(GuessInput in, double* p_out) const {
        // Ошибка пустых входных
        if (!p_out) {
            throw std::invalid_argument("RiemannHLLC:: guess_two_rarefactions: empty input");
        }

        const double g  = gamma_;
        const double z  = (g - 1.0) / (2.0 * g);

        for (std::size_t i = 0; i < in.n; ++i) {
            double P_L = in.P_L[i], P_R = in.P_R[i];
            double a_L = in.a_L[i], a_R = in.a_R[i];
            double u_L = in.u_L[i], u_R = in.u_R[i];
            // Ошибка значений параметров
            if (!positive(P_L) || !positive(P_R) || !positive(a_L) || !positive(a_R) ||
                !ok(u_L) || !ok(u_R)) {
                calc_error("guess_two_rarefactions: invalid input P/a/u", i);
            }

            double num = a_L + a_R - (g - 1.0) * (u_R - u_L) / 2.0;
            double den = a_L / std::pow(P_L, z) + a_R / std::pow(P_R, z);
            // Ошибка значения давления
            if (!positive(den) || !positive(num)) {
                calc_error("guess_two_rarefactions: destruction p", i);
            }

            p_out[i] = std::pow(num / den, 1.0 / z);
        }
    }

    void guess_two_shocks(GuessInput in, const double* p_lin, double* p_out) const {
        // Ошибка пустых входных
        if (!p_lin || !p_out) {
            throw std::invalid_argument("RiemannHLLC:: guess_two_shocks: empty input");
        }

        const double g  = gamma_;

        for (std::size_t i = 0; i < in.n; ++i) {
            double rL = in.rho_L[i], rR = in.rho_R[i];
            double P_L = in.P_L[i], P_R = in.P_R[i];
            double u_L = in.u_L[i], u_R = in.u_R[i];
            double p_linear = p_lin[i];
            // Ошибка значений параметров
            if (!positive(rL) || !positive(rR) || !positive(P_L) || !positive(P_R) ||
                !ok(u_L) || !ok(u_R) || !ok(p_linear)) {
                calc_error("guess_two_shocks: invalid input rho/p/u/p_lin", i);
            }

            if (p_linear < 0.0) {
                p_out[i] = p_linear;
                continue;
            }

            double mL = std::sqrt(rL * ((g + 1.0) * p_linear + (g - 1.0) * P_L) / 2.0);
            double mR = std::sqrt(rR * ((g + 1.0) * p_linear + (g - 1.0) * P_R) / 2.0);
            if (!ok(mL) || !ok(mR)) {
                calc_error("guess_two_shocks: destruction p", i);
            }

            p_out[i] = (mL * mR * (u_L - u_R) + mR * P_L + mL * P_R) / (mL + mR);
        }
    }


    // Непосредственно GUESSP
    void guess_pressure(GuessInput in, double* p_out) const {
        // Ошибка пустых входных
        if (!p_out || in.n == 0 ||
            !in.rho_L || !in.rho_R || !in.u_L   || !in.u_R   ||
            !in.P_L   || !in.P_R   || !in.a_L   || !in.a_R) {

            throw std::invalid_argument("RiemannHLLC:: guess_pressure: empty input");
        }

        // ПРОВЕРКА НА ВАКУУМ
        for (std::size_t i = 0; i < in.n; ++i) {
            if ((in.u_R[i] - in.u_L[i]) >= (2*(in.a_L[i] + in.a_R[i]) / (gamma_ - 1))) {
                calc_error("guess_pressure: vacuum", i);
            }
        }

        const std::size_t n = in.n;
        std::vector<double> p_lin(n);

        guess_linear(in, p_lin.data());

        // Создаем векторы для 2-х волн ударных и разрежения
        std::vector<double> p_2s(n), p_2r(n);
        guess_two_shocks(in, p_lin.data(), p_2s.data());
        guess_two_rarefactions(in, p_2r.data());

        for (std::size_t i = 0; i < n; ++i) {
            double P_L = in.P_L[i], P_R = in.P_R[i];
            double plin  = p_lin[i];
            // Ошибка значений давления
            if (!positive(P_L) || !positive(P_R)) {
                calc_error("guess_pressure: invalid input p", i);
            }

            double pmin = std::fmin(P_L, P_R);
            double pmax = std::fmax(P_L, P_R);
            
            // Отбор по правилу GUESSP
            if (pmax / pmin <= 2.0 && pmin <= plin && plin <= pmax) { // лин.прибл.
                p_out[i] = plin;
            } else if (plin < pmin) { // 2 волны разрежения
                // Ошибка значения давления
                if (!positive(p_2r[i])) {
                    calc_error("guess_pressure: destruction p_2r", i);
                }
                p_out[i] = p_2r[i];

            } else { // 2 ударных волны
                // Ошибка значения давления
                if (!positive(p_2s[i])) {
                    calc_error("guess_pressure: destruction p_2s", i);
                }
                p_out[i] = p_2s[i];
            }
        }
    }
};

}


extern "C" {

RiemannSolver* create_riemann_solver() noexcept {
    try { return new RiemannHLLC(); }
    catch (...) { return nullptr; }
}

void destroy_riemann_solver(RiemannSolver* s) noexcept {
    delete s;
}

}
