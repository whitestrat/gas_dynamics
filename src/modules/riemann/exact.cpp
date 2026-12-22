#include "riemann_intf.hpp"
#include "modules/eos/eos_intf.hpp"

#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <vector>

// косячные номера граней в ошибках!!!!!!!!!!!!! 
namespace {

// Функции для проверки корректности значений
inline bool ok(double v)       { return std::isfinite(v); }
inline bool positive(double v) { return std::isfinite(v) && v > 0.0; }

// При разрушении расчета выбрасывается соответствующая ошибка
void calc_error(const char* message, std::size_t i /*номер шага разрушения*/) {
    throw std::runtime_error(std::string("invalid value in cell: RiemannExact::") + message + " at index " + std::to_string(i));
}



class RiemannExact : public RiemannSolver {
    const EOS* eos_;
    double eps_;
    int max_iter_;
    double gamma_;

public:
    void init(const EOS* eos, const double* params, std::size_t n) override {
        if (!eos) {
            throw std::invalid_argument("RiemannExact: empty eos");
        }
        if (!params || n < 2) { 
            throw std::invalid_argument("RiemannExact: empty eps/max_iter");
        }

        if (!ok(params[0]) || params[0] <= 0.0 || params[0] >= 1.0)
            throw std::invalid_argument("RiemannExact: invalid eps");
        if (!positive(params[1]))
            throw std::invalid_argument("RiemannExact: invalid max_iter");
        
        eps_ = params[0];
        max_iter_ = static_cast<int>(params[1]);
        eos_ = eos;
        gamma_ = eos_->gamma();
    }

    // Вызывает решатель Римана при необходимости (иначе сразу пишет поток)
    // и возвращает кол-во граней, где решался распад 
    std::size_t flux_S0(W wL, W wR, F result) const override {
        // Ошибка пустых/кривых входных
        if (!wL.rho || !wL.u || !wL.P ||
            !wR.rho || !wR.u || !wR.P ||
            !result.F_m || !result.F_imp || !result.F_e ||
            wL.N != wR.N || wL.N != result.N || wL.N == 0) {
            throw std::invalid_argument("RiemannExact:: flux_S0: empty wL/wR/result or different size");
        }

        const std::size_t nf = wL.N; // Число граней
        std::vector<std::size_t> riemann_faces; // Грани с распадом
        for (std::size_t i = 0; i < nf; ++i) {
            if (wL.rho[i] != wR.rho[i] || wL.u[i] != wR.u[i] || wL.P[i] != wR.P[i]) {
                riemann_faces.push_back(i); // Записывает индекс в конец вектора
            }
        }

        const std::size_t count = riemann_faces.size(); // Количество граней с распадом
        if (count == 0) { // Нет распада
            standart_flux(wL, result);
            return 0;
        }
        if (count == nf) { // Распад на всех гранях
            solve_exact(wL, wR, result);
            return count;
        }

        // Собираем состояния и сохраняем исходные индексы граней для записи потоков
        Container left_data, right_data, smooth_data; // Хранение 3-х векторов
        // alocate - выделяет память
        left_data.alocate(count);
        right_data.alocate(count);
        smooth_data.alocate(nf - count);

        W left{}, right{}, smooth{};
        // link - линкует ссылки структуры на выделенную память
        left.link(left_data);
        right.link(right_data);
        smooth.link(smooth_data);

        std::vector<std::size_t> smooth_faces(nf - count); // Гладкие грани (без распада)
        std::size_t j = 0;
        std::size_t k = 0;
        for (std::size_t i = 0; i < nf; ++i) {
            if (j < count && i == riemann_faces[j]) {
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
        solve_exact(left, right, result, riemann_faces.data());
        return count;
    }



    // Функция W(S) Феде для задачи Римана
    // CHECK: RIEMANN_EXACT
    void primitive_S(W wL, W wR, const double* S, W result) const override {
        if (!S || wL.N != wR.N || wL.N != result.N) {
            throw std::invalid_argument("RiemannExact:: primitive_S: empty S/wL/wR/result or different size");
        }

        const std::size_t nf = wL.N; // Число граней (поданых на решение, а не всех в сетке)

        // Скорости звука для левых и правых состояний
        std::vector<double> aL(nf), aR(nf);
        eos_->sound_speed(wL, aL.data());
        eos_->sound_speed(wR, aR.data());


        // GUESSP на гранях
        GuessInput gi{wL.rho, wR.rho, wL.u, wR.u, wL.P, wR.P, aL.data(), aR.data(), nf};
        std::vector<double> p(nf);
        guess_pressure(gi, p.data());


        // Метод Ньютона----------------------------------------------------------------------------------------
        std::vector<double> fL(nf), dfL(nf), fR(nf), dfR(nf);
        std::vector<char> conv(nf, 0); // Идентификатор окончания расчета на грани
        std::size_t active = nf; // Счетчик граней в процесе расчета

        for (int it = 0; it < max_iter_ && active > 0; ++it) {
            riemann_f(wL.rho, wL.P, p.data(), fL.data(), dfL.data(), nf);
            riemann_f(wR.rho, wR.P, p.data(), fR.data(), dfR.data(), nf);

            for (std::size_t i = 0; i < nf; ++i) {
                if (conv[i]) continue;
                double delta = fL[i] + fR[i] - (wL.u[i] - wR.u[i]);
                double df = dfL[i] + dfR[i];
                if (!ok(delta) || !positive(df)) {
                    calc_error("primitive_S: destruction p (newton)", i);
                }
                double pn = p[i] - delta / df;
                if (pn <= 0.0) {
                    pn = p[i] / 2.0;
                }
                if (pn <= 0.0) {
                    calc_error("primitive_S: destruction p (newton)", i);
                }
                
                double rel = 2.0 * std::fabs(pn - p[i]) / (pn + p[i]);
                p[i] = pn;
                if (rel < eps_) {
                    conv[i] = 1; 
                    --active;
                }
            }
        }
        for (std::size_t i = 0; i < nf; ++i) {
            if (!conv[i]) {
                calc_error("primitive_S: newton did not converge", i);
            }
        }
        // ^----------------------------------------------------------------------------------------------^



        // Скорость в звездной области
        riemann_f(wL.rho, wL.P, p.data(), fL.data(), dfL.data(), nf);
        riemann_f(wR.rho, wR.P, p.data(), fR.data(), dfR.data(), nf);
        std::vector<double> u_star(nf);
        for (std::size_t i = 0; i < nf; ++i) {
            if (!(ok(fL[i]) && ok(fR[i]))) {
                calc_error("primitive_S: destruction u_star (riemann_f)", i);
            }
            u_star[i] = (wL.u[i] + wR.u[i] + fR[i] - fL[i]) / 2.0;
        }


        // Плотности в звездной области
        std::vector<double> rhoL_s(nf), rhoR_s(nf);
        star_density(wL.rho, wL.P, p.data(), rhoL_s.data(), nf);
        star_density(wR.rho, wR.P, p.data(), rhoR_s.data(), nf);


        // Скорости УВ и ВР
        std::vector<double> S_L(nf), S_TL(nf), S_R(nf), S_TR(nf);
        shock_speed(wL.u, wL.P, aL.data(), p.data(), +1, S_L.data(), nf);
        shock_speed(wR.u, wR.P, aR.data(), p.data(), -1, S_R.data(), nf);

        rarefaction_tail(wL.P, aL.data(), u_star.data(), p.data(), 1, S_TL.data(), nf);
        rarefaction_tail(wR.P, aR.data(), u_star.data(), p.data(), -1, S_TR.data(), nf);


        // Параметры на поданой S (и отюор че в них записать)
        std::vector<double> rho(nf), u(nf), P(nf);
        for (std::size_t i = 0; i < nf; ++i) {
            if (!ok(u_star[i]) || !ok(p[i]) || !ok(S[i])) {
                calc_error("primitive_S: destruction u_star/p", i);
            }

            // Скорость внутри веера вынужденно пишется внутри (иначе хз как ошибку ловить)
            // + приходится подавать указатель со сдвигом на наш шаг и n = 1
            if (S[i] < u_star[i]) { // Левая волна
                if (p[i] > wL.P[i]) { // УВ
                    if (S[i] < S_L[i])    // левая обл.
                        { rho[i] = wL.rho[i]; u[i] = wL.u[i]; P[i] = wL.P[i]; }
                    else                  // звезд.обл.
                        { rho[i] = rhoL_s[i];  u[i] = u_star[i]; P[i] = p[i]; }
                } else {              // ВР
                    double S_HL = wL.u[i] - aL[i];
                    if (S[i] < S_HL)         // левая обл. 
                        { rho[i] = wL.rho[i]; u[i] = wL.u[i]; P[i] = wL.P[i]; }
                    else if (S[i] > S_TL[i]) // звезд.обл.
                        { rho[i] = rhoL_s[i];  u[i] = u_star[i]; P[i] = p[i]; }
                    else                     // внутри веера
                        rarefaction_fan(wL.rho + i, wL.u + i, wL.P + i, aL.data() + i, S[i], 1,
                                              rho.data() + i, u.data() + i, P.data() + i, 1);
                }
            } else {               // Правая волна
                if (p[i] > wR.P[i]) { // УВ
                    if (S[i] > S_R[i])    // левая обл.
                        { rho[i] = wR.rho[i]; u[i] = wR.u[i]; P[i] = wR.P[i]; }
                    else                  // звезд.обл.
                        { rho[i] = rhoR_s[i];  u[i] = u_star[i]; P[i] = p[i]; }
                } else {              // ВР
                    double S_HR = wR.u[i] + aR[i];
                    if (S[i] > S_HR)         // левая обл.
                        { rho[i] = wR.rho[i]; u[i] = wR.u[i]; P[i] = wR.P[i]; }
                    else if (S[i] < S_TR[i]) // звезд.обл.
                        { rho[i] = rhoR_s[i];  u[i] = u_star[i]; P[i] = p[i]; }
                    else                     // внутри веера
                        rarefaction_fan(wR.rho + i, wR.u + i, wR.P + i, aR.data() + i, S[i], -1,
                                              rho.data() + i, u.data() + i, P.data() + i, 1);
                }
            }

            result.rho[i] = rho[i];
            result.u[i] = u[i];
            result.P[i] = P[i];
        }
    }




private:
    // Значение функции Римана и ее производной
    void riemann_f(const double* rho, const double* P, const double* p_star,
                  double* f, double* df, std::size_t n) const {
        // Ошибка пустых входных
        if (!rho || !P || !p_star || !f || !df) {
            throw std::invalid_argument("RiemannExact:: riemann_f: empty input");
        }

        const double g  = gamma_;

        for (std::size_t i = 0; i < n; ++i) {
            double r = rho[i], Pk = P[i], pi = p_star[i];
            // Ошибка значения плотности/давления в области/давления в звездной области
            if (!positive(r) || !positive(Pk) || !positive(pi)) {
                calc_error("riemann_f: invalid input r/P/p_star", i);
            }

            if (pi > Pk) {// Ударная волна
                double A = 2.0 / ((g + 1.0) * r);
                double B = (g - 1.0) / (g + 1.0) * Pk;

                f[i]  = (pi - Pk) * std::sqrt(A / (pi + B));
                df[i] = std::sqrt(A / (pi + B)) * (1.0 - (pi - Pk) / (2.0 * (pi + B)));
            } else {// Волна разрежения
                double a = std::sqrt(g * Pk / r);

                f[i]  = 2.0 * a / (g - 1.0) * (std::pow(pi / Pk, (g - 1.0) / (2.0 * g)) - 1.0);
                df[i] = std::pow(pi / Pk, -(g + 1.0) / (2.0 * g)) / (r * a);
            }
        }
    }

    // Плтность в звездной области
    void star_density(const double* rho, const double* P, const double* p_star,
                           double* rho_star, std::size_t n) const {
        // Ошибка пустых входных
        if (!rho || !P || !p_star || !rho_star) {
            throw std::invalid_argument("RiemannExact:: star_density: empty input");
        }

        const double g = gamma_;

        for (std::size_t i = 0; i < n; ++i) {
            double r = rho[i], Pk = P[i], pi = p_star[i];
            // Ошибка значений плотности/давления/давления в звездной области
            if (!positive(r) || !positive(Pk) || !positive(pi)) {
                calc_error("star_density: invalid input rho/P/p_star", i);
            }

            if (pi > Pk) { // Ударная волна
                rho_star[i] = r * ((g + 1.0) * pi + (g - 1.0) * Pk) / ((g - 1.0) * pi + (g + 1.0) * Pk);
            } else { // Волна разрежения
                rho_star[i] = r * std::pow(pi / Pk, 1.0 / g);
            }
        }
    }

    // Скорость УВ
    void shock_speed(const double* u, const double* P, const double* a, const double* p_star,
                          int side, double* S, std::size_t n) const {
        // Ошибка пустых входных
        if (!u || !P || !a || !p_star || !S) {
            throw std::invalid_argument("RiemannExact:: shock_speed: empty input");
        }

        const double g = gamma_;
        const double sgn = static_cast<double>(side);   // +1 левая, -1 правая


        for (std::size_t i = 0; i < n; ++i) {
            double Pk = P[i], pi = p_star[i];
            // Ошибка скорости/давления/скорости звука/давления в звезд.обл.
            if (!ok(u[i]) || !positive(Pk) || !positive(a[i]) || !positive(pi)) {
                calc_error("shock_speed: invalid input u/P/a/p_star", i);
            }

            if (pi <= Pk) { // не УВ — пропуск грани
                continue;
            }

            S[i] = u[i] - sgn * a[i] * std::sqrt((g + 1.0) * pi / (2.0 * g * Pk) + (g - 1.0) / (2.0 * g));
        }
    }

    // Скорость хвоста ВР
    void rarefaction_tail(const double* P, const double* a, const double* u_star, const double* p_star,
                               int side, double* S_tail, std::size_t n) const {
        // Ошибка пустых входных
        if (!P || !a || !u_star || !p_star || !S_tail) {
            throw std::invalid_argument("RiemannExact:: rarefaction_tail: empty input");
        }

        const double g = gamma_;
        const double sgn = static_cast<double>(side);   // +1 левая, -1 правая

        for (std::size_t i = 0; i < n; ++i) {
            double Pk = P[i], pi = p_star[i];
            // Ошибка значений понятно чего
            if (!positive(Pk) || !positive(a[i]) || !ok(u_star[i]) || !positive(pi)) {
                calc_error("rarefaction_tail: invalid input P/a/u_star/p_star", i);
            }
            if (pi > Pk) { // Не ВР - пропуск грани
                continue;
            }

            S_tail[i] = u_star[i] - sgn * a[i] * std::pow(pi / Pk, (g - 1.0) / (2.0 * g));
        }
    }

    // Скорость внутри веера ВР
    void rarefaction_fan(const double* rho, const double* u, const double* P,
                           const double* a, double S, int side,
                           double* rho_out, double* u_out, double* P_out, std::size_t n) const {
        // ОШибка пустых входных
        if (!rho || !u || !P || !a || !rho_out || !u_out || !P_out) {
            throw std::invalid_argument("RiemannExact:: rarefaction_fan: empty input");
        }

        const double g  = gamma_;
        const double sgn = static_cast<double>(side);   // +1 левая, -1 правая

        for (std::size_t i = 0; i < n; ++i) {
            double r = rho[i], ui = u[i], Pk = P[i], ai = a[i];
            if (!positive(r) || !ok(ui) || !positive(Pk) || !positive(ai)) {
                calc_error("rarefaction_fan: invalid input rho/u/P/a", i);
            }

            double c = 2.0 / (g + 1.0)
                           + sgn * (g - 1.0) * (ui - S) / ((g + 1.0) * ai);
            if (!positive(c)) {
                calc_error("rarefaction_fan: destruction u/p", i);
            }

            rho_out[i] = r * std::pow(c, 2.0 / (g - 1.0));
            u_out[i] = 2.0 / (g + 1.0) * (sgn * ai + (g - 1.0) * ui / 2.0 + S);
            P_out[i] = Pk * std::pow(c, 2.0 * g / (g - 1.0));
        }
    }
    // Скорость головы считается сразу внутри Римана (формула простая)


    // GUESSP функции
    void guess_linear(GuessInput in, double* p_lin) const {
        // Ошибка пустых входных
        if (!p_lin ||
            !in.rho_L || !in.rho_R || !in.u_L || !in.u_R ||
            !in.P_L || !in.P_R || !in.a_L || !in.a_R) {
                throw std::invalid_argument("RiemannExact:: guess_linear: empty input");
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
            throw std::invalid_argument("RiemannExact:: guess_two_rarefactions: empty input");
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
            throw std::invalid_argument("RiemannExact:: guess_two_shocks: empty input");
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

            throw std::invalid_argument("RiemannExact:: guess_pressure: empty input");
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


    // Решение задачи Римана
    void solve_exact(W wL, W wR, F result, const std::size_t* face_ind = nullptr) const {
        if (wL.N != wR.N || (face_ind == nullptr && wL.N != result.N)) {
            throw std::invalid_argument("RiemannExact:: solve_exact: empty S/wL/wR/result or different size");
        }
        
        std::vector<double> S(wL.N, 0.0);
        Container w0_data;
        w0_data.alocate(wL.N);

        W w0{};
        w0.link(w0_data);

        primitive_S(wL, wR, S.data(), w0);
        standart_flux(w0, result, face_ind);
    }


    // Стандартный поток через грань
    void standart_flux(W w, F result, const std::size_t* face_ind = nullptr) const {
        std::vector<double> E(w.N);
        eos_->total_energy(w, E.data());

        for (std::size_t i = 0; i < w.N; ++i) {

            std::size_t face = i; // По умолчанию перебор всех граней
            if (face_ind != nullptr) {
                face = face_ind[i];
            }

            double r = w.rho[i], u = w.u[i], p = w.P[i];
            double F_m = r * u;
            double F_imp = r * u * u + p;
            double F_e = (r * E[i] + p) * u;
            if (!ok(F_m) || !ok(F_imp) || !ok(F_e)) {
                calc_error("standart_flux: destruction flux at face", face);
            }
            result.F_m[face] = F_m;
            result.F_imp[face] = F_imp;
            result.F_e[face] = F_e;
        }
    }
    
};

}



extern "C" {

RiemannSolver* create_riemann_solver() noexcept {
    try { return new RiemannExact(); }
    catch (...) { return nullptr; }
}

void destroy_riemann_solver(RiemannSolver* s) noexcept {
    delete s;
}

}
