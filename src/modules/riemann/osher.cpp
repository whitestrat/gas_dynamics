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
    throw std::runtime_error(std::string("RiemannOsher:: ") + message + " at index " + std::to_string(i));
}


class RiemannOsher : public RiemannSolver {
    const EOS* eos_;
    double gamma_;

    // С какой стороны идем (левая - P порядок; правая - O порядок)
    double first_side_; // Просто определяет знак добавок к потоку

public:
    void init(const EOS* eos, const double* params, std::size_t n) override {
        if (!eos) {
            throw std::invalid_argument("RiemannOsher: empty eos");
        }

        if (n < 1) {
            throw std::invalid_argument("RiemannOsher: empty params");
        }

        if (!params || n != 1 || (params[0] != -1.0 && params[0] != 1.0)) {
            throw std::invalid_argument("RiemannOsher: invalid params");
        }
        
        // 1.0 - Порядок P (слева направо); -1.0 - порядок O (справа налево)
        first_side_ = params[0]; 

        eos_ = eos;
        gamma_ = eos_->gamma();
    }

    // Возвращает число граней, где считается поток Ошера
    std::size_t flux_S0(W wL, W wR, F result) const override {
        // Ошибка пустых/кривых входных
        if (!wL.rho || !wL.u || !wL.P ||
            !wR.rho || !wR.u || !wR.P ||
            !result.F_m || !result.F_imp || !result.F_e ||
            wL.N != wR.N || wL.N != result.N || wL.N == 0) {
            throw std::invalid_argument("RiemannOsher: empty wL/wR/result or different size");
        }


        const std::size_t nf = wL.N; // Число граней
        std::vector<std::size_t> osher_faces; // Грани с разрывом
        for (std::size_t i = 0; i < nf; ++i) {
            if (wL.rho[i] != wR.rho[i] || wL.u[i] != wR.u[i] || wL.P[i] != wR.P[i]) {
                osher_faces.push_back(i); // Записывает индекс в конец вектора
            }
        }

        const std::size_t count = osher_faces.size(); // Количество граней с разрывом
        if (count == 0) { // Нет разрыва
            standart_flux(wL, result);
            return 0;
        }
        if (count == nf) { // Поток Ошера на всех гранях
            solve_osher(wL, wR, result);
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
            if (j < count && i == osher_faces[j]) {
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
        solve_osher(left, right, result, osher_faces.data());
        return count;
    }



private:
    // Промежуточные состояния A и B
    void intermediate_states(W wL, W wR, const double* aL, const double* aR,
                             W wA, W wB, double* aA, double* aB,
                             const std::size_t* face_ind) const {
        if (!aL || !aR || !aA || !aB) {
            throw std::invalid_argument("RiemannOsher:: intermediate_states: empty input");
        }

        const double g = gamma_;
        const double z = (g - 1.0) / (2.0 * g);
        const double sgn = first_side_;

        for (std::size_t i = 0; i < wL.N; ++i) {
            std::size_t face = i;
            if (face_ind != nullptr) {
                face = face_ind[i];
            }

            double pL = wL.P[i], pR = wR.P[i];
            double uL = wL.u[i], uR = wR.u[i];
            if (!positive(aL[i]) || !positive(aR[i]) ||
                !ok(uL) || !ok(uR) || !positive(pL) || !positive(pR)) {

                calc_error("intermediate_states: invalid p/u/a", face);
            }

            double num = aL[i] + aR[i] - sgn * (g - 1.0) / 2.0 * (uR - uL);
            double den = aL[i] / std::pow(pL, z) + aR[i] / std::pow(pR, z);
            if (!positive(num) || !positive(den)) {
                calc_error("intermediate_states: destruction p_star", face);
            }

            double p_star = std::pow(num / den, 1.0 / z);
            if (!positive(p_star)) {
                calc_error("intermediate_states: destruction p_star", face);
            }


            double rhoA = wL.rho[i] * std::pow(p_star / pL, 1.0 / g);
            double rhoB = wR.rho[i] * std::pow(p_star / pR, 1.0 / g);

            // Промежуточные скорости звука
            aA[i] = aL[i] * std::pow(p_star / pL, z);
            aB[i] = aR[i] * std::pow(p_star / pR, z);

            double u_star = uL + sgn * 2.0 / (g - 1.0) * (aL[i] - aA[i]);

            if (!positive(rhoA) || !positive(rhoB) || !positive(aA[i]) ||
                !positive(aB[i]) || !ok(u_star)) {
                calc_error("intermediate_states: destruction rho/a/u_star", face);
            }

            // Промежуточные состояния
            wA.rho[i] = rhoA;
            wA.u[i] = u_star;
            wA.P[i] = p_star;
            wB.rho[i] = rhoB;
            wB.u[i] = u_star;
            wB.P[i] = p_star;
        }
    }

    // Добавка к потоку
    void add_flux(W w_start, W w_end, const double* a_start, const double* a_end,
                  const double side, F F_start, F F_end,
                  F flux, const std::size_t* face_ind) const {
        const double g = gamma_;
        const double sgn = side;

        for (std::size_t i = 0; i < w_start.N; ++i) {
            std::size_t face = i;
            if (face_ind != nullptr) {
                face = face_ind[i];
            }

            double lambda_start = w_start.u[i] - sgn * a_start[i];
            double lambda_end = w_end.u[i] - sgn * a_end[i];
            if (!ok(lambda_start) || !ok(lambda_end)) {
                calc_error("add_flux: destruction lambda", face);
            }

            if (lambda_start >= 0.0 && lambda_end >= 0.0) {
                continue;
            }

            double Fa[3] = {F_start.F_m[i], F_start.F_imp[i], F_start.F_e[i]};
            double Fb[3] = {F_end.F_m[i], F_end.F_imp[i], F_end.F_e[i]};
            
            if ((lambda_start < 0.0 && lambda_end > 0.0) ||
                (lambda_start > 0.0 && lambda_end < 0.0)) {

                // Исходное состояние для расчета звуковой точки
                W w_ref = w_start;
                double a_ref = a_start[i];
                if (side != first_side_) {
                    w_ref = w_end;
                    a_ref = a_end[i];
                }

                // Состояние в звуковой точке
                double u_s = (g - 1.0) / (g + 1.0) * w_ref.u[i]
                                 + sgn * 2.0 / (g + 1.0) * a_ref;
                double a_s = sgn * u_s;
                if (!positive(a_s)) {
                    calc_error("add_flux: destruction a", face);
                }

                double rho_s = w_ref.rho[i] * std::pow(a_s / a_ref, 2.0 / (g - 1.0));
                double p_s = w_ref.P[i] * std::pow(rho_s / w_ref.rho[i], g);
                if (!positive(rho_s) || !positive(p_s)) {
                    calc_error("add_flux: destruction rho/p", face);
                }

                // Поток в звуковой точке----------------------------------
                W w_s{&rho_s, &u_s, &p_s, 1};
                double E_s = 0.0;
                eos_->total_energy(w_s, &E_s);

                double F_m = rho_s * u_s;
                double F_imp = rho_s * u_s * u_s + p_s;
                double F_e = (rho_s * E_s + p_s) * u_s;
                if (!ok(F_m) || !ok(F_imp) || !ok(F_e)) {
                    calc_error("add_flux: destruction flux", face);
                } //^-----------------------------------------------------^


                // Заменяем поток Fa или Fb
                if (lambda_start > 0.0) {
                    Fa[0] = F_m;
                    Fa[1] = F_imp;
                    Fa[2] = F_e;
                }
                if (lambda_end > 0.0) {
                    Fb[0] = F_m;
                    Fb[1] = F_imp;
                    Fb[2] = F_e;
                }
            }

            flux.F_m[i] += Fb[0] - Fa[0];
            flux.F_imp[i] += Fb[1] - Fa[1];
            flux.F_e[i] += Fb[2] - Fa[2];
        }
    }



    // Стандартный поток (нет разрыва)
    void standart_flux(W w, F result, const std::size_t* face_ind = nullptr) const {
        if (!result.F_m || !result.F_imp || !result.F_e) {
            throw std::invalid_argument("RiemannOsher:: standart_flux: empty result");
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


    // Поток Ошера через грани (разрыв)
    void solve_osher(W wL, W wR, F result, const std::size_t* face_ind = nullptr) const {

        const std::size_t nf = wL.N; // Число граней поданых на решение (не вся сетка)

        // Сразу найдем скорость звука слева и справа (везде нужна + чтобы в одном месте с A, B)
        std::vector<double> aL(nf), aR(nf), aA(nf), aB(nf);
        eos_->sound_speed(wL, aL.data());
        eos_->sound_speed(wR, aR.data());

        // Данные под промежуточные значения
        Container wA_data, wB_data;
        wA_data.alocate(nf);
        wB_data.alocate(nf);

        W wA{}, wB{};
        wA.link(wA_data);
        wB.link(wB_data);
        intermediate_states(wL, wR, aL.data(), aR.data(), wA, wB,
                                    aA.data(), aB.data(), face_ind);

        // Данные стандартных потоков слева, справа, промежуточных и ИТОГОВОГО
        Container FL_data, FA_data, FB_data, FR_data, flux_data;
        FL_data.alocate(nf);
        FA_data.alocate(nf);
        FB_data.alocate(nf);
        FR_data.alocate(nf);
        flux_data.alocate(nf);

        F FL{}, FA{}, FB{}, FR{}, flux{};
        FL.link(FL_data);
        FA.link(FA_data);
        FB.link(FB_data);
        FR.link(FR_data);
        flux.link(flux_data);

        standart_flux(wL, FL);
        standart_flux(wA, FA);
        standart_flux(wB, FB);
        standart_flux(wR, FR);


        // Начальный поток - левый
        for (std::size_t i = 0; i < nf; ++i) {
            flux.F_m[i] = FL.F_m[i];
            flux.F_imp[i] = FL.F_imp[i];
            flux.F_e[i] = FL.F_e[i];
        }

        // Дуга от L до A
        add_flux(wL, wA, aL.data(), aA.data(), first_side_,
                 FL, FA, flux, face_ind);

        // Контактная дуга от A до B
        for (std::size_t i = 0; i < nf; ++i) {
            if (wA.u[i] < 0.0) {
                flux.F_m[i] += FB.F_m[i] - FA.F_m[i];
                flux.F_imp[i] += FB.F_imp[i] - FA.F_imp[i];
                flux.F_e[i] += FB.F_e[i] - FA.F_e[i];
            }
        }

        // Дуга от B до R
        add_flux(wB, wR, aB.data(), aR.data(), -first_side_,
                 FB, FR, flux, face_ind);

        
        // Итоговые потоки
        for (std::size_t i = 0; i < nf; ++i) {
            std::size_t face = i;
            if (face_ind != nullptr) {
                face = face_ind[i];
            }

            if (!ok(flux.F_m[i]) || !ok(flux.F_imp[i]) || !ok(flux.F_e[i])) {
                calc_error("solve_osher: destruction flux", face);
            }

            result.F_m[face] = flux.F_m[i];
            result.F_imp[face] = flux.F_imp[i];
            result.F_e[face] = flux.F_e[i];
        }
    }
};

}


extern "C" {

RiemannSolver* create_riemann_solver() noexcept {
    try { return new RiemannOsher(); }
    catch (...) { return nullptr; }
}

void destroy_riemann_solver(RiemannSolver* s) noexcept {
    delete s;
}

}
