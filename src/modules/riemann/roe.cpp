#include "riemann_intf.hpp"
#include "modules/eos/eos_intf.hpp"

#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <vector>

// косячные номера граней в ошибках!!!!!!!!!
namespace {

// Функции для проверки корректности значений
inline bool ok(double v)       { return std::isfinite(v); }
inline bool positive(double v) { return std::isfinite(v) && v > 0.0; }

// При разрушении расчета выбрасывается соответствующая ошибка
void calc_error(const char* message, std::size_t i /*номер шага разрушения*/) {
    throw std::runtime_error(std::string("RiemannRoe:: ") + message + " at index " + std::to_string(i));
}


class RiemannRoe : public RiemannSolver {
    const EOS* eos_;
    double gamma_;

public:
    void init(const EOS* eos, const double*, std::size_t) override {
        if (!eos) {
            throw std::invalid_argument("RiemannRoe: empty eos");
        }

        eos_ = eos;
        gamma_ = eos_->gamma();
    }

    // Возвращает кол-вол граней, где считается поток Роу
    std::size_t flux_S0(W wL, W wR, F result) const override {
        // Ошибка пустых/кривых входных
        if (!wL.rho || !wL.u || !wL.P ||
            !wR.rho || !wR.u || !wR.P ||
            !result.F_m || !result.F_imp || !result.F_e ||
            wL.N != wR.N || wL.N != result.N || wL.N == 0) {
            throw std::invalid_argument("RiemannRoe: empty wL/wR/result or different size");
        }


        const std::size_t nf = wL.N; // Число граней
        std::vector<std::size_t> roe_faces; // Грани с разрывом
        for (std::size_t i = 0; i < nf; ++i) {
            if (wL.rho[i] != wR.rho[i] || wL.u[i] != wR.u[i] || wL.P[i] != wR.P[i]) {
                roe_faces.push_back(i); // Записывает индекс в конец вектора
            }
        }

        const std::size_t count = roe_faces.size(); // Количество граней с разрывом
        if (count == 0) { // Нет разрыва
            standart_flux(wL, result);
            return 0;
        }
        if (count == nf) { // поток Роу на всех гранях
            solve_roe(wL, wR, result);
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

        std::vector<std::size_t> smooth_faces(nf - count); // Гладкие грани (без разрыва)
        std::size_t j = 0;
        std::size_t k = 0;
        for (std::size_t i = 0; i < nf; ++i) {
            if (j < count && i == roe_faces[j]) {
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
        solve_roe(left, right, result, roe_faces.data());
        return count;
    }



private:
    // Средние параметры Роу
    void average_parameters(W wL, W wR, double* rho_av, double* u_av, double* H_av, double* a_av) const {
        if (!rho_av || !u_av || !H_av || !a_av) {
            throw std::invalid_argument("RiemannRoe:: average_parameters: empty input");
        }

        const std::size_t nf = wL.N; // Число граней
        std::vector<double> EL(nf), ER(nf);

        // Значения полной энергии слева и справа от граней
        eos_->total_energy(wL, EL.data());
        eos_->total_energy(wR, ER.data());

        for (std::size_t i = 0; i < nf; ++i) {
            double rL = wL.rho[i], rR = wR.rho[i];
            double uL = wL.u[i], uR = wR.u[i];
            double pL = wL.P[i], pR = wR.P[i];
            if (!positive(rL) || !positive(rR) || !ok(uL) || !ok(uR) ||
                !positive(pL) || !positive(pR)) {
                calc_error("average_parameters: invalid input rho/u/P", i);
            }

            // Энтальпия
            double HL = EL[i] + pL / rL;
            double HR = ER[i] + pR / rR;

            // Средние значения (скорость звука отдельно на положительность)
            rho_av[i] = std::sqrt(rL) * std::sqrt(rR);
            u_av[i] = (std::sqrt(rL) * uL + std::sqrt(rR) * uR) / (std::sqrt(rL) + std::sqrt(rR));
            H_av[i] = (std::sqrt(rL) * HL + std::sqrt(rR) * HR) / (std::sqrt(rL) + std::sqrt(rR));
            double a2 = (gamma_ - 1.0) * (H_av[i] - 0.5 * u_av[i] * u_av[i]);

            if (!positive(rho_av[i]) || !ok(u_av[i]) ||
                !positive(H_av[i]) || !positive(a2)) {
                calc_error("average_parameters: destruction rho/u/H/a2", i);
            }

            a_av[i] = std::sqrt(a2);
        }
    }

    // Собственные значения и векторы
    void vectors(const double* u_av, const double* H_av, const double* a_av,
                       std::vector<double>* lambda, std::vector<double>* r, std::size_t n) const {
        if (!u_av || !H_av || !a_av || !lambda || !r) {
            throw std::invalid_argument("RiemannRoe:: vectors: empty input");
        }

        for (std::size_t i = 0; i < n; ++i) {
            double u = u_av[i], H = H_av[i], a = a_av[i];

            lambda[i][0] = u - a;
            lambda[i][1] = u;
            lambda[i][2] = u + a;

            // Каждому с.зн. соответствует вектор (размером 3)
            // Но сделано соответствие вектор lambda(3) - вектор r(9)
            double r_3[3] = {H - u * a, 0.5 * u * u, H + u * a}; // значения для третьей компоненты
            for (std::size_t k = 0; k < 3; ++k) {
                r[i][3 * k] = 1.0;
                r[i][3 * k + 1] = lambda[i][k];
                r[i][3 * k + 2] = r_3[k];

                if (!ok(lambda[i][k]) || !ok(r_3[k])) {
                    calc_error("vectors: destruction lambda/r", i);
                }
            }
        }
    }

    // Амплитуды волн
    void amplitudes(W wL, W wR, const double* rho_av, const double* a_av, std::vector<double>* alpha) const {
        if (!rho_av || !a_av || !alpha) {
            throw std::invalid_argument("RiemannRoe:: amplitudes: empty input");
        }

        for (std::size_t i = 0; i < wL.N; ++i) {
            double drho = wR.rho[i] - wL.rho[i];
            double du = wR.u[i] - wL.u[i];
            double dp = wR.P[i] - wL.P[i];

            alpha[i][0] = 0.5 * ((dp - (rho_av[i] * a_av[i] * du)) / std::pow(a_av[i], 2));
            alpha[i][1] = drho - dp / std::pow(a_av[i], 2);
            alpha[i][2] = 0.5 * ((dp + (rho_av[i] * a_av[i] * du)) / std::pow(a_av[i], 2));

            if (!ok(alpha[i][0]) || !ok(alpha[i][1]) || !ok(alpha[i][2])) {
                calc_error("amplitudes: destruction alpha", i);
            }
        }
    }

    // Модули скоростей волн с энтропийной поправкой для первой и третьей
    void entropy_correction(W wL, W wR, const std::vector<double>* lambda, std::vector<double>* speed) const {
        if (!lambda || !speed) {
            throw std::invalid_argument("RiemannRoe:: entropy_correction: empty input");
        }

        const std::size_t nf = wL.N;
        std::vector<double> aL(nf), aR(nf);

        // Значения скорости звука слева и справа от грани
        eos_->sound_speed(wL, aL.data());
        eos_->sound_speed(wR, aR.data());

        for (std::size_t i = 0; i < nf; ++i) {
            double uL = wL.u[i], uR = wR.u[i];

            // Значения скорости слева и справа
            double lambda1_L = uL - aL[i], lambda1_R = uR - aR[i];
            double lambda3_L = uL + aL[i], lambda3_R = uR + aR[i];

            if (!ok(lambda1_L) || !ok(lambda1_R) ||
                !ok(lambda3_L) || !ok(lambda3_R)) {
                calc_error("entropy_correction: destruction lambda_L/lambda_R", i);
            }

            // Первая волна
            double wave1 = std::fabs(lambda[i][0]);
            speed[i][0] = wave1; // по умолчанию без поправки
            if (lambda1_R > lambda1_L) { // иначе delta1 = 0 и заведомо не превосходит скорость
                double delta1 = std::fmax(0.0, std::fmax(lambda[i][0] - lambda1_L,
                                                               lambda1_R - lambda[i][0]));
                if (!ok(delta1)) {
                    calc_error("entropy_correction: destruction delta", i);
                }
                if (wave1 < delta1) {
                    speed[i][0] = 0.5 * delta1 + 0.5 * wave1 * (wave1 / delta1);
                }
            }

            // Вторая волна (контактная - без поправки)
            speed[i][1] = std::fabs(lambda[i][1]);

            // Третья волна
            double wave3 = std::fabs(lambda[i][2]);
            speed[i][2] = wave3; // по умолчанию без поправки
            if (lambda3_R > lambda3_L) { // Иначе delta3 = 0 и заведомо не превосходит скорость
                double delta3 = std::fmax(0.0, std::fmax(lambda[i][2] - lambda3_L,
                                                            lambda3_R - lambda[i][2]));
                if (!ok(delta3)) {
                    calc_error("entropy_correction: destruction delta", i);
                }
                if (wave3 < delta3) {
                    speed[i][2] = 0.5 * delta3 + 0.5 * wave3 * (wave3 / delta3);
                }
            }
        }
    }

    // Стандартный поток (без разрыва)
    void standart_flux(W w, F result, const std::size_t* face_ind = nullptr) const {
        if (!result.F_m || !result.F_imp || !result.F_e) {
            throw std::invalid_argument("RiemannRoe:: standart_flux: empty input");
        }

        std::size_t nf = w.N; // Число граней
        std::vector<double> E(nf);

        // Полная энергия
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

    // Поток Роу через грани (разрыв)
    void solve_roe(W wL, W wR, F result, const std::size_t* face_ind = nullptr) const {

        const std::size_t nf = wL.N; // Число граней (поданых на решение, а не всех в сетке)

        // Средние параметры Роу
        std::vector<double> rho_av(nf), u_av(nf), H_av(nf), a_av(nf);
        average_parameters(wL, wR, rho_av.data(), u_av.data(), H_av.data(), a_av.data());

        // Разложение скачка по волнам и энтропийная поправка (векторы величин для уточнения потока)
        std::vector<std::vector<double>> lambda(nf, std::vector<double>(3)); // вектор векторов по 3 собств. зн.
        std::vector<std::vector<double>> r(nf, std::vector<double>(9)); // вектор векторов по 3 собств. вектора
        std::vector<std::vector<double>> alpha(nf, std::vector<double>(3)); // амплитуды
        std::vector<std::vector<double>> speed(nf, std::vector<double>(3)); // скорости с поправками

        vectors(u_av.data(), H_av.data(), a_av.data(), lambda.data(), r.data(), nf);
        amplitudes(wL, wR, rho_av.data(), a_av.data(), alpha.data());
        entropy_correction(wL, wR, lambda.data(), speed.data());

        // Стандартные потоки слева и справа
        Container FL_data, FR_data; // см. пояснение принципа работы в flux_S0
        FL_data.alocate(nf);
        FR_data.alocate(nf);

        F FL{}, FR{};
        FL.link(FL_data);
        FR.link(FR_data);

        standart_flux(wL, FL);
        standart_flux(wR, FR);

        // Итоговые потоки с учетом вклада трех волн
        for (std::size_t i = 0; i < nf; ++i) {
            std::size_t face = i;
            if (face_ind != nullptr) {
                face = face_ind[i];
            }

            // Статические массивы, чтобы записать потоки
            double fl[3] = {FL.F_m[i], FL.F_imp[i], FL.F_e[i]}; 
            double fr[3] = {FR.F_m[i], FR.F_imp[i], FR.F_e[i]};
            double flux[3];

            for (std::size_t j = 0; j < 3; ++j) {
                double sum = 0.0;
                for (std::size_t k = 0; k < 3; ++k) {
                    sum += speed[i][k] * alpha[i][k] * r[i][3 * k + j];
                }
                flux[j] = 0.5 * (fl[j] + fr[j] - sum);
            }

            if (!ok(flux[0]) || !ok(flux[1]) || !ok(flux[2])) {
                calc_error("solve_roe: destruction flux", face);
            }

            result.F_m[face] = flux[0];
            result.F_imp[face] = flux[1];
            result.F_e[face] = flux[2];
        }
    }

};

}



extern "C" {

RiemannSolver* create_riemann_solver() noexcept {
    try { return new RiemannRoe(); }
    catch (...) { return nullptr; }
}

void destroy_riemann_solver(RiemannSolver* s) noexcept {
    delete s;
}

}