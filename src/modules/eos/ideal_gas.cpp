#include "eos_intf.hpp"

#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <vector>

namespace {

// Функции для проверки корректности значений
inline bool ok(double v)       { return std::isfinite(v); }
inline bool positive(double v) { return std::isfinite(v) && v > 0.0; }

// При разрушении расчета выбрасывается соответствующая ошибка
void calc_error(const char* message, std::size_t i /*номер шага разрушения*/) {
    throw std::runtime_error(std::string("IdealGas::") + message + " at index " + std::to_string(i));
}

// Внутри класса все функции записывают результат действия по указателю
class IdealGas : public EOS {
    double gamma_;

public:
    // Проверка корректности входных параметров
    void init(const double* params, std::size_t n) override {
        if (!params || !n) {
            throw std::invalid_argument("IdealGas: empty params");
        }
        const double gamma = params[0];
        if (!ok(gamma) || gamma <= 1.0) {
            throw std::invalid_argument("IdealGas: invalid gamma");
        }
        gamma_ = gamma;
    }

    // Значение gamma
    double gamma() const override {
        return gamma_;
    }


    // Внутренняя энергия по примитивным
    void internal_energy(const W w, double* result) const override {
        // Ошибка пустых входных
        if (!result || !w.rho || !w.P) {
            throw std::invalid_argument("internal_energy: empty input W/result");
        }


        for (std::size_t i = 0; i < w.N; ++i) {
            double r = w.rho[i], p = w.P[i];

            // Ошибка значения плотности/давления
            if (!positive(r) || !positive(p)) {
                calc_error("internal_energy: invalid input rho/p", i);
            }

            double e = p / ((gamma_ - 1.0) * r);
            // Ошибка значения энергии
            if (!positive(e)) {
                calc_error("internal_energy: destruction e", i);
            }

            result[i] = e;
        }
    }

    // Внутренняя энергия по консервативным
    void internal_energy(const Q q, double* result) const override {
        // Ошибка пустых входных
        if (!result || !q.rho || !q.rho_u || !q.rho_e) {
            throw std::invalid_argument("internal_energy: empty input Q/result");
        }

        for (std::size_t i = 0; i < q.N; ++i) {
            double r = q.rho[i], ru = q.rho_u[i], rE = q.rho_e[i];
            if (!positive(r) || !ok(ru) || !ok(rE)) {
                calc_error("internal_energy: invalid input rho/rho_u/rho_E", i);
            }

            double u = ru / r;
            double e = rE / r - 0.5 * u * u;
            if (!positive(e)) {
                calc_error("internal_energy: destruction e", i);
            }

            result[i] = e;
        }
    }



    // Полная энергия по примитивным
    void total_energy(const W w, double* result) const override {
        // Ошибка пустых входных
        if (!result || !w.rho || !w.u || !w.P) {
            throw std::invalid_argument("total_energy: empty input W/result");
        }

        for (std::size_t i = 0; i < w.N; ++i) {
            double r = w.rho[i], u = w.u[i], p = w.P[i];

            // Ошибка значения плотности/давления/скорости
            if (!positive(r) || !positive(p) || !ok(u)) {
                calc_error("total_energy: invalid input rho/p/u", i);
            }

            double e = p / ((gamma_ - 1.0) * r);
            double E = e + 0.5 * u * u;
            // Ошибка значения энергии
            if (!positive(E)) {
                calc_error("total_energy: destruction E", i);
            }
            
            result[i] = E;
        }
    }

    // Полная энергия по консервативным
    void total_energy(const Q q, double* result) const override {
        // Ошибка пустых входных
        if (!result || !q.rho || !q.rho_e) {
            throw std::invalid_argument("total_energy: empty input Q/result");
        }

        for (std::size_t i = 0; i < q.N; ++i) {
            double r = q.rho[i], rE = q.rho_e[i];
            if (!positive(r) || !positive(rE)) {
                calc_error("total_energy: invalid input rho/rho_E", i);
            }

            double E = rE / r;
            if (!positive(E)) {
                calc_error("total_energy: destruction E", i);
            }

            result[i] = E;
        }
    }



    // Скорость звука по примитивным
    void sound_speed(const W w, double* result) const override {
        // Ошибка пустых входных
        if (!result || !w.rho || !w.P) {
            throw std::invalid_argument("sound_speed: empty input W/result");
        }

        for (std::size_t i = 0; i < w.N; ++i) {
            double r = w.rho[i], p = w.P[i];

            // Ошибка значения плотности/давления
            if (!positive(r) || !positive(p)) {
                calc_error("sound_speed: invalid input rho/p", i);
            }

            double a = std::sqrt(gamma_ * p / r);
            // Ошибка значения скорости звука
            if (!positive(a)) {
                calc_error("sound_speed: destruction a", i);
            }

            result[i] = a;
        }
    }

    // Скорость звука по консервативным
    void sound_speed(const Q q, double* result) const override {
        // Ошибка пустых входных
        if (!result || !q.rho || !q.rho_u || !q.rho_e) {
            throw std::invalid_argument("sound_speed: empty input Q/result");
        }

        for (std::size_t i = 0; i < q.N; ++i) {
            double r = q.rho[i], ru = q.rho_u[i], rE = q.rho_e[i];
            if (!positive(r) || !ok(ru) || !ok(rE)) {
                calc_error("sound_speed: invalid input rho/rho_u/rho_E", i);
            }

            double u = ru / r;
            double e = rE / r - 0.5 * u * u;
            if (!positive(e)) {
                calc_error("sound_speed: destruction e", i);
            }

            double a = std::sqrt(gamma_ * (gamma_ - 1.0) * e);
            if (!positive(a)) {
                calc_error("sound_speed: destruction a", i);
            }

            result[i] = a;
        }
    }



    // Энтропийная функция по примитивным
    void entropy_function(const W w, double* result) const override {
        // Ошибка пустых входных
        if (!result || !w.rho || !w.P) {
            throw std::invalid_argument("entropy_function: empty input W/result");
        }

        for (std::size_t i = 0; i < w.N; ++i) {
            double r = w.rho[i], p = w.P[i];

            // Ошибка значения плотности/давления
            if (!positive(r) || !positive(p)) {
                calc_error("entropy_function: invalid input rho/p", i);
            }

            double s = p / std::pow(r, gamma_);
            // Ошибка значения энтропийной функции
            if (!positive(s)) {
                calc_error("entropy_function: destruction s", i);
            }

            result[i] = s;
        }
    }

    // Энтропийная функция по консервативным
    void entropy_function(const Q q, double* result) const override {
        // Ошибка пустых входных
        if (!result || !q.rho || !q.rho_u || !q.rho_e) {
            throw std::invalid_argument("entropy_function: empty input Q/result");
        }

        for (std::size_t i = 0; i < q.N; ++i) {
            double r = q.rho[i], ru = q.rho_u[i], rE = q.rho_e[i];
            if (!positive(r) || !ok(ru) || !ok(rE)) {
                calc_error("entropy_function: invalid input rho/rho_u/rho_E", i);
            }

            double u = ru / r;
            double e = rE / r - 0.5 * u * u;
            if (!positive(e)) {
                calc_error("entropy_function: destruction e", i);
            }

            double p = e * r * (gamma_ - 1.0);
            double s = p / std::pow(r, gamma_);
            if (!positive(s)) {
                calc_error("entropy_function: destruction s", i);
            }

            result[i] = s;
        }
    }



    // Давление по примитивным
    void pressure(const W w, double* result) const override {
        // Ошибка пустых входных
        if (!result || !w.P) {
            throw std::invalid_argument("pressure: empty input W/result");
        }

        for (std::size_t i = 0; i < w.N; ++i) {
            double p = w.P[i];
            if (!positive(p)) {
                calc_error("pressure: invalid input p", i);
            }

            result[i] = p;
        }
    }

    // Давление по консервативным
    void pressure(const Q q, double* result) const override {
        // Ошибка пустых входных
        if (!result || !q.rho || !q.rho_u || !q.rho_e) {
            throw std::invalid_argument("pressure: empty input Q/result");
        }

        for (std::size_t i = 0; i < q.N; ++i) {
            double r = q.rho[i], ru = q.rho_u[i], rE = q.rho_e[i];
            if (!positive(r) || !ok(ru) || !ok(rE)) {
                calc_error("pressure: invalid input rho/rho_u/rho_E", i);
            }

            double u = ru / r;
            double e = rE / r - 0.5 * u * u;
            if (!positive(e)) {
                calc_error("pressure: destruction e", i);
            }

            double p = e * r * (gamma_ - 1.0);
            if (!positive(p)) {
                calc_error("pressure: destruction p", i);
            }

            result[i] = p;
        }
    }



    // Переход от примитивных к консервативным
    void to_conservative(const W w, Q result) const override {
        // Ошибка пустых входных
        if (w.N != result.N ||
            !w.rho || !w.u || !w.P ||
            !result.rho || !result.rho_u || !result.rho_e) {
            
            throw std::invalid_argument("to_conservative: empty input W/result or different size");
        }

        for (std::size_t i = 0; i < w.N; ++i) {
            double r = w.rho[i], u = w.u[i], p = w.P[i];
            
            // Ошибка плотности/скорости/давления
            if (!positive(r) || !positive(p) || !ok(u)) {
                calc_error("to_conservative: invalid input rho/p/u", i);
            }

            double e = p / ((gamma_ - 1.0) * r);
            double E = e + 0.5 * u * u;
            // Ошибка значения энергии
            if (!positive(e) || !positive(E)) {
                calc_error("to_conservative: destruction e/E", i);
            }

            result.rho[i] = r;
            result.rho_u[i] = r * u;
            result.rho_e[i] = r * E;
        }
    }


    // Переход от консервативных к примитивным
    void to_primitive(const Q q, W result) const override {
        // Ошибка пустых входных
        if (q.N != result.N ||
            !q.rho || !q.rho_u || !q.rho_e ||
            !result.rho || !result.u || !result.P) {

            throw std::invalid_argument("to_primitive: empty input Q/result or different size");
        }

        for (std::size_t i = 0; i < q.N; ++i) {
            double r = q.rho[i], ru = q.rho_u[i], rE = q.rho_e[i];
            // Ошибка понятно чего
            if (!positive(r) || !ok(ru) || !ok(rE)) {
                calc_error("to_primitive: invalid input rho/rho_u/rho_E", i);
            }

            double u = ru / r;
            double e = rE / r - 0.5 * u * u;
            // Ошибка внутренней энергии
            if (!positive(e) || !ok(u)) {
                calc_error("to_primitive: destruction e/u", i);
            }

            result.rho[i] = r;
            result.u[i] = u;
            result.P[i] = e * r * (gamma_ - 1.0);
        }
    }


    // Функции потоков по значению
    void flows(const Q q, F result, const std::size_t* face_ind = nullptr) const override {
        // Ошибка пустых входных
        if (q.N != result.N ||
            !q.rho || !q.rho_u || !q.rho_e ||
            !result.F_m || !result.F_imp || !result.F_e) {

            throw std::invalid_argument("flows: empty input Q/result or different size");
        }


        for(size_t i = 0; i < q.N; ++i){
            std::size_t face = i;
            if (face_ind != nullptr) {
                face = face_ind[i];
            }
            
            // Ошибка плотности
            if(q.rho[i] <= 0){
                calc_error("flows: destruction rho", face);
            }

            double p = (gamma_ - 1) * (q.rho_e[i] - 0.5 * q.rho_u[i] * q.rho_u[i] / q.rho[i]);

            // Ошибка давления
            if(p <= 0.0){
                calc_error("flows: destruction p", face);
            }

            result.F_m[i] = q.rho_u[i];
            result.F_imp[i] = q.rho_u[i] * q.rho_u[i] / q.rho[i] + p;
            result.F_e[i] = q.rho_u[i] / q.rho[i] * (q.rho_e[i] + p);

            
        }
    }

    void flows(const W w, F result, const std::size_t* face_ind = nullptr) const override {
        // Ошибка пустых входных
        if (w.N != result.N ||
            !w.rho || !w.u || !w.P ||
            !result.F_m || !result.F_imp || !result.F_e) {

            throw std::invalid_argument("flows: empty input W/result or different size");
        }

        std::vector<double> E(w.N);
        total_energy(w, E.data());

        for(size_t i = 0; i < w.N; ++i){
            std::size_t face = i;
            if (face_ind != nullptr) {
                face = face_ind[i];
            }

            result.F_m[i] = w.rho[i] * w.u[i];
            result.F_imp[i] = w.rho[i] * w.u[i] * w.u[i] + w.P[i];
            result.F_e[i] = w.u[i] * (w.P[i] + w.rho[i] * E[i]);
        }
    }

};

}



extern "C" {

EOS* create_eos() noexcept {
    try { return new IdealGas(); }
    catch (...) { return nullptr; }
}

void destroy_eos(EOS* eos) noexcept {
    delete eos;
}

}