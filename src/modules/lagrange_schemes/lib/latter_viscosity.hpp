#pragma once

#include <cmath>
#include <cstddef>
#include <cstring>
#include <stdexcept>
#include <string>

// rho, a и result имеют n элементов, u содержит n + 1 значение в узлах
// nothing, linear, quadratic, total задают режим вязкости
// CHECK: ART_VISC
inline void latter_viscosity(const double* rho, const double* u, const double* a,
                            const char* type, double nu1, double nu2,
                            double* result, std::size_t n) {
    if (!type || !result || n == 0) {
        throw std::invalid_argument("latter_viscosity: empty type/result/n");
    }

    if (std::strcmp(type, "nothing") == 0) {
        for (std::size_t i = 0; i < n; ++i) {
            result[i] = 0.0;
        }
        return;
    }

    const bool total = std::strcmp(type, "total") == 0;
    const bool linear = total || std::strcmp(type, "linear") == 0;
    const bool quadratic = total || std::strcmp(type, "quadratic") == 0;
    if (!linear && !quadratic) {
        throw std::invalid_argument("latter_viscosity: invalid type");
    }
    if (!rho || !u || (linear && !a)) {
        throw std::invalid_argument("latter_viscosity: empty rho/u/a");
    }
    if (!std::isfinite(nu1) || nu1 < 0.0 || !std::isfinite(nu2) || nu2 < 0.0) {
        throw std::invalid_argument("latter_viscosity: invalid nu1/nu2");
    }

    for (std::size_t i = 0; i < n; ++i) {
        const double du = u[i + 1] - u[i];
        if (!std::isfinite(du)) {
            throw std::runtime_error("latter_viscosity: destruction du at index " + std::to_string(i));
        }

        result[i] = 0.0;
        if (du >= 0.0) {
            continue;
        }

        if (!std::isfinite(rho[i]) || rho[i] <= 0.0 ||
            (linear && (!std::isfinite(a[i]) || a[i] <= 0.0))) {
            throw std::runtime_error("latter_viscosity: invalid rho/a at index " + std::to_string(i));
        }

        if (linear) {
            result[i] = nu1 * rho[i] * a[i] * std::abs(du);
        }
        if (quadratic) {
            result[i] += nu2 * rho[i] * du * du;
        }
        if (!std::isfinite(result[i])) {
            throw std::runtime_error("latter_viscosity: destruction viscosity at index " + std::to_string(i));
        }
    }
}
