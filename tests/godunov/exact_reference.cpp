#include "riemann_exact.hpp"

#include <algorithm>
#include <array>
#include <iostream>
#include <vector>

namespace {

// Положительные узлы и веса квадратуры Гаусса из 16 точек.
constexpr std::array<double, 8> gauss_nodes{
    0.09501250983763744, 0.2816035507792589, 0.4580167776572274, 0.6178762444026437,
    0.7554044083550030, 0.8656312023878317, 0.9445750230732326, 0.9894009349916499,
};
constexpr std::array<double, 8> gauss_weights{
    0.1894506104550685, 0.1826034150449236, 0.1691565193950025, 0.1495959888165767,
    0.1246289712555339, 0.0951585116824928, 0.0622535239386479, 0.0271524594117541,
};
constexpr int csv_precision = 17;

std::vector<double> wave_positions(const riemann::Solution& solution, double time, double x0) {
    std::vector<double> waves{solution.u_star};
    if (solution.left == riemann::WaveType::shock) {
        waves.push_back(solution.S_L);
    } else {
        waves.insert(waves.end(), {solution.S_HL, solution.S_TL});
    }
    if (solution.right == riemann::WaveType::shock) {
        waves.push_back(solution.S_R);
    } else {
        waves.insert(waves.end(), {solution.S_HR, solution.S_TR});
    }

    for (double& wave : waves) {
        wave = x0 + wave * time;
    }
    std::sort(waves.begin(), waves.end());
    return waves;
}

std::array<double, 4> cell_average(
    double a, double b, const std::vector<double>& waves,
    const riemann::Solution& solution, double time, double x0
) {
    // Делим ячейку на гладкие участки по положениям волн.
    std::vector<double> edges{a};
    const auto first = std::upper_bound(waves.begin(), waves.end(), a);
    const auto last = std::lower_bound(first, waves.end(), b);
    edges.insert(edges.end(), first, last);
    edges.push_back(b);

    std::array<double, 4> mean{};
    const double width = b - a;
    for (std::size_t j = 1; j < edges.size(); ++j) {
        const double half = (edges[j] - edges[j - 1]) / 2.0;
        const double center = edges[j - 1] + half;
        for (std::size_t k = 0; k < gauss_nodes.size(); ++k) {
            const double weight = gauss_weights[k] * half / width;
            for (int sign : {-1, 1}) {
                const double x = center + sign * half * gauss_nodes[k];
                const auto w = riemann::sample(solution, (x - x0) / time).value();
                const double energy = riemann::parameters(w, solution.gamma).e;
                mean[0] += weight * w.rho;
                mean[1] += weight * w.u;
                mean[2] += weight * w.p;
                mean[3] += weight * energy;
            }
        }
    }
    return mean;
}

}  // namespace

int main() {
    riemann::W left{}, right{};
    double gamma{}, time{}, x0{}, domain_left{}, domain_right{};
    int n{};

    std::cin >> n >> gamma >> time >> x0 >> domain_left >> domain_right;
    std::cin >> left.rho >> left.u >> left.p >> right.rho >> right.u >> right.p;
    if (!std::cin || n <= 0 || time <= 0.0 || domain_right <= domain_left) {
        std::cerr << "Некорректные параметры точного решения.\n";
        return 1;
    }

    const auto solution = riemann::solve(left, right, gamma);
    if (!solution.ok()) {
        std::cerr << solution.message << '\n';
        return 1;
    }

    const auto waves = wave_positions(solution, time, x0);
    const double dx = (domain_right - domain_left) / n;
    std::cout.precision(csv_precision);
    for (int i = 0; i < n; ++i) {
        const double a = domain_left + i * dx;
        const double b = domain_left + (i + 1) * dx;
        const auto mean = cell_average(a, b, waves, solution, time, x0);
        std::cout << mean[0] << ',' << mean[1] << ',' << mean[2] << ',' << mean[3] << '\n';
    }
}
