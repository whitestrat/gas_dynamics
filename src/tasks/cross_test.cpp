#include <cmath>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>

#include "../lib/module_loader.hpp"
#include "../lib/nlohmann_json.hpp"
#include "../lib/rapidcsv.h"
#include "../modules/lagrange_schemes/lagrange_schemes_intf.hpp"
#include "../modules/lagrange_schemes/lib/data_init.hpp"

using json = nlohmann::json;
namespace fs = std::filesystem;

namespace {

std::size_t positive_size(const json& value, const char* name) {
    if (!value.is_number_integer() || value <= 0 ||
        value >= std::numeric_limits<std::size_t>::max()) {
        throw std::invalid_argument(std::string("Invalid positive integer: ") + name);
    }
    return value.get<std::size_t>();
}

vec read_mesh(const json& mesh, const fs::path& directory) {
    if (mesh.is_string()) {
        const auto path = directory / mesh.get<std::string>();
        rapidcsv::Document mesh_file(path.string());
        return mesh_file.GetColumn<double>("x");
    }

    const double x_min = mesh.at("x_min").get<double>();
    const double x_max = mesh.at("x_max").get<double>();
    const std::size_t N = positive_size(mesh.at("N"), "mesh.N");
    const double dx = (x_max - x_min) / static_cast<double>(N);
    if (!std::isfinite(dx) || dx <= 0.0) {
        throw std::invalid_argument("Invalid mesh.x_min/x_max");
    }

    vec x(N + 1);
    for (std::size_t i = 0; i < N; ++i) {
        x[i] = x_min + dx * static_cast<double>(i);
    }
    x.back() = x_max;
    return x;
}

LagrangeState read_state(const json& state) {
    LagrangeState w{state.at("density").get<double>(), state.at("velocity").get<double>(),
                    state.at("pressure").get<double>()};
    if (!std::isfinite(w.rho) || w.rho <= 0.0 || !std::isfinite(w.u) ||
        !std::isfinite(w.P) || w.P <= 0.0) {
        throw std::invalid_argument("Invalid initial density/velocity/pressure");
    }
    return w;
}

LagrangeBoundary read_boundary(const json& boundary, double initial_pressure) {
    const auto params = boundary.value("params", json::object());
    return {boundary.value("type", std::string("fixed_pressure")),
            params.value("pressure", initial_pressure)};
}

}

int main(int argc, const char* argv[]) {
    if (argc != 2) {
        std::cerr << "Usage: cross_test <config.json>\n";
        return 1;
    }

    try {
        // Читаем параметры расчета из JSON
        const auto config_path = fs::absolute(argv[1]);
        const auto directory = config_path.parent_path();
        std::ifstream config_file(config_path);
        if (!config_file) {
            throw std::runtime_error("Cannot open config: " + config_path.string());
        }

        json config;
        config_file >> config;
        const auto task = config.at("type").get<std::string>();
        if (task != "cross_test" && task != "lagrange") {
            throw std::invalid_argument("Wrong task type");
        }

        vec x_0 = read_mesh(config.at("mesh"), directory);
        const auto& states = config.at("states");
        const auto left = read_state(states.at("left"));
        const auto right = read_state(states.at("right"));
        const double x0 = config.at("discontinuity").get<double>();
        vec rho_0, u_0, P_0;
        init_state(x_0, x0, left, right, rho_0, u_0, P_0);

        const auto boundary = config.value("boundary", json::object());
        const auto bc_left = read_boundary(boundary.value("left", json::object()), left.P);
        const auto bc_right = read_boundary(boundary.value("right", json::object()), right.P);

        const auto& time = config.at("time");
        const double t_end = time.at("t_end").get<double>();
        const double CFL = time.at("CFL").get<double>();
        if (!std::isfinite(t_end) || t_end <= 0.0 ||
            (time.contains("out_time_interval") && !std::isfinite(time.at("out_time_interval").get<double>()))) {
            throw std::invalid_argument("Invalid time.t_end/out_time_interval");
        }
        TimeManager tm;
        if (time.value("latest_step_only", false)) {
            tm.init(t_end, t_end);
        } else if (time.contains("out_time_interval")) {
            tm.init(t_end, time.at("out_time_interval").get<double>());
        } else {
            const auto interval = time.value("out_step_interval", json(1));
            tm.init(t_end, positive_size(interval, "time.out_step_interval"));
        }

        const auto& modules = config.at("modules");
        const auto& solver_config = modules.at("solver");
        const auto solver_name = solver_config.at("name").get<std::string>();
        const auto eos_name = modules.at("eos").get<std::string>();
        const double gamma = modules.at("eos_params").at("gamma").get<double>();

        LagrangeOptions options;
        const auto energy = solver_config.value("options", json::object());
        options.energy = energy.value("energy", options.energy);
        options.alpha = energy.value("alpha", options.alpha);
        const auto viscosity = config.value("viscosity", json::object());
        options.viscosity = viscosity.value("type", options.viscosity);
        options.nu1 = viscosity.value("nu1", options.nu1);
        options.nu2 = viscosity.value("nu2", options.nu2);

        // Загружаем УрС, модуль схемы и запись CSV
        auto eos = ModuleLoader::import_class<eos_intf::Class>(
            eos_name + ".so", eos_intf::create_f_name, eos_intf::delete_f_name, &gamma, std::size_t{1});
        auto writer = ModuleLoader::import_class<writer_intf::Class>(
            "write_csv.so", writer_intf::create_f_name, writer_intf::delete_f_name);
        auto solver = ModuleLoader::import_class<lagrange_schemes_intf::Class>(
            solver_name + ".so", lagrange_schemes_intf::create_f_name,
            lagrange_schemes_intf::delete_f_name);
        if (!eos || !solver || !writer) {
            throw std::invalid_argument("Empty eos/solver/writer module");
        }
        writer->open(directory / config.value("path", std::string(".")));

        solver->init(std::move(x_0), std::move(rho_0), std::move(u_0), std::move(P_0),
                     CFL, eos.get(), bc_left, bc_right, writer.get(), &tm, options);
        std::size_t steps = 0;
        const auto start = std::clock();
        const auto output_before = writer->layer_output_ticks;
        std::string failure;
        try {
            while (tm.continue_calc()) {
                solver->advance();
                ++steps;
            }
        } catch (const std::runtime_error& error) {
            failure = error.what();
            if (!failure.starts_with("CrossSolver:: destruction") &&
                !failure.starts_with("CrossSolver:: no valid layer") &&
                !failure.starts_with("invalid value in cell:")) {
                throw;
            }
        }
        const auto ticks = std::clock() - start - (writer->layer_output_ticks - output_before);
        writer->write_constants({{"cpu_s", static_cast<double>(ticks) / CLOCKS_PER_SEC},
                                 {"steps", static_cast<double>(steps)}});
        if (!failure.empty()) {
            std::cerr << failure << '\n';
            solver->write_last();
            writer->write();
            return 2;
        }
        writer->write();
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
