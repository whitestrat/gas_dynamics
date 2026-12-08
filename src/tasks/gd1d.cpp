//Одномерный газодинамический решатель, работает по методу Годунова и его модификаций
#include <algorithm>
#include <chrono>
#include <cmath>
#include <iostream>
#include <fstream>
#include <string>
#include <exception>

#include "../lib/nlohmann_json.hpp"
#include "../lib/rapidcsv.h"
#include "../lib/module_loader.hpp"

#include "../modules/eos/eos_intf.hpp"
#include "../modules/riemann/riemann_intf.hpp"
#include "../modules/flows1d/flows1d_intf.hpp"
#include "../modules/bc1d/bc1d_intf.hpp"
#include "../modules/writers/writer_intf.hpp"

using json = nlohmann::json;

constexpr const char* TASK_TYPE = "gd1d";
constexpr const double BIG_NUMBER = 1e20;
constexpr int BREAKDOWN = 2;

double delta_t(W* w, std::vector<double>& a, std::vector<double>& mesh, double CFL){
    double dt = BIG_NUMBER;
    double probe = 0.0;
    for(size_t i = 0; i < w->N; i++){
        probe = (mesh[i+1] - mesh[i])/(std::abs(w->u[i]) + a[i]);
        if(probe < dt){
            dt = probe;
        }
    }
    return dt*CFL;
}

int main(int argc, const char* argv[]){

    //Парсинг входного config.json
    if(argc != 2){
        std::cerr << "wrong input" << std::endl;
        return 1;
    }
    const std::string config_path = argv[1];

    std::fstream config_file(config_path);
    if(!config_file.is_open()) {
        std::cerr << "Cannot open config.json: " +  config_path  << std::endl;
        return 1;
    }

    json config;
    try{
        config_file >> config;
    }catch(const json::parse_error& e){
        std::cerr << e.what() << std::endl;   
        return 1;
    }catch(const std::exception& e){
        std::cerr << e.what() << std::endl; 
        return 1;
    }

    //Что хотим достать из конфига:
    std::string out_path;
    std::string mesh_path;
    std::string initial_state_path;
    std::string left_boundary_type;
    std::vector<double> lb_params;
    std::string right_boundary_type;
    std::vector<double> rb_params;
    double t_end;
    double CFL;
    bool save_steps;
    std::string riemann_solver_name;
    std::vector<double> riemann_params;
    std::string solver_name;
    std::string eos_name;
    std::vector<double> eos_params;
    try{
        if(TASK_TYPE != config["type"]){
            std::cerr << "wrong task type" << std::endl;
            return 1;
        }
        out_path = config["path"];
        mesh_path = config["mesh"];

        initial_state_path = config["initial_state"];

        left_boundary_type = config["boundary"]["left"]["type"];
        right_boundary_type = config["boundary"]["right"]["type"];

        //Ключи хранятся отсортированными по алфавиту
        for (const auto& x : config["boundary"]["left"]["params"]){
            lb_params.push_back(x.get<double>());
        }
        for (const auto& x : config["boundary"]["right"]["params"]){
            rb_params.push_back(x.get<double>());
        }

        t_end = config["time"]["t_end"].get<double>();
        CFL = config["time"]["CFL"].get<double>();
        save_steps = config["time"].value("save_steps", true);

        solver_name = config["modules"]["solver"];
        eos_name = config["modules"]["eos"];
        for (const auto& x : config["modules"]["eos_params"]){
            eos_params.push_back(x.get<double>());
        }
        riemann_solver_name = config["modules"]["riemann_solver"];
        for (const auto& x : config["modules"]["riemann_params"]){
            riemann_params.push_back(x.get<double>());
        }

        

    }catch(const json::exception& e){
        std::cerr << e.what() << std::endl;
        return 1;
    }catch(const std::exception& e){
        std::cerr << e.what() << std::endl; 
        return 1;
    }

    if (!std::isfinite(t_end) || t_end <= 0.0 || !std::isfinite(CFL) || CFL <= 0.0) {
        std::cerr << "Время и CFL должны быть положительными числами.\n";
        return 1;
    }

    //Импорт модулей
    //Уравнение состояния
    auto EoS = ModuleLoader::import_class<eos_intf::Class>(
            eos_name+".so", eos_intf::create_f_name, eos_intf::delete_f_name,
            eos_params.data(), eos_params.size()
    );
    //Решатель Римана
    auto create_riemann = ModuleLoader::import<create_solver_f>(
        riemann_solver_name+".so", riemann_interface::create_f_name
    );
    auto delete_riemann = ModuleLoader::import<delete_solver_f>(
        riemann_solver_name+".so", riemann_interface::delete_f_name
    );
    auto solver = create_riemann(EoS.get(), riemann_params.data(), riemann_params.size());
    std::unique_ptr<RiemannSolver, delete_solver_f> Riemann(solver, delete_riemann);
    //Порядок схемы
    auto order = ModuleLoader::import<flows1d_intf::order_func>(
        solver_name+".so", flows1d_intf::order
    );
    size_t n_fic = order(); // Число фиктивных ячеек с одной стороны
    //Схема
    auto flows = ModuleLoader::import<flows1d_intf::flows_func>(
        solver_name+".so", flows1d_intf::flows_func_name
    );
    auto fallback_count = ModuleLoader::import_optional<flows1d_intf::fallback_count_func>(
        solver_name + ".so", flows1d_intf::fallback_count
    );
    //Граничные условия
    auto boundary_left = ModuleLoader::import<bc1d_intf::boundary>(
        left_boundary_type+".so", bc1d_intf::lb_func_name
    );
    auto boundary_right = ModuleLoader::import<bc1d_intf::boundary>(
        right_boundary_type+".so", bc1d_intf::rb_func_name
    );
    //Запись данных
    auto create_writer = ModuleLoader::import<Writer* (*)()>(
        "write_csv.so", writer_interface::create_f_name);
    auto destroy_writer = ModuleLoader::import<void (*)(Writer*)>(
        "write_csv.so", writer_interface::delete_f_name);
    std::unique_ptr<Writer, void (*)(Writer*)> Writer(create_writer(), destroy_writer);
    if (!Writer) throw std::runtime_error("writer constructor failed");
    Writer->open(out_path);

    //Чтение сетки и начальных условий
    rapidcsv::Document mesh_file(mesh_path);
    std::vector<double> mesh_0 = mesh_file.GetColumn<double>("x");

    rapidcsv::Document initial_state_file(initial_state_path);
    std::vector<double> rho_0 = initial_state_file.GetColumn<double>("rho");
    std::vector<double> u_0 = initial_state_file.GetColumn<double>("u");
    std::vector<double> P_0 = initial_state_file.GetColumn<double>("P");

    size_t Np = rho_0.size(); // Число физических ячеек
    if (Np < n_fic || mesh_0.size() != Np + 1 || u_0.size() != Np || P_0.size() != Np) {
        std::cerr << "Размеры сетки и начальных данных не совпадают.\n";
        return 1;
    }
    size_t N = Np + 2*n_fic; // Число всех ячеек

    //Создаём фиктивные ячейки
    std::vector<double> mesh(N+1);
    std::vector<double> rho(N);
    std::vector<double> u(N);
    std::vector<double> P(N);
    for(size_t i = 0; i < mesh_0.size(); i++){
        mesh[i+n_fic] = mesh_0[i];
    }
    for(size_t i = 0; i < rho_0.size(); i++){
        rho[i+n_fic] = rho_0[i];
        u[i+n_fic] = u_0[i];
        P[i+n_fic] = P_0[i];
    }
    W w{rho.data(), u.data(), P.data(), N};

    //Контейнер для потоков
    std::vector<double> F_m(Np+1); //число физических граней
    std::vector<double> F_imp(Np+1);
    std::vector<double> F_e(Np+1);
    F f{F_m.data(), F_imp.data(), F_e.data(), Np+1};

    //Контейнер для консервативной формы
    std::vector<double> q1(N);
    std::vector<double> q2(N);
    std::vector<double> q3(N);
    Q q{q1.data(), q2.data(), q3.data(), N};

    double t = 0.0;
    std::size_t step = 0;
    std::vector<double> a(N);
    std::vector<double> centers(Np);
    for (std::size_t i = 0; i < Np; ++i) {
        centers[i] = 0.5 * (mesh_0[i] + mesh_0[i + 1]);
    }
    W physical{w.rho + n_fic, w.u + n_fic, w.P + n_fic, Np};
    const std::vector<WriterColumn> time_layer{
        {"density", physical.rho}, {"velicity", physical.u}, {"pressure", physical.P},
    };
    Writer->write_space(Np, {{"x", centers.data()}});

    using Clock = std::chrono::steady_clock;
    std::chrono::duration<double> elapsed{};
    const auto write_diagnostics = [&] {
        const double replacements = fallback_count ? static_cast<double>(fallback_count()) : 0.0;
        Writer->write_constants({
            {"fallbacks", replacements},
            {"time_seconds", elapsed.count()},
            {"riemann_calls_per_step", static_cast<double>(f.N)},
            {"flux_calls_per_step", solver_name == "gkr" ? 2.0 * (Np + 2) : 0.0},
        });
    };
    const auto valid_state = [&] {
        for (std::size_t i = 0; i < Np; ++i) {
            if (!(physical.rho[i] > 0.0) || !(physical.P[i] > 0.0) ||
                !std::isfinite(physical.rho[i]) || !std::isfinite(physical.P[i]) ||
                !std::isfinite(physical.u[i])) {
                return false;
            }
        }
        return true;
    };
    if (!valid_state()) {
        std::cerr << "Некорректное начальное состояние.\n";
        return 1;
    }

    while (t < t_end) {
        const auto started = Clock::now();
        boundary_left(mesh.data(), &w, n_fic, lb_params.data(), lb_params.size());
        boundary_right(mesh.data(), &w, n_fic, rb_params.data(), rb_params.size());

        const int sound_status = EoS->sound_speed(&w, a.data());
        const double proposed_dt = delta_t(&w, a, mesh, CFL);
        const double remaining = t_end - t;
        const double dt = std::min(proposed_dt, remaining);
        const bool last_step = proposed_dt >= remaining;
        const bool can_step = sound_status == 0 && std::isfinite(dt) && dt > 0.0 && t + dt > t;
        const bool have_flux = can_step && EoS->to_conservative(&w, &q) == 0 &&
                               flows(mesh.data(), &w, &f, Riemann.get(), EoS.get(), dt) == 0;
        if (!have_flux) {
            elapsed += Clock::now() - started;
            write_diagnostics();
            std::cerr << "Разрушение расчёта при t=" << t << ": шаг или поток недопустим.\n";
            return BREAKDOWN;
        }

        for (std::size_t i = 0; i < Np; ++i) {
            const std::size_t cell = i + n_fic;
            const double scale = dt / (mesh[cell + 1] - mesh[cell]);
            q.rho[cell] += scale * (f.F_m[i] - f.F_m[i + 1]);
            q.rho_u[cell] += scale * (f.F_imp[i] - f.F_imp[i + 1]);
            q.rho_e[cell] += scale * (f.F_e[i] - f.F_e[i + 1]);
        }
        const int primitive_status = EoS->to_primitive(&q, &w);
        const bool valid = primitive_status == 0 && valid_state();
        elapsed += Clock::now() - started;
        if (!valid) {
            write_diagnostics();
            std::cerr << "Разрушение расчёта при t=" << t + dt
                      << ": плотность, давление или скорость недопустимы.\n";
            return BREAKDOWN;
        }

        t = last_step ? t_end : t + dt;
        ++step;
        if (save_steps || last_step) {
            Writer->remember(t);
            Writer->write_layer(step, Np, time_layer);
        }
    }

    write_diagnostics();
    Writer->write();
    return 0;
}
