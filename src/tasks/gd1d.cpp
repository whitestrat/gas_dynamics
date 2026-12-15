//Одномерный газодинамический решатель, работает по методу Годунова и его модификаций
#include <iostream>
#include <fstream>
#include <string>
#include <exception>
#include <cmath>
#include <limits>

#include "../lib/nlohmann_json.hpp"
#include "../lib/rapidcsv.h"
#include "../lib/module_loader.hpp"
#include "../lib/time_manager.hpp"

#include "../modules/eos/eos_intf.hpp"
#include "../modules/riemann/riemann_intf.hpp"
#include "../modules/schemes1d/solver_intf.hpp"
#include "../modules/bc1d/bc1d_intf.hpp"
#include "../modules/writers/writer_intf.hpp"

using json = nlohmann::json;

constexpr const char* TASK_TYPE = "gd1d";
constexpr int BREAKDOWN = 2;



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
    vec lb_params;
    std::string right_boundary_type;
    vec rb_params;

    double t_end;
    double CFL;
    bool out_by_time = false;
    bool out_by_step = true;
    double out_time_interval = 0.0;
    size_t out_step_interval = 1;

    std::string riemann_solver_name;
    vec riemann_params;
    std::string solver_name;
    std::string eos_name;
    vec eos_params;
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
        if(config["time"].contains("out_time_interval")){
            out_by_step = false;
            out_by_time = true;
            out_time_interval = config["time"]["out_time_interval"].get<double>();
        }
        if(config["time"].contains("out_step_interval")){
            out_by_step = true;
            out_by_time = false;
            out_step_interval = config["time"]["out_step_interval"].get<size_t>();
        } else if (!out_by_time && !config["time"].value("save_steps", true)) {
            out_step_interval = std::numeric_limits<size_t>::max();
        }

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

    try {
        //Импорт модулей
        //Уравнение состояния
        auto EoS = ModuleLoader::import_class<eos_intf::Class>(
            eos_name+".so", eos_intf::create_f_name, eos_intf::delete_f_name,
            eos_params.data(), eos_params.size());
        //Решатель Римана
        const auto riemann_module = riemann_solver_name + ".so";
        auto create_riemann = ModuleLoader::import<create_solver_f>(
            riemann_module, riemann_interface::create_f_name);
        auto destroy_riemann = ModuleLoader::import<delete_solver_f>(
            riemann_module, riemann_interface::delete_f_name);
        std::unique_ptr<RiemannSolver, delete_solver_f> Riem(
            create_riemann(EoS.get(), riemann_params.data(), riemann_params.size()), destroy_riemann);
        if (!Riem) throw std::runtime_error("Не удалось создать решатель Римана.");
        //Граничные условия
        auto bc_left = ModuleLoader::import_class<bc1d_intf::Class>(
            left_boundary_type+".so", bc1d_intf::create_f_name, bc1d_intf::delete_f_name
        );
        auto bc_right = ModuleLoader::import_class<bc1d_intf::Class>(
            right_boundary_type+".so", bc1d_intf::create_f_name, bc1d_intf::delete_f_name
        );
        bc_left -> init(lb_params);
        bc_right -> init(rb_params);
        //Схема
        auto solver = ModuleLoader::import_class<solver_intf::Class>(
            solver_name+".so", solver_intf::create_f_name, solver_intf::delete_f_name);
        //Запись данных
        auto writer = ModuleLoader::import_class<writer_intf::Class>(
            "write_csv.so", writer_intf::create_f_name,
             writer_intf::delete_f_name);
        writer->open(out_path);

        TimeManager tm;
        if(out_by_time){
            tm.init(t_end, out_time_interval);
        }
        if(out_by_step){
            tm.init(t_end, out_step_interval);
        }
        if(!(out_by_step || out_by_time)){
            throw std::runtime_error("Invalid write interval");
        }



        //Чтение сетки и начальных условий
        rapidcsv::Document mesh_file(mesh_path);
        vec mesh_0 = mesh_file.GetColumn<double>("x");

        rapidcsv::Document initial_state_file(initial_state_path);
        vec rho_0 = initial_state_file.GetColumn<double>("rho");
        vec u_0 = initial_state_file.GetColumn<double>("u");
        vec P_0 = initial_state_file.GetColumn<double>("P");


        //Создаём фиктивные ячейки
        size_t n_fic = solver->order;
        size_t Np = rho_0.size(); // Число физических ячеек
        if (Np < n_fic || mesh_0.size() != Np + 1 || u_0.size() != Np || P_0.size() != Np) {
            throw std::invalid_argument("Размеры сетки и начальных данных не совпадают.");
        }
        if (!std::isfinite(CFL) || CFL <= 0.0) {
            throw std::invalid_argument("CFL должно быть положительным числом.");
        }
        for (size_t i = 0; i < Np; ++i) {
            if (!(mesh_0[i + 1] > mesh_0[i]) || !std::isfinite(mesh_0[i + 1]) ||
                !std::isfinite(mesh_0[i]) || !std::isfinite(u_0[i]) ||
                !(rho_0[i] > 0.0) || !(P_0[i] > 0.0) ||
                !std::isfinite(rho_0[i]) || !std::isfinite(P_0[i])) {
                throw std::invalid_argument("Некорректная сетка или начальное состояние.");
            }
        }
        size_t N = Np + 2*n_fic; // Число всех ячеек
        vec mesh_data(N+1);

        Container states;
        W w;
        states.alocate(N);
        w.link(states);
        for(size_t i = 0; i < mesh_0.size(); i++){
            mesh_data[i+n_fic] = mesh_0[i];
        }
        Mesh mesh{mesh_data.data(), mesh_data.size()};

        for(size_t i = 0; i < rho_0.size(); i++){
            w.rho[i+n_fic] = rho_0[i];
            w.u[i+n_fic] = u_0[i];
            w.P[i+n_fic] = P_0[i];
        }
        bc_left->fill_left(mesh, w, n_fic);
        bc_right->fill_right(mesh, w, n_fic);
        solver->init(mesh, w, EoS.get(), Riem.get(), bc_left.get(), bc_right.get(), writer.get(), &tm);

        vec centers(Np);
        for (size_t i = 0; i < Np; ++i) {
            centers[i] = 0.5 * (mesh_0[i] + mesh_0[i + 1]);
        }
        writer->write_space(Np, {{"x", centers.data()}});

        int status = 0;
        try {
            while (tm.continue_calc()) {
                solver->advance(CFL);
            }
        } catch (const NumericalBreakdown& error) {
            std::cerr << "Разрушение расчёта при t=" << tm.time() << ": " << error.what() << '\n';
            status = BREAKDOWN;
        }

        const auto& ms = solver->total_ms;
        writer->write_constants({
            {"fallbacks", static_cast<double>(solver->fallbacks)},
            {"time_seconds", (ms.setup + ms.reconstruction + ms.predictor + ms.riemann + ms.update) / 1000},
            {"riemann_calls_per_step", static_cast<double>(Np + 1)},
            {"flux_calls_per_step", solver_name == "gkr" ? 2.0 * (Np + 2) : 0.0},
            {"steps", static_cast<double>(solver->steps)},
            {"step_setup_seconds", ms.setup / 1000},
            {"reconstruction_seconds", ms.reconstruction / 1000},
            {"predictor_seconds", ms.predictor / 1000},
            {"riemann_seconds", ms.riemann / 1000},
            {"update_seconds", ms.update / 1000},
        });
        writer->write();
        return status;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
