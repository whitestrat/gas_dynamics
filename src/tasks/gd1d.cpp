//Одномерный газодинамический решатель, работает по методу Годунова и его модификаций
#include <iostream>
#include <fstream>
#include <string>
#include <exception>
#include <ctime>
#include <cmath>
#include <unordered_map>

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
    std::string initial_state_layout;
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
    std::unordered_map<std::string, std::string> solver_options;
    std::string eos_name;
    vec eos_params;
    // CHECK: INPUT_PARSE
    try{
        if(TASK_TYPE != config["type"]){
            std::cerr << "wrong task type" << std::endl;
            return 1;
        }
        out_path = config["path"];
        mesh_path = config["mesh"];

        initial_state_path = config["initial_state"];
        initial_state_layout = config.value("initial_state_layout", "cells");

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
        if (!std::isfinite(CFL) || CFL <= 0.0) {     
            throw std::invalid_argument("CFL must be positive number");
        }
        if(config["time"].contains("out_time_interval")){
            out_by_step = false;
            out_by_time = true;
            out_time_interval = config["time"]["out_time_interval"].get<double>();
        }
        if(config["time"].contains("out_step_interval")){
            out_by_step = true;
            out_by_time = false;
            out_step_interval = config["time"]["out_step_interval"].get<size_t>();
        } 

        if(config["time"].value("latest_step_only", false)){
            out_time_interval = t_end;
            out_by_step = false;
            out_by_time = true;
        }

        solver_name = config["modules"]["solver"]["name"];
        if(config["modules"]["solver"].contains("options")){
            for (const auto& [key, value] : config["modules"]["solver"]["options"].items()){
                solver_options[key] = value.get<std::string>();
            }
        }
        eos_name = config["modules"]["eos"];
        for (const auto& x : config["modules"]["eos_params"]){
            eos_params.push_back(x.get<double>());
        }
        if(config["modules"].contains("riemann_solver")){
            riemann_solver_name = config["modules"]["riemann_solver"];
            for (const auto& x : config["modules"]["riemann_params"]){
                riemann_params.push_back(x.get<double>());
            }
        }
        else{
            riemann_solver_name = "none";
        }
        if (riemann_solver_name == "none" && solver_name != "maccormack") {
            throw std::invalid_argument("Set the Riemann solver for " + solver_name);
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
        std::unique_ptr<RiemannSolver, delete_solver_f>
        Riem(nullptr, nullptr);

        if(riemann_solver_name != "none"){

            Riem = ModuleLoader::import_class<riemann_interface::Class>(
                riemann_solver_name + ".so",
                riemann_interface::create_f_name,
                riemann_interface::delete_f_name
            );

            Riem->init(
                EoS.get(),
                riemann_params.data(),
                riemann_params.size()
            );
        }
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
        vec x_0 = mesh_file.GetColumn<double>("x");

        rapidcsv::Document initial_state_file(initial_state_path);
        vec rho_0 = initial_state_file.GetColumn<double>("rho");
        vec u_0 = initial_state_file.GetColumn<double>("u");
        vec P_0 = initial_state_file.GetColumn<double>("P");


        size_t n_fic = solver->get_order();
        const bool point_input = initial_state_layout == "points";
        if (!point_input && initial_state_layout != "cells") {
            throw std::invalid_argument("Неизвестный формат начального состояния.");
        }
        if (x_0.size() <= n_fic) {
            throw std::invalid_argument("Размеры сетки и начальных данных не совпадают.");
        }
        size_t Np = x_0.size() - 1; // Число физических ячеек
        const size_t initial_size = point_input ? 4*Np+1 : Np;
        if (rho_0.size() != initial_size || u_0.size() != initial_size || P_0.size() != initial_size) {
            throw std::invalid_argument("Размеры сетки и начальных данных не совпадают.");
        }
        for (size_t i = 0; i < Np; ++i) {
            if (!(x_0[i + 1] > x_0[i]) || !std::isfinite(x_0[i + 1]) ||
                !std::isfinite(x_0[i])) {
                throw std::invalid_argument("Некорректная сетка.");
            }
        }
        for (size_t i = 0; i < initial_size; ++i) {
            if (!std::isfinite(u_0[i]) || !(rho_0[i] > 0.0) || !(P_0[i] > 0.0) ||
                !std::isfinite(rho_0[i]) || !std::isfinite(P_0[i])) {
                throw std::invalid_argument("Некорректное начальное состояние.");
            }
        }

        // Прежний формат с одним состоянием в ячейке передаём как постоянное состояние.
        if (!point_input) {
            for (vec* values : {&rho_0, &u_0, &P_0}) {
                vec points(4*Np+1);
                for (size_t i = 0; i < Np; ++i) {
                    for (size_t j = 0; j < 4; ++j) {
                        points[4*i+j] = (*values)[i];
                    }
                }
                points.back() = values->back();
                values->swap(points);
            }
        }

        solver->init(x_0, rho_0, u_0, P_0, EoS.get(), Riem.get(),
                     bc_left.get(), bc_right.get(), writer.get(),
                    &tm, solver_options);
        
        std::size_t steps = 0;
        const auto output_before = writer->layer_output_ticks;
        const auto loop_start = std::clock();
        std::exception_ptr failure;
        try {
            while (tm.continue_calc()) {
                ++steps;
                solver->advance(CFL);
            }
        } catch (...) {
            failure = std::current_exception();
        }
        const auto loop_ticks = std::clock() - loop_start - (writer->layer_output_ticks - output_before);
        writer->write_constants({
            {"cpu_s", static_cast<double>(loop_ticks) / CLOCKS_PER_SEC},
            {"steps", static_cast<double>(steps)}
        });
        writer->write();
        if (failure) std::rethrow_exception(failure);

    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}