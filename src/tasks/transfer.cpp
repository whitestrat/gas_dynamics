//Одномерное уравнение переноса
#include <algorithm>
#include <cmath>
#include <ctime>
#include <iostream>
#include <limits>
#include <fstream>
#include <string>
#include <exception>
#include <unordered_map>

#include "../lib/nlohmann_json.hpp"
#include "../lib/rapidcsv.h"
#include "../lib/module_loader.hpp"
#include "../lib/time_manager.hpp"

#include "../modules/transfer_schemes/transfer_schemes_intf.hpp"
#include "../modules/bc1d/bc1d_intf.hpp"
#include "../modules/writers/writer_intf.hpp"

using json = nlohmann::json;

constexpr const char* TASK_TYPE = "transfer";

double total_variation(const Solver& solver, bool periodic){
    const auto& u = solver.values();
    const auto first = solver.get_order();
    const auto last = u.size() - first - 1;
    double sum = periodic ? std::abs(u[first] - u[last]) : 0.0;
    for(size_t i = first; i < last; i++){
        sum += std::abs(u[i+1] - u[i]);
    }
    return sum;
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
    vec lb_params;
    std::string right_boundary_type;
    vec rb_params;

    //Скорость переноса
    double a; 

    double t_end;
    double CFL;
    bool out_by_time = false;
    bool out_by_step = true;
    double out_time_interval = 0.0;
    size_t out_step_interval = 1;

    std::string solver_name;
    std::unordered_map<std::string, std::string> solver_options;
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

        a = config["transfer_velocity"].get<double>();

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
    }catch(const json::exception& e){
        std::cerr << e.what() << std::endl;
        return 1;
    }catch(const std::exception& e){
        std::cerr << e.what() << std::endl;
        return 1;
    }

    try {
        if(!std::isfinite(a) || a <= 0.0){
            throw std::invalid_argument("transfer_velocity must be positive");
        }
        if(!std::isfinite(CFL) || CFL <= 0.0 || !std::isfinite(t_end) || t_end <= 0.0 ||
           (out_by_time && !std::isfinite(out_time_interval))){
            throw std::invalid_argument("Invalid time.CFL, time.t_end or out_time_interval");
        }
        //Импорт модулей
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
        vec u_0 = initial_state_file.GetColumn<double>("u");

        solver->init(x_0, u_0, a, CFL, 
                     bc_left.get(), bc_right.get(), writer.get(),
                    &tm, solver_options);
        
        bool periodic = bc_left->is_periodic() && bc_right->is_periodic();
        double tv = total_variation(*solver, periodic);
        double tv_growth = -std::numeric_limits<double>::infinity();
        std::clock_t loop_ticks = 0;
        const auto output_before = writer->layer_output_ticks;
        size_t steps = 0;
        while (tm.continue_calc()) {
            const auto start = std::clock();
            solver->advance();
            loop_ticks += std::clock() - start;
            ++steps;

            const double next_tv = total_variation(*solver, periodic);
            tv_growth = std::max(tv_growth, next_tv - tv);
            tv = next_tv;
        }
        loop_ticks -= writer->layer_output_ticks - output_before;
        writer->write_constants({{"cpu_s", static_cast<double>(loop_ticks) / CLOCKS_PER_SEC},
                                 {"steps", static_cast<double>(steps)}, {"TV_growth", tv_growth}});
        writer->write();

    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}