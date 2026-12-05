//Одномерный газодинамический решатель, работает по методу Годунова и его модификаций
#include <iostream>
#include <fstream>
#include <string>
#include <exception>

#include "lib/nlohmann_json.hpp"
#include "lib/module_loader.hpp"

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
    }catch(const std::exception& e){
        std::cerr << e.what() << std::endl; 
    }

    //Что хотим достать из конфига:
    std::string out_path;
    std::string mesh_path;
    std::string initial_state_path;
    std::string left_boundary_type;
    std::vector<double> lb_params;
    std::string right_boundary_type;
    std::vector<double> rb_params;
    double end_time;
    std::string solver_name;
    std::string eos_name;
    std::vector<double> eos_params;
    try{
        if(TASK_TYPE != config["type"]){
            std::cerr << "wrong task type" << std::endl;
            return 1;
        }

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

        end_time = config["time"]["t_end"].get<double>();

        solver_name = config["modules"];
        eos_name = config["modules"]["eos"];
        for (const auto& x : config["modules"]["eos_params"]){
            eos_params.push_back(x.get<double>());
        }

    }catch(const json::exception& e){
        std::cerr << e.what() << std::endl;   
    }catch(const std::exception& e){
        std::cerr << e.what() << std::endl; 
    }

    //Импорт модулей

    //Чтение сетки и начальных условий

    //Цикл расчёта и записи
}