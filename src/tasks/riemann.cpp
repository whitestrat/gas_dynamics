//Одномерный газодинамический решатель, работает по методу Годунова и его модификаций
#include <iostream>
#include <fstream>
#include <string>
#include <exception>
#include <cmath>
#include <unordered_map>

#include "../lib/nlohmann_json.hpp"
#include "../lib/rapidcsv.h"
#include "../lib/module_loader.hpp"

#include "../modules/eos/eos_intf.hpp"
#include "../modules/riemann/riemann_intf.hpp"
#include "../modules/writers/writer_intf.hpp"

using json = nlohmann::json;

constexpr const char* TASK_TYPE = "riemann_problem";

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
    Container left_c, right_c;
    left_c.alocate(1); right_c.alocate(1);
    W left, right;
    left.link(left_c); right.link(right_c);

    double t_end;
    double x0;

    std::string riemann_solver_name = "exact";
    vec riemann_params;
    std::string eos_name;
    vec eos_params;
    try{
        if(TASK_TYPE != config["type"]){
            std::cerr << "wrong task type" << std::endl;
            return 1;
        }
        out_path = config["path"];
        mesh_path = config["mesh"];

        t_end = config["time"]["t_end"].get<double>();
        x0 = config.value("discontinuity", 0.0);
        if (!std::isfinite(t_end) || t_end <= 0.0) {
            throw std::invalid_argument("t_end must be positive");
        }

        if(config.contains("left")){
            left.rho[0] = config["left"]["density"].get<double>();;
            left.u[0] = config["left"]["velocity"].get<double>();;
            left.P[0] = config["left"]["pressure"].get<double>();;
        }
        else{
            throw std::runtime_error("set left values");
        }

        if(config.contains("right")){
            right.rho[0] = config["right"]["density"].get<double>();;
            right.u[0] = config["right"]["velocity"].get<double>();;
            right.P[0] = config["right"]["pressure"].get<double>();;
        }
        else{
            throw std::runtime_error("set right values");
        }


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
            eos_params.data(), eos_params.size()
        );
        //Решатель Римана
        auto Riem = ModuleLoader::import_class<riemann_interface::Class>(
            riemann_solver_name + ".so", riemann_interface::create_f_name, riemann_interface::delete_f_name
        );
        Riem->init(EoS.get(), riemann_params.data(), riemann_params.size());
        //Запись данных
        auto writer = ModuleLoader::import_class<writer_intf::Class>(
            "write_csv.so", writer_intf::create_f_name,
             writer_intf::delete_f_name);
        writer->open(out_path);

        //Чтение сетки
        rapidcsv::Document mesh_file(mesh_path);
        vec mesh = mesh_file.GetColumn<double>("x");
        if (mesh.size() < 2) {
            throw std::invalid_argument("Mesh must have at least two nodes");
        }
        size_t N = mesh.size() - 1;

        Container w_c; w_c.alocate(N);
        W w; w.link(w_c);

        std::vector<WriterColumn> layer = {
                WriterColumn{"density", w.rho, N}, 
                WriterColumn{"velocity", w.u, N},
                WriterColumn{"pressure", w.P, N}
        };
        
        vec centers(N); vec S(N);
        for (size_t i = 0; i < N; ++i) {
            centers[i] = 0.5 * (mesh[i] + mesh[i + 1]);
        }
        writer->write_space(N, {{"x", centers.data(), N}});

        for(size_t i = 0; i < N; i++){
            S[i] = (centers[i] - x0)/t_end;
        }

        // Начальные состояния слева и справа одинаковы для всех точек.
        Container left_data, right_data;
        left_data.alocate(N);
        right_data.alocate(N);
        W left_states, right_states;
        left_states.link(left_data);
        right_states.link(right_data);
        for (size_t j = 0; j < 3; ++j) {
            for (size_t i = 0; i < N; ++i) {
                left_states[j][i] = left[j][0];
                right_states[j][i] = right[j][0];
            }
        }

        //Получаем значения через W(S)
        Riem -> primitive_S(left_states, right_states, S.data(), w);
        
        writer->remember(t_end);
        writer->write_layer(N, layer);
        writer->write();

    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}