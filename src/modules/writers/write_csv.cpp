#include <fstream>
#include <iomanip> //для std::setprecision
#include <iostream>
#include <stdexcept>

#include "writer_intf.hpp"

namespace fs = std::filesystem;

namespace file_names {
    constexpr const char* c   = "c.csv";
    constexpr const char* fx  = "f_x.csv";
    constexpr const char* ft  = "f_t.csv";
    constexpr const char* fxt = "f_xt";
}

class CsvWriter : public Writer {
    fs::path directory;
    bool finished = false;

    std::vector<Value> constants;

    std::vector<std::string> fx_names;
    std::vector<std::vector<double>> fx_data;

    std::vector<std::string> ft_names;
    std::vector<std::vector<double>> ft_data;

    //Точность записи даблов
    size_t precision = 17;

public:
    void open(const fs::path& dir) override {
        //Создаём директорию
        fs::path path = fs::absolute(dir);
        fs::create_directories(path);

        //Проверяем на наличие готового расчёта
        if(fs::exists(path / file_names::c)||
        fs::exists(path / file_names::fx)||
        fs::exists(path / file_names::ft)||
        fs::exists(path / file_names::fxt)){
            throw std::runtime_error("Calculation results already exist: " + path.string());
        }

        if (!fs::create_directory(path / file_names::fxt)) {
            throw std::runtime_error("Cannot create f_xt directory");
        }

        directory = path;
    }
    
    void set_precision(size_t _precision = 17){
        precision = _precision;
    }

    void save_csv(const fs::path& path, size_t N, const std::vector<Column>& columns) {

        std::ofstream out(path);

        if(!out){
            throw std::runtime_error("Cannot open file: " + path.string());
        }

        //Устанавливааем точность
        out << std::setprecision(precision);

        // Записываем заголовок
        for (size_t j = 0; j < columns.size(); j++) {
            if(j != 0){out << ',';}
            out << columns[j].name;
        }
        out << '\n';

        // Записываем данные
        for (size_t i = 0; i < N; i++) {
            for (size_t j = 0; j < columns.size(); j++) {
                if(j != 0){out << ',';}
                out << columns[j].data[i];
            }
            out << '\n';
        }

        out.close();
    }

    void write_constants(const std::vector<Value>& values) override {
        for(const auto& value : values){
            constants.push_back(value);
        }
    }

    void write_space(size_t N, const std::vector<Column>& columns) override {

        if(!fx_data.empty() && fx_data[0].size() != N){
            throw std::runtime_error("wrong space data size");
        }

        for(const auto& column : columns){
            fx_names.push_back(column.name);
            fx_data.push_back(std::vector<double>(N));

            for(size_t i = 0; i < N; i++){
                fx_data.back()[i] = column.data[i];
            }
        }
    }
    void remember(double t, const std::vector<Value>& values = {}) override {

        if(step == 0){
            ft_names.push_back("t");
            for(size_t j = 0; j < values.size(); j++){
                ft_names.push_back(values[j].name);
            }
            ft_data.resize(ft_names.size());
        }

        // Проверяем количество столбцов
        if(values.size() + 1 != ft_names.size()){
            throw std::runtime_error("wrong time data size");
        }

        ft_data[0].push_back(t);

        for(size_t j = 0; j < values.size(); j++){
            ft_data[j+1].push_back(values[j].value);
        }
        step++;
    }

    void write_layer(size_t N, const std::vector<Column>& columns) override {

        if(step == 0){
            throw std::runtime_error("remember(t) before write_layer");
        }

        fs::path path = directory / file_names::fxt;
        path = path / (std::to_string(step) + ".csv");

        if(fs::exists(path)){
            throw std::runtime_error("layer already exists: " + path.string());
        }

        auto start = std::clock();

        save_csv(path, N, columns);

        layer_output_ticks += std::clock() - start;
    }

    void write() override {

        //после записи или до инициализации
        if(finished || directory.empty()){return;}

        std::vector<Column> columns;

        // Константы
        for(size_t i = 0; i < constants.size(); i++){
            columns.push_back({constants[i].name, &constants[i].value});
        }

        if(!columns.empty()){
            save_csv(directory / file_names::c, 1, columns);
        }

        columns.clear();

        // Пространственные распределения
        for(size_t i = 0; i < fx_data.size(); i++){
            columns.push_back({fx_names[i], fx_data[i].data()});
        }

        if(!columns.empty()){
            save_csv(directory / file_names::fx, fx_data[0].size(), columns);
        }

        columns.clear();

        // Временные зависимости
        for(size_t i = 0; i < ft_data.size(); i++){
            columns.push_back({ft_names[i], ft_data[i].data()});
        }

        if(!columns.empty()){
            save_csv(directory / file_names::ft, step, columns);
        }

        finished = true;
    }

    ~CsvWriter() override {
        try{
            write();
        }
        catch(const std::exception& e){
            std::cerr << "write error: " << e.what() << std::endl;
        }
        catch(...){
            std::cerr << "write error" << std::endl;
        }
    }

};

extern "C" {

    Writer* create_writer() noexcept {
        return new CsvWriter();
    }

    void destroy_writer(Writer* writer) noexcept {
        delete writer;
    }

}