#pragma once

#include <iostream>
#include <string>
#include <dlfcn.h>
#include <stdexcept>
#include <unordered_map>
#include <memory>


class ModuleLoader{
//Загрузка всех модулей должна производиться в одном потоке
private:
    ModuleLoader() = default;
    ~ModuleLoader() = default;
    //Запрещаем копирование и присваивание
    ModuleLoader(const ModuleLoader&) = delete;
    ModuleLoader& operator=(const ModuleLoader&) = delete;

    std::unordered_map<std::string, void*> handles;

    static ModuleLoader& instance(){
        //Статический объект: создаётся один раз и живёт всё время работы программы
        static ModuleLoader ml;
        return ml;
    }

    //Загрузка модуля
    static void* load(const std::string& path){
        ModuleLoader& ml = instance();
        if(ml.handles.contains(path)){
            return ml.handles[path];
        }
        else{
            void* h = dlopen(path.c_str(), RTLD_NOW | RTLD_LOCAL);
            if(!h) {throw std::runtime_error(path + dlerror());}
            ml.handles[path] = h;
            return h;
        }
    }

public:
    //Импорт функции из модуля
    template<typename FuncType>
    static FuncType import(const std::string& module_path, const char* func_name){
        void* h = ModuleLoader::load(module_path);
        dlerror();
        void* sym = dlsym(h, func_name);
        if (const char* err = dlerror()){
            throw std::runtime_error(std::string(func_name) + ": " + err);
        }
        return reinterpret_cast<FuncType>(sym);
    }
    // Некоторые схемы дополнительно экспортируют счётчик замен.
    template<typename FuncType>
    static FuncType import_optional(const std::string& module_path, const char* func_name) {
        return reinterpret_cast<FuncType>(dlsym(load(module_path), func_name));
    }

    template<typename Class>
    static std::unique_ptr<Class, void (*)(Class*)> import_class(
        const std::string& module_path, const char* create_name, const char* destroy_name
    ){
        auto create = import<Class* (*)()>(module_path, create_name);
        auto destroy = import<void (*)(Class*)>(module_path, destroy_name);

        Class* obj = create();
        if (!obj) throw std::runtime_error(std::string(create_name) + " failed");
        return std::unique_ptr<Class, void (*)(Class*)>(obj, destroy);
    }

    //Импорт класса
    template<typename Class>
    static std::unique_ptr<Class, void (*)(Class*)> import_class(
        const std::string& module_path, const char* create_name, const char* destroy_name,
        const double* params, size_t n
    ){
        auto create = import<Class* (*)(const double* params, size_t n)>(module_path, create_name);
        auto destroy = import<void (*)(Class*)>(module_path, destroy_name);

        Class* obj = create(params, n);
        if (!obj) throw std::runtime_error("class constructor failed");
        return std::unique_ptr<Class, void (*)(Class*)>(obj, destroy);
    }
};
