#pragma once

#include <cstddef>
#include <ctime>
#include <filesystem>
#include <string_view>
#include <vector>

struct WriterValue {
    std::string_view name;
    double value;
};

struct WriterColumn {
    std::string_view name;
    const double* data;
    size_t N;
};

class Writer {
public:
    size_t step=0; //Должны считать сколько раз записали
    std::clock_t layer_output_ticks = 0;
    virtual ~Writer() = default;

    // Папка расчёта, в которой лежит config.json.
    virtual void open(const std::filesystem::path& directory) = 0;
    virtual void write_constants(const std::vector<WriterValue>& values) = 0;
    virtual void write_space(std::size_t rows, const std::vector<WriterColumn>& columns) = 0;

    // Для каждого сохраняемого слоя запоминаем его время и скаляры.
    // Для записи только f_t этот метод можно вызывать без write_layer.
    virtual void remember(double t, const std::vector<WriterValue>& values = {}) = 0;

    // Читаем rows элементов из каждого массива только во время вызова.
    //rows - можно считать фиксированным и хранить в WriterColumn
    virtual void write_layer(std::size_t rows, const std::vector<WriterColumn>& columns) = 0;

    // В конце расчёта сохраняем накопленную таблицу f_t.csv.
    virtual void write() = 0;
};

namespace writer_intf {
    using Class = Writer;
    constexpr const char* create_f_name = "create_writer";
    constexpr const char* delete_f_name = "destroy_writer";
}
