#include "writer_intf.hpp"

#include <fstream>
#include <iomanip>
#include <limits>
#include <locale>
#include <set>
#include <stdexcept>
#include <string>
#include <system_error>
#include <utility>

namespace {

namespace fs = std::filesystem;

template <typename Item>
std::vector<std::string> get_names(const std::vector<Item>& items) {
    std::vector<std::string> names;
    for (const auto& item : items) {
        const auto name = item.name;
        if (name.empty() || name.front() == ' ' || name.back() == ' ' ||
            name.find_first_of(",\"\t\r\n") != std::string_view::npos) {
            throw std::invalid_argument("Недопустимое имя столбца CSV");
        }
        names.emplace_back(name);
    }
    return names;
}

void write_row(std::ostream& out, const std::vector<double>& row) {
    out << row.front();
    for (std::size_t j = 1; j < row.size(); ++j) {
        out << ',' << row[j];
    }
    out << '\n';
}

// Сначала пишем во временный файл, затем даём ему имя CSV.
template <typename WriteRows>
void save_csv(const fs::path& path, const std::vector<std::string>& names,
              WriteRows write_rows) {
    auto temp = path;
    temp += ".tmp";
    if (fs::exists(fs::symlink_status(path)) || fs::exists(fs::symlink_status(temp))) {
        throw std::runtime_error("Файл уже существует: " + path.string());
    }

    try {
        std::ofstream out;
        out.exceptions(std::ios::failbit | std::ios::badbit);
        out.imbue(std::locale::classic());
        out.open(temp);
        out << std::setprecision(std::numeric_limits<double>::max_digits10);
        out << names.front();
        for (std::size_t j = 1; j < names.size(); ++j) {
            out << ',' << names[j];
        }
        out << '\n';
        write_rows(out);
        out.close();
        fs::rename(temp, path);
    } catch (...) {
        std::error_code ignored;
        fs::remove(temp, ignored);
        throw;
    }
}

// Пишем массивы построчно, без копирования данных решателя.
void save_columns(const fs::path& path, const std::vector<std::string>& names,
                  std::size_t rows, const std::vector<WriterColumn>& columns) {
    if (rows == 0 || columns.empty()) {
        throw std::invalid_argument("CSV требует хотя бы одну строку и один столбец");
    }
    for (const auto& column : columns) {
        if (!column.data) {
            throw std::invalid_argument("Отсутствует массив столбца " + std::string(column.name));
        }
        // При N == 0 вызывающий код задаёт длину массива через rows.
        if (column.N != 0 && column.N < rows) {
            throw std::invalid_argument("Массив короче числа строк: " + std::string(column.name));
        }
    }

    save_csv(path, names, [&](std::ostream& out) {
        for (std::size_t i = 0; i < rows; ++i) {
            out << columns.front().data[i];
            for (std::size_t j = 1; j < columns.size(); ++j) {
                out << ',' << columns[j].data[i];
            }
            out << '\n';
        }
    });
}

class CsvWriter : public Writer {
    fs::path directory_;
    bool finished_ = false;
    std::size_t space_rows_ = 0;
    std::size_t layer_rows_ = 0;
    std::size_t layer_count_ = 0;
    std::size_t last_step_ = 0;

    std::vector<std::string> constant_names_, space_names_, time_names_, layer_names_;
    std::vector<double> constant_values_;
    std::vector<std::vector<double>> space_data_, time_rows_;

    void check_open() const {
        if (directory_.empty() || finished_) {
            throw std::logic_error("Writer должен быть открыт и ещё не завершён");
        }
    }

    // Python ищет величину по имени среди всех таблиц.
    void check_new_names(const std::vector<std::string>& names) const {
        std::set<std::string> used;
        for (const auto* table : {&constant_names_, &space_names_, &time_names_, &layer_names_}) {
            used.insert(table->begin(), table->end());
        }
        for (const auto& name : names) {
            if (!used.insert(name).second) {
                throw std::invalid_argument("Повторяется имя столбца: " + name);
            }
        }
    }

public:
    void open(const fs::path& directory) override {
        if (directory.empty() || !directory_.empty()) {
            throw std::invalid_argument("Укажите папку расчёта один раз");
        }
        auto path = fs::absolute(directory);
        fs::create_directories(path);

        // Создаём f_xt один раз, чтобы не смешивать результаты разных запусков.
        if (fs::exists(fs::symlink_status(path / "c.csv")) ||
            fs::exists(fs::symlink_status(path / "f_x.csv")) ||
            fs::exists(fs::symlink_status(path / "f_t.csv")) ||
            !fs::create_directory(path / "f_xt")) {
            throw std::runtime_error("В папке уже есть результаты расчёта: " + path.string());
        }
        directory_ = std::move(path);
    }

    void write_constants(const std::vector<WriterValue>& values) override {
        check_open();
        auto names = get_names(values);
        check_new_names(names);
        constant_names_.insert(constant_names_.end(), names.begin(), names.end());
        for (const auto& value : values) {
            constant_values_.push_back(value.value);
        }
    }

    void write_space(std::size_t rows, const std::vector<WriterColumn>& columns) override {
        check_open();
        if (rows == 0 || columns.empty() || (space_rows_ != 0 && rows != space_rows_) ||
            (layer_count_ != 0 && rows != layer_rows_)) {
            throw std::invalid_argument("Число строк f_x должно совпадать с сеткой слоёв");
        }
        auto names = get_names(columns);
        check_new_names(names);
        for (const auto& column : columns) {
            if (!column.data || (column.N != 0 && column.N < rows)) {
                throw std::invalid_argument("Некорректный массив f_x: " + std::string(column.name));
            }
        }
        // Пространственные массивы копируются, поскольку сетка пишется при завершении.
        for (const auto& column : columns) {
            space_data_.emplace_back(column.data, column.data + rows);
        }
        space_names_.insert(space_names_.end(), names.begin(), names.end());
        space_rows_ = rows;
    }

    void remember(double t, const std::vector<WriterValue>& values) override {
        check_open();
        auto names = get_names(values);
        names.insert(names.begin(), "t");
        if (time_names_.empty()) {
            check_new_names(names);
        } else if (names != time_names_) {
            throw std::invalid_argument("Изменились имена или порядок столбцов f_t");
        }

        std::vector<double> row{t};
        for (const auto& item : values) {
            row.push_back(item.value);
        }
        time_rows_.push_back(std::move(row));
        if (time_names_.empty()) {
            time_names_ = std::move(names);
        }
        ++step;
    }

    void write_layer(std::size_t rows,
                     const std::vector<WriterColumn>& columns) override {
        check_open();
        if (layer_count_ == time_rows_.size()) {
            throw std::logic_error("Сначала передайте время слоя через remember");
        }
        if (layer_count_ != 0 && step <= last_step_) {
            throw std::invalid_argument("Номера слоёв должны расти");
        }
        if ((space_rows_ != 0 && rows != space_rows_) ||
            (layer_count_ != 0 && rows != layer_rows_)) {
            throw std::invalid_argument("Число строк слоя не совпадает с сеткой или предыдущим слоем");
        }

        auto names = get_names(columns);
        if (layer_names_.empty()) {
            check_new_names(names);
        } else if (names != layer_names_) {
            throw std::invalid_argument("Изменились имена или порядок столбцов f_xt");
        }

        const auto path = directory_ / "f_xt" / (std::to_string(step) + ".csv");
        const auto output_start = std::clock();
        save_columns(path, names, rows, columns);
        layer_output_ticks += std::clock() - output_start;
        if (layer_names_.empty()) {
            layer_names_ = std::move(names);
        }
        layer_rows_ = rows;
        last_step_ = step;
        ++layer_count_;
    }

    void write() override {
        check_open();
        if (layer_count_ != 0 && layer_count_ != time_rows_.size()) {
            throw std::logic_error("Каждому слою f_xt должна соответствовать строка в f_t");
        }
        if (!constant_values_.empty()) {
            save_csv(directory_ / "c.csv", constant_names_,
                     [&](std::ostream& out) { write_row(out, constant_values_); });
        }
        if (!space_data_.empty()) {
            std::vector<WriterColumn> columns;
            for (std::size_t i = 0; i < space_names_.size(); ++i) {
                columns.push_back({space_names_[i], space_data_[i].data(), space_rows_});
            }
            save_columns(directory_ / "f_x.csv", space_names_, space_rows_, columns);
        }
        if (!time_rows_.empty()) {
            save_csv(directory_ / "f_t.csv", time_names_, [&](std::ostream& out) {
                for (const auto& row : time_rows_) {
                    write_row(out, row);
                }
            });
        }
        finished_ = true;
    }
};

} // namespace

extern "C" {

Writer* create_writer() noexcept {
    try {
        return new CsvWriter();
    } catch (...) {
        return nullptr;
    }
}

void destroy_writer(Writer* writer) noexcept {
    delete writer;
}

}
