#pragma once
#include "../../lib/data_struct.hpp"

// CHECK: BOUNDARY
class BC1d{
public:
    virtual ~BC1d() = default;
    virtual bool is_periodic() const { return false; }
    virtual void init(const vec& params) = 0;
    virtual void fill_left(Mesh mesh, W w, size_t order) const = 0;
    virtual void fill_right(Mesh mesh, W w, size_t order) const = 0;
    virtual void fill_left(Mesh mesh, Q q, size_t order) const = 0;
    virtual void fill_right(Mesh mesh, Q q, size_t order) const = 0;

    virtual void fill_left(vec& x, vec& u, size_t order) const = 0;
    virtual void fill_right(vec& x, vec& u, size_t order) const = 0;
};

namespace bc1d_intf{
    using Class = BC1d;
    //Первый аргумент - узлы ячеек (вместе с фиктивными)
    constexpr const char* create_f_name = "create_solver";
    constexpr const char* delete_f_name = "destroy_solver";
}