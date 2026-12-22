#include "../../lib/data_struct.hpp"
#include "bc1d_intf.hpp"
#include <cstddef>

class Wall : public BC1d{
public:    
    void init(const vec& params) override{}
    void fill_left(Mesh mesh, W w, size_t order) const override {
        for(size_t i = 0; i < order; i++){
            size_t fic = order - 1 - i;
            size_t phys =  order + i;
            mesh.x[fic] = mesh.x[fic + 1] - (mesh.x[phys + 1] - mesh.x[phys]);
            w.rho[fic] = w.rho[phys];
            w.u[fic] = -w.u[phys];
            w.P[fic] = w.P[phys];
        }
    }
    void fill_right(Mesh mesh, W w, size_t order) const override {
        for(size_t i = 0; i < order; i++){
            size_t fic = w.N - order + i;
            size_t phys = w.N - 1 - order - i;
            mesh.x[fic+1] = mesh.x[fic]  + (mesh.x[phys + 1] - mesh.x[phys]);
            w.rho[fic] = w.rho[phys];
            w.u[fic] = -w.u[phys];
            w.P[fic] = w.P[phys];
        }
    }

    void fill_left(Mesh mesh, Q q, size_t order) const override {
        for(size_t i = 0; i < order; i++){
            size_t fic = order - 1 - i;
            size_t phys =  order + i;
            mesh.x[fic] = mesh.x[fic + 1] - (mesh.x[phys + 1] - mesh.x[phys]);
            q.rho[fic] = q.rho[phys];
            q.rho_u[fic] = -q.rho_u[phys];
            q.rho_e[fic] = q.rho_e[phys];
        }
    }
    void fill_right(Mesh mesh, Q q, size_t order) const override {
        for(size_t i = 0; i < order; i++){
            size_t fic = q.N - order + i;
            size_t phys = q.N - 1 - order - i;
            mesh.x[fic+1] = mesh.x[fic]  + (mesh.x[phys + 1] - mesh.x[phys]);
            q.rho[fic] = q.rho[phys];
            q.rho_u[fic] = -q.rho_u[phys];
            q.rho_e[fic] = q.rho_e[phys];
        }
    }


    void fill_left(vec& x, vec& u, size_t order) const override {
        size_t N = u.size();
        for(size_t i = 0; i < order; i++){
            size_t fic = order - 1 - i;
            size_t phys =  order + i;
            x[fic] = x[fic + 1] - (x[phys + 1] - x[phys]);
            u[fic] = -u[phys];
        }
    }
    void fill_right(vec& x, vec& u, size_t order) const override {
        size_t N = u.size();
        for(size_t i = 0; i < order; i++){
            size_t fic = N - order + i;
            size_t phys = N - 1 - order - i;
            x[fic+1] = x[fic] + (x[phys + 1] - x[phys]);
            u[fic] = -u[phys];
        }
    }
};
extern "C"{
    BC1d* create_solver() noexcept {
        return new Wall();
    }

    void destroy_solver(BC1d* bc) noexcept {
        delete bc;
    }
}