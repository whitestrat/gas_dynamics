#include "../../lib/data_struct.hpp"
#include "bc1d_intf.hpp"
#include <cstddef>

class ZeroGradient : public BC1d{
public:    
    void init(const vec& params) override{}
    void fill_left(Mesh mesh, W w, size_t order) const override {
        double delta_x = mesh.x[order+1] - mesh.x[order];
        for(int i = order-1; i >= 0; i--){
            mesh.x[i] = mesh.x[i+1] - delta_x;
            for(size_t j = 0; j < 3; j++){
                w[j][i] = w[j][i+1];
            }
        }
    }
    void fill_right(Mesh mesh, W w, size_t order) const override {
        double delta_x = mesh.x[mesh.N-order-1] - mesh.x[mesh.N - order - 2];
        for(size_t i = w.N-order; i < w.N; i++){
            mesh.x[i+1] = mesh.x[i] + delta_x;
            for(size_t j = 0; j < 3; j++){
                w[j][i] = w[j][i-1];
            }
        }
    }

     void fill_left(Mesh mesh, Q q, size_t order) const override {
        double delta_x = mesh.x[order+1] - mesh.x[order];
        for(int i = order-1; i >= 0; i--){
            mesh.x[i] = mesh.x[i+1] - delta_x;
            for(size_t j = 0; j < 3; j++){
                q[j][i] = q[j][i+1];
            }
        }
    }
    void fill_right(Mesh mesh, Q q, size_t order) const override {
        double delta_x = mesh.x[mesh.N-order-1] - mesh.x[mesh.N - order - 2];
        for(size_t i = q.N-order; i < q.N; i++){
            mesh.x[i+1] = mesh.x[i] + delta_x;
            for(size_t j = 0; j < 3; j++){
                q[j][i] = q[j][i-1];
            }
        }
    }

    void fill_left(vec x, vec u, size_t order) const override {
        size_t N = u.size();
        for(size_t i = 0; i < order; i++){
            size_t fic = order - 1 - i;
            size_t phys =  order + i;
            x[fic] = x[fic + 1] - (x[phys + 1] - x[phys]);
            u[fic] = u[phys];
        }
    }
    void fill_right(vec x, vec u, size_t order) const override {
        size_t N = u.size();
        for(size_t i = 0; i < order; i++){
            size_t fic = N - order + i;
            size_t phys = N - 1 - order - i;
            x[fic] = x[fic + 1] - (x[phys + 1] - x[phys]);
            u[fic] = u[phys];
        }
    }
};
extern "C"{
    BC1d* create_solver() noexcept {
        return new ZeroGradient();
    }

    void destroy_solver(BC1d* bc) noexcept {
        delete bc;
    }
}