#include <string>
#include <unordered_map>

#include "../../lib/data_struct.hpp"
#include "../../lib/time_manager.hpp"
#include "../bc1d/bc1d_intf.hpp"
#include "../eos/eos_intf.hpp"
#include "../riemann/riemann_intf.hpp"
#include "../writers/writer_intf.hpp"


class Solver{
    size_t order;
protected:
    explicit Solver(std::size_t order) : order(order) {}
public:
    virtual ~Solver() = default;

    size_t get_order() const {
        return order;
    }

    virtual void init(const vec x0, const vec rho0, const vec u0, const vec P0, 
                      EOS* _EoS, RiemannSolver* _Riem, 
                      BC1d* _bc_left, BC1d* _bc_right, 
                      Writer* _writer, TimeManager* _tm, 
                      std::unordered_map<std::string, std::string>& options) = 0;
    virtual void advance(double CFL) = 0; //Заполняет значения на n+1 слое
};

namespace solver_intf{
    using Class = Solver;
    constexpr const char* create_f_name = "create_solver";
    constexpr const char* delete_f_name = "destroy_solver";    
};
