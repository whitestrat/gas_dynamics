#include "../../lib/data_struct.hpp"
#include "../../lib/time_manager.hpp"
#include "../bc1d/bc1d_intf.hpp"
#include "../eos/eos_intf.hpp"
#include "../riemann/riemann_intf.hpp"
#include "../flows1d/flows1d_intf.hpp"
#include "../writers/writer_intf.hpp"

class Solver{
public:
    size_t order;
    virtual ~Solver() = default;
    virtual void init(Mesh _mesh, W _state, EOS* _EoS, RiemannSolver* _Riem,
        BC1d* _bc_left, BC1d* _bc_right, Writer* _writer, TimeManager* tm) = 0;
    virtual void advance(double CFL) = 0; //Заполняет значения на n+1 слое
};

namespace solver_intf{
    using Class = Solver;
    constexpr const char* create_f_name = "create_solver";
    constexpr const char* delete_f_name = "destroy_solver";    
};
