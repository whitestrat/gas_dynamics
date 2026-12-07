//Постоянные значения в ячейке
//Потоки из задачи Римана
#include "../../lib/data_struct.hpp"
#include "../eos/eos_intf.hpp"
#include "../riemann/riemann_intf.hpp"
extern "C"{
    int flows(const double* mesh, const W* cell_walues, F* flows, RiemannSolver* riemann, EOS* EoS, double dt){
        size_t N;
        if(cell_walues->N < 2){
            return -1;
        }
        N = cell_walues->N-1;
        W left{cell_walues->rho, cell_walues->u, cell_walues->P, N};
        W right{cell_walues->rho+1, cell_walues->u+1, cell_walues->P+1, N};
        int code = riemann -> flux_S0(&left, &right, flows);
        return code;
    }

    int order(){
        return 1;
    }
}