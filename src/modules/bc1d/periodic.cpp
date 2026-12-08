#include "bc1d_intf.hpp"

extern "C" {

int boundary_left(double* mesh, W* w, int order, const double*, std::size_t) {
    const std::size_t first = order;
    const std::size_t end = w->N - order;
    const double length = mesh[end] - mesh[first];

    for (std::size_t i = 0; i < first; ++i) {
        const std::size_t wrapped = end - first + i;
        mesh[i] = mesh[wrapped] - length;
        w->rho[i] = w->rho[wrapped];
        w->u[i] = w->u[wrapped];
        w->P[i] = w->P[wrapped];
    }
    return 0;
}

int boundary_right(double* mesh, W* w, int order, const double*, std::size_t) {
    const std::size_t first = order;
    const std::size_t end = w->N - order;
    const double length = mesh[end] - mesh[first];

    for (std::size_t i = 0; i < first; ++i) {
        const std::size_t wrapped = first + i;
        mesh[end + i + 1] = mesh[wrapped + 1] + length;
        w->rho[end + i] = w->rho[wrapped];
        w->u[end + i] = w->u[wrapped];
        w->P[end + i] = w->P[wrapped];
    }
    return 0;
}

}
