#include <cmath>
#include <exception>
#include <iostream>
#include <memory>
#include <vector>

#include "lib/module_loader.hpp"
#include "modules/eos/eos_intf.hpp"
#include "modules/riemann/riemann_intf.hpp"

namespace eos_interface {
    using create_f = EOS* (*)(const double*, std::size_t);
    using delete_f = void (*)(EOS*);
}

namespace {

bool approx(double got, double want, double rel_tol) {
    return std::fabs(got - want) <= rel_tol * std::fabs(want);
}

// Sod: одна грань, wL = (1, 0, 1), wR = (0.125, 0, 0.1).
int run_sod_test(const RiemannSolver* solver) {
    // По одному состоянию на грань — для Godunov без реконструкции
    // wL = w[i], wR = w[i+1]
    double rL = 1.0,   uL = 0.0, pL = 1.0;
    double rR = 0.125, uR = 0.0, pR = 0.1;

    W wL{ &rL, &uL, &pL, 1 };
    W wR{ &rR, &uR, &pR, 1 };

    double Fm, Fimp, Fe;
    F f{ &Fm, &Fimp, &Fe, 1 };

    int rc = solver->flux_S0(&wL, &wR, &f);
    if (rc < 0) { std::cerr << "flux_S0 returned -1\n"; return 1; }
    if (rc > 0) { std::cerr << "flux_S0: face is NaN\n"; return 1; }

    std::cout << "  F_m   = " << Fm   << " (want ≈ 0.3954)\n";
    std::cout << "  F_imp = " << Fimp << " (want ≈ 0.6699)\n";
    std::cout << "  F_e   = " << Fe   << " (want ≈ 1.1541)\n";

    int bad = 0;
    auto check = [&](const char* nm, double got, double want) {
        if (!approx(got, want, 1e-2)) {
            std::cerr << "  [FAIL] " << nm << ": got " << got
                      << ", want ≈ " << want << "\n";
            ++bad;
        }
    };
    check("F_m",   Fm,   0.3954);
    check("F_imp", Fimp, 0.6699);
    check("F_e",   Fe,   1.1541);

    if (bad == 0) std::cout << "  [OK] Sod shock tube\n";
    return bad == 0 ? 0 : 1;
}

// Единообразный поток: wL == wR во всех гранях → поток тривиален.
//   F_m = rho*u, F_imp = rho*u^2 + p, F_e = (rho*E + p)*u
int run_uniform_test(const RiemannSolver* solver) {
    constexpr std::size_t nf = 5;
    std::vector<double> r(nf, 1.0), u(nf, 0.5), p(nf, 2.0);

    W wL{ r.data(), u.data(), p.data(), nf };
    W wR{ r.data(), u.data(), p.data(), nf };
    std::vector<double> Fm(nf), Fimp(nf), Fe(nf);
    F f{ Fm.data(), Fimp.data(), Fe.data(), nf };

    int rc = solver->flux_S0(&wL, &wR, &f);
    if (rc != 0) {
        std::cerr << "  [FAIL] uniform: rc=" << rc << "\n";
        return 1;
    }

    // ideal gas: e = p/((gamma-1)rho) = 2.0/(0.4*1.0) = 5.0
    //            E = e + u^2/2 = 5.0 + 0.125 = 5.125
    // F_m   = 1.0 * 0.5 = 0.5
    // F_imp = 1.0 * 0.25 + 2.0 = 2.25
    // F_e   = (1.0 * 5.125 + 2.0) * 0.5 = 3.5625
    int bad = 0;
    for (std::size_t i = 0; i < nf; ++i) {
        if (!approx(Fm[i],   0.5,    1e-10)) { std::cerr << "  [FAIL] F_m[" << i << "]=" << Fm[i] << "\n"; ++bad; }
        if (!approx(Fimp[i], 2.25,   1e-10)) { std::cerr << "  [FAIL] F_imp[" << i << "]=" << Fimp[i] << "\n"; ++bad; }
        if (!approx(Fe[i],   3.5625, 1e-10)) { std::cerr << "  [FAIL] F_e[" << i << "]=" << Fe[i] << "\n"; ++bad; }
    }
    if (bad == 0) std::cout << "  [OK] uniform state\n";
    return bad == 0 ? 0 : 1;
}

// N=0 граней — должно вернуться -1.
int run_edge_case_empty(const RiemannSolver* solver) {
    W wL{ nullptr, nullptr, nullptr, 0 };
    W wR{ nullptr, nullptr, nullptr, 0 };
    F f{ nullptr, nullptr, nullptr, 0 };
    int rc = solver->flux_S0(&wL, &wR, &f);
    if (rc != -1) {
        std::cerr << "  [FAIL] empty: expected -1, got " << rc << "\n";
        return 1;
    }
    std::cout << "  [OK] empty rejected with -1\n";
    return 0;
}

// N не совпадает — должно вернуться -1.
int run_edge_case_mismatch(const RiemannSolver* solver) {
    double r1 = 1.0, u1 = 0.0, p1 = 1.0;
    W wL{ &r1, &u1, &p1, 1 };
    W wR{ &r1, &u1, &p1, 2 };   // ← разный N
    double Fm[1] = {}, Fimp[1] = {}, Fe[1] = {};
    F f{ Fm, Fimp, Fe, 1 };
    int rc = solver->flux_S0(&wL, &wR, &f);
    if (rc != -1) {
        std::cerr << "  [FAIL] mismatch: expected -1, got " << rc << "\n";
        return 1;
    }
    std::cout << "  [OK] N mismatch rejected with -1\n";
    return 0;
}

} // namespace

int main() {
    try {
        auto create_eos  = ModuleLoader::import<eos_interface::create_f>(
            "ideal_gas.so", "create_eos");
        auto destroy_eos = ModuleLoader::import<eos_interface::delete_f>(
            "ideal_gas.so", "destroy_eos");

        std::vector<double> eos_params = {1.4};
        std::unique_ptr<EOS, eos_interface::delete_f> eos(
            create_eos(eos_params.data(), eos_params.size()), destroy_eos);
        if (!eos) { std::cerr << "create_eos returned nullptr\n"; return 1; }
        std::cout << "Loaded EOS (ideal_gas, gamma=1.4)\n";

        auto create_solver  = ModuleLoader::import<create_solver_f>(
            "riemann_exact.so", "create_riemann_solver");
        auto destroy_solver = ModuleLoader::import<delete_solver_f>(
            "riemann_exact.so", "destroy_riemann_solver");

        std::vector<double> solver_params = {1e-8, 1000.0};
        std::unique_ptr<RiemannSolver, delete_solver_f> solver(
            create_solver(eos.get(), solver_params.data(), solver_params.size()),
            destroy_solver);
        if (!solver) { std::cerr << "create_riemann_solver returned nullptr\n"; return 1; }
        std::cout << "Loaded solver (riemann_exact)\n\n";

        int rc = 0;
        std::cout << "Test: Sod shock tube\n";
        rc |= run_sod_test(solver.get());
        std::cout << "\nTest: uniform state\n";
        rc |= run_uniform_test(solver.get());
        std::cout << "\nTest: empty (N=0)\n";
        rc |= run_edge_case_empty(solver.get());
        std::cout << "\nTest: N mismatch\n";
        rc |= run_edge_case_mismatch(solver.get());

        std::cout << (rc == 0 ? "\nALL TESTS PASSED\n"
                              : "\nSOME TESTS FAILED\n");
        return rc;
    } catch (const std::exception& e) {
        std::cerr << "❌ " << e.what() << "\n";
        return 1;
    }
}