#include "../../../../include/dg/sldg.h"

#include <cmath>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

#ifndef PI
#define PI 3.14159265358979323846
#endif

double character_line(double x, double t) {
    (void)x;
    (void)t;
    return -1.0;
}

double initValue(double x) {
    return std::sin(x);
}

double exactFunc(double x, double t) {
    return std::sin(x + t);
}

int main() {
    const double t       = 0.0;
    const double t_final = 1.0;
    const double xLeft   = 0.0;
    const double xRight  = 2.0 * PI;
    const double cfl     = 0.1;

    const int k        = 3;
    const int num_dofs = k + 1;

    std::vector<int> Ns = {20, 40, 80, 160, 320};

    std::vector<double> E2, Einf;
    std::vector<int> steps;

    E2.reserve(Ns.size());
    Einf.reserve(Ns.size());
    steps.reserve(Ns.size());

    for (int N : Ns) {
        sldg::Solver1D::Params p;
        p.t       = t;
        p.t_final = t_final;
        p.x_left  = xLeft;
        p.x_right = xRight;
        p.cfl     = cfl;
        p.nCell_  = N;
        p.nDof_   = num_dofs;
        p.periodic = true;

        sldg::Solver1D::Callbacks cb;
        cb.velocity  = character_line;
        cb.initValue = initValue;
        cb.exact     = exactFunc;

        sldg::Solver1D solver(p, cb);
        auto result = solver.run_return();

        E2.push_back(result.l2_error);
        Einf.push_back(result.linf_error);
        steps.push_back(result.steps);
    }

    std::cout << "\nSmooth periodic advection convergence test\n";
    std::cout << "PDE: u_t - u_x = 0\n";
    std::cout << "Initial condition: u(x,0) = sin(x)\n";
    std::cout << "Exact solution: u(x,t) = sin(x+t)\n";
    std::cout << "Domain: [0, 2pi]\n";
    std::cout << "Polynomial degree k = " << k << "\n";
    std::cout << "Expected L2 order: about " << k + 1 << "\n\n";

    std::cout
        << std::setw(8)  << "N"
        << std::setw(10) << "steps"
        << std::setw(18) << "L2"
        << std::setw(12) << "p2"
        << std::setw(18) << "Linf"
        << std::setw(12) << "pinf"
        << "\n";

    std::cout << std::string(8 + 10 + 18 + 12 + 18 + 12, '-') << "\n";

    std::cout << std::scientific << std::setprecision(6);

    for (size_t i = 0; i < Ns.size(); ++i) {
        double p2 = 0.0;
        double pInf = 0.0;

        if (i > 0) {
            double rN = static_cast<double>(Ns[i]) / static_cast<double>(Ns[i - 1]);
            p2 = std::log(E2[i - 1] / E2[i]) / std::log(rN);
            pInf = std::log(Einf[i - 1] / Einf[i]) / std::log(rN);
        }

        std::cout
            << std::setw(8)  << Ns[i]
            << std::setw(10) << steps[i]
            << std::setw(18) << E2[i]
            << std::setw(12) << p2
            << std::setw(18) << Einf[i]
            << std::setw(12) << pInf
            << "\n";
    }

    return 0;
}