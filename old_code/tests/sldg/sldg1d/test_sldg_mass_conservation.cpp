#include "../../../../include/dg/sldg.h"
#include <cmath>
#include <iomanip>
#include <iostream>

#ifndef PI
#define PI 3.14159265358979323846
#endif

double character_line(double x, double t) {
    (void)x;
    (void)t;
    return 1.0;
}

double initValue(double x) {
    return std::sin(x);
}

double exactFunc(double x, double t) {
    return std::sin(x - t);
}

int main() {
    const double t        = 0.0;
    const double t_final  = 50.0;
    const double xLeft    = 0.0;
    const double xRight   = 2.0 * PI;
    const double cfl      = 0.1;

    const int num_elements = 100;
    const int num_dofs     = 2;   // k = 1

    sldg::Solver1D::Params p;
    p.t        = t;
    p.t_final  = t_final;
    p.x_left   = xLeft;
    p.x_right  = xRight;
    p.cfl      = cfl;
    p.nCell_   = num_elements;
    p.nDof_    = num_dofs;
    p.periodic = true;

    sldg::Solver1D::Callbacks cb;
    cb.velocity  = character_line;
    cb.initValue = initValue;
    cb.exact     = exactFunc;

    sldg::Solver1D solver(p, cb);

    const double mass0 = solver.computeMass();

    auto result = solver.run_return();

    const double mass1 = solver.computeMass();

    std::cout << std::scientific << std::setprecision(12);

    std::cout << "\nLong-time mass conservation test\n";
    std::cout << "PDE: u_t + u_x = 0\n";
    std::cout << "Initial condition: u(x,0) = sin(x)\n";
    std::cout << "Exact solution: u(x,t) = sin(x-t)\n";
    std::cout << "Domain: [0, 2pi]\n";
    std::cout << "t_final = " << t_final << "\n";
    std::cout << "num_elements = " << num_elements << "\n";
    std::cout << "num_dofs = " << num_dofs << "\n\n";

    std::cout << "Initial mass = " << mass0 << "\n";
    std::cout << "Final mass   = " << mass1 << "\n";
    std::cout << "Mass change  = " << mass1 - mass0 << "\n";
    std::cout << "Mass error   = " << std::abs(mass1 - mass0) << "\n\n";

    std::cout << "L2 error     = " << result.l2_error << "\n";
    std::cout << "Linf error   = " << result.linf_error << "\n";
    std::cout << "Steps        = " << result.steps << "\n";

    return 0;
}