#include "../include/dg/sldg.h"
#include <cmath>
#include <iostream>

double character_line(double x, double t) { return -1.0; }
double initValue    (double x)        { return std::sin(x); }
double exactFunc    (double x, double t) { return std::sin(x+t); }

int main(){
    constexpr double twoPi = 2.0 * sldg::constants::pi;

    sldg::Solver1D::Params p;
    p.t            = 0.0;
    p.t_final       = 1.0;
    p.x_left        = 0.0;
    p.x_right       = twoPi;
    p.cfl           = 0.1;
    p.nCell_        = 80;
    p.nDof_         = 3;

    p.periodic = true;

    p.omp_threads = 0;
    p.mpi_processor = 0;
    p.backend = "cpu";
    // p.backend = "gpu";

    sldg::Solver1D::Callbacks cb{
        character_line,
        initValue,
        exactFunc
    };

    sldg::Solver1D solver(p, cb);
    const auto result = solver.run_return();

    std::cout << "Solver finished\n";
    std::cout << "L2 error   : " << result.l2_error << "\n";
    std::cout << "Linf error : " << result.linf_error << "\n";
    std::cout << "Steps      : " << result.steps << "\n";

    return 0;
}
