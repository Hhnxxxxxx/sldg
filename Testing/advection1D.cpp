#include "../include/dg/sldg.h"

double character_line(double x, double t) { return -1.0; }
double initValue    (double x)        { return std::sin(x); }
double exactFunc    (double x, double t) { return std::sin(x+t); }

int main(){

    sldg::Solver1D::Params p;
    p.t0            = 0.0;
    p.t_final       = 1.0;
    p.x_left        = 0.0;
    p.x_right       = 1.0;
    p.cfl           = 0.1;
    p.nCell_  = 10;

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
}
