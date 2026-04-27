#include "../include/SLDG1DSolver.hpp"
// #include <cmath>

double character_line(double x, double t) {
    return 1.0;
}

double initValue(double x) {
    return std::sin(x);
}

double exactFunc(double x, double t) {
    return std::sin(x - t);
}

int main(){

    double t        = 0.0;
    double t_final  = 50.0;
    double xLeft    = 0.0;
    double xRight   = 2*PI;
    // double xRight   = 1.0;
    // double cfl      = 1.0;
    double cfl      = 0.1;
    
    // int num_elements = 2;
    int num_elements = 100;
    int num_dofs = 2;           // k+1 = 2

    SLDG1DSolver solver(
        /*t=*/           t,
        /*t_final=*/     t_final,
        /*xLeft=*/       xLeft,
        /*xRight=*/      xRight,
        /*cfl=*/         cfl,
        /*num_elements=*/num_elements,
        /*num_dofs=*/    num_dofs,
        /*characterFunc=*/character_line,
        /*initFunc=*/     initValue,
        /*exactFunc=*/    exactFunc
    );


    solver.run_mass();
    return 0;
}
