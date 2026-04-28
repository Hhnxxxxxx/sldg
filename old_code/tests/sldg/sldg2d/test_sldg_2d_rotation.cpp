#include "../../include/SLDG2DSolver.hpp"
#ifndef PI
  #define PI 3.14159265358979323846
#endif
double charX(double x, double y, double t) {
    return -1.0 * y;
}

double charY(double x, double y, double t) {
    return x;
}

double initialEq2D(double x, double y) {
    double result = exp( - (x*x) - (y*y) );
    if (result < 1e-12) result = 0;
    return result;
}

// double exactEq2D(double x, double y, double t){
//     double result = exp( - (x*x) - (y*y) );
//     if (result < 1e-12) result = 0;
//     return result;
// }

double exactEq2D(double x, double y, double t)
{
    double x0 =  std::cos(t) * x - std::sin(t) * y;
    double y0 =  std::sin(t) * x + std::cos(t) * y;
    double res = std::exp(-(x0*x0 + y0*y0));
    return (res < 1e-12) ? 0.0 : res;
}


int main(){
    double t        = 0.0;
    double t_final  = 20*PI;
    double xLeft    = -2*PI;
    double xRight   = 2*PI;
    double yBottom  = -2*PI;
    double yTop     = 2*PI;
    double cfl      = 2.5;
    
    int numEleX     = 20;
    int numEleY     = 20;
    int numGaussianPoints      = 2;           // k+1 = 2

    SLDG2DSolver solver2D(
        /*t=*/           t,
        /*t_final=*/     t_final,
        /*xLeft=*/       xLeft,
        /*xRight=*/      xRight,
        /*yBottom=*/     yBottom,
        /*yTop=*/        yTop,
        /*cfl=*/         cfl,
        /*numEleX=*/     numEleX,
        /*numEleY=*/     numEleY,
        /*num_dofs=*/    numGaussianPoints,
        /*characterFunc=*/initialEq2D,
        /*initFunc=*/     charX,
        /*initFunc=*/     charY,
        /*exactFunc=*/    exactEq2D
    );

    solver2D.runStrangSplitting();


}