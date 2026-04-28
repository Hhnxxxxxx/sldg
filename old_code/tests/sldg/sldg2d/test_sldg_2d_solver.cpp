#include "../../include/SLDG2DSolver.hpp"

double charX(double x, double y, double t) {
    return 1.0;
}

double charY(double x, double y, double t) {
    return 1.0;
}

double initialEq2D(double x, double y) {
    return sin(x + y);
}

double exactEq2D(double x, double y, double t){
    return sin(x + y - 2 * t);
}

int main(){
    double t        = 0.0;
    double t_final  = 1.0;
    double xLeft    = -PI;
    double xRight   = PI;
    double yBottom  = -PI;
    double yTop     = PI;
    double cfl      = 0.1;
    
    int numEleX     = 160;
    int numEleY     = 160;
    int numGaussPoints      = 2;           // k+1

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
        /*num_dofs=*/    numGaussPoints,
        /*characterFunc=*/initialEq2D,
        /*initFunc=*/     charX,
        /*initFunc=*/     charY,
        /*exactFunc=*/    exactEq2D
    );

    solver2D.runStrangSplitting();
}