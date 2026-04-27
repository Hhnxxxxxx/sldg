#include "../../include/SLDG2DSolver.hpp"
#include <iomanip>

#ifndef PI
  #define PI 3.14159265358979323846
#endif

// double charX(double x, double y, double t) {
//     return 1.0;
// }

// double charY(double x, double y, double t) {
//     return 1.0;
// }

// double initialEq2D(double x, double y) {
//     return sin(x + y);
// }

// double exactEq2D(double x, double y, double t){
//     return sin(x + y - 2 * t);
// }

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

double exactEq2D(double x, double y, double t)
{
    double x0 =  std::cos(t) * x - std::sin(t) * y;
    double y0 =  std::sin(t) * x + std::cos(t) * y;
    double res = std::exp(-(x0*x0 + y0*y0));
    return (res < 1e-12) ? 0.0 : res;
}

int main(){
    double t        = 0.0;
    // double t_final  = 1.0;
    double tFinal  =  20*PI;
    double xLeft    = -2*PI;
    double xRight   = 2*PI;
    double yBottom  = -2*PI;
    double yTop     = 2*PI;
    double cfl      = 2.5;
    

    std::vector<int> numDofs = {1,2,3};

    // 要扫的元素数
    std::vector<int> Ns = {10, 20, 40, 80, 160};

    // 存储各范数
    std::ofstream csv("2d_time_history.csv");
    csv << "p,N,time\n";

    // 1) 逐个 N 求误差
    for (int numDof : numDofs) {
        for (int N : Ns) {
            SLDG2DSolver solver2D(
                /*t=*/           t,
                /*t_final=*/     tFinal,
                /*xLeft=*/       xLeft,
                /*xRight=*/      xRight,
                /*yBottom=*/     yBottom,
                /*yTop=*/        yTop,
                /*cfl=*/         cfl,
                /*numEleX=*/     N,
                /*numEleY=*/     N,
                /*num_dofs=*/    numDof,
                /*characterFunc=*/initialEq2D,
                /*initFunc=*/     charX,
                /*initFunc=*/     charY,
                /*exactFunc=*/    exactEq2D
            );
            auto t0 = std::chrono::high_resolution_clock::now();
            (void)solver2D.run_return();
            auto t1 = std::chrono::high_resolution_clock::now();
            double tm = std::chrono::duration<double>(t1 - t0).count();
            csv << numDof << "," << N << "," << tm << "\n";
            std::cout << "P^" << numDof
                      << "  N=" << std::setw(6) << N
                      << "   time=" << std::fixed << std::setprecision(4)
                      << tm << " s\n";

        }
    }

    csv.close();

    return 0;
}
