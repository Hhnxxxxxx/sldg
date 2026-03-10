#include "../../include/SLDG2DSolver.hpp"
#include <iomanip>

#ifndef PI
  #define PI 3.14159265358979323846
#endif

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

// double charX(double x, double y, double t) {
//     return -1.0 * y;
// }

// double charY(double x, double y, double t) {
//     return x;
// }

// double initialEq2D(double x, double y) {
//     double result = exp( - (x*x) - (y*y) );
//     if (result < 1e-12) result = 0;
//     return result;
// }

// double exactEq2D(double x, double y, double t){
//     double result = exp( - (x*x) - (y*y) );
//     if (result < 1e-12) result = 0;
//     return result;
// }

// double exactEq2D(double x, double y, double t){
//     double x_new = x * std::cos(t) + y * std::sin(t);
//     double y_new = -x * std::sin(t) + y * std::cos(t);
//     double result = exp(-(x_new * x_new + y_new * y_new));
//     if (result < 1e-12) result = 0;
//     return result;
// }

int main(){
    double t        = 0.0;
    double t_final  = 2*PI;
    double xLeft    = -2*PI;
    double xRight   = 2*PI;
    double yBottom  = -2*PI;
    double yTop     = 2*PI;
    double cfl      = 0.1;
    
    // int numEleX     = 20;
    // int numEleY     = 20;
    int numGaussPoints      = 2;           // k+1 



    // 要扫的元素数
    std::vector<int> Ns = {20, 40, 80};// , 160, 320};

    // 存储各范数
    std::vector<double> E1, E2, Einf;
    E1.reserve(Ns.size()); E2.reserve(Ns.size()); Einf.reserve(Ns.size());

    // 1) 逐个 N 求误差
    for (int N : Ns) {
        static int count = 0;
        std::cout << "Running case " << (++count) << " / " << Ns.size() 
                  << " (N = " << N << ") ..." << std::endl;
        SLDG2DSolver solver2D(
            /*t=*/           t,
            /*t_final=*/     t_final,
            /*xLeft=*/       xLeft,
            /*xRight=*/      xRight,
            /*yBottom=*/     yBottom,
            /*yTop=*/        yTop,
            /*cfl=*/         cfl,
            /*numEleX=*/     N,
            /*numEleY=*/     N,
            /*num_dofs=*/    numGaussPoints,
            /*characterFunc=*/initialEq2D,
            /*initFunc=*/     charX,
            /*initFunc=*/     charY,
            /*exactFunc=*/    exactEq2D
        );
        auto [L1, L2, Linf] = solver2D.run_return();
        E1.push_back(L1);
        E2.push_back(L2);
        Einf.push_back(Linf);
    }

    // 2) 输出表头
    std::cout 
        << std::setw(6)  << "N"
        << std::setw(18) << "L1"
        << std::setw(10) << "p1"
        << std::setw(18) << "L2"
        << std::setw(10) << "p2"
        << std::setw(18) << "Linf"
        << std::setw(10) << "p∞" << "\n";

    std::cout << std::string(6 + 18 + 10 + 18 + 10 + 18 + 10, '-') << "\n";


    // 3) 输出每行 N, 误差, 收敛阶
    std::cout << std::fixed << std::setprecision(8);

    for (size_t i = 0; i < Ns.size(); ++i) {
        double p1   = NAN, p2   = NAN, pInf = NAN;
        if (i > 0) {
            double rN = double(Ns[i]) / Ns[i-1];
            p1   = std::log(E1[i-1]/E1[i]) / std::log(rN);
            p2   = std::log(E2[i-1]/E2[i]) / std::log(rN);
            pInf = std::log(Einf[i-1]/Einf[i]) / std::log(rN);
        }
        std::cout 
            << std::setw(6)  << Ns[i]     << "  "
            << std::setw(17) << E1[i]     << "  "
            << std::setw(9)  << (i > 0 ? p1 : 0.0) << "  "
            << std::setw(17) << E2[i]     << "  "
            << std::setw(9)  << (i > 0 ? p2 : 0.0) << "  "
            << std::setw(17) << Einf[i]   << "  "
            << std::setw(9)  << (i > 0 ? pInf : 0.0)
            << "\n";
    }


    return 0;
}
