#include "../include/SLDG1DSolver.hpp"
#include <iomanip>

#ifndef PI
  #define PI 3.14159265358979323846
#endif

double character_line(double x, double t) { return -1.0; }
double initValue    (double x)        { return std::sin(x); }
double exactFunc    (double x, double t) { return std::sin(x+t); }
// double character_line(double x, double t) { return sin(x); }
// double initValue(double x) { return 1.0; }
// double exactFunc(double x, double t) {
//     if (std::abs(x) < 1e-10)  // 防止除0
//         return 1;

//     double numerator = std::sin(2 * std::atan(std::exp(-t) * std::tan(x / 2.0)));
//     double denominator = std::sin(x);
//     return numerator / denominator;
// }

int main(){
    const double t        = 0.0;
    const double t_final  = 1.0;
    const double xLeft    = 0.0;
    const double xRight   = 2*PI;
    const double cfl      = 0.1;
    const int    k        = 3;       // 多项式阶数 k = num_dofs-1
    const int    num_dofs = k+1;

    // number of grid
    std::vector<int> Ns = {20, 40, 80, 160, 320};

    // store each L^p norm
    std::vector<double> E1, E2, Einf;
    E1.reserve(Ns.size()); E2.reserve(Ns.size()); Einf.reserve(Ns.size());

    // 1) 逐个 N 求误差
    for (int N : Ns) {
        SLDG1DSolver solver(
            /*t=*/           t,
            /*t_final=*/     t_final,
            /*xLeft=*/       xLeft,
            /*xRight=*/      xRight,
            /*cfl=*/         cfl,
            /*num_elements=*/N,
            /*num_dofs=*/    num_dofs,
            /*characterFunc=*/character_line,
            /*initFunc=*/      initValue,
            /*exactFunc=*/     exactFunc
        );
        auto [L1, L2, Linf] = solver.run_return();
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
