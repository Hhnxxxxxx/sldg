// === main.cpp ===
#include "../include/SLDG1DSolver.hpp"
#include <iostream>
#include <vector>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <chrono>

#ifndef PI
  #define PI 3.14159265358979323846
#endif

double character_line(double x, double t)    { return 1.0; }
double initValue    (double x)               { return std::sin(x); }
double exactFunc    (double x, double t)     { return std::sin(x - t); }

int main(){
    const double t       = 0.0;
    const double t_final = 50.0;
    const double xLeft   = 0.0;
    const double xRight  = 2*PI;
    const double cfl     = 0.1;

    std::vector<int> poly_degrees = {1, 2, 3};
    std::vector<int> Ns = {64, 128, 256, 512, 1024, 2048, 4096};

    std::ofstream csv("time_history.csv");
    csv << "p,N,time\n";

    for (int p : poly_degrees) {
        for (int N : Ns) {
            SLDG1DSolver solver(
                t, t_final, xLeft, xRight, cfl,
                /*num_elements=*/ N,
                /*num_dofs=*/     p,
                character_line, initValue, exactFunc
            );

            auto t0 = std::chrono::high_resolution_clock::now();
            (void)solver.run_return();
            auto t1 = std::chrono::high_resolution_clock::now();
            double tm = std::chrono::duration<double>(t1 - t0).count();

            csv << p << "," << N << "," << tm << "\n";
            std::cout << "P^" << p
                      << "  N=" << std::setw(6) << N
                      << "   time=" << std::fixed << std::setprecision(4)
                      << tm << " s\n";
        }
    }

    csv.close();
    return 0;
}
