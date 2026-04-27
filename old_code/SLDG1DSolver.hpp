#pragma once
#include "Mesh.hpp"
#include "Quadrature.hpp"
#include "HelperFunctions.hpp"
#include <iostream>
#include <functional> // for std::function
#include <vector>
#include <fstream>
#include <cmath>
#include <tuple>      
#include <chrono>
#include <iomanip>  // 确保你引入了这个头文件


#define PI 3.14159265358979323846

class SLDG1DSolver {
public:
    SLDG1DSolver(
        double t,
        double tFinal,
        double xLeft,
        double xRight,
        double cfl,
        int numElements, 
        int numGaussPoints,
        std::function<double(double, double)> characterFunc,
        std::function<double(double)> initFunc,
        std::function<double(double, double)> exactFunc
    );
    ~SLDG1DSolver();

    // Main steps
    void initialVariables();    // Allocated the memory for all global variable
    void constructLHS();        // Construct the LHS
    void discretize();          // Discretization
    void initialUpstremCoeff(); // 
    void computeDt();           // Compute dt
    void updateUpstreamMesh();  // Update the upstream with RK method
    void gridSearch();          // Search the position of grid.
    void interpTestFunc();      // Interpolate the test function for each grid
    void constructRHS();        // Construct the RHS
    void getCoefficients();     // Get the coefficients for each grid. 
    void updateCoefficients();  // Update the coefficients for numerical

    // Set some variables
    void setDt(double dt);

    // ------------------------------------------------------------------------
    const double getValofTestFunc(int idxEle, int idxDof, double x_ref);
    const double getValofNumFunc(double x_phy, double xL, double xR);
    double* constructSubInterval(int idxEle, double upstreamEle_left, double upstreamEle_right);

    // ------------------------------------------------------------------------
    void computeError(std::function<double(double, double)> u_exact, double &L1, double &L2, double &Linf) const;
    double computeMass() const;

    // ------------------------------------------------------------------------
    void run();
    std::tuple<double,double,double> run_return();
    void run_mass();
    double run_time();
    double* run2DSplitting(double dt, double* coeff);

private:
    // The variables are needed to input.
    double t_, tFinal_;        // Time
    double xLeft_, xRight_;     // Space
    double cfl_;                // CFL
    double dt_, dx_;            // Space step, time step
    int numElements_;          // Number of element
    int numGaussPoints_;              // Degree of freedom for DG space (k + 1)
    int numIntrgralGaussPoints_;       // 

    // The variables are needed to construct wthin the class.
    Mesh* currentMesh_;        // t^{n+1} Mesh
    Mesh* upstreamMesh_;       // t^n Mesh
    double* upstreamCoeff_;   // Current mesh numerical solution coefficient
    double* currentCoeff_;    // Upstream mesh numerical solution coefficient
    double* elementMass_;       // Length = numElements_ * numGaussPoints_ * numGaussPoints
    double* coeffDG_;           // Take the DG solution coefficient for all element
    double* coeffInterp_;       // The interpolated poly coefficient for each element
    double* rhs_;               // The value for rhs.

    int* searchResult_;        // Get the element index for each upstream node

    std::function<double(double)> initFunction_;
    std::function<double(double, double)> characterFunc_;
    std::function<double(double, double)> exactFunc_;
};