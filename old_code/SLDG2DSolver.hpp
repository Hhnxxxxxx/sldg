#pragma once
#include "SLDG1DSolver.hpp"
#include <memory>
#include <cstring>

class SLDG2DSolver {
    public:
        SLDG2DSolver(
            double t,
            double tFinal,
            double xLeft, double xRight,
            double yBottom, double yTop,
            double cfl,
            int numEleX, int numEleY,
            int numGaussPoints,
            std::function<double(double, double)> intialEq2D,
            std::function<double(double, double, double)> charX,
            std::function<double(double, double, double)> charY,
            std::function<double(double, double, double)> exactEq2D
        );
        ~SLDG2DSolver();

        // Initialize, construct 2D mesh and allocated 1D solver
        void initialVars_();

        // Create the structure 2D mesh
        void discretize2D_();

        // Compute dt
        void computeDt2D_();

        // Compute in X direction
        void computeX_(double tX_, double dtX_);

        // Compute in Y direction
        void computeY_(double tY_, double dtY_);

        // Re-organize the order of gauss-legendre / gauss-lobatto points value
        void reOrganizeXtoY_();
        void reOrganizeYtoX_();

        // Use the gauss-lobatto points value to construct a linear system to get the DG coefficients
        double* computeCoeff_(double* gaussPoints, Mesh* mesh, int numEle);

        // Running with runStrangSplitting
        void runStrangSplitting();

        // Compute error
        void computeError(std::function<double(double, double, double)>uExact, double &L1, double &L2, double &Linf) const;

        // Return the error as a tuple
        std::tuple<double, double, double> run_return();

        // Return the run time
        double run_time();

    private:
        // --------------------------------------------------
        // Parameters
        double t_, tFinal_;
        double xLeft_, xRight_, yBottom_, yTop_;
        double cfl_, dt_, dx_, dy_;
        int numEleX_, numEleY_, numGaussPoints_;
        bool useInitial_;

        // Functions
        std::function<double(double, double)> initialEq2D_;
        std::function<double(double, double, double)> charX_;
        std::function<double(double, double, double)> charY_;
        std::function<double(double, double, double)> exactEq2D_;

        // Meshes
        Mesh* meshX_;
        Mesh* meshY_;

        // Gauss points for each mesh
        double* gaussPointsX_;
        double* gaussPointsY_;

        // SLDG 1D Solver
        SLDG1DSolver** sldg1DSolver_;

        // Value of gauss points for the computational domain
        double* valueOfGaussPoints_;

        // The coefficients for X and Y
        double* coeffX_;
        double* coeffY_; 
};
