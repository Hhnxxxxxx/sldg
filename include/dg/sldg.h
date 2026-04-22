#pragma once
#include "../math_utils.h"

namespace sldg {
    
    namespace constants {
        HD inline constexpr double pi = 3.141592653589793238462643383279502884;
    }

    class Solver1D {
        public:
            // 1) User-configurable parameters: future extended parallelism/backend without breaking ABI/API
            struct Params {
                double t0       = 0.0;
                double t_final  = 0.0;
                double x_left   = 0.0;
                double x_right  = 0.0;
                double cfl      = 0.0;

                int32_t nCell_ = 0;
                int32_t nDof_     = 0;
                int32_t nIntQuad_ = nDof_ + 1;
                int32_t num_nodes    = 0;

                bool periodic = false;
                
                // Optional:
                int32_t omp_threads = 0;    //  0=use default
                int32_t mpi_processor = 0;  //  0=use default
                std::string backend = "cpu";//  0=use default
            };
        
            // 2) Unified callback interface: velocity field, initial value, exact solution (optional)
            struct Callbacks {
                double (*velocity)(double x, double t) = nullptr; // a(x,t)
                double (*init)(double)                 = nullptr; // u(x,0)
                double (*exact)(double x, double t)    = nullptr; // u_exact(x,t), optional
            };
            
            Solver1D(const Params& p, const Callbacks& cb);

            // Main steps
            void discretize(int numEle, double dx);
            std::vector<double> LHS(int numDof, int numEle, int dx);
            std::vector<double> initUpStreamCoeff(int numEle, int dx, int numDof);
            double DT(int dx, int cfl, int t0, int t_final);
            UniformMesh1D updateUpstreamMesh(UniformMesh1D CurrentMesh, int numNode);
            std::vector<double> gridSearch(UniformMesh1D UpstreamMesh, UniformMesh1D CurrentMesh);


            // Run code
            void run();

            struct Result {
                double l2_error = 0.0;
                double linf_error = 0.0;
                int32_t steps = 0;
            };
            Result run_return();
        
        private:
            Params p_;
            Callbacks cb_;
            
            int32_t nCell_ = 0;
            int32_t nDof_  = 0;
            int32_t nIntQuad_ = nDof_ + 1;
            double t_ = 0.0, dt_ = 0.0, dx_ = 0.0;

            std::vector<double> xL_;     // Left point for each element
            std::vector<double> xR_;     // Right point for each element
            std::vector<double> u_;      // size = ncell_*ndof_
            std::vector<double> rhs_;    // size = ncell_*ndof_            
    };
}   // namespace sldg1d