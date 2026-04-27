#pragma once
#include "../math_utils.h"
#include <cstdint>
#include <string>

namespace sldg {
    
    namespace constants {
        HD inline constexpr double pi = 3.141592653589793238462643383279502884;
    }

    class Solver1D {
        public:
            // 1) User-configurable parameters: future extended parallelism/backend without breaking ABI/API
            struct Params {
                double t        = 0.0;
                double dt       = 0.0;
                double t_final  = 0.0;
                double x_left   = 0.0;
                double x_right  = 0.0;
                double cfl      = 0.0;

                int32_t nCell_ = 0;
                int32_t nDof_     = 0;      // Degree of freedom.
                int32_t nIntQuad_ = nDof_ + 1;
                // int32_t numNodes    = 0;

                bool periodic = false;
                
                // Optional:
                int32_t omp_threads = 0;    //  0=use default
                int32_t mpi_processor = 0;  //  0=use default
                std::string backend = "cpu";//  0=use default
            };
        
            // 2) Unified callback interface: velocity field, initial value, exact solution (optional)
            struct Callbacks {
                double (*velocity)(double x, double t) = nullptr; // a(x,t)
                double (*initValue)(double x)                 = nullptr; // u(x,0)
                double (*exact)(double x, double t)    = nullptr; // u_exact(x,t), optional
            };
            
            Solver1D(const Params& p, const Callbacks& cb);

            // Main steps
            std::vector<double> conMassMatrix(
                int32_t numDof, 
                int32_t numEle, 
                double dx
            );
            std::vector<double> initUpStreamCoeff(
                sldgMesh CurrentMesh, 
                int32_t numEle, 
                int32_t numDof, 
                Callbacks cb
            );
            double DT(
                double dx, 
                double cfl, 
                double t0, 
                double t_final, 
                double dt
            );

            std::vector<double> updateUpstreamMesh(
                sldgMesh CurrentMesh, 
                int32_t numEle, 
                double t, 
                double dt, 
                Callbacks cb
            );
            std::vector<double> gridSearch(
                std::vector<double> UpStreamMesh, 
                double dx, 
                int32_t numEle, 
                double xLeft
            );
            std::vector<double> conIntPolyPointValue(
                int numEle,
                int nDof
            );
            std::vector<double> conIntPolyMatrix(
                int numEle, 
                int nDof, 
                Callbacks cb, 
                sldgMesh mesh, 
                double t,
                double dt
            );
            std::vector<double> conInterpCoeff(
                int numEle, 
                int nDof, 
                Callbacks cb
            );
            std::vector<double> conSubInterval(
                std::vector<double> upStreamMesh,
                std::vector<double> currentMesh
            );
            std::vector<double> conValNumFunc(
                Params p,
                std::vector<double> upSubInterval
            );
            std::vector<double> conValTestFunc(
                Params p,
                std::vector<double> upStreamCoeff,
                std::vector<double> coeffInterp_
            );
            std::vector<double> conRHS(
                sldgMesh mesh
            );
            std::vector<double> conSubIntervalPerCell(
                sldgMesh mesh,
                Params p,
                std::vector<int>& subTargetCell
            );

            std::vector<double> conValTestFunc(
                Params p,
                std::vector<double> upSubInterval,
                std::vector<int> subTargetCell,
                Callbacks cb
            );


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
            
            std::vector<double> u_;                     // size = ncell_*ndof_
            std::vector<double> rhs_;                   // size = ncell_*ndof_
            std::vector<double> massMatrix_;            // size = ncell_*ndof_  
            std::vector<double> coeffInterp_;           // size = ncell_*ndof_  
            std::vector<double> searchResult_;          // size = ncell_
            std::vector<double> upStreamCoeff_;         // size = ncell_*ndof_  
            std::vector<double> upIntPolyPointValue_;   // size = ncell_*ndof_*ndof_
            std::vector<double> upIntPolyMatrix_;       // size = ncell_*ndof_*ndof_*ndof_
            std::vector<double> upInterpCoeff_;         // size = ncell_*ndof_*ndof_
    };
}   // namespace sldg1d