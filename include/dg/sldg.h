#pragma once
#include "../math_utils.h"

namespace sldg {
    
    namespace constants {
        // Common mathematical constants used by the solver and tests.
        HD inline constexpr double pi = 3.141592653589793238462643383279502884;
    }

    // One-dimensional semi-Lagrangian DG solver on a uniform mesh.
    class Solver1D {
        public:
            // User-configurable run parameters and backend hints.
            struct Params {
                double t        = 0.0;
                double dt       = 0.0;
                double t_final  = 0.0;
                double x_left   = 0.0;
                double x_right  = 0.0;
                double cfl      = 0.0;

                int32_t nCell_  = 0;
                int32_t nDof_   = 0;      // Number of DG basis functions per cell.
                int32_t nIntQuad_ = nDof_ + 1;

                bool periodic = false;
                
                // Optional backend settings. They are placeholders for future
                // OpenMP, MPI, and accelerator-aware implementations.
                int32_t omp_threads = 0;    // 0 means "use the runtime default".
                int32_t mpi_processor = 0;  // 0 means "use the runtime default".
                std::string backend = "cpu";
            };
        
            // Problem-dependent callbacks: velocity, initial condition, and
            // optional exact solution for post-processing.
            struct Callbacks {
                double (*velocity)(double x, double t) = nullptr;
                double (*initValue)(double x) = nullptr;
                double (*exact)(double x, double t) = nullptr;
            };
            
            Solver1D(const Params& p, const Callbacks& cb);

            // Build the diagonal mass entries for each cell and basis mode.
            std::vector<double> conMassMatrix(
                int32_t numDof, 
                int32_t numEle, 
                double dx
            );

            // Project the initial condition onto the DG basis in every cell.
            std::vector<double> initUpStreamCoeff(
                const sldgMesh& CurrentMesh, 
                int32_t numEle, 
                int32_t numDof, 
                const Callbacks& cb
            );

            // Advance the physical time by one CFL-limited step.
            double DT(
                double dx, 
                double cfl, 
                double t0, 
                double t_final, 
                double dt
            );

            // Trace all mesh nodes backward along characteristics.
            std::vector<double> updateUpstreamMesh(
                const sldgMesh& CurrentMesh, 
                int32_t numEle, 
                double t, 
                double dt, 
                const Callbacks& cb
            );

            // Count how many local sub-intervals each upstream cell spans.
            std::vector<int> gridSearch(
                const std::vector<double>& UpStreamMesh, 
                double dx, 
                int32_t numEle, 
                double xLeft
            );

            // Build the point values of the reference test basis used by the
            // interpolation solve for traced test functions.
            std::vector<double> conIntPolyPointValue(
                int numEle,
                int nDof
            );

            // Assemble the interpolation matrices that map traced test
            // functions back to the reference polynomial basis.
            std::vector<double> conIntPolyMatrix(
                int numEle, 
                int nDof, 
                const Callbacks& cb, 
                const sldgMesh& mesh, 
                double t,
                double dt
            );

            // Solve the small dense interpolation systems cell by cell.
            std::vector<double> conInterpCoeff(
                int numEle, 
                int nDof
            );

            // Merge the background mesh nodes and upstream nodes into a global
            // sorted partition of the physical line.
            std::vector<double> conSubInterval(
                std::vector<double> upStreamMesh,
                const std::vector<double>& currentMesh
            );

            // Evaluate the old numerical solution on every flattened local
            // sub-interval quadrature point. Layout:
            // valNumFunc[gid * nIntQuad + q].
            std::vector<double> conValNumFunc(
                const Params& p,
                const std::vector<double>& upSubInterval
            );

            // Evaluate the traced test functions on every flattened local
            // sub-interval quadrature point. Layout:
            // valTestFunc[(gid * nDof + dof) * nIntQuad + q].
            std::vector<double> conValTestFunc(
                const Params& p,
                const std::vector<double>& upStreamMesh,
                const std::vector<double>& upSubInterval
            );

            // Assemble the DG right-hand side using precomputed global buffers.
            std::vector<double> conRHS(
                const Params& p,
                const std::vector<double>& upSubInterval,
                const std::vector<double>& valNumFunc,
                const std::vector<double>& valTestFunc
            );

            // Recover the current DG coefficients from RHS / mass.
            std::vector<double> getCoeff(
                int32_t numEle,
                int32_t numDof
            );

            // Promote the current coefficients to the next upstream state.
            std::vector<double> updateCoeff(
                int32_t numEle,
                int32_t numDof
            );

            // Compute L1, L2, and Linf errors against the exact solution.
            void computeError(
                double& L1,
                double& L2,
                double& Linf
            ) const;

            // Compute the total mass of the current DG solution.
            double computeMass() const;

            // Execute the full time stepping loop and discard the return value.
            void run();

            // Lightweight result structure returned by run_return().
            struct Result {
                double l2_error = 0.0;
                double linf_error = 0.0;
                int32_t steps = 0;
            };

            // Execute the full solve and return summary diagnostics.
            Result run_return();
        
        private:
            // Build per-cell lookup tables from the global sub-interval
            // partition:
            // - subStart_[cell]  : first node in upSubInterval_ used by cell
            // - subOffset_[cell] : first flattened sub-interval id for cell
            void buildSubIndex(
                const std::vector<double>& upStreamMesh,
                const std::vector<double>& upSubInterval
            );

            Params p_;
            Callbacks cb_;
            
            std::vector<double> u_;                     // Current DG coefficients.
            std::vector<double> rhs_;                   // Current DG right-hand side.
            std::vector<double> massMatrix_;            // Diagonal DG mass entries.
            std::vector<int> searchResult_;             // Number of local sub-intervals per cell.
            std::vector<int> subStart_;                 // Starting node index in upSubInterval_ per cell.
            std::vector<int> subOffset_;                // Flattened sub-interval prefix sums.
            std::vector<double> upSubInterval_;         // Global merged sub-interval nodes.
            std::vector<double> upStreamCoeff_;         // Old-time DG coefficients.
            std::vector<double> upIntPolyPointValue_;   // Reference basis values for interpolation RHS.
            std::vector<double> upIntPolyMatrix_;       // Interpolation matrices for traced test functions.
            std::vector<double> upInterpCoeff_;         // Polynomial coefficients of traced test functions.
    };
}   // namespace sldg
