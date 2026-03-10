#pragma once
#include "core/cuda_compat.h"
#include "numerics/rk4.h"
#include "numerics/quadrature.h"
#include "numerics/legendre.h"
#include "numerics/periodic.h"
#include "numerics/lu_small.h"

#include <cmath>

namespace sldg {
    
    namespace constants {
        inline constexpr double pi = 3.141592653589793238462643383279502884;
    }

    class Solver1D {
        public:
            // 1) 用户可配置参数：未来扩展并行/后端不破坏 ABI/API
            struct Params {
                double t0       = 0.0;
                double t_final  = 0.0;
                double x_left   = 0.0;
                double x_right  = 0.0;
                double cfl      = 0.0;

                int32_t num_elements = 0;
                int32_t num_dofs     = 0;

                bool periodic = false;
                
                // Optional:
                int32_t omp_threads = 0; // 0=use default
                // std::string backend = "cpu";
            };
        
            // 2) 统一回调接口：速度场、初值、精确解（可选）
            struct Callbacks {
                double (*velocity)(double x, double t) = nullptr; // a(x,t)
                double (*init)(double)                 = nullptr; // u(x,0)
                double (*exact)(double x, double t)    = nullptr; // u_exact(x,t), optional
            };
            
            Solver1D(const Params& p, const Callbacks& cb);
            // Main steps
            std::vector<double> initCoeff(int k, int numEle, int dx);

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
            
            int32_t ncell_ = 0;
            int32_t ndof_  = 0;
            int32_t nIntQuad_ = 0;   // = ndof_ + 1 (你旧版 numIntrgralGaussPoints_)
            double t_ = 0.0, dt_ = 0.0, dx_ = 0.0;

            std::vector<double> xL_;     // 每个元素左端点
            std::vector<double> xR_;     // 每个元素右端点
            std::vector<double> u_;      // size = ncell_*ndof_
            std::vector<double> rhs_;    // size = ncell_*ndof_            
    };
}   // namespace sldg1d