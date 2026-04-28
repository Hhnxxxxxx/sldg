#pragma once
#include "../core/cuda_compat.h"

#ifdef __CUDACC__
  #include <cuda_runtime.h>
#endif

// 1) device/host 通用的模板版本（推荐在 CUDA 代码里统一用这个）
template <class Func>
HD inline double rungeKutta4(double x, double t, double dt, const Func& f) {
    const double k1 = f(x, t);
    const double k2 = f(x + 0.5 * dt * k1, t + 0.5 * dt);
    const double k3 = f(x + 0.5 * dt * k2, t + 0.5 * dt);
    const double k4 = f(x + dt * k3,       t + dt);
    return x + dt * (k1 + 2.0*k2 + 2.0*k3 + k4) / 6.0;
}

// 2) host-only 便利封装：允许 std::function（仅 CPU 路径）
#ifndef __CUDA_ARCH__
  #include <functional>
  H inline double rungeKutta4_host(double x, double t, double dt,
                                  const std::function<double(double,double)>& f) {
      const double k1 = f(x, t);
      const double k2 = f(x + 0.5 * dt * k1, t + 0.5 * dt);
      const double k3 = f(x + 0.5 * dt * k2, t + 0.5 * dt);
      const double k4 = f(x + dt * k3,       t + dt);
      return x + dt * (k1 + 2.0*k2 + 2.0*k3 + k4) / 6.0;
  }
#endif
