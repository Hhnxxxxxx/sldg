#pragma once

#ifdef __CUDACC__
  #define HD __host__ __device__
  #define H  __host__
  #define D  __device__
#else
  #define HD
  #define H
  #define D
#endif

// device 端不要用 iostream/throw；这里提供轻量策略
HD inline double absd(double x) { return x < 0 ? -x : x; }
