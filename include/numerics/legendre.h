#pragma once
#include "../core/cuda_compat.h"
#include <cassert>

// reference interval = [-0.5, 0.5]
inline double legendrePoly(int k, double x) {
    switch (k) {
        case 0: return 1.0;
        case 1: return 2.0 * x;
        case 2: return (x * x - 1.0 / 12.0) * 6.0;
        case 3: return (x * x * x - (3.0 / 20.0) * x) * 20.0;
        case 4: return ((x * x - 3.0 / 14.0) * x * x + 3.0 / 560.0) * 70.0;
        case 5: return (x * x * x * x * x
                      - (5.0 / 18.0) * x * x * x
                      + (5.0 / 336.0) * x) * 252.0;
        case 6: return (x * x * x * x * x * x
                      - (15.0 / 44.0) * x * x * x * x
                      + (5.0 / 176.0) * x * x
                      - 5.0 / 14784.0) * 924.0;
        case 7: return (x * x * x * x * x * x * x
                      - (21.0 / 52.0) * x * x * x * x * x
                      + (105.0 / 2288.0) * x * x * x
                      - (35.0 / 27456.0) * x) * 3432.0;
        case 8: return 12870.0 * x * x * x * x * x * x * x * x
                     - 6006.0 * x * x * x * x * x * x
                     + 3465.0 / 4.0 * x * x * x * x
                     - 315.0 / 8.0 * x * x
                     + 35.0 / 128.0;
        default:
            assert(false && "legendrePoly: unsupported degree k");
            return 0.0;
    }
}
// TODO: function: interval = [-1, 1]
inline double legenMassVal(int n, double h) {
    return h/(2*n+1);
}