#pragma once
#include "../core/cuda_compat.h"

HD inline void periodicAdjust(double &x_left, double &x_right,
                              double x_min, double x_max) {
    const double L = x_max - x_min;

    while (x_left < x_min || x_right < x_min) {
        x_left  += L;
        x_right += L;
    }
    while (x_left >= x_max || x_right >= x_max) {
        x_left  -= L;
        x_right -= L;
    }
}

HD inline void periodicAdjust(double &x, double x_min, double x_max) {
    const double L = x_max - x_min;
    while (x < x_min)  x += L;
    while (x >= x_max) x -= L;
}
