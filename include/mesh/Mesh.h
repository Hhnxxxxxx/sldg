#pragma once
#include <vector>

struct UniformMesh1D {
    int     Ne;
    double  x0;
    double  dx;

    inline double left(int e) const noexcept { return x0 + dx * double(e); }

    inline double right(int e) const noexcept { return x0 + dx * double(e+1); }

    inline double node(int i) const noexcept { return x0 + dx * double(i); }

    inline double h() const noexcept { return dx; }
};