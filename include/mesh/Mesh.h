#pragma once
#include "../math_utils.h"

struct UniformMesh1D {
    int     Ne;
    double  x0;
    double  dx;

    HD inline double left(int e) const noexcept { return x0 + dx * double(e); }

    HD inline double right(int e) const noexcept { return x0 + dx * double(e+1); }

    HD inline double node(int i) const noexcept { return x0 + dx * double(i); }

    HD inline double length() const noexcept { return Ne * dx; }

    std::vector<double> meshNodes;
};

struct sldgMesh : public UniformMesh1D{
    std::vector<double> upStreamMesh;

};