#include "dg/sldg/sldg1d.h"
#include <cmath>

static double velocity(double x, double t) {
    (void)x; (void)t;
    return -3.0;
}

static double init_u(double x) {
    return std::sin(x);
}

static double exact_u(double x, double t) {
    return std::sin(x + 3.0 * t);
}

int main() {
    using namespace sldg;
}