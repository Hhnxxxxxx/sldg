#pragma once
// libraries
#include <vector>
#include <cmath>
#include <cstdint>
#include <string>

#include<algorithm>

// core
#include "core/cuda_compat.h"

// numerics
#include "numerics/legendre.h"
#include "numerics/quadrature.h"
#include "numerics/rk4.h"
#include "numerics/periodic.h"
#include "numerics/lu_small.h"

// mesh
#include "mesh/Mesh.h"