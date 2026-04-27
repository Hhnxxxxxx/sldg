#pragma once
#include "../core/cuda_compat.h"
#include <cassert>

template<int N>
HD inline bool solveLU_N(const double* A, const double* b, double* x,
                        double pivot_eps = 1e-14) {
    double L[N*N], U[N*N], y[N];

    // init
    for (int i = 0; i < N*N; ++i) { L[i] = 0.0; U[i] = 0.0; }

    for (int i = 0; i < N; ++i) {
        for (int k = i; k < N; ++k) {
            double sum = 0.0;
            for (int j = 0; j < i; ++j) sum += L[i*N + j] * U[j*N + k];
            U[i*N + k] = A[i*N + k] - sum;
        }
        if (absd(U[i*N + i]) <= pivot_eps) return false;

        for (int k = i; k < N; ++k) {
            if (k == i) L[i*N + i] = 1.0;
            else {
                double sum = 0.0;
                for (int j = 0; j < i; ++j) sum += L[k*N + j] * U[j*N + i];
                L[k*N + i] = (A[k*N + i] - sum) / U[i*N + i];
            }
        }
    }

    // forward
    for (int i = 0; i < N; ++i) {
        double sum = 0.0;
        for (int j = 0; j < i; ++j) sum += L[i*N + j] * y[j];
        y[i] = b[i] - sum;
    }

    // backward
    for (int i = N - 1; i >= 0; --i) {
        const double piv = U[i*N + i];
        if (absd(piv) <= pivot_eps) return false;
        double sum = 0.0;
        for (int j = i + 1; j < N; ++j) sum += U[i*N + j] * x[j];
        x[i] = (y[i] - sum) / piv;
    }

    return x;
}

HD inline bool solveLU(const double* A, const double* b, double* x,
                       int N, double pivot_eps = 1e-14) {
    switch (N) {
        case 1: return solveLU_N<1>(A, b, x, pivot_eps);
        case 2: return solveLU_N<2>(A, b, x, pivot_eps);
        case 3: return solveLU_N<3>(A, b, x, pivot_eps);
        case 4: return solveLU_N<4>(A, b, x, pivot_eps);
        case 5: return solveLU_N<5>(A, b, x, pivot_eps);
        case 6: return solveLU_N<6>(A, b, x, pivot_eps);
        case 7: return solveLU_N<7>(A, b, x, pivot_eps);
        case 8: return solveLU_N<8>(A, b, x, pivot_eps);
        default:
            assert(false && "solveLU: supported sizes are 1..8");
            return false;
    }
}
