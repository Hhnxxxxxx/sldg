#pragma once
#include "../core/cuda_compat.h"
#include <cassert>

namespace quadrature {

struct QuadData {
    const double* points;
    const double* weights;
    int           size;

    HD inline bool valid() const {
        return points != nullptr && weights != nullptr && size > 0;
    }
};

// =====================
// 1) 编译期模板版本（推荐）
// =====================

template<int N>
struct GaussLegendreTable;

template<>
struct GaussLegendreTable<1> {
    static constexpr int size = 1;
    static constexpr double pts[1] = { 0.0 };
    static constexpr double wts[1] = { 1.0 };
};

template<>
struct GaussLegendreTable<2> {
    static constexpr int size = 2;
    static constexpr double pts[2] = { -0.28867513459481285,  0.28867513459481285 };
    static constexpr double wts[2] = {  0.5,                  0.5 };
};

template<>
struct GaussLegendreTable<3> {
    static constexpr int size = 3;
    static constexpr double pts[3] = { -0.3872983346207417, 0.0, 0.3872983346207417 };
    static constexpr double wts[3] = {  0.2777777777777778, 0.4444444444444444, 0.2777777777777778 };
};

template<>
struct GaussLegendreTable<4> {
    static constexpr int size = 4;
    static constexpr double pts[4] = {
        -0.4305681557970263,
        -0.16999052179242815,
         0.16999052179242815,
         0.4305681557970263
    };
    static constexpr double wts[4] = {
        0.1739274225687269,
        0.32607257743127305,
        0.32607257743127305,
        0.1739274225687269
    };
};

template<>
struct GaussLegendreTable<5> {
    static constexpr int size = 5;
    static constexpr double pts[5] = {
        -0.4530899229693320,
        -0.26923465505284155,
         0.0,
         0.26923465505284155,
         0.4530899229693320
    };
    static constexpr double wts[5] = {
        0.11846344252809455,
        0.23931433524968325,
        0.28444444444444445,
        0.23931433524968325,
        0.11846344252809455
    };
};

template<int N>
HD inline QuadData GaussLegendre() {
    static_assert(N >= 1 && N <= 5, "GaussLegendre<N>: supported orders are 1..5");
    return { GaussLegendreTable<N>::pts, GaussLegendreTable<N>::wts, GaussLegendreTable<N>::size };
}

// ---- Lobatto tables ----

template<int N>
struct GaussLobattoTable;

template<>
struct GaussLobattoTable<1> {
    static constexpr int size = 1;
    static constexpr double pts[1] = { 0.0 };
    static constexpr double wts[1] = { 1.0 };
};

template<>
struct GaussLobattoTable<2> {
    static constexpr int size = 2;
    static constexpr double pts[2] = { -0.5, 0.5 };
    static constexpr double wts[2] = {  0.5, 0.5 };
};

template<>
struct GaussLobattoTable<3> {
    static constexpr int size = 3;
    static constexpr double pts[3] = { -0.5, 0.0, 0.5 };
    static constexpr double wts[3] = { 1.0/6.0, 4.0/6.0, 1.0/6.0 };
};

template<>
struct GaussLobattoTable<4> {
    static constexpr int size = 4;
    static constexpr double pts[4] = {
        -0.5,
        -0.22360679774997897,
         0.22360679774997897,
         0.5
    };
    static constexpr double wts[4] = {
        1.0/12.0,
        5.0/12.0,
        5.0/12.0,
        1.0/12.0
    };
};

template<>
struct GaussLobattoTable<5> {
    static constexpr int size = 5;
    static constexpr double pts[5] = {
        -0.5,
        -0.32732683535398853,
         0.0,
         0.32732683535398853,
         0.5
    };
    static constexpr double wts[5] = {
        0.05,
        0.2722222222222222,
        0.35555555555555557,
        0.2722222222222222,
        0.05
    };
};

template<int N>
HD inline QuadData GaussLobatto() {
    static_assert(N >= 1 && N <= 5, "GaussLobatto<N>: supported orders are 1..5");
    return { GaussLobattoTable<N>::pts, GaussLobattoTable<N>::wts, GaussLobattoTable<N>::size };
}

// =====================
// 2) 运行期版本（兼容你原始接口）
// =====================

HD inline QuadData GaussLegendre(int N) {
    switch (N) {
        case 1: return GaussLegendre<1>();
        case 2: return GaussLegendre<2>();
        case 3: return GaussLegendre<3>();
        case 4: return GaussLegendre<4>();
        case 5: return GaussLegendre<5>();
        default:
            assert(false && "GaussLegendre: supported orders are 1..5");
            return { nullptr, nullptr, 0 };
    }
}

HD inline QuadData GaussLobatto(int N) {
    switch (N) {
        case 1: return GaussLobatto<1>();
        case 2: return GaussLobatto<2>();
        case 3: return GaussLobatto<3>();
        case 4: return GaussLobatto<4>();
        case 5: return GaussLobatto<5>();
        default:
            assert(false && "GaussLobatto: supported orders are 1..5");
            return { nullptr, nullptr, 0 };
    }
}

} // namespace quadrature
