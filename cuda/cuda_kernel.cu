#include "../include/SLDG1DSolver_CUDA.hpp"
// A general CUDA error check macro
#define CUDA_CHECK(call)                                                      \
do {                                                                          \
    cudaError_t err__ = (call);                                               \
    if (err__ != cudaSuccess) {                                               \
        std::cerr << "CUDA error \"" << cudaGetErrorString(err__)             \
                  << "\" at " << __FILE__ << ":" << __LINE__ << std::endl;    \
        std::exit(EXIT_FAILURE);                                              \
    }                                                                         \
} while (0)

namespace {
    constexpr int THREADS_PER_BLOCK = 256;

    inline int divUp(int a, int b) { return (a + b - 1) / b; }
}



//---------------------------------------------
// 1) Two kernels for discretize_gpu()
//---------------------------------------------
__global__ void discretizeNodesKernel(
    d_Mesh* currentMesh,
    double dx,
    double xLeft,
    int numNodes
){
    // if (threadIdx.x==0 && blockIdx.x==0) printf("hello from discretizeNodesKernel kernel\n");
    int idx = blockIdx.x * blockDim.x + threadIdx.x;
    if (idx >= numNodes) return;
    double xCur = xLeft + idx * dx;
    // if (idx < 4) printf("idx=%d xCur=%g\n", idx, xCur);
    currentMesh->setNode(idx, xCur);
}

__global__ void discretizeElemsKernel(
    d_Mesh* currentMesh,
    int numElements
)
{
    // if (threadIdx.x==0 && blockIdx.x==0) printf("hello from discretizeElemsKernel kernel\n");
    int idx = blockIdx.x * blockDim.x + threadIdx.x;
    if(idx >= numElements) return;

    double xL = currentMesh->getNode(idx);
    double xR = currentMesh->getNode(idx + 1);
    // if (idx < 100) printf("xL=%g xR=%g\n", xL, xR);
    currentMesh->setElement(idx, xL, xR);
}
//---------------------------------------------


//---------------------------------------------
// 2) Kernels for constructLHS_gpu()
//---------------------------------------------
__global__ void constructLHSKernel(
    double *d_elementMass_,
    const double* d_refGauss_,
    const double* d_refWeights_,
    double dx_,
    int numElements_,
    int numGaussPoints_,
    int numIntegralGaussPoints_
)
{
    // if (threadIdx.x==0 && blockIdx.x==0) printf("hello from constructLHSKernel kernel\n");
    int idx = blockIdx.x * blockDim.x + threadIdx.x;
    if (idx > numElements_ * numGaussPoints_) return;
    int i = idx % numGaussPoints_;
    double sum = 0.0;
    for (int k = 0; k < numIntegralGaussPoints_; ++k)
    {
        double P = legendrePoly(i, d_refGauss_[k]); // 假设有函数计算勒让德多项式
        // printf("P=%g\n", P);
        sum += d_refWeights_[k] * P * P; // 积分计算
    }
    // printf("i=%d\n", i);
    d_elementMass_[idx] = sum * dx_; // 存储到对应单元的质量矩阵
}
//---------------------------------------------

//---------------------------------------------
// 3) Kernels for initialUpCoeff_gpu()
//---------------------------------------------
template<typename InitFunc>
__global__ void initialUpCoeffKernel(
    const d_Mesh*    currentMesh, 
    double*        coeffUp, 
    const double*  refGauss,
    const double*  refWeights,
    int            numElements,
    int            numGaussPoints,
    InitFunc       initFunction_
)
{
    // if (threadIdx.x==0 && blockIdx.x==0) printf("hello from initialUpCoeffKernel kernel\n");
    int idx = blockIdx.x * blockDim.x + threadIdx.x;
    if (idx > numElements * numGaussPoints) return;
    int e = idx / numGaussPoints;
    int i = idx % numGaussPoints;

    double xL, xR;
    const d_Element& ele = currentMesh->getElement(e);
    ele.getNodes(xL, xR);
    // printf("xL = %g, xR=%g\n", xL, xR);
    double eleLen = xR - xL;

    double mass = 0.0;
    double rhs = 0.0;
    for (int k = 0; k < numGaussPoints; ++k) {
        double xRef = refGauss[k];
        double w    = refWeights[k];
        double P    = legendrePoly(i, xRef);
        mass += w * P * P;
        double xPhys = xL + (xRef + 0.5) * eleLen;
        rhs += w * initFunction_(xPhys) * P;
        // printf("w = %g, initFunction_=%g, P = %g\n", w, initFunction_(xPhys), P);
    }
    // printf("e = %d, i=%d\n", e, i);
    // printf("mass = %g, rhs=%g\n", mass, rhs);
    coeffUp[idx] = rhs/mass;
    // printf("coeffUp = %g\n", coeffUp[idx]);
}
//---------------------------------------------


//---------------------------------------------
// 4) Kernels for updateUpstreamMesh_gpu()
//---------------------------------------------
template<typename CharFunc>
__global__ void updateUpstreamNodesKernel(
    const d_Mesh*   currentMesh,
    d_Mesh*         upstreamMesh,  
    double        t,
    double        dt,
    int           numNodes,
    CharFunc      characterFunc
)
{
    // if (threadIdx.x==0 && blockIdx.x==0) printf("hello from updateUpstreamNodesKernel kernel\n");
    int idx = blockIdx.x * blockDim.x + threadIdx.x;
    if (idx >= numNodes) return;

    double x0 = currentMesh->getNode(idx);

    double x_back = rungeKutta4Device(x0, t, -dt, characterFunc);
    upstreamMesh->setNode(idx, x_back);
    // printf("idx=%d, x_back=%g\n", idx, x_back);
}

__global__ void updateUpstreamElemsKernel(
    d_Mesh* upstreamMesh,
    int   numElements
){
    // if (threadIdx.x==0 && blockIdx.x==0) printf("hello from updateUpstreamNodesKernel kernel\n");
    int idx = blockIdx.x * blockDim.x + threadIdx.x;
    if (idx >= numElements) return;

    double xL = upstreamMesh->getNode(idx);
    double xR = upstreamMesh->getNode(idx + 1);
    upstreamMesh->setElement(idx, xL, xR);
    // printf("idx=%d, xL=%g, xR=%g\n",idx, xL, xR);
}
//---------------------------------------------

//---------------------------------------------
// 5) Kernels for gridSearch_gpu()
//---------------------------------------------
__global__ void gridSearchKernel(
    const d_Mesh* upstreamMesh,
    int*        searchResult,
    double      xLeft0,
    double      dx,
    int         numElements
)
{
    // if (threadIdx.x==0 && blockIdx.x==0) printf("hello from gridSearchKernel kernel\n");
    int idx = blockIdx.x * blockDim.x + threadIdx.x;
    if (idx >= numElements) return;    

    double xL, xR;
    upstreamMesh->getElement(idx).getNodes(xL, xR);
    // printf("xL=%g, xR=%g\n", xL, xR);

    int idxR = static_cast<int>(ceil((xR - xLeft0) / dx));
    int idxL = static_cast<int>(floor((xL - xLeft0) / dx));


    searchResult[idx] = idxR - idxL;
    // printf("idx=%d, idxR=%d, idxL=%d\n", idx, idxR, idxL);
    // printf("idx=%d, idxR-idxL=%d\n", idx, idxR-idxL);
}
//---------------------------------------------

//---------------------------------------------
// 6) Kernels for gridSearch_gpu()
//---------------------------------------------
template<typename CharFunc>
__global__ void interpTestFuncKernel(
    const d_Mesh*     currentMesh,
    const d_Mesh*     upstreamMesh,
    const double*   refPoints,
    const double*   refWeights,
    double          t,
    double          dt,
    double*         coeffInterp,
    int             numElements,
    int             numGaussPoints,
    CharFunc        characterFunc
) {
    // if (threadIdx.x==0 && blockIdx.x==0) printf("hello from interpTestFuncKernel kernel\n");
    int idx = blockIdx.x * blockDim.x + threadIdx.x;
    int total = numElements * numGaussPoints;
    if (idx >= total) return;

    int idxEle = idx / numGaussPoints;
    int idxDof = idx % numGaussPoints;

    double xL, xR, xuL, xuR;
    currentMesh->getElement(idxEle).getNodes(xL, xR);
    upstreamMesh->getElement(idxEle).getNodes(xuL, xuR);
    // printf("idxEle=%d, xuL=%g, xuR=%g\n", idxEle, xuL, xuR);
    double eleLen = xR - xL;
    double upLen = xuR - xuL;
    double midUp = 0.5 * (xuL + xuR);

    extern __shared__ double buf[];
    // 手工划分 shared memory 区间
    double* A = buf;                                       // 大小 numGaussPoints*numGaussPoints
    double* b = A + numGaussPoints*numGaussPoints;         // 大小 numGaussPoints
    double* xSol = b + numGaussPoints;
    

    for (int j = 0; j < numGaussPoints; ++j) {
        double xRef = refPoints[j];
        double phi_j = legendrePoly(idxDof, xRef);
        double xPhy = xL + (xRef + 0.5) * eleLen;
        double xUp = rungeKutta4Device(xPhy, t, -dt, characterFunc);
        double xUpRef = (xUp - midUp) / upLen;
        // printf("idxEle=%d, xUpRef=%g, xUp=%g, midUp=%g, upLen=%g\n",idxEle, xUpRef, xUp, midUp,upLen);

        b[j] = phi_j;
        // printf("idxEle=%d, idxDof=%d, j=%d, phi_j=%g\n", idxEle, idxDof, j, phi_j);
        for (int i = 0; i < numGaussPoints; ++i) {
            A[j * numGaussPoints + i] = legendrePoly(i, xUpRef);
            // printf("idxEle=%d, idxDof=%d, j=%d, i=%d, legendrePoly(i, xUpRef)=%g\n", idxEle, idxDof, j, i, legendrePoly(i, xUpRef));

        }
    }

    solveLU(A, b, xSol, numGaussPoints);

    int base = idxEle * numGaussPoints * numGaussPoints + idxDof * numGaussPoints;
    for (int k = 0; k < numGaussPoints; ++k) {
        coeffInterp[base + k] = xSol[k];
        // printf("idxEle=%d, idxDof=%d, k=%d, xSol[k]=%g\n", idxEle, idxDof, k, xSol[k]);
    }
}
//---------------------------------------------


//---------------------------------------------
// 7) Kernels for constructRHS_gpu()
//---------------------------------------------
__device__ inline double device_getValTest(
    int             idxEle,
    int             idxDof,
    double          xRef,
    const double*   d_coeffInterp,
    int             numGaussPoints
){
    // if (threadIdx.x==0 && blockIdx.x==0) printf("hello from device_getValTest kernel\n");
    double sum = 0.0;

    int base = idxEle * numGaussPoints * numGaussPoints + idxDof * numGaussPoints;

    #pragma unroll
    for (int idxGP = 0; idxGP < numGaussPoints; ++idxGP) {
        double Pj = legendrePoly(idxGP, xRef);
        sum += d_coeffInterp[base + idxGP] * Pj;
        // printf("d_coeffInterp = %g, Pj = %g\n", d_coeffInterp[base + idxGP], Pj);
    }

    return sum;
}

__device__ double device_getValNum(
    double         x_phy,
    int            idxEle,
    const double*  d_upstreamCoeff,
    int            numGaussPoints,
    double         xLeft,
    double         xRight,
    double         dx,
    int            numElements,
    const d_Mesh*     upstreamMesh
) {
    // if (threadIdx.x==0 && blockIdx.x==0) printf("hello from device_getValNum kernel\n");
    // 1) 拿到 upstreamMesh 在 idxEle 处的两个节点
    double xL = upstreamMesh->getNode(idxEle);
    double xR = upstreamMesh->getNode(idxEle + 1);

    // 2) 计算这个子区间中心在全局索引系上的元素号 idxTemp
    double center = 0.5 * (xL + xR);
    int idxTemp = static_cast<int>(floor((center - xLeft) / dx));

    // 3) 周期映射到 [0, numElements-1]
    int e = (idxTemp % numElements + numElements) % numElements;

    // 4) 重新取映射后元素的节点
    xL = upstreamMesh->getNode(e);
    xR = upstreamMesh->getNode(e + 1);
    if (idxTemp < 0) {
        double length = xRight - xLeft;
        xL -= length;
        xR -= length;
    }
    if (idxTemp > numElements-1) {
        double length = xRight - xLeft;
        xL += length;
        xR += length;
    }

    // 5) 把物理坐标 x_phy 映射到参考坐标 ξ ∈ [−1,1]
    double xi = (x_phy - 0.5 * (xL + xR)) / (xR - xL);

    // 6) 用 Legendre 多项式展开，累加所有自由度的贡献
    double sum = 0.0;
    int base = e * numGaussPoints;
    #pragma unroll
    for (int j = 0; j < numGaussPoints; ++j) {
        double Pj = legendrePoly(j, xi);
        sum += d_upstreamCoeff[base + j] * Pj;
        // printf("d_upstreamCoeff = %g, Pj = %g\n", d_upstreamCoeff[base + j], Pj);
    }

    
    return sum;
}


__global__ void constructRHSKernel(
    int              numElements,
    int              numGaussPoints,
    int              numIntegralGaussPoints,
    double           xLeft,
    double           xRight,
    double           dx,
    const int*       d_searchResult,
    const d_Mesh*    upstreamMesh,
    const double*    d_coeffInterp,
    const double*    d_upstreamCoeff,
    const double*    d_quadPoints,
    const double*    d_quadWeights,
    double*          d_rhs
) {
    // if (threadIdx.x==0 && blockIdx.x==0) printf("hello from constructRHSKernel kernel\n");
    int idxEle = blockIdx.x;
    int idxDof = threadIdx.x;
    if (idxEle >= numElements || idxDof >= numGaussPoints) return;

    // 1) 上游网格当前元素两端点
    double xL = upstreamMesh->getNode(idxEle);
    double xR = upstreamMesh->getNode(idxEle+1);

    // TODO: Fix this bug
    int nSub = d_searchResult[idxEle];
    double acc = 0.0;

    // 2) 遍历每个子区间
    for (int s = 0; s < nSub; ++s) {
        double subL   = xLeft + ((idxEle + s) % numElements) * dx;
        double subR   = subL + dx;
        double length = subR - subL;
        printf("idx=%d, s = %d, subR=%g, subL=%g\n",idxEle * numGaussPoints + idxDof, s, subR, subL);

        // 3) 在每个子区间上做 Gauss-Legendre 积分
        for (int q = 0; q < numIntegralGaussPoints; ++q) {
            double xi_q   = d_quadPoints[q];
            double wq     = d_quadWeights[q] * length;
            // printf("idx=%d, s = %d, q = %d, d_quadWeights[q] = %g, length = %g\n", idxEle * numGaussPoints + idxDof, s, q, d_quadWeights[q], length);
            double x_phys = subL + (xi_q + 0.5) * length;

            // 4) 重建 u_prev：这里总是用 device_getValNum，
            //    如果首次时间步需要 initFunc，可在 host 端用不同 kernel
            double u_prev = device_getValNum(
                x_phys, 
                idxEle,
                d_upstreamCoeff, 
                numGaussPoints,
                xLeft, 
                xRight,
                dx, 
                numElements,
                upstreamMesh
            );

            // 5) 计算测试基函数 φ(idxDof, x_ref)
            double x_refT = (x_phys - 0.5 * (xL + xR)) / (xR - xL);
            double phi    = device_getValTest(
                idxEle, 
                idxDof, 
                x_refT,
                d_coeffInterp, 
                numGaussPoints
            );

            acc += wq * u_prev * phi;
            // printf("idx=%d, wq = %g, u_prev = %g, phi = %g\n", idxEle * numGaussPoints + idxDof, wq, u_prev, phi);
        }
    }

    // 6) 写回 RHS 数组
    int outIdx = idxEle * numGaussPoints + idxDof;
    d_rhs[outIdx] = acc;
    // printf("outIdx=%d, acc = %g\n", outIdx, acc);
}
//---------------------------------------------

//---------------------------------------------
// 8) Kernels for getCoefficients_gpu()
//---------------------------------------------
__global__ void getCoefficientsKernel(
    int             totalGaussPoints,
    const double*   d_rhs,
    const double*   d_elementMass,
    double*         d_currentCoeff
) {
    // if (threadIdx.x==0 && blockIdx.x==0) printf("hello from getCoefficientsKernel kernel\n");
    int idx = blockIdx.x * blockDim.x + threadIdx.x;
    if(idx >= totalGaussPoints) return;
    d_currentCoeff[idx] = d_rhs[idx] / d_elementMass[idx];
}
//---------------------------------------------

//---------------------------------------------
// 9) Kernels for updateCoefficients_gpu()
//---------------------------------------------
__global__ void updateCoefficientsKernel(
    int             totalGaussPoints,
    const double*   d_currentCoeff,
    double*         d_upstreamCoeff
) {
    // if (threadIdx.x==0 && blockIdx.x==0) printf("hello from updateCoefficientsKernel kernel\n");
    int idx = blockIdx.x * blockDim.x + threadIdx.x;
    if(idx >= totalGaussPoints) return;
    d_upstreamCoeff[idx] = d_currentCoeff[idx];
}
//---------------------------------------------