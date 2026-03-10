#ifdef __CUDACC__
#include <cuda_runtime.h>
#include "core/cuda_compat.h"
#include "mesh/Mesh.h"

// struct DeviceMeshBuffer {
//     double*  d_nodes{nullptr};
//     Element* d_elements{nullptr};
//     int numNodes{0};
//     int numElements{0};

//     DeviceMeshBuffer(const Mesh& h)
//         : numNodes(h.numNodes), numElements(h.numElements) {

//         cudaMalloc(&d_nodes,    sizeof(double)  * numNodes);
//         cudaMalloc(&d_elements, sizeof(Element) * numElements);

//         cudaMemcpy(d_nodes, h.nodes.data(),
//                    sizeof(double) * numNodes, cudaMemcpyHostToDevice);
//         cudaMemcpy(d_elements, h.elements.data(),
//                    sizeof(Element) * numElements, cudaMemcpyHostToDevice);
//     }

//     ~DeviceMeshBuffer() {
//         cudaFree(d_nodes);
//         cudaFree(d_elements);
//     }

//     MeshView view() const noexcept {
//         return MeshView{d_nodes, d_elements, numNodes, numElements};
//     }
// };
#endif