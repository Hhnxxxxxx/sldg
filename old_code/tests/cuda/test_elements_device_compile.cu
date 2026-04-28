// tests/cuda/test_elements_device_compile.cu
#include "include/mesh/Element.h"

__global__ void compile_smoke_kernel(Element* outElem, double* outVal) {
    // Element: constructors + methods
    Element e0;
    Element e1(3, 1.0, 2.5);
    e0.setNodes(-1.0, 4.0);

    auto nd = e1.nodes();
    double len0 = e0.length();
    double len1 = e1.length();

    // Span + MeshView: minimal usage
    double localNodesArr[2] = {nd.left, nd.right};
    Element localElemArr[1] = {e1};

    Span<double> sn;
    sn.ptr = localNodesArr;
    sn.n = 2;

    Span<Element> se;
    se.ptr = localElemArr;
    se.n = 1;

    MeshView mv;
    mv.nodes = sn;
    mv.elements = se;
    mv.numNodes = 2;
    mv.numElements = 1;

    double x0 = mv.getNode(0);
    mv.setNode(1, x0 + 1.0);

    Element ee = mv.getElement(0);
    mv.setElement(0, ee.left, ee.right);

    // write something to avoid unused warnings
    if (threadIdx.x == 0 && blockIdx.x == 0) {
        if (outElem) outElem[0] = mv.getElement(0);
        if (outVal)  outVal[0]  = len0 + len1 + mv.getNode(1);
    }
}

// A host-side function to ensure the kernel symbol is referenced.
void launch_compile_smoke() {
    // We do not actually launch in CI if you want compile-only.
    // But keeping this function is useful for some build systems.
}
