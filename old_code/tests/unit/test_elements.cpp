#include <cassert>
#include <cmath>
#include <vector>
#include "../../include/mesh/Element.h"

static inline bool almost_equal(double a, double b, double eps = 1e-14) {
    return std::abs(a - b) <= eps * (1.0 + std::abs(a) + std::abs(b));
}

int main() {
    // -----------------------------
    // Element: default ctor
    // -----------------------------
    {
        Element e;
        assert(e.index == -1);
        assert(almost_equal(e.left, 0.0));
        assert(almost_equal(e.right, 0.0));
        assert(almost_equal(e.length(), 0.0));

        auto nd = e.nodes();
        assert(almost_equal(nd.left, 0.0));
        assert(almost_equal(nd.right, 0.0));
    }

    // -----------------------------
    // Element: value ctor + nodes/length
    // -----------------------------
    {
        Element e(7, 0.25, 0.5);
        assert(e.index == 7);
        assert(almost_equal(e.left, 0.25));
        assert(almost_equal(e.right, 0.5));
        assert(almost_equal(e.length(), 0.25));

        auto nd = e.nodes();
        assert(almost_equal(nd.left, 0.25));
        assert(almost_equal(nd.right, 0.5));
    }

    // -----------------------------
    // Element: setNodes
    // -----------------------------
    {
        Element e(1, -1.0, 1.0);
        e.setNodes(2.0, 3.5);
        assert(almost_equal(e.left, 2.0));
        assert(almost_equal(e.right, 3.5));
        assert(almost_equal(e.length(), 1.5));
    }

    // -----------------------------
    // Span: operator[]
    // -----------------------------
    {
        std::vector<double> a(5);
        for (int i = 0; i < 5; ++i) a[i] = 10.0 + i;

        Span<double> s;
        s.ptr = a.data();
        s.n = static_cast<int>(a.size());

        assert(almost_equal(s[0], 10.0));
        assert(almost_equal(s[4], 14.0));

        s[2] = 123.0;
        assert(almost_equal(a[2], 123.0));
    }

    // -----------------------------
    // MeshView: get/set node + element
    // -----------------------------
    {
        const int numNodes = 4;
        const int numElements = 3;

        std::vector<double> nodes(numNodes);
        std::vector<Element> elems(numElements);

        MeshView mv;
        mv.nodes.ptr = nodes.data();
        mv.nodes.n   = numNodes;
        mv.elements.ptr = elems.data();
        mv.elements.n   = numElements;
        mv.numNodes = numNodes;
        mv.numElements = numElements;

        // set/get nodes
        mv.setNode(0, 0.0);
        mv.setNode(1, 0.5);
        mv.setNode(2, 1.0);
        mv.setNode(3, 2.0);

        assert(almost_equal(mv.getNode(0), 0.0));
        assert(almost_equal(mv.getNode(3), 2.0));

        // set/get elements
        mv.setElement(0, mv.getNode(0), mv.getNode(1));
        mv.setElement(1, mv.getNode(1), mv.getNode(2));
        mv.setElement(2, mv.getNode(2), mv.getNode(3));

        Element e1 = mv.getElement(1);
        assert(e1.index == 1);
        assert(almost_equal(e1.left, 0.5));
        assert(almost_equal(e1.right, 1.0));
        assert(almost_equal(e1.length(), 0.5));

        // verify backing storage updated
        assert(elems[2].index == 2);
        assert(almost_equal(elems[2].left, 1.0));
        assert(almost_equal(elems[2].right, 2.0));
    }

    return 0;
}
