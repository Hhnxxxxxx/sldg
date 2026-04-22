
#include "../../include/dg/sldg.h"

namespace sldg {
    Solver1D::Solver1D(const Params& p, const Callbacks& cb):
    p_(p), cb_(cb){
        p_.nDof_ = p.nCell_ + 1;
        p_.num_nodes = p_.nDof_;

        // initial mesh
        UniformMesh1D mesh1d_;
        mesh1d_.Ne = p_.num_nodes;
        mesh1d_.x0 = p_.x_left;
        mesh1d_.dx = (p_.x_right - p_.x_left)/p_.nCell_;

        // variables
        std::vector<double> 
        currentMesh_, 
        upstreamMesh_, 
        rhs_, elementMass_, 
        coeffInterp,
        numIntegralGaussPoints_;

        // Functions
        discretize(p_.nCell_, mesh1d_.dx);
        LHS(p_.nDof_, p_.nCell_, mesh1d_.dx);
    };

    void Solver1D::discretize(int numEle, double dx){
        xL_.resize(numEle);
        xR_.resize(numEle);

        for (int i = 0; i < numEle; ++i) {
            xL_[i] = p_.x_left + i * dx;
            xR_[i] = p_.x_left + (i + 1) * dx;
        }
    }



}
