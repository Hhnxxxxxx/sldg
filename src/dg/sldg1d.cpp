#include "../../include/dg/sldg.h"

namespace sldg {
    Solver1D::Solver1D(const Params& p, const Callbacks& cb):
    p_(p), cb_(cb){
        p_.nIntQuad_ = p.nDof_ + 1;
    };

    // Build the diagonal mass matrix entries shared by all cells on a uniform mesh.
    std::vector<double> Solver1D::conMassMatrix(
        int32_t numDof, 
        int32_t numEle, 
        double dx
    ){
        auto quad = quadrature::GaussLegendre(numDof + 1);
        massMatrix_.resize(numEle * numDof, 0.0);
        for (int idxDof = 0; idxDof < numDof; ++idxDof){
            for (int idxIntQuad = 0; idxIntQuad < numDof + 1; ++idxIntQuad){
                massMatrix_[idxDof] += quad.weights[idxIntQuad] * legenMassVal(idxDof, dx);
            }
            
        }
        for (int idxEle = 1; idxEle < numEle; ++idxEle){
            std::copy(massMatrix_.begin(), massMatrix_.begin() + numDof, massMatrix_.begin() + idxEle * numDof);
        }
        return massMatrix_;
    }

    // Project the initial condition onto the reference DG basis in each cell.
    std::vector<double> Solver1D::initUpStreamCoeff(
        const sldgMesh& currentMesh, 
        int32_t numEle, 
        int32_t numDof, 
        const Callbacks& cb
    ){
        auto quad = quadrature::GaussLegendre(numDof);
        upStreamCoeff_.resize(numEle * numDof, 0.0);
        for (int idxEle = 0; idxEle < numEle; ++idxEle){
            for (int idxDof = 0; idxDof < numDof; ++idxDof){
                double tempMass = 0.0;
                double tempRHS = 0.0;
                for (int idxGP = 0; idxGP < numDof; ++idxGP){
                    double x_phys = currentMesh.left(idxEle) + (quad.points[idxGP] + 0.5) * currentMesh.dx;
                    tempMass += quad.weights[idxGP]
                              * legenMassVal(idxDof, 1.0);
                    tempRHS += quad.weights[idxGP] * cb.initValue(x_phys) * legendrePoly(idxDof, quad.points[idxGP]);
                }
                
                upStreamCoeff_[idxEle * numDof + idxDof] = tempRHS / tempMass;
            }
        }
        return upStreamCoeff_;
    }

    // Compute the next CFL-limited time level.
    double Solver1D::DT(
        double dx, 
        double cfl, 
        double t, 
        double t_final, 
        double dt
    ){
        dt = cfl * dx;
        if (t + dt > t_final) dt = t_final - t;
        return t += dt;
    }

    // Trace the mesh nodes backward by one time step.
    std::vector<double> Solver1D::updateUpstreamMesh(
        const sldgMesh& CurrentMesh,
        int numEle,
        double t,
        double dt,
        const Callbacks& cb
    ){
        std::vector<double> upstreamMesh(numEle + 1);
        for (int idxNode = 0; idxNode < numEle+1; ++idxNode){
            upstreamMesh[idxNode] = rungeKutta4_host(CurrentMesh.node(idxNode),  t, -dt, cb.velocity);
        }
        return upstreamMesh;
    }

    // Count how many local sub-intervals each upstream cell spans after the
    // traced interval is cut by the background grid.
    std::vector<int> Solver1D::gridSearch(
        const std::vector<double>& UpStreamMesh, 
        double dx, 
        int32_t numEle, 
        double xLeft
    ){
        searchResult_.resize(numEle, 0);
        for (int i = 0; i < numEle; ++i){
            searchResult_[i] = static_cast<int>(std::ceil((UpStreamMesh[i+1] - xLeft) / dx)) - static_cast<int>(std::floor((UpStreamMesh[i] - xLeft) / dx));
        }
        
        return searchResult_;
    }

    // Build two lookup tables for the flattened global sub-interval storage:
    // subStart_ points into the global node list, while subOffset_ points into
    // the flattened per-cell sub-interval buffers.
    void Solver1D::buildSubIndex(
        const std::vector<double>& upStreamMesh,
        const std::vector<double>& upSubInterval
    ) {
        const double eps = 1e-12;
        subStart_.assign(p_.nCell_, 0);
        subOffset_.assign(p_.nCell_ + 1, 0);

        int cursor = 0;
        for (int idxEle = 0; idxEle < p_.nCell_; ++idxEle) {
            while (cursor < static_cast<int>(upSubInterval.size()) &&
                   std::abs(upSubInterval[cursor] - upStreamMesh[idxEle]) > eps) {
                ++cursor;
            }
            subStart_[idxEle] = cursor;
            subOffset_[idxEle + 1] = subOffset_[idxEle] + searchResult_[idxEle];
        }
    }

    // Build the interpolation right-hand side values, i.e. the reference test
    // basis sampled at the interpolation points.
    std::vector<double> Solver1D::conIntPolyPointValue(
        int numEle, 
        int nDof
    ){
        
        upIntPolyPointValue_.resize(numEle * nDof * nDof, 0.0);
        auto quad = quadrature::GaussLegendre(nDof);
        for (int idxEle = 0; idxEle < numEle; ++idxEle){
            int baseEle = idxEle * nDof * nDof;
            for (int idxDof = 0; idxDof < nDof; ++ idxDof){
                int baseDof = idxDof * nDof;
                for (int idxQuaP_j = 0; idxQuaP_j < nDof; ++idxQuaP_j)
                {
                    double xRefP = quad.points[idxQuaP_j];
                    upIntPolyPointValue_[baseEle + baseDof + idxQuaP_j] = legendrePoly(idxDof, xRefP);
                }
            }
        }
        return upIntPolyPointValue_;
    }

    // Assemble the dense interpolation matrices used to represent traced test
    // functions in the reference polynomial basis.
    std::vector<double> Solver1D::conIntPolyMatrix(
        int numEle, 
        int nDof, 
        const Callbacks& cb, 
        const sldgMesh& mesh,
        double t, 
        double dt
    ){
        upIntPolyMatrix_.resize(numEle * nDof * nDof * nDof, 0.0);
        auto quad = quadrature::GaussLegendre(nDof);

        for (int idxEle = 0; idxEle < numEle; ++idxEle){
            double xLeft = mesh.left(idxEle); 
            double xRight = mesh.right(idxEle);
            double xLength = xRight - xLeft;
            double xUpLeft = mesh.upStreamMesh[idxEle];
            double xUpRight = mesh.upStreamMesh[idxEle+1];
            double xUpLength = xUpRight - xUpLeft;

            double base = idxEle * nDof * nDof * nDof;
            for (int idxDof = 0; idxDof < nDof; ++idxDof){            
                for (int idxIntQuaP_j = 0; idxIntQuaP_j < nDof; ++idxIntQuaP_j){
                        
                    double xRef = quad.points[idxIntQuaP_j];
                    double xPhy = xLeft + (xRef + 0.5) * xLength;
                    double xUp = rungeKutta4_host(
                                    xPhy, t, 
                                    -dt, 
                                    cb.velocity);
                    double xUpRef = (xUp - (xUpRight + xUpLeft) / 2) / xUpLength;

                    for (int idxIntQuaP_i = 0; idxIntQuaP_i < nDof; ++idxIntQuaP_i){
                        upIntPolyMatrix_[base + (idxDof * nDof * nDof) + (idxIntQuaP_j * nDof + idxIntQuaP_i)] = legendrePoly(idxIntQuaP_i, xUpRef);
                        }
                }
            }
        }
        return upIntPolyMatrix_;
    }

    // Solve one small interpolation system per cell and per test basis mode.
    std::vector<double> Solver1D::conInterpCoeff(
        int numEle,
        int nDof
    ){
        upInterpCoeff_.resize(numEle * nDof * nDof, 0.0);
        for (int idxEle = 0; idxEle < numEle; ++idxEle){
            int baseEleMat = idxEle * nDof * nDof * nDof;
            int baseEleVec = idxEle * nDof * nDof;
            for (int idxDof = 0; idxDof < nDof; ++idxDof){
                int baseDofMat = idxDof * nDof * nDof;
                int baseDofVec = idxDof * nDof;
                solveLU(
                    upIntPolyMatrix_.data() + baseEleMat + baseDofMat,
                    upIntPolyPointValue_.data() + baseEleVec + baseDofVec,
                    upInterpCoeff_.data() + baseEleVec + baseDofVec,
                    nDof
                );
            }
        }
        return upInterpCoeff_;
    }

    // Merge traced cell boundaries and background mesh nodes into one sorted
    // global partition of the line.
    std::vector<double> Solver1D::conSubInterval(
        std::vector<double> upStreamMesh,
        const std::vector<double>& currentMesh
    ){
        std::sort(upStreamMesh.begin(), upStreamMesh.end());

        std::vector<double> mergedVec;
        mergedVec.reserve(currentMesh.size() + upStreamMesh.size());

        std::merge(
            currentMesh.begin(), currentMesh.end(),
            upStreamMesh.begin(), upStreamMesh.end(),
            std::back_inserter(mergedVec)
        );

        const double eps = 1e-12;
        std::vector<double> upSubInterval;
        upSubInterval.reserve(mergedVec.size());

        for (double x : mergedVec){
            if (upSubInterval.empty() || std::abs(x - upSubInterval.back()) > eps){
                upSubInterval.push_back(x);
            }
        }
        return upSubInterval;
    }

    // Evaluate the old numerical solution at every quadrature point of the
    // flattened local sub-interval list. The output layout is
    // valNumFunc[gid * nIntQuad + q].
    std::vector<double> Solver1D::conValNumFunc(
        const Params& p,
        const std::vector<double>& upSubInterval
    ){
        auto quad = quadrature::GaussLegendre(p.nIntQuad_);

        const int totalSub = subOffset_.empty() ? 0 : subOffset_[p.nCell_];
        if (totalSub <= 0) {
            return {};
        }

        std::vector<double> valNumFunc(totalSub * p.nIntQuad_, 0.0);

        const double domainLeft = p.x_left;
        const double domainRight = p.x_right;
        const double domainLength = domainRight - domainLeft;
        const double cellLength = domainLength / p.nCell_;

        for (int idxEle = 0; idxEle < p.nCell_; ++idxEle) {
            const int numSub = searchResult_[idxEle];
            const int start = subStart_[idxEle];

            for (int idxSubI = 0; idxSubI < numSub; ++idxSubI) {
                const int gid = subOffset_[idxEle] + idxSubI;
                const int nodeId = start + idxSubI;

                const double xSubL = upSubInterval[nodeId];
                const double xSubR = upSubInterval[nodeId + 1];
                const double xSubLength = xSubR - xSubL;
                const double xMid = 0.5 * (xSubL + xSubR);

                int idxTemp = static_cast<int>(std::floor((xMid - domainLeft) / cellLength));
                const int idxOwner = (idxTemp % p.nCell_ + p.nCell_) % p.nCell_;

                double cellL = domainLeft + idxOwner * cellLength;
                double cellR = cellL + cellLength;

                while (xMid < cellL) {
                    cellL -= domainLength;
                    cellR -= domainLength;
                }
                while (xMid >= cellR) {
                    cellL += domainLength;
                    cellR += domainLength;
                }

                for (int idxQua = 0; idxQua < p.nIntQuad_; ++idxQua){
                    const double xRef = quad.points[idxQua];
                    const double xPhys = xSubL + (xRef + 0.5) * xSubLength;
                    const double xi = (xPhys - 0.5 * (cellL + cellR)) / (cellR - cellL);

                    double uh = 0.0;
                    for (int idxDof = 0; idxDof < p.nDof_; ++idxDof){
                        uh += upStreamCoeff_[idxOwner * p.nDof_ + idxDof]
                            * legendrePoly(idxDof, xi);
                    }

                    valNumFunc[gid * p.nIntQuad_ + idxQua] = uh;
                }
            }
        }

        return valNumFunc;
    }


    // Evaluate the traced test functions at every quadrature point of the
    // flattened local sub-interval list. The output layout is
    // valTestFunc[(gid * nDof + dof) * nIntQuad + q].
    std::vector<double> Solver1D::conValTestFunc(
        const Params& p,
        const std::vector<double>& upStreamMesh,
        const std::vector<double>& upSubInterval
    ){
        auto quad = quadrature::GaussLegendre(p.nIntQuad_);
        const int totalSub = subOffset_.empty() ? 0 : subOffset_[p.nCell_];
        if (totalSub <= 0) {
            return {};
        }

        std::vector<double> valTestFunc(totalSub * p.nDof_ * p.nIntQuad_, 0.0);
        for (int idxEle = 0; idxEle < p.nCell_; ++idxEle){
            const int numSub = searchResult_[idxEle];
            const int start = subStart_[idxEle];
            const double xUpLeft = upStreamMesh[idxEle];
            const double xUpRight = upStreamMesh[idxEle + 1];
            const double upLen = xUpRight - xUpLeft;
            const int base = idxEle * p.nDof_ * p.nDof_;

            for (int idxDof = 0; idxDof < p.nDof_; ++idxDof){
                for (int idxSubI = 0; idxSubI < numSub; ++idxSubI){
                    const int gid = subOffset_[idxEle] + idxSubI;
                    const int nodeId = start + idxSubI;
                    const double xSubL = upSubInterval[nodeId];
                    const double xSubR = upSubInterval[nodeId + 1];
                    const double xSubLen = xSubR - xSubL;

                    for (int idxQua = 0; idxQua < p.nIntQuad_; ++idxQua){
                        const double xRef = quad.points[idxQua];
                        const double xPhys = xSubL + (xRef + 0.5) * xSubLen;
                        const double xiUp = (xPhys - (xUpLeft + xUpRight) / 2.0) / upLen;

                        double val = 0.0;
                        for (int k = 0; k < p.nDof_; ++k){
                            const int coeffId = base + idxDof * p.nDof_ + k;
                            val += upInterpCoeff_[coeffId] * legendrePoly(k, xiUp);
                        }

                        const int id = (gid * p.nDof_ + idxDof) * p.nIntQuad_ + idxQua;

                        valTestFunc[id] = val;
                    }
                }
            }
        }

        return valTestFunc;
    }

    // Assemble the right-hand side from the precomputed global solution and
    // traced-test buffers.
    std::vector<double> Solver1D::conRHS(
        const Params& p,
        const std::vector<double>& upSubInterval,
        const std::vector<double>& valNumFunc,
        const std::vector<double>& valTestFunc
    ){
        auto quad = quadrature::GaussLegendre(p.nIntQuad_);

        if (upSubInterval.size() < 2){
            return std::vector<double>(p.nCell_ * p.nDof_, 0.0);
        }

        std::vector<double> rhs(p.nCell_ * p.nDof_, 0.0);

        for (int idxEle = 0; idxEle < p.nCell_; ++idxEle){
            const int numSub = searchResult_[idxEle];
            const int start = subStart_[idxEle];

            for (int idxSubI = 0; idxSubI < numSub; ++idxSubI){
                const int gid = subOffset_[idxEle] + idxSubI;
                const int nodeId = start + idxSubI;
                const double xSubL = upSubInterval[nodeId];
                const double xSubR = upSubInterval[nodeId + 1];
                const double xSubLength = xSubR - xSubL;

                for (int idxDof = 0; idxDof < p.nDof_; ++idxDof){
                    for (int idxQua = 0; idxQua < p.nIntQuad_; ++idxQua){
                        const double weight = quad.weights[idxQua] * xSubLength;
                        const double uh = valNumFunc[gid * p.nIntQuad_ + idxQua];
                        const double phiStar = valTestFunc[(gid * p.nDof_ + idxDof) * p.nIntQuad_ + idxQua];

                        rhs[idxEle * p.nDof_ + idxDof] += weight * uh * phiStar;
                    }
                }
            }
        }
        return rhs;
    }

    // Recover the DG coefficients by dividing the assembled RHS by the
    // diagonal mass entries.
    std::vector<double> Solver1D::getCoeff(
        int32_t numEle,
        int32_t numDof
    ){
        u_.resize(numEle * numDof, 0.0);

        for (int idxEle = 0; idxEle < numEle; ++idxEle){
            for (int idxDof = 0; idxDof < numDof; ++idxDof){
                int id = idxEle * numDof + idxDof;
                u_[id] = rhs_[id] / massMatrix_[id];
            }
        }

        return u_;
    }

    // Promote the newly computed coefficients to the "old solution" state used
    // by the next semi-Lagrangian step.
    std::vector<double> Solver1D::updateCoeff(
        int32_t numEle,
        int32_t numDof
    ){
        (void)numEle;
        (void)numDof;
        upStreamCoeff_ = u_;
        return upStreamCoeff_;
    }

    // Compute L1, L2, and Linf errors by quadrature on the current mesh.
    void Solver1D::computeError(
        double& L1,
        double& L2,
        double& Linf
    ) const {
        L1 = 0.0;
        L2 = 0.0;
        Linf = 0.0;

        if (cb_.exact == nullptr || u_.empty() || p_.nCell_ <= 0 || p_.nDof_ <= 0) {
            return;
        }

        double sumL2sq = 0.0;
        auto quad = quadrature::GaussLegendre(p_.nDof_);
        const double cellLength = (p_.x_right - p_.x_left) / p_.nCell_;

        for (int idxEle = 0; idxEle < p_.nCell_; ++idxEle) {
            const double xLeft = p_.x_left + idxEle * cellLength;

            for (int k = 0; k < p_.nDof_; ++k) {
                const double xRef = quad.points[k];
                const double wRef = quad.weights[k];
                const double xPhys = xLeft + (xRef + 0.5) * cellLength;

                double uh = 0.0;
                for (int idxDof = 0; idxDof < p_.nDof_; ++idxDof) {
                    uh += u_[idxEle * p_.nDof_ + idxDof] * legendrePoly(idxDof, xRef);
                }

                const double ue = cb_.exact(xPhys, p_.t);
                const double diff = uh - ue;
                const double absDiff = std::fabs(diff);

                L1 += wRef * absDiff * cellLength;
                sumL2sq += wRef * diff * diff * cellLength;
                if (absDiff > Linf) {
                    Linf = absDiff;
                }
            }
        }

        L2 = std::sqrt(sumL2sq);
    }

    // Integrate the current DG solution over the full physical domain.
    double Solver1D::computeMass() const {
        if (u_.empty() || p_.nCell_ <= 0 || p_.nIntQuad_ <= 0) {
            return 0.0;
        }

        auto quad = quadrature::GaussLegendre(p_.nIntQuad_);
        const double cellLength = (p_.x_right - p_.x_left) / p_.nCell_;
        double mass = 0.0;

        for (int idxEle = 0; idxEle < p_.nCell_; ++idxEle) {
            for (int q = 0; q < p_.nIntQuad_; ++q) {
                double uh = 0.0;
                for (int j = 0; j < p_.nDof_; ++j) {
                    uh += u_[idxEle * p_.nDof_ + j] * legendrePoly(j, quad.points[q]);
                }
                mass += quad.weights[q] * uh * cellLength;
            }
        }

        return mass;
    }

    // Convenience wrapper for callers that only need side effects.
    void Solver1D::run() {
        (void)run_return();
    }

    // Execute the full semi-Lagrangian DG time-stepping loop and return a
    // compact diagnostic summary.
    Solver1D::Result Solver1D::run_return() {
        Result out{};

        sldgMesh mesh1d_;
        mesh1d_.Ne = p_.nCell_ + 1;
        mesh1d_.x0 = p_.x_left;
        mesh1d_.dx = (p_.x_right - p_.x_left) / p_.nCell_;
        mesh1d_.meshNodes.clear();
        mesh1d_.meshNodes.reserve(p_.nCell_ + 1);
        for (int idxNode = 0; idxNode <= p_.nCell_; ++idxNode) {
            mesh1d_.meshNodes.push_back(mesh1d_.x0 + idxNode * mesh1d_.dx);
        }

        p_.nIntQuad_ = p_.nDof_ + 1;
        massMatrix_ = conMassMatrix(p_.nDof_, p_.nCell_, mesh1d_.dx);
        upStreamCoeff_ = initUpStreamCoeff(mesh1d_, p_.nCell_, p_.nDof_, cb_);

        while (p_.t < p_.t_final) {
            const double tPrev = p_.t;
            const double tNext = DT(mesh1d_.dx, p_.cfl, p_.t, p_.t_final, p_.dt);
            p_.dt = tNext - tPrev;
            p_.t = tNext;

            mesh1d_.upStreamMesh = updateUpstreamMesh(
                mesh1d_,
                p_.nCell_,
                p_.t,
                p_.dt,
                cb_
            );

            searchResult_ = gridSearch(
                mesh1d_.upStreamMesh,
                mesh1d_.dx,
                p_.nCell_,
                mesh1d_.left(0)
            );

            upIntPolyPointValue_ = conIntPolyPointValue(
                p_.nCell_,
                p_.nDof_
            );
            upIntPolyMatrix_ = conIntPolyMatrix(
                p_.nCell_,
                p_.nDof_,
                cb_,
                mesh1d_,
                p_.t,
                p_.dt
            );
            upInterpCoeff_ = conInterpCoeff(
                p_.nCell_,
                p_.nDof_
            );

            upSubInterval_ = conSubInterval(
                mesh1d_.upStreamMesh,
                mesh1d_.meshNodes
            );
            buildSubIndex(
                mesh1d_.upStreamMesh,
                upSubInterval_
            );
            std::vector<double> valNumFunc = conValNumFunc(
                p_,
                upSubInterval_
            );
            std::vector<double> valTestFunc = conValTestFunc(
                p_,
                mesh1d_.upStreamMesh,
                upSubInterval_
            );

            rhs_ = conRHS(
                p_,
                upSubInterval_,
                valNumFunc,
                valTestFunc
            );
            u_ = getCoeff(
                p_.nCell_,
                p_.nDof_
            );
            upStreamCoeff_ = updateCoeff(
                p_.nCell_,
                p_.nDof_
            );
            ++out.steps;
        }

        double L1 = 0.0;
        computeError(L1, out.l2_error, out.linf_error);
        return out;
    }
}
