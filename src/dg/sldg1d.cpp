#include "../../include/dg/sldg.h"
#include <algorithm>
#include <cstdint> 

namespace sldg {
    Solver1D::Solver1D(const Params& p, const Callbacks& cb):
    p_(p), cb_(cb){
        p_.nIntQuad_ = p.nDof_ + 1;

        // initial mesh
        sldgMesh mesh1d_;
        mesh1d_.Ne = p_.nCell_ + 1;
        mesh1d_.x0 = p_.x_left;
        mesh1d_.dx = (p_.x_right - p_.x_left)/p_.nCell_;
        for (int idxNode = 0; idxNode <= p_.nCell_; ++idxNode){
            mesh1d_.meshNodes.push_back(idxNode * mesh1d_.dx);
        }

        // Local scratch containers. Persistent state lives on the class.
        std::vector<double> upSubInterval_, valNumFunc_;
        std::vector<int> subTargetCell_;

        std::vector<double> upSubIntervalNew = conSubIntervalPerCell(
            mesh1d_,
            p_,
            subTargetCell_
        );

        std::vector<double> valTestFunc = conValTestFunc(
            p_,
            upSubIntervalNew,
            subTargetCell_,
            cb_
        );

        // Functions
        massMatrix_ = conMassMatrix(
            p_.nDof_, 
            p_.nCell_, 
            mesh1d_.dx
        );
        upStreamCoeff_ = initUpStreamCoeff(
            mesh1d_, 
            p_.nCell_, 
            p_.nDof_, 
            cb_
        );
        p_.t = DT(
            mesh1d_.dx, 
            p_.cfl, 
            p_.t, 
            p_.t_final, 
            p_.dt
        );
        mesh1d_.upStreamMesh = updateUpstreamMesh(
            mesh1d_, 
            p.nCell_, 
            p_.t, 
            p_.dt, 
            cb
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
            p_.nDof_,
            cb_
        );
        upSubInterval_ = conSubInterval(
            mesh1d_.upStreamMesh,
            mesh1d_.meshNodes
        );
        valNumFunc_ = conValNumFunc(
            p_,
            upSubInterval_
        );

        upSubInterval_ = conSubIntervalPerCell(
            mesh1d_,
            p_,
            subTargetCell_
        );


    };

    // Construct the Left hand side matrix    
    // This matrix will constructed as a vector
    std::vector<double> Solver1D::conMassMatrix(
        int32_t numDof, 
        int32_t numEle, 
        double dx
    ){
        auto quad = quadrature::GaussLegendre(numDof + 1);
        massMatrix_.resize(numEle * numDof, 0.0);
        for (int idxDof = 0; idxDof < numDof + 1; ++idxDof){
            for (int idxIntQuad = 0; idxIntQuad < numDof + 1; ++idxIntQuad){
                massMatrix_[idxDof] += quad.weights[idxIntQuad] * legenMassVal(idxDof, dx);
            }
            
        }
        for (int idxEle = 1; idxEle < numEle; ++idxEle){
            std::copy(massMatrix_.begin(), massMatrix_.begin() + numDof, massMatrix_.begin() + idxEle * numDof);
        }
        return massMatrix_;
    }

    // Construct the initial upstream node coefficients.
    // The output will be a vector
    std::vector<double> Solver1D::initUpStreamCoeff(
        sldgMesh currentMesh, 
        int32_t numEle, 
        int32_t numDof, 
        Callbacks cb
    ){
        auto quad = quadrature::GaussLegendre(numDof);
        upStreamCoeff_.resize(numEle * numDof, 0.0);
        for (int idxEle = 0; idxEle < numEle; ++idxEle){
            for (int idxDof = 0; idxDof < numDof; ++idxDof){
                double tempMass = 0.0;
                double tempRHS = 0.0;
                for (int idxGP = 0; idxGP < numDof; ++idxGP){
                    double x_phys = currentMesh.left(idxEle) + (quad.points[idxGP] + 0.5) * currentMesh.dx;
                    tempMass += quad.weights[idxGP] * legenMassVal(idxDof, currentMesh.dx);
                    tempRHS += quad.weights[idxGP] * cb.initValue(x_phys) * legendrePoly(idxDof, quad.points[idxGP]);
                }
                
                upStreamCoeff_[idxEle * numDof + idxDof] = tempRHS / tempMass;
            }
        }
        return upStreamCoeff_;
    }

    // Compute next t;
    // Return the current time t.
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

    // Using the dt to compute the 
    std::vector<double> Solver1D::updateUpstreamMesh(sldgMesh CurrentMesh, int numEle, double t, double dt, Callbacks cb){
        std::vector<double> upstreamMesh(numEle + 1);
        for (int idxNode = 0; idxNode < numEle+1; ++idxNode){
            upstreamMesh[idxNode] = rungeKutta4_host(CurrentMesh.node(idxNode),  t, -dt, cb.velocity);
        }
        return upstreamMesh;
    }

    // For each interval at t^{n+1}, we get the number of sub-interval after tracing by the characteristic line.
    // The output is a vector.
    std::vector<double> Solver1D::gridSearch(
        std::vector<double> UpStreamMesh, 
        double dx, 
        int32_t numEle, 
        double xLeft
    ){
        searchResult_.resize(numEle, 0.0);
        for (int i = 0; i < numEle; ++i){
            searchResult_[i] = static_cast<int>(std::ceil((UpStreamMesh[i+1] - xLeft) / dx)) - static_cast<int>(std::floor((UpStreamMesh[i] - xLeft) / dx));
        }
        
        return searchResult_;
    }

    // Construct the quadrature point within each upstream element.
    // The output is a vector.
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

    // Construct the interpolatation polynomial to approximate a test function at upstream mesh and using LU decomposition to get the coefficients for interpolatation polynomial.
    // The output is a vector.
    std::vector<double> Solver1D::conIntPolyMatrix(
        int numEle, 
        int nDof, 
        Callbacks cb, 
        sldgMesh mesh,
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
                    double xPhy = xLeft + (xLeft + 0.5) * xLength;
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

    // Construct the coefficients for interpolatation polynomial.
    // The output is a vector.
    std::vector<double> Solver1D::conInterpCoeff(
        int numEle,
        int nDof,
        Callbacks cb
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
                    upInterpCoeff_.data() + baseEleVec + baseDofVec,
                    upInterpCoeff_.data() + baseEleVec + baseDofVec,
                    nDof
                );
            }
        }
        return upInterpCoeff_;
    }

    // Construct the subinterval for each upstream element.
    // The output should be a vector.
    std::vector<double> Solver1D::conSubInterval(
        std::vector<double> upStreamMesh,
        std::vector<double> currentMesh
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

    // Construct the numerical u_h at t^n
    // The output should be a vector
    std::vector<double> Solver1D::conValNumFunc(
        Params p,
        std::vector<double> upSubInterval
    ){
        auto quad = quadrature::GaussLegendre(p.nIntQuad_);
        std::vector<double> valNumFunc(p.nIntQuad_ * upSubInterval.size(), 0.0);
        double xLeft = p.x_left;
        double xRight = p.x_right;
        double xLength = (xRight - xLeft)/p.nCell_;

        for (int idxSubI = 0; idxSubI < upSubInterval.size(); ++idxSubI){
            double xSubL = upSubInterval[idxSubI];
            double xSubR = upSubInterval[idxSubI + 1];
            double xSubLength = xSubR - xSubL;
            double y = std::fmod(xSubL - p.x_left, xLength);
            if(y < p.x_left) y += xLength;
            xSubL = y + xLeft;
            xSubR = xSubL + xSubLength;
            int idxTemp = static_cast<int>(std::floor( ((xSubL + xSubR)/2 - xLeft) / xLength ));
            int idxEle = (idxTemp % p.nCell_ + p.nCell_) % p.nCell_;

            for (int idxQua = 0; idxQua < p.nIntQuad_; ++idxQua){
                double xRef = quad.points[idxQua];
                double weight = quad.points[idxQua] * xSubLength;
                double xPhys = xSubL + (xRef + 0.5) * xSubLength;
                double xi = (xPhys - (xSubR + xSubL) / 2) / xSubLength;
                
                for (int idxDof = 0; idxDof < p.nDof_; ++idxDof)
                    valNumFunc[idxSubI * p.nIntQuad_ + idxQua] += upStreamCoeff_[idxEle * p.nDof_ + idxDof] * legendrePoly(idxDof, xi);
            }
        }
        return valNumFunc;
    }


    // Construct the vector storaged the value of interpolate test function.
    // The output should be a vector


    std::vector<double> Solver1D::conSubIntervalPerCell(
        sldgMesh mesh,
        Params p,
        std::vector<int>& subTargetCell
    ){
        std::vector<double> upSubInterval;

        const double dx = mesh.dx;
        const double eps = 1e-14;

        for (int j = 0; j < p.nCell_; ++j) {
            double a = mesh.upStreamMesh[j];
            double b = mesh.upStreamMesh[j + 1];

            if (a > b) std::swap(a, b);

            std::vector<double> cuts;
            cuts.push_back(a);
            cuts.push_back(b);

            for (int k = 0; k <= p.nCell_; ++k) {
                double node = p.x_left + k * dx;
                if (node > a + eps && node < b - eps) {
                    cuts.push_back(node);
                }
            }

            std::sort(cuts.begin(), cuts.end());

            for (int m = 0; m + 1 < static_cast<int>(cuts.size()); ++m) {
                double xL = cuts[m];
                double xR = cuts[m + 1];

                if (std::abs(xR - xL) > eps) {
                    upSubInterval.push_back(xL);
                    upSubInterval.push_back(xR);
                    subTargetCell.push_back(j);
                }
            }
        }

        return upSubInterval;
    }



    std::vector<double> Solver1D::conValTestFunc(
        Params p,
        std::vector<double> upSubInterval,
        std::vector<int> subTargetCell,
        Callbacks cb
    ){
        auto quad = quadrature::GaussLegendre(p.nIntQuad_);

        const int nSub = static_cast<int>(subTargetCell.size());
        const int nDof = p.nDof_;
        const int nQuad = p.nIntQuad_;

        std::vector<double> valTestFunc(nSub * nDof * nQuad, 0.0);

        const double dx = (p.x_right - p.x_left) / p.nCell_;
        const double tOld = p.t - p.dt;

        for (int s = 0; s < nSub; ++s) {
            double xSubL = upSubInterval[2 * s];
            double xSubR = upSubInterval[2 * s + 1];
            double hSub = xSubR - xSubL;

            int j = subTargetCell[s];

            double cellL = p.x_left + j * dx;
            double cellR = cellL + dx;
            double cellCenter = 0.5 * (cellL + cellR);

            for (int q = 0; q < nQuad; ++q) {
                double xRef = quad.points[q];

                // reference interval is [-0.5, 0.5]
                double xOld = xSubL + (xRef + 0.5) * hSub;

                // trace from t^n to t^{n+1}
                double xNew = rungeKutta4_host(
                    xOld,
                    tOld,
                    p.dt,
                    cb.velocity
                );

                // reference coordinate in target cell I_j, also [-0.5, 0.5]
                double xi = (xNew - cellCenter) / dx;

                for (int i = 0; i < nDof; ++i) {
                    valTestFunc[(s * nDof + i) * nQuad + q] =
                        legendrePoly(i, xi);
                }
            }
        }

        return valTestFunc;
    }

    
}