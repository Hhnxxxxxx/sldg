#include "../include/SLDG1DSolver.hpp"

SLDG1DSolver::SLDG1DSolver(
        double t, 
        double tFinal, 
        double xLeft, 
        double xRight, 
        double cfl, 
        int numElements, 
        int numGaussPoints,
        std::function<double(double, double)> characterFunc,
        std::function<double(double)> initFunc,
        std::function<double(double, double)> exactFunc
)
    : t_(t),
      tFinal_(tFinal),
      xLeft_(xLeft),
      xRight_(xRight),
      cfl_(cfl),
      numElements_(numElements),
      numGaussPoints_(numGaussPoints),
      initFunction_(initFunc),
      characterFunc_(characterFunc),
      exactFunc_(exactFunc)
{
}

SLDG1DSolver::~SLDG1DSolver() {
    delete currentMesh_;
    delete upstreamMesh_;
    delete[] searchResult_;

    delete[] elementMass_;
    delete[] rhs_;
    delete[] upstreamCoeff_;
    delete[] currentCoeff_;
    delete[] coeffInterp_;
}

void SLDG1DSolver::initialVariables(){
    // dx_ = (xRight_ - xLeft_) / numElements_;
    
    // currentMesh_ = new Mesh(numElements_ + 1, numElements_);
    // upstreamMesh_ = new Mesh(numElements_ + 1, numElements_);

    searchResult_ = new int[numElements_];

    rhs_ = new double[numElements_*numGaussPoints_];

    elementMass_ = new double[numElements_ * numGaussPoints_];
    coeffInterp_ = new double[numElements_ * numGaussPoints_ * numGaussPoints_];

    upstreamCoeff_ = new double[numElements_ * numGaussPoints_];
    currentCoeff_ = new double[numElements_ * numGaussPoints_];

    numIntrgralGaussPoints_ = numGaussPoints_ + 1;   // Gauss-Legendre    
    // numIntrgralGaussPoints_ = numGaussPoints_ + 1;      // Gauss-lobatto    
}

void SLDG1DSolver::discretize() {

    for (int i = 0; i < numElements_ + 1; ++i) {
        // double pointValue = xLeft_ + (i - 0.5) * dx_;
        double pointValue = xLeft_ + i * dx_;
        currentMesh_->setNode(i, pointValue);
    }

    for (int i = 0; i < numElemewwnts_; ++i) {
        currentMesh_->setElement(i, currentMesh_->getNode(i), currentMesh_->getNode(i+1));
    }
}

// TODO: (k + 1) * numElements_ 只算一遍 k+1
void SLDG1DSolver::constructLHS() {
    const auto& x = quadrature::GaussLegendre(numIntrgralGaussPoints_).points;
    const auto& w = quadrature::GaussLegendre(numIntrgralGaussPoints_).weights;
    
    for (int idxEle = 0; idxEle < numElements_; ++idxEle) {
        double eleLength = currentMesh_->getElement(idxEle).length();
        for (int i = 0; i < numGaussPoints_; ++i) {
                double sum = 0.0;
                for (int k = 0; k < numIntrgralGaussPoints_; ++k){
                    sum += w[k] * legendrePoly(i, x[k]) * legendrePoly(i, x[k]);
                }
                elementMass_[idxEle * numGaussPoints_ + i] = sum * eleLength;
        }
    }
}

void SLDG1DSolver::initialUpstremCoeff(){
    const auto& x = quadrature::GaussLegendre(numGaussPoints_).points;
    const auto& w = quadrature::GaussLegendre(numGaussPoints_).weights;

    for (int idxEle = 0; idxEle < numElements_; ++idxEle){
        double eleLength = currentMesh_->getElement(idxEle).length();
        double xL, xR;
        currentMesh_->getElement(idxEle).getNodes(xL, xR);

        for (int idxDof = 0; idxDof < numGaussPoints_; ++idxDof){
            double tempMass = 0.0;
            double tempRHS = 0.0;
            for (int idxGP = 0; idxGP < numGaussPoints_; ++idxGP){
                double x_phys = xL + (x[idxGP] + 0.5) * eleLength;
                
                tempMass += w[idxGP] * legendrePoly(idxDof, x[idxGP]) * legendrePoly(idxDof, x[idxGP]);
                tempRHS += w[idxGP] * initFunction_(x_phys) * legendrePoly(idxDof, x[idxGP]);    
            }
            
            upstreamCoeff_[idxEle * numGaussPoints_ + idxDof] = tempRHS / tempMass;
        }
    }
}

void SLDG1DSolver::computeDt() {
    dt_ = cfl_ * dx_;
    if (t_ + dt_ > tFinal_) dt_ = tFinal_ - t_;
    t_ += dt_;
}

void SLDG1DSolver::updateUpstreamMesh() {
    // Using the fourth order Runge-Kutta method to get the upstream mesh. 
    int totalNumNode_ = numElements_ + 1;

    // Step 1: trace back all nodes using RK4
    for (int i = 0; i < totalNumNode_; ++i) {
        double x = currentMesh_->getNode(i);
        double x_new = rungeKutta4(x, t_, -dt_, characterFunc_); // back in time
        upstreamMesh_->setNode(i, x_new);
    }

    // Step 2: set elements (same as current mesh)
    for (int i = 0; i < numElements_; ++i) {
        upstreamMesh_->setElement(i, upstreamMesh_->getNode(i), upstreamMesh_->getNode(i+1));
    }
}

void SLDG1DSolver::gridSearch() {

    if (searchResult_ == nullptr) {
        searchResult_ = new int[numElements_];
    }

    for (int i = 0; i < numElements_; ++i) {
        Element upstream_element = upstreamMesh_->getElement(i);
        double xLeft = currentMesh_->getNode(0);
        double x_left, x_right;
        upstream_element.getNodes(x_left, x_right);
        searchResult_[i] = static_cast<int>(std::ceil((x_right - xLeft) / dx_)) - static_cast<int>(std::floor((x_left - xLeft) / dx_));
    }
}

// TODO: Next version，for upstreamMesh_ takes x_left and x_right, then turn back to currentMesh_ with RK
void SLDG1DSolver::interpTestFunc() {
    const auto GaussLegendre = quadrature::GaussLegendre(numGaussPoints_);

    double* interpPolyMatrix = new double[numGaussPoints_ * numGaussPoints_];
    double* interPolyValueEle = new double[numGaussPoints_];
    double* coeffInterpEle = new double[numGaussPoints_];
    // Step 1: For loop in each elements
    for (int idxEle = 0; idxEle < numElements_; ++idxEle) {
        // Step 2: Get the Gauss-lobatto / Gauss-Legendre points
        Element current_element_ = currentMesh_->getElement(idxEle);
        Element upstream_element_ = upstreamMesh_->getElement(idxEle);
        double x_left, x_right;
        double x_up_left, x_up_right;
        current_element_.getNodes(x_left, x_right);
        upstream_element_.getNodes(x_up_left, x_up_right);
        double eleLenegth = current_element_.length();
        double up_eleLength = upstream_element_.length();
        
        int base = idxEle * numGaussPoints_ * numGaussPoints_;
        
        for (int idxDof = 0; idxDof < numGaussPoints_; ++idxDof) {
            for (int j = 0; j < numGaussPoints_; ++j) {
                double x_ref = GaussLegendre.points[j];
                interPolyValueEle[j] = legendrePoly(idxDof, x_ref);
                double x_phys = x_left + (x_ref + 0.5) * eleLenegth;
                double x_up = rungeKutta4(x_phys, t_, -dt_, characterFunc_);
                double x_up_ref = (x_up - (x_up_right + x_up_left) / 2) / up_eleLength;

                for (int i = 0; i < numGaussPoints_; ++i) {
                    interpPolyMatrix[j * numGaussPoints_ + i] = legendrePoly(i, x_up_ref);
                }
            }
            solveLU(interpPolyMatrix, interPolyValueEle, coeffInterpEle, numGaussPoints_);
            for (int k = 0; k < numGaussPoints_; ++k) {
                coeffInterp_[base + idxDof * numGaussPoints_ + k] = coeffInterpEle[k];
            }
        }
    }

    delete[] interpPolyMatrix;
    delete[] interPolyValueEle;
    delete[] coeffInterpEle;
}

const double SLDG1DSolver::getValofTestFunc(int idxEle, int idxDof, double x_ref){
    
    double testFuncVal = 0;
    int base = idxEle * numGaussPoints_ * numGaussPoints_;
    for (int idxCoeff = 0; idxCoeff < numGaussPoints_; ++idxCoeff){
        testFuncVal += coeffInterp_[base + idxDof * numGaussPoints_ + idxCoeff] * legendrePoly(idxCoeff, x_ref);
    }
    return testFuncVal;
}

// TODO: Optimize this function
const double SLDG1DSolver::getValofNumFunc(double x_phy, double xL, double xR) {
    double numFuncVal = 0;
    int idxTemp = static_cast<int>(std::floor( ((xL + xR)/2 - xLeft_) / dx_ ));
    int idxEle = (idxTemp % numElements_ + numElements_) % numElements_;

    currentMesh_->getElement(idxEle).getNodes(xL, xR);
    if (idxTemp < 0) {
        double length = xRight_ - xLeft_;
        xL -= length;
        xR -= length;
    }
    if (idxTemp > numElements_-1) {
        double length = xRight_ - xLeft_;
        xL += length;
        xR += length;
    }
    double xi = (x_phy - (xR + xL) / 2) / (xR - xL);

    for (int idxDof = 0; idxDof < numGaussPoints_; ++idxDof){
        double coeff = upstreamCoeff_[idxEle * numGaussPoints_ + idxDof]; 
        numFuncVal += coeff * legendrePoly(idxDof, xi);
    }
    return numFuncVal;
}

double* SLDG1DSolver::constructSubInterval(int idxEle, double upstreamEle_left, double upstreamEle_right){
    // TODO: Maybe use mesh?
    double* upstream_subintervals = new double[searchResult_[idxEle] + 1];
    
    upstream_subintervals[0] = upstreamEle_left;
    upstream_subintervals[searchResult_[idxEle]] = upstreamEle_right;

    int idxCurrentEle = floor((upstreamEle_left - xLeft_) / dx_);

    for (int idxSubEle = 1; idxSubEle < searchResult_[idxEle]; ++idxSubEle) {
        upstream_subintervals[idxSubEle] = xLeft_ + (idxCurrentEle + idxSubEle) * dx_;
    }
    return upstream_subintervals;
}

void SLDG1DSolver::constructRHS() {
    const auto GaussLegendre = quadrature::GaussLegendre(numIntrgralGaussPoints_);
    std::fill(rhs_, rhs_ + numElements_ * numGaussPoints_, 0.0);

    for (int idxEle = 0; idxEle < numElements_; ++idxEle) {
        double x_left, x_right;
        upstreamMesh_->getElement(idxEle).getNodes(x_left, x_right);

        double* subIntervals = constructSubInterval(idxEle, x_left, x_right);
        int numSubIntervals = searchResult_[idxEle];

        for (int idxDof = 0; idxDof < numGaussPoints_; ++idxDof) {

            for (int idxSubI = 0; idxSubI < numSubIntervals; ++idxSubI){
                double xL = subIntervals[idxSubI], xR = subIntervals[idxSubI + 1], xLength = xR - xL;

                for (int idxQua = 0; idxQua < numIntrgralGaussPoints_; ++ idxQua){
                    double x_ref = GaussLegendre.points[idxQua];
                    double weight = GaussLegendre.weights[idxQua] * xLength;
                    double x_phys = xL + (x_ref + 0.5) * xLength;
                
                    // double u_prev = (t_ == dt_) 
                    //     ? initFunction_(x_phys) 
                    //     : getValofNumFunc(x_phys, xL, xR);
                    double u_prev = getValofNumFunc(x_phys, xL, xR);
                    
                    double x_ref_TestFunc = (x_phys - (x_left + x_right) / 2) / (x_right - x_left);
                    double phi_idxDof = getValofTestFunc(idxEle, idxDof, x_ref_TestFunc);
                    
                    rhs_[idxEle*numGaussPoints_ + idxDof] += weight * u_prev * phi_idxDof;
                }
            }
        }
        delete[] subIntervals;
    }
}

void SLDG1DSolver::getCoefficients() {
    for (int idxEle = 0; idxEle < numElements_; ++idxEle) {
        for (int idxDof = 0; idxDof < numGaussPoints_; ++ idxDof) {
            currentCoeff_[idxEle * numGaussPoints_ + idxDof] = rhs_[idxEle * numGaussPoints_ + idxDof] / elementMass_[idxEle * numGaussPoints_ + idxDof];
        }
    }
}

void SLDG1DSolver::updateCoefficients() {
    for (int idxEle = 0; idxEle < numElements_; ++idxEle) {
        for (int idxDof = 0; idxDof < numGaussPoints_; ++ idxDof) {
            upstreamCoeff_[idxEle * numGaussPoints_ + idxDof] = currentCoeff_[idxEle * numGaussPoints_ + idxDof];
        }
    }
}

//-----------------------------------------------------------------------------
void SLDG1DSolver::computeError(std::function<double(double, double)> u_exact, double &L1, double &L2, double &Linf) const {
    // Preparation
    L1 = 0.0;
    double sumL2sq = 0.0;
    Linf = 0.0;

    // Create a CSV file，write in title
    std::ofstream csv("solution_data.csv");
    csv << "x_phy,uh,ue\n";

    // Get the Gauss points and weights
    const auto GaussLegendre = quadrature::GaussLegendre(numGaussPoints_);
    const double* x_ref  = GaussLegendre.points;   // 在 [-0.5,0.5] 上
    const double* w_ref  = GaussLegendre.weights;  // 对应权重

    // Loop for each element
    for (int idxEle = 0; idxEle < numElements_; ++idxEle) {
        
        // Get the e'th element left and right node.
        double x_left, x_right;
        currentMesh_->getElement(idxEle).getNodes(x_left, x_right);
        double eleLength = currentMesh_->getElement(idxEle).length();

        // Get the Gauss point
        for (int k = 0; k < numGaussPoints_; ++k) {
            // Mapping reference points (x_ref[k] ∈ [-0.5,0.5]) to phyical space
            double x_phy = x_left + (x_ref[k] + 0.5) * eleLength;

            
            // Compute numerical solution u_h(xk)： DG coefficient * legendrePoly
            double uh = 0.0;
            for (int idxDof = 0; idxDof < numGaussPoints_; ++idxDof) {
                // The value of x_ref[k] on legendre polynomial
                double phi_j = legendrePoly(idxDof, x_ref[k]);
                uh += currentCoeff_[idxEle * numGaussPoints_ + idxDof] * phi_j;
            }

            // Exact solution
            double ue = u_exact(x_phy, t_);

            // Write in CSV
            csv << x_phy << "," << uh << "," << ue << "\n";

            double diff = uh - ue;
            double abs_diff = std::fabs(diff);

            // Summation L¹：weight * |error| * element length
            L1 += w_ref[k] * abs_diff * eleLength;
            
            // Summation L²：weight * (error)² * element length
            sumL2sq += w_ref[k] * diff * diff * eleLength;
            // Update L^∞：global maximum
            if (abs_diff > Linf) {
                Linf = abs_diff;
            }
        }
    }
    // Close CSV
    csv.close();

    // Take the square root for L2
    L2 = std::sqrt(sumL2sq);
    
}


double SLDG1DSolver::computeMass() const {
    // Get Gauss-Lobatto point and weight on reference unit.
    const auto quad = quadrature::GaussLegendre(numIntrgralGaussPoints_);
    const double* x_ref = quad.points;
    const double* w_ref = quad.weights;
    double mass = 0.0;

    // Loop all element and get the mass
    for (int e = 0; e < numElements_; ++e) {
        double xL, xR;
        currentMesh_->getElement(e).getNodes(xL, xR);
        double len = currentMesh_->getElement(e).length();

        for (int q = 0; q < numIntrgralGaussPoints_; ++q) {
            // Reconstruct uh(x_phy)
            double uh = 0.0;
            for (int j = 0; j < numGaussPoints_; ++j) {
                uh += currentCoeff_[e * numGaussPoints_ + j]
                      * legendrePoly(j, x_ref[q]);
            }
            // Quadrature
            mass += w_ref[q] * uh * len;
        }
    }
    return mass;
}

//-----------------------------------------------------------------------------------------
void SLDG1DSolver::setDt(double dt){
    dt_ = dt;
}
//-----------------------------------------------------------------------------------------

void SLDG1DSolver::run() {
    double L1 = 0.0, L2 = 0.0, Linf = 0.0;

    initialVariables();
    discretize();
    constructLHS();
    initialUpstremCoeff();
    // computeError(exactFunc_, L1, L2, Linf);

    while (t_ < tFinal_) {
        
        computeDt();            // 更新 dt_，并把 t_ += dt_
        updateUpstreamMesh();   // 用 RK4 得到上游网格 upstreamMesh_
        gridSearch();           // 计算每个上游单元要分成多少子区间
        interpTestFunc();

        constructRHS();         // 得到 RHS 投影
        getCoefficients();      // 由 M 和 RHS 求出 next currentCoeff_
        updateCoefficients();   // upstreamCoeff_ = currentCoeff_
        computeError(exactFunc_, L1, L2, Linf);
        std::cout << "------------t = " << t_ << "---------------" << "\n";
        std::cout << "L1 error: " << L1 << "\n";
        std::cout << "L2 error: " << L2 << "\n";
        std::cout << "L∞ error: " << Linf << "\n";
    }
        // computeError(exactFunc_, L1, L2, Linf);
        // std::cout << "------------t = " << t_ << "---------------" << "\n";
        // std::cout << "L1 error: " << L1 << "\n";
        // std::cout << "L2 error: " << L2 << "\n";
        // std::cout << "L∞ error: " << Linf << "\n";
}

std::tuple<double,double,double> SLDG1DSolver::run_return() {
    double L1 = 0.0, L2 = 0.0, Linf = 0.0;

    initialVariables();
    discretize();
    constructLHS();
    initialUpstremCoeff();

    while (t_ < tFinal_) {
        computeDt();
        updateUpstreamMesh();
        gridSearch();
        interpTestFunc();
        constructRHS();
        getCoefficients();
        updateCoefficients();
    }

    computeError(exactFunc_, L1, L2, Linf);
    return std::make_tuple(L1, L2, Linf);
}

void SLDG1DSolver::run_mass() {
    initialVariables();
    discretize();
    constructLHS();
    initialUpstremCoeff();

    // 打开 CSV，并写表头
    std::ofstream csv("mass_history.csv");
    csv << "time,mass\n";

    // 记录初始质量
    double m0 = computeMass();
    csv << t_ << "," << m0 << "\n";

    // 时间步循环
    while (t_ < tFinal_) {
        computeDt();            // 更新 dt_ 并推进 t_
        updateUpstreamMesh();   // RK4 生成 upstreamMesh_
        gridSearch();
        interpTestFunc();
        constructRHS();
        getCoefficients();
        updateCoefficients();

        // 计算并写入当前质量
        double m = computeMass();
        csv << t_ << "," << m << "\n";
    }

    csv.close();
}

double SLDG1DSolver::run_time() {
    using namespace std::chrono;
    auto t_start = high_resolution_clock::now();

    // 调用已有的 run_return 执行整个流程（包括初始变量、时间步循环、误差计算等）
    (void)run_return();

    auto t_end = high_resolution_clock::now();
    duration<double> elapsed = t_end - t_start;
    return elapsed.count();
}

double* SLDG1DSolver::run2DSplitting(double dt, double* coeff){
    initialVariables();
    discretize();
    constructLHS();
    
    if (coeff != nullptr){
        upstreamCoeff_ = coeff;        
    }else{
        initialUpstremCoeff();
    }
    setDt(dt);
    updateUpstreamMesh();
    gridSearch();
    interpTestFunc();
    constructRHS();
    getCoefficients();
    double L1 = 0.0, L2 = 0.0, Linf = 0.0;
    computeError(exactFunc_, L1, L2, Linf);
    // std::cout << "------------t = " << t_ << "---------------" << "\n";
    // std::cout << "L1 error: " << L1 << "\n";
    // std::cout << "L2 error: " << L2 << "\n";
    // std::cout << "L∞ error: " << Linf << "\n";
    // Get Gauss-Lobatto point and weight on reference unit.
    const auto quad = quadrature::GaussLegendre(numGaussPoints_);
    const double* x_ref = quad.points;
    double* valGaussX_ = new double[numElements_ * numGaussPoints_];

    // Loop all element and get the mass
    for (int e = 0; e < numElements_; ++e) {

        for (int q = 0; q < numGaussPoints_; ++q) {
            // Reconstruct uh(x_phy)
            double uh = 0.0;
            for (int j = 0; j < numGaussPoints_; ++j) {
                uh += currentCoeff_[e * numGaussPoints_ + j]
                      * legendrePoly(j, x_ref[q]);
            }
            // Quadrature
            valGaussX_[e*numGaussPoints_ + q] = uh;
        }
    }
    return valGaussX_;
}