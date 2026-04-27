#include "../include/SLDG2DSolver.hpp"

SLDG2DSolver::SLDG2DSolver(
    double t,
    double tFinal,
    double xLeft, double xRight,
    double yBottom, double yTop,
    double cfl,
    int numEleX, int numEleY,
    int numGaussPoints,
    std::function<double(double, double)> intialEq2D,
    std::function<double(double, double, double)> charX,
    std::function<double(double, double, double)> charY,
    std::function<double(double, double, double)> exactEq2D
)
    : t_(t),
      tFinal_(tFinal),
      xLeft_(xLeft), xRight_(xRight),
      yBottom_(yBottom), yTop_(yTop),
      cfl_(cfl),
      numEleX_(numEleX), numEleY_(numEleY),
      numGaussPoints_(numGaussPoints),
      initialEq2D_(intialEq2D),
      charX_(charX), charY_(charY),
      exactEq2D_(exactEq2D),
      coeffX_(nullptr), coeffY_(nullptr)
{
}

SLDG2DSolver::~SLDG2DSolver() {
    delete meshX_;
    delete meshY_;
    delete[] gaussPointsX_;
    delete[] gaussPointsY_;
    delete[] valueOfGaussPoints_;
    delete[] coeffX_;
    delete[] coeffY_;
}

void SLDG2DSolver::initialVars_(){
    dx_ = (xRight_ - xLeft_) / numEleX_;
    dy_ = (yTop_ - yBottom_) / numEleY_;

    meshX_ = new Mesh(numEleX_ + 1, numEleX_);
    meshY_ = new Mesh(numEleY_ + 1, numEleY_);

    gaussPointsX_ = new double[numGaussPoints_ * numEleX_];
    gaussPointsY_ = new double[numGaussPoints_ * numEleY_];

    size_t total = size_t(numEleY_) // Explicit transfer numEleY_ to size_t
                * numGaussPoints_ 
                * numEleX_ 
                * numGaussPoints_;

    valueOfGaussPoints_ = new double[total];

    useInitial_ = true;

    sldg1DSolver_ = new SLDG1DSolver*[numEleY_ * numGaussPoints_];
}

//------------------------------------------------------------------------
void SLDG2DSolver::discretize2D_(){
    
    for (int i = 0; i < numEleX_ + 1; ++i){
        double pointValue = xLeft_ + i * dx_;
        meshX_->setNode(i, pointValue);
    }
    for (int i = 0; i < numEleX_; ++i) {
        meshX_->setElement(i, meshX_->getNode(i), meshX_->getNode(i+1));
    }

    for (int i = 0; i < numEleY_ + 1; ++i){
        double pointValue = yBottom_ + i * dy_;
        meshY_->setNode(i, pointValue);
    }
    for (int i = 0; i < numEleY_; ++i) {
        meshY_->setElement(i, meshY_->getNode(i), meshY_->getNode(i+1));
    }

    const auto GaussLegendre = quadrature::GaussLegendre(numGaussPoints_);

    for (int idxEle = 0; idxEle < numEleX_; ++idxEle){
        double eleLeft = meshX_->getNode(idxEle);
        double eleRight = meshX_->getNode(idxEle + 1);
        for (int idxDof = 0; idxDof < numGaussPoints_; ++idxDof){
            double xRef = GaussLegendre.points[idxDof];
            double xPhy = eleLeft + (xRef + 0.5) * dx_;
            gaussPointsX_[idxEle * numGaussPoints_ + idxDof] = xPhy;
        }
    }

    for (int idxEle = 0; idxEle < numEleY_; ++idxEle){
        double eleLeft = meshY_->getNode(idxEle);
        double eleRight = meshY_->getNode(idxEle + 1);
        for (int idxDof = 0; idxDof < numGaussPoints_; ++idxDof){
            double yRef = GaussLegendre.points[idxDof];
            double yPhy = eleLeft + (yRef + 0.5) * dy_;
            gaussPointsY_[idxEle * numGaussPoints_ + idxDof] = yPhy;
        }
    }
}

void SLDG2DSolver::computeDt2D_(){
    dt_ = cfl_ / (1/dx_ + 1/dy_);
    if (t_ + dt_ > tFinal_) dt_ = tFinal_ - t_;
}

void SLDG2DSolver::computeX_(double tX_, double dtX_){
    
    // for each y-slice allocate new pointers
    const size_t NX = size_t(numEleX_) * numGaussPoints_;

    for (int idxGaussY = 0; idxGaussY < numEleY_ * numGaussPoints_; ++idxGaussY){
        
        if (useInitial_ == false){
            double* slice = valueOfGaussPoints_ + idxGaussY * NX;
            coeffX_ = computeCoeff_(slice, meshX_, numEleX_);
        }

        double y_k = gaussPointsY_[idxGaussY];

        // dynamic create a 1D solver
        sldg1DSolver_[idxGaussY] = new SLDG1DSolver(
            tX_, tFinal_,
            xLeft_, xRight_,
            cfl_,
            numEleX_,
            numGaussPoints_,
            [this, y_k](double x, double t){return charX_(x, y_k, t); },
            [this, y_k](double x){return initialEq2D_(x, y_k); },
            [this, y_k](double x, double t){return exactEq2D_(x, y_k, t); }
        );

        double* valGaussX_ = sldg1DSolver_[idxGaussY]->run2DSplitting(dtX_, coeffX_);

        std::memcpy(valueOfGaussPoints_ + idxGaussY * (numEleX_ * numGaussPoints_),
                    valGaussX_,
                    (numEleX_ * numGaussPoints_) * sizeof(double));
        
        delete[] valGaussX_;
    }
    useInitial_ = false;
}

void SLDG2DSolver::computeY_(double tY_, double dtY_){
    
    // for each y-slice allocate new pointers
    const size_t NY = size_t(numEleY_) * numGaussPoints_;

    for (int idxGaussX = 0; idxGaussX < numEleX_ * numGaussPoints_; ++idxGaussX){
        double* slice = valueOfGaussPoints_ + idxGaussX * NY;
        coeffY_ = computeCoeff_(slice, meshY_, numEleY_);

        double x_k = gaussPointsX_[idxGaussX];
        // dynamic create a 1D solver
        sldg1DSolver_[idxGaussX] = new SLDG1DSolver(
            tY_, tFinal_,
            yBottom_, yTop_,
            cfl_,
            numEleY_,
            numGaussPoints_,
            [this, x_k](double y, double t){return charY_(x_k, y, t); },
            [this, x_k](double y){return initialEq2D_(x_k, y); },
            [this, x_k](double y, double t){return exactEq2D_(x_k, y, t); }
        );

        double* valGaussY_ = sldg1DSolver_[idxGaussX]->run2DSplitting(dtY_, coeffY_);
        

        std::memcpy(valueOfGaussPoints_ + idxGaussX * (numEleY_ * numGaussPoints_), valGaussY_, (numEleY_ * numGaussPoints_) * sizeof(double));
        
        delete[] valGaussY_;
    }
}

void SLDG2DSolver::reOrganizeXtoY_() {
    size_t NY = numEleY_ * numGaussPoints_;
    size_t NX = numEleX_ * numGaussPoints_;
    size_t total = NY * NX;
    double* tempArray = new double[total];

    // for each “row” iy in [0..NY), each “col” ix in [0..NX):
    // temp[ix,iy] = old[iy,ix]
    for (size_t iy = 0; iy < NY; ++iy) {
        for (size_t ix = 0; ix < NX; ++ix) {
            tempArray[ix * NY + iy] = valueOfGaussPoints_[iy * NX + ix];
            // std::cout<<valueOfGaussPoints_[iy * NX + ix]<<std::endl;
        }
    }

    std::swap(valueOfGaussPoints_, tempArray);
    delete[] tempArray;
}

void SLDG2DSolver::reOrganizeYtoX_() {
    size_t NY = numEleY_ * numGaussPoints_;
    size_t NX = numEleX_ * numGaussPoints_;
    size_t total = NY * NX;
    double* tempArray = new double[total];

    // invert the transpose: new[iy,ix] = old[ix,iy]
    for (size_t ix = 0; ix < NX; ++ix) {
        for (size_t iy = 0; iy < NY; ++iy) {
            tempArray[iy * NX + ix] = valueOfGaussPoints_[ix * NY + iy];
        }
    }

    std::swap(valueOfGaussPoints_, tempArray);
    delete[] tempArray;
}

// inpute the gauss points array on Y direction for one single X direction gauss pionts.
double* SLDG2DSolver::computeCoeff_(double* gaussPoints, Mesh* mesh, int numEle){
    const auto& x = quadrature::GaussLegendre(numGaussPoints_).points;
    const auto& w = quadrature::GaussLegendre(numGaussPoints_).weights;
    
    double* coeff = new double[numEle * numGaussPoints_];

    for (int idxEle = 0; idxEle < numEle; ++idxEle){
        double eleLength = mesh->getElement(idxEle).length();

        for (int idxDof = 0; idxDof < numGaussPoints_; ++idxDof){
            double tempMass = 0.0;
            double tempRHS = 0.0;
            for (int idxGP = 0; idxGP < numGaussPoints_; ++idxGP){
                tempMass += w[idxGP] * legendrePoly(idxDof, x[idxGP]) * legendrePoly(idxDof,x[idxGP]);
                tempRHS += w[idxGP] * gaussPoints[(idxEle * numGaussPoints_) + idxGP] * legendrePoly(idxDof,x[idxGP]);
            }

            coeff[idxEle * numGaussPoints_ + idxDof] = tempRHS / tempMass;
        }
    }
    return coeff;
}

void SLDG2DSolver::computeError(std::function<double(double, double, double)>uExact, double &L1, double &L2, double &Linf) const{
    // Preparation
    L1 = 0.0;
    double sumL2sq = 0.0;
    Linf = 0.0;

    // Create a CSV file, wirte in title
    std::ofstream csv("2d_solution_data.csv");
    csv << "X, Y, uh, ue\n";

    // Get the Gauss points and weights
    const auto GaussLegendre = quadrature::GaussLegendre(numGaussPoints_);
    const double* wRef = GaussLegendre.weights;

    int totalGaussX = numGaussPoints_ * numEleX_;  

    // Loop for each element
    for (int idxGaussPY = 0; idxGaussPY < numGaussPoints_ * numEleY_; ++idxGaussPY){
        for (int idxGaussPX = 0; idxGaussPX < numGaussPoints_ * numEleX_; ++idxGaussPX){
            // 扁平索引
            int flatIndex = idxGaussPY * totalGaussX + idxGaussPX;

            // 从 [-0.5,0.5] 映射到 [x0, x0+dx_] 以及 [y0, y0+dy_]
            double x = gaussPointsX_[idxGaussPX];
            double y = gaussPointsY_[idxGaussPY];

            // 数值解和精确解
            double uh = valueOfGaussPoints_[flatIndex];
            double ue = uExact(x, y, t_);
            double diff = uh - ue;
            double ad   = std::fabs(diff);

            // 写入 CSV
            csv << x << "," << y << "," << uh << "," << ue << "\n";

            // 关键：恢复局部高斯点编号
            int igx = idxGaussPX % numGaussPoints_;
            int igy = idxGaussPY % numGaussPoints_;

            // 权重：J = dx_*dy_
            double w = wRef[igx] * wRef[igy] * dx_ * dy_;

            L1       += ad    * w; // / (numGaussPoints_ * numEleX_ * numEleY_);
            sumL2sq  += diff*diff * w; // / (numGaussPoints_ * numEleX_ * numEleY_);
            Linf      = std::max(Linf, ad);
        }
    }
    csv.close();
    L2 = std::sqrt(sumL2sq);
} 

void SLDG2DSolver::runStrangSplitting(){
    double L1 = 0.0, L2 = 0.0, Linf = 0.0;
    initialVars_();
    discretize2D_();

    while (t_ < tFinal_){
        double t0 = t_;
        computeDt2D_();
        computeX_(t0 + (dt_/2), (dt_/2));
        reOrganizeXtoY_();
        computeY_(t0 + dt_, dt_);
        reOrganizeYtoX_();
        computeX_(t0 + dt_, (dt_/2));
        t_ = t0 + dt_;
        // computeError(exactEq2D_, L1, L2, Linf);
        // std::cout << "------------t = " << t_ << "---------------" << "\n";
        // std::cout << "L1 error: " << L1 << "\n";
        // std::cout << "L2 error: " << L2 << "\n";
        // std::cout << "L∞ error: " << Linf << "\n";
    }

    // computeError(exactEq2D_, L1, L2, Linf);
    // std::cout << "------------t = " << t_ << "---------------" << "\n";
    // std::cout << "L1 error: " << L1 << "\n";
    // std::cout << "L2 error: " << L2 << "\n";
    // std::cout << "L∞ error: " << Linf << "\n";
}

std::tuple<double, double, double> SLDG2DSolver::run_return() {
    double L1 = 0.0, L2 = 0.0, Linf = 0.0;
    initialVars_();
    discretize2D_();

    while (t_ < tFinal_){
        double t0 = t_;
        computeDt2D_();
        computeX_(t0 + (dt_/2), (dt_/2));
        reOrganizeXtoY_();
        computeY_(t0 + dt_, dt_);
        reOrganizeYtoX_();
        computeX_(t0 + dt_, (dt_/2));
        t_ = t0 + dt_;
        // computeError(exactEq2D_, L1, L2, Linf);
        // std::cout << "------------t = " << t_ << "---------------" << "\n";
        // std::cout << "L1 error: " << L1 << "\n";
        // std::cout << "L2 error: " << L2 << "\n";
        // std::cout << "L∞ error: " << Linf << "\n";
    }

    computeError(exactEq2D_, L1, L2, Linf);
    
    return std::make_tuple(L1, L2, Linf);
}

double SLDG2DSolver::run_time() {
    using namespace std::chrono;
    auto start = high_resolution_clock::now();

    runStrangSplitting();

    auto end = high_resolution_clock::now();
    auto duration = duration_cast<microseconds>(end - start);
    return static_cast<double>(duration.count()) / 1e6; // transform to seconds
}