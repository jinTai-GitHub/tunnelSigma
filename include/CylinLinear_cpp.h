#ifndef CylinLinear_cpp_H
#define CylinLinear_cpp_H
#include <iostream>
#include <cmath>
#include <stdio.h>
#include "/opt/fftw/include/fftw3.h"
#include <Eigen/Dense>  /*线性代数库，编译参数：   -I /usr/include/eigen3/    */
#include <Eigen/Core>
#include <Eigen/Geometry>
#include <Eigen/Sparse>
#include <complex>    /* Standard Library of Complex Numbers */
#include "eigenVectorDefine_cpp.h"
#include "matrixTrans_cpp.h"
#include "greenFuncField.h"
#include </opt/fftw/include/fftw3.h>
#include "getTriElems.h"/*inversion*/
#include "/opt/Libs_jintai/libSolverMUMPS/solverMUMPS.h"/*inversion*/
/*可以不要的一些库，把相关代码删掉就可以去掉了*/
#include <time.h>//引入头文件
void getPowMatrix(Eigen::Map<Eigen::MatrixXcd> outMat,
    Eigen::Map<Eigen::MatrixXcd> inMat){
    Eigen::SelfAdjointEigenSolver<Eigen::MatrixXcd> eigensolver(inMat);    /* 方案3 使用eigen3特征值*/
    if (eigensolver.info() != Eigen::Success) {std::cerr << "特征分解失败！" << std::endl;return;}
    Eigen::MatrixXcd eigenvalues = eigensolver.eigenvalues();// 获取特征值
    Eigen::MatrixXcd eigenvectors = eigensolver.eigenvectors();// 获取特征向量
    outMat = eigenvectors * eigenvalues.cwiseSqrt().asDiagonal() * eigenvectors.transpose(); // 计算矩阵的1/2次方
}

/// @brief 定义复数类型，是c++库<complex>的复数，不是c的复数
typedef std::complex<double> COMPLEX128_t;
namespace CylinLinear{
const double M_mu0 = 4*M_PI*1e-7;// M_PI 
const double M_epsilon0 = 8.854187816292039e-12;
const size_t HCP=0;
const size_t PERPX=1;
const size_t WALL_HCP=2;
const size_t WALL_PERPX=3;
const int NOT_EXIST = -2333;

const size_t TYPE_IP =1;
const size_t TYPE_OP =2;
    
struct CylinGrid{
    Eigen::ArrayXd rhoGrid;
    Eigen::ArrayXd phiGrid;
    Eigen::ArrayXd zGrid;
};//end struct CylinderGrid
class EMICylin{
    public:                        
    double sigmaFullSpace;
    double frequency;
    double magMomnent;
    double lambdaRho, lambdaPhi, lambdaX, lambdaM; /*反演的正则化权重*/
    double loopRho, loopPhi, loopX, loopM; /*修正的正则化权重*/
    bool outMagField;
    double *objValue, *lastValue;
    size_t configNum, lenRho, lenPhi, lenZ, lenZFFT,lenPhiFFT, startShiftZ;

    Eigen::MatrixXd configEmit_XYZ, configRece_XYZ;
    Eigen::ArrayXd configOffset;
    CylinGrid cylinGrid;

    COMPLEX128_t *mod3d, *mod3dFD, *sens3d, *sens3dFD, *predData, *predDataFD, *obsData, *obsDataFD, *invMod3d, *invMod3dFD;
    fftw_plan modFFT, sensFFT, predIFFT, obsFFT, invModIFFT;


    /*inversion*/
    /*regularization*/
    COMPLEX128_t *diracVecX, *diracVecXFD, *diracVecPhi, *diracVecPhiFD;
    Eigen::SparseMatrix<COMPLEX128_t, Eigen::RowMajor>  matSmooth_L, matSmooth_LtL,
                                                    matRho_D, matRho_DtD,
                                                    regularSmoothRho, regularSmoothPhi, regularSmoothX;
    Eigen::Matrix<COMPLEX128_t, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> regularMin;
    Eigen::SparseMatrix<COMPLEX128_t, Eigen::RowMajor> depthW;

    EMICylin();
    ~EMICylin();
    EMICylin(Eigen::Map<Eigen::ArrayXd> rhoGrid,
            Eigen::Map<Eigen::ArrayXd> phiGrid,
            Eigen::Map<Eigen::ArrayXd> zGrid,
            Eigen::Map<Eigen::MatrixXd> configEmit,
            Eigen::Map<Eigen::MatrixXd> configRece,
            Eigen::Map<Eigen::ArrayXd> configOffset,
            const double &sigmaFullSpace,
            const double &frequency, const double &magMomnent);
    void setModPara(COMPLEX128_t* modArrRhoPhiX, size_t layerN, size_t lineN, size_t cubeN);
    void Info();
    void runPredData();
    /*返回configID通道的数据outData*/
    void getPredData(Eigen::Map<Eigen::MatrixXcd> outData, size_t configID, bool isIP);
    
    void initPredFFT();//正演的准备, modFFT, sensFFT, predIFFT,
    void genSens(bool isMagnetic, const size_t &intPtNum);
    void loadSens(COMPLEX128_t* inSensPtr, size_t configNum, size_t lenRho, size_t lenPhi, size_t lenZ);    
    /*inversion*/
    void setObsData(COMPLEX128_t* obsData, size_t configNum, size_t phiNum, size_t xNum);
    void setLambda(double lambdaRho, double lambdaPhi, double lambdaX, double lambdaM);
    void genDiracVec();
    void genSmoothMatrix();
    void genRhoMatrix();
    void genMoreRegularization();
    /*反演*/  
    void inversion(); 
   /*反演特定波数*/  
    void invWaveNum(size_t idKPhi, size_t idKX);
    void invWaveNumLoop(size_t idKPhi, size_t idKX);
    void multinaryInversion();
    void multiParaInv_kxkyDomain(size_t idKPhi, size_t idKX); 
};//end class EMICylinder
}//end namespace
#endif  