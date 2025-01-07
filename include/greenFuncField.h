#ifndef greenFuncField_H
#define greenFuncField_H
#include <cmath>
#include <Eigen/Dense>  /*线性代数库，编译参数：   -I /usr/include/eigen3/    */
#include <Eigen/Core>
#include <Eigen/Geometry>
#include <Eigen/Sparse>
#include <complex>    /* Standard Library of Complex Numbers */
#include "eigenVectorDefine_cpp.h"
#include "matrixTrans_cpp.h"
#include "gaussIntegral_cpp.h"
#include <unsupported/Eigen/Polynomials> //多项式求解
#include <iostream>
#include <random>
typedef std::complex<double> COMPLEX128_t;
using namespace std::complex_literals;
const double M_mu0 = 4*M_PI*1e-7;// M_PI 
const double M_epsilon0 = 8.854187816292039e-12;
/// @brief 使用格林函数计算任意方向的偶极子源的电磁场，时谐因子exp(iwt)
/// 电场格林函数是奇函数(磁偶极子源)
/// 磁场格林函数是偶函数(磁偶极子源)
void greenFuncField(const Eigen::Map<Eigen::Vector3d> sourceDirection,
                        const Eigen::Map<Eigen::Vector3d> receiverXYZ,
                        Eigen::Map<Eigen::Vector3cd> outFieldXYZ,
                        const double &sigmaFullSpace,
                        const double &frequency,
                        const double &magMomnent,
                        const bool &outMagField){
    double omega = 2.0*M_PI*frequency;
    double mur = 1.0;
    double mu = M_mu0*mur;
    double r = receiverXYZ.norm();//2范数，平方和开根号 .lpNorm<2>()
    if (r<1e-10){
        r = 1e-10;
    }
    COMPLEX128_t k = sqrt(-1i*omega*mu*sigmaFullSpace +omega*omega *mu *M_epsilon0);
    COMPLEX128_t kr = k*r;
    COMPLEX128_t ikr = 1.0i*kr;

    double x = receiverXYZ[x_];
    double y = receiverXYZ[y_];
    double z = receiverXYZ[z_];
    double r2 = r*r;
    Eigen::Matrix3cd outGreenFunc;
    if (outMagField){/*true outField is magnetic field*/
        COMPLEX128_t subA = magMomnent/(4.0*M_PI*std::pow(r,3.0))*exp(-1.0i*kr);
        COMPLEX128_t sumA = -1.0*kr*kr+3.0*ikr+3.0;
        COMPLEX128_t sumB = kr*kr-ikr-1.0;
        outGreenFunc(0, 0) = subA*(sumA*(x*x/r2) +sumB);
        outGreenFunc(1, 0) = subA*sumA*(y*x/r2);
        outGreenFunc(2, 0) = subA*sumA*(z*x/r2);

        outGreenFunc(0, 1) = subA*sumA*(x*y/r/r);
        outGreenFunc(1, 1) = subA*(sumA*(y*y/r/r) +sumB);
        outGreenFunc(2, 1) = subA*sumA*(z*y/r/r);

        outGreenFunc(0, 2) = subA*sumA*(x*z/r2);
        outGreenFunc(1, 2) = subA*sumA*(y*z/r2);
        outGreenFunc(2, 2) = subA*(sumA*(z*z/r2) +sumB);
    }else{/*false outField is electric field*/
        COMPLEX128_t subA = 1.0i*omega*mu*magMomnent/(4.0*M_PI*r*r)*exp(-1.0i*kr)*(ikr+1.0);
        outGreenFunc(0, 0) = 0.0;
        outGreenFunc(1, 0) = subA*z/r;
        outGreenFunc(2, 0) = -1.0*subA*y/r;

        outGreenFunc(0, 1) = -1.0*subA*z/r;
        outGreenFunc(1, 1) = 0.0;
        outGreenFunc(2, 1) = subA*x/r;

        outGreenFunc(0, 2) = subA*y/r;
        outGreenFunc(1, 2) = -1.0*subA*x/r;
        outGreenFunc(2, 2) = 0.0;
    }//endif
    std::cout<<outGreenFunc<<std::endl;
    outFieldXYZ = outGreenFunc*(sourceDirection.normalized());
    }//endFunc

/// @brief 三重积分计算某点的场（网格为柱子坐标系Z为巷道延伸方向，需要转化）,限制还没用到sigma
/// @param recePtXYZ X为巷道延伸方向，Y为水平方向，Z为深度方向
/// @param sourceDirection X为巷道延伸方向，Y为水平方向，Z为深度方向
/// @param outFieldXYZ X为巷道延伸方向，Y为水平方向，Z为深度方向
double  forwardPt_CylinGrid(const Eigen::Map<Eigen::Vector3d> centerPtXYZ,
                Eigen::Map<Eigen::Vector3d> emitDirectionXYZ,
                Eigen::Map<Eigen::Vector3d> receDirectionXYZ,
                const Eigen::Map<Eigen::ArrayXd> rhoGrid,
                const Eigen::Map<Eigen::ArrayXd> phiGrid,
                const Eigen::Map<Eigen::ArrayXd> zGrid,
                COMPLEX128_t *mod3d_RhoPhiZ,
                const size_t &intPtNum,
                const double &offset,
                const double &frequency,
                const double &magMomnent,
                const bool &IPflag){
bool magneticFlag = IPflag;
double sigmaFullSpace = 1e-10;
Eigen::Vector3d cellLoc_Cylin;
Eigen::Vector3d cellLoc_CylinXYZ;//巷道柱坐标转化的XYZ，与实际的有偏差
Eigen::Vector3d cellLoc_XYZ; //X为巷道延伸方向，Y为水平方向，Z为深度方向
Eigen::Matrix<double, 3, 3, Eigen::RowMajor> circShiftMat;
circShiftMatrix(Eigen::Map<Eigen::MatrixXd>(&circShiftMat(0), circShiftMat.rows(), circShiftMat.cols()), 1);/*逆变换是这个矩阵的转置*/

Eigen::Vector3d shift_XYZ;
shift_XYZ<<0.5*offset, 0.0, 0.0;
Eigen::Vector3d emitrer_XYZ = centerPtXYZ-shift_XYZ;//发射线圈的位置
Eigen::Vector3d receptor_XYZ = centerPtXYZ+shift_XYZ;//接受线圈的位置

Eigen::Vector3cd emitCellField_XYZ, receCellField_XYZ;
COMPLEX128_t outIPOP=0.0;/*初始化*/
Eigen::Vector3d relaRece_XYZ;
double volumRho,volumZ,volumPhi,lenRho;
Eigen::Vector3d maxResponseLoc;
Eigen::Vector3cd maxE1,maxE2;
Eigen::Vector3d maxRelaRece_XYZ;
Eigen::Vector3d maxemitDir_XYZ;


// 使用三重高斯积分
Eigen::VectorXd x0(intPtNum), w0(intPtNum), wrapRho(intPtNum),wrapPhi(intPtNum),wrapZ(intPtNum);
getGaussPt(Eigen::Map<Eigen::VectorXd>(&x0[0], intPtNum),
            Eigen::Map<Eigen::VectorXd>(&w0[0], intPtNum) );//算出高斯点和权重
COMPLEX128_t elemIPOP=0.0; /*单元提供的响应*/
COMPLEX128_t elemModPara=0.0; /*单元参数->模型参数*/
COMPLEX128_t cellPara = 0.0; /*单元参数->体积*模型参数*/
for(size_t idz=0; idz< (size_t)zGrid.size()-1; ++idz){
    volumZ = std::fabs(zGrid[idz+1]-zGrid[idz]);//z方向长度
    for(size_t idrho=0; idrho< (size_t)rhoGrid.size()-1; ++idrho){
        volumRho =std::fabs(rhoGrid[idrho+1]-rhoGrid[idrho]);//rho方向长度
        lenRho = 0.5*(rhoGrid[idrho+1]+rhoGrid[idrho]);//该单元对应的半径rho
        for(size_t idphi=0; idphi< (size_t)phiGrid.size()-1; ++idphi){
            volumPhi = lenRho*std::fabs(phiGrid[idphi+1]-phiGrid[idphi]);//phi方向长度 partB

            //===================================================================
            // 高斯积分
            //计算积分点坐标
            wrapGaussPt(Eigen::Map<Eigen::VectorXd> (&x0[0], intPtNum), 
                        Eigen::Map<Eigen::VectorXd> (&wrapRho[0], intPtNum),
                        rhoGrid[idrho], rhoGrid[idrho+1] );
            wrapGaussPt(Eigen::Map<Eigen::VectorXd> (&x0[0], intPtNum), 
                        Eigen::Map<Eigen::VectorXd> (&wrapPhi[0], intPtNum),
                        phiGrid[idphi], phiGrid[idphi+1] );
            wrapGaussPt(Eigen::Map<Eigen::VectorXd> (&x0[0], intPtNum), 
                        Eigen::Map<Eigen::VectorXd> (&wrapZ[0], intPtNum),
                        zGrid[idz], zGrid[idz+1] );
            // 使用三重高斯积分
            elemIPOP=0.0;
            for(size_t lpRho=0; lpRho<intPtNum; ++lpRho){//半径
                cellLoc_Cylin[rho_] = wrapRho[lpRho];
                for(size_t lpPhi=0; lpPhi<intPtNum; ++lpPhi){//角度
                    cellLoc_Cylin[phi_] = wrapPhi[lpPhi];
                    for(size_t lpZ=0; lpZ<intPtNum; ++lpZ){//深度
                        cellLoc_Cylin[z_] = wrapZ[lpZ];
                        //计算积分点坐标
                        cylindercial_to_cartesian(Eigen::Map<Eigen::Vector3d>(&cellLoc_Cylin[0]), Eigen::Map<Eigen::Vector3d>(&cellLoc_CylinXYZ[0])); //坐标转化XYZ to YZX
                        cellLoc_XYZ = circShiftMat*cellLoc_CylinXYZ; //转化成x为巷道延伸方向
                        /*计算XYZ坐标系下发射给该单元的电场 emitCellField_XYZ*/
                        relaRece_XYZ = cellLoc_XYZ-emitrer_XYZ;
                        greenFuncField(Eigen::Map<Eigen::Vector3d>(&emitDirectionXYZ[0]),
                                    Eigen::Map<Eigen::Vector3d> (&relaRece_XYZ[0]),
                                    Eigen::Map<Eigen::Vector3cd> (&emitCellField_XYZ[0]),
                                    sigmaFullSpace, frequency, magMomnent, magneticFlag);
                        /*计算XYZ坐标系下拟似源给该单元的电场 receCellField_XYZ*/
                        relaRece_XYZ = cellLoc_XYZ-receptor_XYZ;
                        greenFuncField(Eigen::Map<Eigen::Vector3d> (&receDirectionXYZ[0]),
                                    Eigen::Map<Eigen::Vector3d> (&relaRece_XYZ[0]),
                                    Eigen::Map<Eigen::Vector3cd> (&receCellField_XYZ[0]),
                                    sigmaFullSpace, frequency, 1.0, magneticFlag);
                        elemIPOP += w0[lpPhi]*w0[lpRho]*w0[lpZ]*emitCellField_XYZ.dot(receCellField_XYZ);
                    }//lpGaussInt
                }//lpGaussInt
            }//lpGaussInt
            elemModPara = mod3d_RhoPhiZ[idrho*(phiGrid.size()-1)*(zGrid.size()-1)+idphi*(zGrid.size()-1)+idz];
            cellPara = volumRho*volumZ*volumPhi*elemModPara/8.0;/*这里需要乘上单元模型参数*/
            outIPOP += elemIPOP*cellPara;
            //===================================================================
        }//end for idphi
    }//end for idrho
}//end for idz

/*除以一次场转化为IP-OP,mu=mu0*/
double omega = 2.0*M_PI*frequency;
double mur = 1.0;
double mu = M_mu0*mur;
COMPLEX128_t paraC;
if(IPflag){/*IP*/
    paraC = -1.0*(4.0*M_PI*offset*offset*offset)/magMomnent;
}else{/*OP*/
    paraC = -16.0*M_PI*offset/(mu*mu*omega*omega*magMomnent*magMomnent);
}
outIPOP*=paraC;
return outIPOP.real()*1e6;/*IPOP in ppm*/
}//end Func


#endif