/*一些坐标变换的函数和功能】
正确性还不明确
*/
#ifndef matrixTrans_cpp_H
#define matrixTrans_cpp_H
#include <cmath>
#include <Eigen/Dense>  /*线性代数库，编译参数：   -I /usr/include/eigen3/    */
#include <Eigen/Core>
#include <Eigen/Geometry>
#include <Eigen/Sparse>
#include <complex>    /* Standard Library of Complex Numbers */
#include "eigenVectorDefine_cpp.h"

double toRadians(double &angle){
    return angle * M_PI / 180.0;
}

void circShiftMatrix(Eigen::Map<Eigen::MatrixXd> Matrix, const int64_t &shiftLen){
    Matrix << Eigen::MatrixXd::Zero(Matrix.rows(), Matrix.cols());//赋值为0
    for(size_t idx =0; idx< (size_t)Matrix.rows(); ++idx){
        Matrix(idx, (idx+shiftLen)%(Matrix.cols()) )=1.0;
    }//endfor
};//Endfunc

void field_cartesian_to_cylinderical(const Eigen::Map<Eigen::Vector3d> FieldLocXYZ, const Eigen::Map<Eigen::Vector3cd> FieldXYZ, Eigen::Map<Eigen::Vector3cd> outField){
        double rho = std::sqrt(FieldLocXYZ[y_]*FieldLocXYZ[y_]+FieldLocXYZ[z_]*FieldLocXYZ[z_]);
        double cosphi = FieldLocXYZ[y_]/rho;
        double sinphi = FieldLocXYZ[z_]/rho;
        outField[z_] =  FieldXYZ[x_];
        outField[rho_] = FieldXYZ[y_]*cosphi+FieldXYZ[z_]*sinphi;
        outField[phi_] = -1.0*FieldXYZ[y_]*sinphi+FieldXYZ[z_]*cosphi;
};//endFunc

void cartesian_to_cylindercial(const Eigen::Map<Eigen::Vector3d> inP, Eigen::Map<Eigen::Vector3d> outP){
    outP[z_] = inP[z_];
    outP[rho_] = std::sqrt(inP[x_] * inP[x_] + inP[y_] * inP[y_]);
    outP[phi_] =  std::atan2(inP[y_], inP[x_]);
}

//柱坐标系inP(rho_, phi_, z_)转化到直角坐标系outP(x_,y_,z_)
void cylindercial_to_cartesian(const Eigen::Map<Eigen::Vector3d> inP, Eigen::Map<Eigen::Vector3d> outP){
    outP[x_] = inP[rho_] * std::cos(inP[phi_]);
    outP[y_] = inP[rho_] * std::sin(inP[phi_]);
    outP[z_] = inP[z_];
}

//柱坐标系inP(rho_, phi_, z_)转化到直角坐标系outP(x_,y_,z_)
void cartesian_to_spherical(const Eigen::Map<Eigen::Vector3d> inP, Eigen::Map<Eigen::Vector3d> outP){
    // 计算径向距离
    outP[r_] = std::sqrt(inP[x_]*inP[x_] + inP[y_]*inP[y_] + inP[z_]*inP[z_]);
    // 计算方位角
    outP[phi_]= std::atan2(inP[y_], inP[x_]);// 取值范围 [-π, π ]
    if (outP[phi_] < 0) outP[phi_] += 2 * M_PI; // 转换为 [0, 2π]
    // 计算极角
    outP[theta_] = std::acos(inP[z_] / outP[r_]); // 取值范围 [0, π]
}

void spherical_to_cartesian(const Eigen::Map<Eigen::Vector3d> inP, Eigen::Map<Eigen::Vector3d> outP) {
  // 计算直角坐标系中的三个坐标
  outP[x_] = inP[r_] * std::sin( inP[theta_]) * std::cos( inP[phi_]);
  outP[y_] = inP[r_] * std::sin( inP[theta_]) * std::sin( inP[phi_]);
  outP[z_] = inP[r_] * std::cos( inP[theta_]);
}

void cylindrical_to_spherical(const Eigen::Map<Eigen::Vector3d> inP, Eigen::Map<Eigen::Vector3d> outP)
{
    outP[r_] = std::sqrt(inP[rho_]*inP[rho_] + inP[z_]*inP[z_]);
    outP[phi_] = inP[phi_];
    outP[theta_] = std::atan2(inP[rho_], inP[z_]);
}

void spherical_to_cylindrical(const Eigen::Map<Eigen::Vector3d> inP, Eigen::Map<Eigen::Vector3d> outP)
{
    outP[rho_] = inP[rho_] * std::sin(inP[theta_]);
    outP[phi_] = inP[phi_];
    outP[z_] = inP[rho_] *  std::cos(inP[theta_]);
}

/*罗德里格斯旋转公式(Rodrigues' Rotation Formula)*/
/*绕轴逆时针旋转*/
/*Eigen::Matrix<double, 3,3,Eigen::RowMajor> python 是ropwmajor C格式 */
void rodrigues_rotation(Eigen::Map<Eigen::Matrix<double, 3,3,Eigen::RowMajor>> outMatrix, const Eigen::Map<Eigen::Vector3d> rotateAxisNorm, const double &rotateAngle){
    Eigen::Vector3d r = rotateAxisNorm.normalized();
    double rx = r(0); 
    double ry = r(1);
    double rz = r(2);
    Eigen::Matrix3d Mmat = Eigen::MatrixXd::Zero(3, 3);
    Mmat(0,1) = -1.0*rz;
    Mmat(0,2) = ry;
    Mmat(1,0) = rz;
    Mmat(1,2) = -1.0*rx;
    Mmat(2,0) = -1.0*ry;
    Mmat(2,1) = rx;
    Eigen::Matrix3d Imat = Eigen::MatrixXd::Identity(3, 3);
    outMatrix = cos(rotateAngle)*Imat+ (1.0-cos(rotateAngle))*r*r.transpose()+sin(rotateAngle)*Mmat;
    // std::cout<<outMatrix<<std::endl;
}

/*正确性未知*/
double rotAngleCounterClockwise(const Eigen::Map<Eigen::Vector3d> startVector, const Eigen::Map<Eigen::Vector3d> endVector){
double NormNorm = startVector.norm()*endVector.norm();
double sinAngle = startVector.cross(endVector).norm()/NormNorm;
double cosAngle = startVector.dot(endVector)/NormNorm;
double angle  = std::acos(cosAngle);
if (sinAngle>=0){
    return angle;
}else{
    return -1.0*angle;
}//endif
}//endFunc

/*正确性未知*/
void field_spherical_to_cartesian(const Eigen::Map<Eigen::Vector3d> FieldLocSph, const Eigen::Map<Eigen::Vector3cd> Field, Eigen::Map<Eigen::Vector3cd> transField){
COMPLEX128_t plainFieldXY = Field[r_]*std::sin(FieldLocSph[theta_])+Field[theta_]*std::cos(FieldLocSph[theta_]);
transField[x_]=plainFieldXY*std::cos(phi_)-Field[phi_]*std::sin(phi_);
transField[y_]=plainFieldXY*std::sin(phi_)+Field[phi_]*std::cos(phi_);
transField[z_]=Field[r_]*std::cos(FieldLocSph[theta_])-Field[theta_]*std::sin(FieldLocSph[theta_]);
}//endFunc


#endif