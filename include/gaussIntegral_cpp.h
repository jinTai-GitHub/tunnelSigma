#ifndef gaussIntegral_cpp_h
#define gaussIntegral_cpp_h
#include <cmath>
#include <iostream>
#include <Eigen/Dense>  /*线性代数库，编译参数：   -I /usr/include/eigen3/    */
#include <Eigen/Core>
#include <Eigen/Geometry>
#include <Eigen/Sparse>
#include <complex>    /* Standard Library of Complex Numbers */
#include <unsupported/Eigen/Polynomials> //多项式求解
void legendrePara(Eigen::Map<Eigen::VectorXd> filt_x){
    //计算pn+1的系数，filtx的长度应该是n+2
    // Pn 的长度是 n+1, pn+1 长度应该是n+2
    size_t n_plus1 = filt_x.size()-1;
    if (n_plus1 ==0){
        filt_x.coeffRef(0) =1.0;
        return;
    }else if(n_plus1 ==1){
        filt_x.coeffRef(0) =0.0;
        filt_x.coeffRef(1) =1.0;
        return;}
    else{
        size_t n =filt_x.size()-2;
        Eigen::VectorXd pn(n_plus1), pn_1(n); //注意长度,pn为n+1, pn-1为n
        legendrePara(Eigen::Map<Eigen::VectorXd>(&pn[0], n_plus1)
        );
        legendrePara(Eigen::Map<Eigen::VectorXd>(&pn_1[0], n));
        filt_x.segment(1, n_plus1) = (2*n+1)*pn;////filt_x.tail(n_plus1-1)
        filt_x.coeffRef(0)=0.0;
        filt_x.segment(0, n_plus1-1) -= n*pn_1;//filt_x.head(n_plus1-2)
        filt_x /=n_plus1;
        return;
    }
}
/// @brief 求序列x0的拉格朗日基函数 l_k(x)的多项式poly
/// @param x0  Eigen::Map<Eigen::VectorXd> 
/// @param idk  size_t 
/// @param polyLk Eigen::Map<Eigen::VectorXd>
void lagrangeBasePoly_lk(Eigen::Map<Eigen::VectorXd> x0, size_t idk, Eigen::Map<Eigen::VectorXd> polyLk){
    size_t x0Len = x0.size();
    size_t frontNum = idk;
    size_t endNum = x0Len-idk-1;
    Eigen::VectorXd numeratorPolyVector(x0Len-1), denominatorVector(x0Len-1);
    numeratorPolyVector.head(frontNum) = x0.head(frontNum);
    numeratorPolyVector.tail(endNum) = x0.tail(endNum);
    Eigen::VectorXd polyLkNotMap(x0Len);
    Eigen::roots_to_monicPolynomial(numeratorPolyVector, polyLkNotMap);
    polyLk = polyLkNotMap;
    denominatorVector.head(frontNum) = x0.head(frontNum);
    denominatorVector.tail(endNum) = x0.tail(endNum);
    denominatorVector =x0(idk)*Eigen::VectorXd::Ones(denominatorVector.size())-denominatorVector;
    double tempValue =1.0;
    for(size_t idx=0;idx< (size_t) denominatorVector.size();++idx){tempValue*=denominatorVector.coeff(idx);}
    polyLk /= tempValue;
}

void polyIntegral(Eigen::Map<Eigen::VectorXd> poly, Eigen::Map<Eigen::VectorXd> polyInt){
    polyInt.coeffRef(0)=0.0;
    for(size_t idx=0; idx< (size_t) poly.size();++idx){
        polyInt.coeffRef(idx+1) = poly.coeffRef(idx)/((double)(idx+1));
    }
}
void getGaussPt(Eigen::Map<Eigen::VectorXd> x0, Eigen::Map<Eigen::VectorXd> weights){
    size_t ptNum = x0.size(); 
    if (ptNum ==1){
        x0.coeffRef(0)=0.0;
        weights.coeffRef(0)=2.0;
        return;
    }
    Eigen::VectorXd legend_poly(ptNum+1);//多项式比根长1
    legendrePara(Eigen::Map<Eigen::VectorXd>(&legend_poly(0), legend_poly.size()));
    Eigen::PolynomialSolver<double, Eigen::Dynamic> legend_Solver;//求解器
    std::vector<double> vecTempX0;//STL容器
    legend_Solver.compute(legend_poly);/*计算多项式的复根*/
    legend_Solver.realRoots(vecTempX0, 1e-10);/*清空并保存多项式的实数根（虚部小于1e-4的）到STL容器中*/
    for(size_t idx=0; idx<vecTempX0.size();++idx){
        x0.coeffRef(idx)= vecTempX0[idx];}  //保存到输出x0中 
    Eigen::VectorXd lagRangePoly(ptNum);
    Eigen::VectorXd lagRangePolyInt(ptNum+1);
    for(size_t idx=0; idx<ptNum;++idx){ 
        lagrangeBasePoly_lk(Eigen::Map<Eigen::VectorXd>(&x0(0),ptNum), idx,
                            Eigen::Map<Eigen::VectorXd>(&lagRangePoly(0), ptNum));
        polyIntegral(Eigen::Map<Eigen::VectorXd>(&lagRangePoly(0), ptNum),
                     Eigen::Map<Eigen::VectorXd>(&lagRangePolyInt(0), ptNum+1));
        weights.coeffRef(idx) = Eigen::poly_eval(lagRangePolyInt, 1.0)-Eigen::poly_eval(lagRangePolyInt, -1.0);
    }//endfor
}

void wrapGaussPt(Eigen::Map<Eigen::VectorXd> x0, Eigen::Map<Eigen::VectorXd> wrapX0, double xMin, double xMax){
    double Dx = (xMax-xMin)*0.5;
    double midX = (xMax+xMin)*0.5;
    for(size_t idx=0;idx< (size_t) x0.size();++idx){
        wrapX0(idx) = x0(idx)*Dx +midX;
    }
}
#endif