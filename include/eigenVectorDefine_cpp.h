#ifndef eigenVectorDefine_cpp_h
#define eigenVectorDefine_cpp_h
#include <Eigen/Dense>  /*线性代数库，编译参数：   -I /usr/include/eigen3/    */
#include <Eigen/Core>  /*default is ColMajor.*/
#include <Eigen/Geometry>
#include <Eigen/Sparse>

#define rho_ 0 /*柱坐标系 索引*/
#define phi_ 1 /*柱坐标系 球坐标系 索引*/
#define z_ 2 /*柱坐标系 直角坐标系 索引*/
#define x_ 0 /*直角坐标系 索引*/
#define y_ 1 /*直角坐标系 索引*/
#define r_ 0 /*球坐标系 索引*/
#define theta_ 2 /*球坐标系 索引*/

typedef std::complex<double> COMPLEX128_t;
using namespace std::complex_literals;

#endif