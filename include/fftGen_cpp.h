/* 
this file is not used now
这个文件现在没有用到
构建一个类，内部用fftw3，接口只有复数的指针和FFT的参数
编译得带上傅里叶变换库
"-L/opt/fftw/lib",
"-lfftw3",
这个函数的解释：
http://www.fftw.org/fftw3_doc/Advanced-Complex-DFTs.html
*/
#ifndef fftGen_cpp_H
#define fftGen_cpp_H
#include </opt/fftw/include/fftw3.h>
class fftGen{
    private:
    fftw_plan fftPlan;
    public:
    fftGen(){};
    fftGen(int rank, int* nArray, int howmanyTransForms,
    std::complex<double> *inData, int inStride,  int *inNembed, int inDist,
    std::complex<double> *outData, int outStride, int *outNembed, int outDist,
     bool ifForward){
        int FFTW_type;
        if(ifForward){
            FFTW_type=FFTW_FORWARD;
        }else{
            FFTW_type=FFTW_BACKWARD;
        }
        this->fftPlan = fftw_plan_many_dft(rank,  nArray,  howmanyTransForms,
                             reinterpret_cast<fftw_complex*> (&inData[0]), inNembed,
                              inStride,  inDist,
                             reinterpret_cast<fftw_complex*> (&outData[0]), outNembed,
                              outStride,  outDist,
                             FFTW_type, FFTW_MEASURE);
        };
    ~fftGen(){};
    run(){fftw_execute(this->fftPlan);};
}

#endif