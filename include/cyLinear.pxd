import numpy as np
cimport numpy as np #include_dirs=[numpy.get_include()],
np.import_array()#应该是说只要cimport numpy ,就加上这句
from eigency.core cimport *
from libcpp cimport bool #使用bool类型
from libcpp cimport complex

ctypedef double complex COMPLEX128_t #z这个竟然对应cpp complex
cdef extern from "greenFuncField.h":
    cdef void _greenFuncField 'greenFuncField'(const Map[Vector3d] sourceDirection,
                                const Map[Vector3d] receiverXYZ,
                                Map[Vector3cd] &outFieldXYZ,
                                const double &sigmaFullSpace, const double &frequency, const double &magMomnent, const bint &outMagField) except +
    cdef double _forwardPt_CylinGrid 'forwardPt_CylinGrid'(const Map[Vector3d] centerPtXYZ,
                            Map[Vector3d] emitDirectionXYZ,
                            Map[Vector3d] receDirectionXYZ,
                            const Map[ArrayXd] rhoGrid,
                            const Map[ArrayXd] phiGrid,
                            const Map[ArrayXd] zGrid,
                            COMPLEX128_t *mod3d_RhoPhiZ,
                            const size_t &intPtNum,
                            const double &offset,  const double &frequency, const double &magMomnent, const bool &IPflag ) except +
cdef extern from "CylinLinear_cpp.cpp":
   pass
cdef extern from "CylinLinear_cpp.h" namespace "CylinLinear":
    cdef:
        struct _CylinGrid "CylinGrid":
            ArrayXd rhoGrid, phiGrid, zGrid
    cdef cppclass EMICylin:
        double sigmaFullSpace
        double frequency
        double magMomnent
        bint outMagField
        size_t configNum, lenRho, lenPhi, lenZ, lenZFFT, lenPhiFFT
        COMPLEX128_t *invMod3d, *sens3d, *predData

        _CylinGrid cylinGrid
        EMICylin()
        EMICylin(Map[ArrayXd] rhoGrid, 
                Map[ArrayXd] phiGrid, 
                Map[ArrayXd] zGrid, 
                Map[MatrixXd] configEmit, 
                Map[MatrixXd] configRece,
                Map[ArrayXd] configOffset, 
                const double &sigmaFullSpace, 
                const double &frequency, 
                const double &magMomnent)
        void Info()
        void setModPara(COMPLEX128_t* modArrRhoPhiX, size_t layerN, size_t lineN, size_t cubeN)
        void initPredFFT()
        void runPredData()
        void genSens(bool isMagnetic, const size_t &intPtNum)
        void loadSens(COMPLEX128_t* inSensPtr, size_t configNum, size_t lenRho, size_t lenPhi, size_t lenZ)
        void getPredData(Map[MatrixXcd] outData, size_t configID,  bool isIP)

        void setObsData(COMPLEX128_t* obsData, size_t configNum, size_t phiNum, size_t xNum)
        void setLambda(double lambdaRho, double lambdaPhi, double lambdaX, double lambdaM)
        void inversion()
        void multinaryInversion()
