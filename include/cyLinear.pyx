import numpy as np
cimport numpy as np #include_dirs=[numpy.get_include()],
np.import_array()#应该是说只要cimport numpy ,就加上这句
from eigency.core cimport *
from cyLinear cimport EMICylin as cEMIclass

def greenFuncField(np.ndarray[double] sourceDirection, np.ndarray[double] receiverXYZ, double sigmaFullSpace, double frequency, double magMomnent, bint outMagField):
    cdef np.ndarray[np.complex128_t, ndim=1, mode="c"] outFieldXYZ = np.ascontiguousarray(np.zeros(3, dtype = np.complex128))
    _greenFuncField(Map[Vector3d](sourceDirection),
     Map[Vector3d](receiverXYZ),
     Map[Vector3cd](outFieldXYZ),
      <double> sigmaFullSpace, <double> frequency, <double> magMomnent, <bint> outMagField)
    return outFieldXYZ

def forwardPt_CylinGrid(np.ndarray[np.float64_t] rhoGrid,
                np.ndarray[np.float64_t] phiGrid,
                np.ndarray[np.float64_t] zGrid,
                np.ndarray[np.float64_t] centerPtXYZ,
                np.ndarray[np.float64_t] emitDirectionXYZ,
                np.ndarray[np.float64_t] receDirectionXYZ,
                np.ndarray[np.complex128_t, ndim=3] mod3d_RhoPhiZ,
                int intgralPtNum,
                double offset,
                double frequency, double magMomnent, bint IPflag):
    cdef np.ndarray[double, ndim=1, mode="c"] c_rhoGrid = np.ascontiguousarray(rhoGrid)
    cdef np.ndarray[double, ndim=1, mode="c"] c_phiGrid = np.ascontiguousarray(phiGrid)
    cdef np.ndarray[double, ndim=1, mode="c"] c_zGrid = np.ascontiguousarray(zGrid)
    cdef np.ndarray[np.complex128_t, ndim=3, mode="c"] c_mod3d_RhoPhiZ = np.ascontiguousarray(mod3d_RhoPhiZ, dtype = np.complex128)
    return _forwardPt_CylinGrid(Map[Vector3d](centerPtXYZ),  
                            Map[Vector3d](emitDirectionXYZ),  
                            Map[Vector3d](receDirectionXYZ), 
                            Map[ArrayXd](c_rhoGrid),
                            Map[ArrayXd](c_phiGrid),
                            Map[ArrayXd](c_zGrid),
                            <COMPLEX128_t*> &c_mod3d_RhoPhiZ[0,0,0],
                            <size_t> intgralPtNum,
                            <double> offset,  <double> frequency,  <double> magMomnent,  <bint> IPflag)

cdef class cyEMICylin:
    cdef cEMIclass* _cthisPtr
    def __cinit__(self, 
                np.ndarray[np.float64_t] rhoGrid,
                np.ndarray[np.float64_t] phiGrid,
                np.ndarray[np.float64_t] zGrid,
                np.ndarray[np.float64_t, ndim=2,] configEmit,
                np.ndarray[np.float64_t, ndim=2,] configRece,
                np.ndarray[np.float64_t] configOffset,
                double sigmaFullSpace = 1e-2,
                double frequency =1e4,
                double magMomnent =1.0):
        cdef np.ndarray[np.float64_t, ndim=1, mode="c"] c_rhoGrid = np.ascontiguousarray(rhoGrid)
        cdef np.ndarray[np.float64_t, ndim=1, mode="c"] c_phiGrid = np.ascontiguousarray(phiGrid)
        cdef np.ndarray[np.float64_t, ndim=1, mode="c"] c_zGrid = np.ascontiguousarray(zGrid)
        cdef np.ndarray[np.float64_t, ndim=2, mode="c"] c_configEmit = np.ascontiguousarray(configEmit)
        cdef np.ndarray[np.float64_t, ndim=2, mode="c"] c_configRece = np.ascontiguousarray(configRece)
        cdef np.ndarray[np.float64_t, ndim=1, mode="c"] c_configOffset = np.ascontiguousarray(configOffset)

        self._cthisPtr = new cEMIclass(Map[ArrayXd](rhoGrid),
                                        Map[ArrayXd](phiGrid),
                                        Map[ArrayXd](zGrid),
                                        Map[MatrixXd](c_configEmit),
                                        Map[MatrixXd](c_configRece),
                                        Map[ArrayXd](c_configOffset), 
                                        sigmaFullSpace,frequency,magMomnent)
    def __dealloc__(self):
        del self._cthisPtr
    def __repr__(self):
        pass
    @property
    def ShowInfo(self):
        self._cthisPtr.Info()
    def setModProperty(self, np.ndarray[np.complex128_t, ndim=3] inputMod):
        cdef np.ndarray[np.complex128_t, ndim=3, mode="c"] c_inputMod = np.ascontiguousarray(inputMod, dtype = np.complex128)
        self._cthisPtr.setModPara(<COMPLEX128_t*> &c_inputMod[0,0,0], np.size(c_inputMod,0), np.size(c_inputMod,1), np.size(c_inputMod,2))
    def runPred(self):
        self._cthisPtr.runPredData()
    def getPredData(self, bool isIP):
        cdef np.ndarray[np.complex128_t, ndim=3, mode="c"] c_outField = np.ascontiguousarray(np.zeros((self._cthisPtr.configNum, self._cthisPtr.lenPhi, self._cthisPtr.lenZ), dtype = np.complex128))
        for idx in range(self._cthisPtr.configNum):
            self._cthisPtr.getPredData(Map[MatrixXcd](c_outField[idx]), <size_t>idx, <bool>isIP)
        return c_outField
        # cdef np.ndarray[np.complex128_t, ndim=3, mode="c"] outField = np.ascontiguousarray(np.zeros((self._cthisPtr.configNum, self._cthisPtr.lenPhi, self._cthisPtr.lenZ), dtype = np.complex128))
        # for idChan in range(self._cthisPtr.configNum):
        #     for idRow in range(self._cthisPtr.lenPhi):
        #         for idCol in range(self._cthisPtr.lenZ):
        #             outField[idChan,idRow,idCol] = self._cthisPtr.predData[idChan*(self._cthisPtr.lenPhi*self._cthisPtr.lenZ)+idRow*self._cthisPtr.lenZ+idCol]
        # return outField
        
    def genSens(self, isIP, intPtNum):
        self._cthisPtr.genSens(<bool> isIP, <size_t> intPtNum)
    def loadSens(self, np.ndarray[np.complex128_t, ndim=4] inputSens):
        cdef np.ndarray[np.complex128_t, ndim=4, mode="c"] c_inputSens = np.ascontiguousarray(inputSens, dtype = np.complex128)
        self._cthisPtr.loadSens(<COMPLEX128_t*> &c_inputSens[0,0,0,0], np.size(c_inputSens,0), np.size(c_inputSens,1), np.size(c_inputSens,2), np.size(c_inputSens,3))
    def getSens(self):
        cdef np.ndarray[np.complex128_t, ndim=4, mode="c"] sens = np.ascontiguousarray(np.zeros((self._cthisPtr.configNum, self._cthisPtr.lenRho ,self._cthisPtr.lenPhi, self._cthisPtr.lenZ), dtype = np.complex128))
        cdef size_t idSens
        for idC in range(self._cthisPtr.configNum):
            for idz in range(self._cthisPtr.lenRho):
                for idRow in range(self._cthisPtr.lenPhi):
                    for idCol in range(self._cthisPtr.lenZ):
                        idSens = idC*self._cthisPtr.lenRho*self._cthisPtr.lenPhiFFT*self._cthisPtr.lenZFFT+idz*self._cthisPtr.lenPhiFFT*self._cthisPtr.lenZFFT+idRow*self._cthisPtr.lenZFFT+idCol
                        sens[idC, idz, idRow, idCol] = self._cthisPtr.sens3d[idSens]
        return sens
    def initPredFFT(self):
        self._cthisPtr.initPredFFT()
    def setObsData(self, np.ndarray[np.complex128_t, ndim=3] obsData):
        #输入数据格式应该是（configNum, PhiNum, xNum）
        cdef np.ndarray[np.complex128_t, ndim=3, mode="c"] c_inData = np.ascontiguousarray(obsData)
        self._cthisPtr.setObsData(<COMPLEX128_t*> &c_inData[0,0,0], <size_t> np.size(c_inData,0), <size_t> np.size(c_inData,1), <size_t> np.size(c_inData,2))
    def setLambda(self, double lambdaRho, double lambdaPhi, double lambdaX, double lambdaM):
        self._cthisPtr.setLambda(lambdaRho, lambdaPhi, lambdaX, lambdaM)
    def inversion(self):
        self._cthisPtr.inversion()
    def multinaryInversion(self):
        self._cthisPtr.multinaryInversion()
    def getInvMod(self):
        cdef np.ndarray[np.complex128_t, ndim=3, mode="c"] model = np.ascontiguousarray(np.zeros((self._cthisPtr.lenRho ,self._cthisPtr.lenPhi, self._cthisPtr.lenZ), dtype = np.complex128))
        for idz in range(self._cthisPtr.lenRho):
            for idRow in range(self._cthisPtr.lenPhi):
                for idCol in range(self._cthisPtr.lenZ):
                    model[idz, idRow, idCol] = self._cthisPtr.invMod3d[idz*self._cthisPtr.lenPhiFFT*self._cthisPtr.lenZFFT+idRow*self._cthisPtr.lenZFFT+idCol]
        return model
