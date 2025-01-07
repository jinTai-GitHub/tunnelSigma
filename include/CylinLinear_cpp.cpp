#include "CylinLinear_cpp.h"
namespace CylinLinear{
EMICylin::EMICylin(){};
EMICylin::~EMICylin(){
};
/*参数设置==============================================================
参数设置==============================================================
参数设置==============================================================*/
EMICylin::EMICylin(Eigen::Map<Eigen::ArrayXd> rhoGrid, Eigen::Map<Eigen::ArrayXd> phiGrid,  Eigen::Map<Eigen::ArrayXd> zGrid, Eigen::Map<Eigen::MatrixXd> configEmit, Eigen::Map<Eigen::MatrixXd> configRece, Eigen::Map<Eigen::ArrayXd> configOffset, const double &sigmaFullSpace, const double &frequency, const double &magMomnent){
    this->cylinGrid.rhoGrid = rhoGrid;
    this->cylinGrid.phiGrid = phiGrid;
    this->cylinGrid.zGrid = zGrid;
    this->sigmaFullSpace = sigmaFullSpace;
    this->frequency = frequency;
    this->magMomnent = magMomnent;
    this->configEmit_XYZ = configEmit.transpose();/*python的数据是行优先，eigen是列优先*/
    this->configRece_XYZ = configRece.transpose();
    this->configOffset = configOffset;
    this->configNum = this->configOffset.size();

    /*数据初始化*/
    this->lenRho = this->cylinGrid.rhoGrid.size()-1;
    this->lenPhi = this->cylinGrid.phiGrid.size()-1;
    this->lenZ = this->cylinGrid.zGrid.size()-1;
    
    this->lenPhiFFT=this->lenPhi;
    this->lenZFFT=2*this->lenZ-1;
    this->startShiftZ = (size_t)(this->lenZ-1)/2;/*this->lenSensZ, 这里敏感度函数也为测区大小*/

    this->mod3d = new COMPLEX128_t[this->lenRho*this->lenPhiFFT*this->lenZFFT]();
    this->mod3dFD = new COMPLEX128_t[this->lenRho*this->lenPhiFFT*this->lenZFFT]();
    this->sens3d = new COMPLEX128_t[this->configNum* this->lenRho*this->lenPhiFFT*this->lenZFFT]();
    this->sens3dFD = new COMPLEX128_t[this->configNum* this->lenRho*this->lenPhiFFT*this->lenZFFT]();
    this->predData = new COMPLEX128_t[this->configNum* this->lenPhiFFT*this->lenZFFT]();
    this->predDataFD = new COMPLEX128_t[this->configNum* this->lenPhiFFT*this->lenZFFT]();//置为0，这个很重要！
    this->obsData =NULL;
    this->obsDataFD=NULL;
    this->invMod3d =NULL;/*设置观测数据的时候在创建内存*/
    this->invMod3dFD=NULL;/*设置观测数据的时候在创建内存*/
    // this->genSens(true, 3); /*先使用IP做实验 这个函数比较费时间*/
    // this->initPredFFT();
    }//endFunc
void EMICylin::Info(){
    std::cout<<"================================================="<<std::endl;
    std::cout<<"EMICylin Info-cellNum:"<<(this->cylinGrid.rhoGrid.size()-1)*(this->cylinGrid.phiGrid.size()-1)*(this->cylinGrid.zGrid.size()-1)<<std::endl;
    std::cout<<"    rhoGridLen:"<<this->cylinGrid.rhoGrid.size()<<", start:"<<this->cylinGrid.rhoGrid[0]<<", end:"<<this->cylinGrid.rhoGrid[this->cylinGrid.rhoGrid.size()-1]<<std::endl;

    std::cout<<"    phiGridLen:"<<this->cylinGrid.phiGrid.size()<<", start:"<<this->cylinGrid.phiGrid[0]<<", end:"<<this->cylinGrid.phiGrid[this->cylinGrid.phiGrid.size()-1]<<std::endl;

    std::cout<<"    zGridLen:"<<this->cylinGrid.zGrid.size()<<", start:"<<this->cylinGrid.zGrid[0]<<", end:"<<this->cylinGrid.zGrid[this->cylinGrid.zGrid.size()-1]<<std::endl;

    std::cout<<"sourceInfo: frequency:"<<this->frequency<<",\t moment:"<<this->magMomnent<<std::endl;
    std::cout<<"================================================="<<std::endl;
}//endFunc;
void EMICylin::setModPara(COMPLEX128_t* modArrRhoPhiX, size_t layerN, size_t lineN, size_t cubeN){
    if(layerN== this->lenRho && lineN== this->lenPhi && cubeN== this->lenZ){
        for(size_t idz=0;idz<layerN;++idz){/*rho方向*/
            for(size_t idy=0;idy<lineN;++idy){/*phi方向*/
                for(size_t idx=0;idx<cubeN;++idx){ /*z方向*/
                    this->mod3d[idz*this->lenPhiFFT*this->lenZFFT+idy*this->lenZFFT+idx]=modArrRhoPhiX[idz*lineN*cubeN+idy*cubeN+idx];
                }
            }
        }//endfor
    }else{
        std::cout<<"ERROR Input mod3d size!"<<std::endl;
    }
}//endFunc

/*正演计算==============================================================*/
void EMICylin::initPredFFT(){
    int rank =2;
    //每个矩阵是 5*6， 5组，每组6个连续的
    int n[] = {(int)this->lenPhiFFT, (int) this->lenZFFT};
    int idist = n[0]*n[1], odist = n[0]*n[1];
    int istride  = 1, ostride =1; /* array is contiguous in memory */
    int *inembed = n, *onembed = n;
    int fftNUM_sens = (int) this->lenRho*this->configNum;
    int fftNUM_mod = (int) this->lenRho;
    int fftNUM_data = this->configNum; //只有一条线，转一下是一个下一行数据, 做的是二维FFT，因此一个装置只有一个FFTd, 只有装置类型数量的组数
    this->modFFT = fftw_plan_many_dft(rank,  n,  fftNUM_mod,
                            reinterpret_cast<fftw_complex*> (&this->mod3d[0]), inembed,
                            istride,  idist,
                            reinterpret_cast<fftw_complex*> (&this->mod3dFD[0]), onembed,
                            ostride,  odist,
                            FFTW_FORWARD, FFTW_MEASURE);
    this->sensFFT = fftw_plan_many_dft(rank,  n,  fftNUM_sens,
                            reinterpret_cast<fftw_complex*> (&this->sens3d[0]), inembed,
                            istride,  idist,
                            reinterpret_cast<fftw_complex*> (&this->sens3dFD[0]), onembed,
                            ostride,  odist,
                            FFTW_FORWARD, FFTW_MEASURE);
    this->predIFFT = fftw_plan_many_dft(rank,  n,  fftNUM_data,
                            reinterpret_cast<fftw_complex*> (&this->predDataFD[0]), inembed,
                            istride,  idist,
                            reinterpret_cast<fftw_complex*> (&this->predData[0]), onembed,
                            ostride,  odist,
                            FFTW_BACKWARD, FFTW_MEASURE);
}//endFunc
void EMICylin::runPredData(){
    // this->genSens(true, 1); /*先使用IP做实验 这个函数比较费时间*/
    /*数据做 FFT 变换*/
    fftw_execute(this->modFFT);
    fftw_execute(this->sensFFT);
    /*在频率域做乘法*/
    size_t lenRho = this->lenRho;
    size_t lenPhi = this->lenPhiFFT;
    size_t lenZ = this->lenZFFT;
    size_t shiftLayer = lenZ*lenPhi, shiftChannel = lenRho*lenZ*lenPhi;

    size_t sizeData = this->configNum* lenPhi*lenZ;
    for(size_t idx=0; idx<sizeData; ++idx){
        this->predDataFD[idx]=0.0;
    }
    for(size_t idC=0; idC<(size_t)this->configNum; ++idC){
        for(size_t idRho = 0; idRho<lenRho; ++idRho){
            for(size_t idPhi = 0; idPhi<lenPhi; ++idPhi){
                for(size_t idx =0; idx<lenZ;++idx){
                    this->predDataFD[idC*shiftLayer+idPhi*lenZ+idx] += this->mod3dFD[idRho*shiftLayer+idPhi*lenZ+idx]*this->sens3dFD[idC*shiftChannel+idRho*shiftLayer+idPhi*lenZ+idx];
                }//endFor4
            }//endFor3
        }//endFor2
    }//endFor1
    /*IFFT 然后除以长度*/
    fftw_execute(this->predIFFT);
    double FFTdiv_Value = lenPhi*lenZ;
    //revise the data in space domain
    for(size_t idz = 0; idz<sizeData; ++idz){
        this->predData[idz]/=(FFTdiv_Value);
    }
}//endFunc
void EMICylin::genSens(bool isMagnetic, const size_t &intPtNum){
/*坐标旋转矩阵*/
Eigen::Matrix<double, 3, 3, Eigen::RowMajor> circShiftMat;
circShiftMatrix(Eigen::Map<Eigen::MatrixXd>(&circShiftMat(0), circShiftMat.rows(), circShiftMat.cols()), 1);/*逆变换是这个矩阵的转置 xyz=> yzx*/

// 使用三重高斯积分
Eigen::VectorXd x0(intPtNum), w0(intPtNum), wrapRho(intPtNum),wrapPhi(intPtNum),wrapZ(intPtNum);
getGaussPt(Eigen::Map<Eigen::VectorXd>(&x0[0], intPtNum),
            Eigen::Map<Eigen::VectorXd>(&w0[0], intPtNum) );//算出高斯点和权重
/*准备需要计算的参数========================================================
==========================================================================
*/
Eigen::Vector3cd emitCellField_XYZ, receCellField_XYZ; /*敏感度函数分子的两个项目*/
Eigen::Vector3cd HpXYZ; /*一次场*/
COMPLEX128_t Hp_single;
Eigen::Vector3d relaRece_XYZ; /*每个单元在计算的时候的相对坐标*/
double volumRho, volumZ, volumPhi, lenRho;
COMPLEX128_t elemSens=0.0; /*单元提供的响应*/
double omega = 2.0*M_PI*this->frequency;
double mur = 1.0; 
double mu = M_mu0*mur;
Eigen::Vector3d emitrer_XYZ,receptor_XYZ,RTET_XYZ;
COMPLEX128_t paraC; //需要乘上这个, 主要是一次场和别的信息

Eigen::Vector3d cellLoc_Cylin;/*每个单元的坐标，多种格式*/
Eigen::Vector3d cellLoc_CylinXYZ;//巷道柱坐标转化的XYZ，与实际的有偏差
Eigen::Vector3d cellLoc_XYZ; //X为巷道延伸方向，Y为水平方向，Z为深度方向
size_t rhoLen = this->cylinGrid.rhoGrid.size()-1;
size_t gridPhiLen = this->cylinGrid.phiGrid.size()-1;
size_t gridZLen = this->cylinGrid.zGrid.size()-1;
COMPLEX128_t k = sqrt(-1i*omega*mu*sigmaFullSpace +omega*omega *mu *M_epsilon0);
COMPLEX128_t kr,ikr;
Eigen::Vector3d emitDirectionXYZ, receDirectionXYZ; //收发装置的方向

// COMPLEX128_t IPOPtes;
/*准备需要计算的参数========================================================
==========================================================================*/
for(size_t idC=0; idC< (size_t)this->configNum; ++idC){
    /*这一个部分可以调整对应仪器不同的姿态*/
    emitrer_XYZ << -0.5*this->configOffset.coeffRef(idC), 0.0, 0.0;
    receptor_XYZ <<  0.5*this->configOffset.coeffRef(idC), 0.0, 0.0;//接收线圈位置
    RTET_XYZ = receptor_XYZ-emitrer_XYZ;
    if(this->configNum<2){
        emitDirectionXYZ = this->configEmit_XYZ;//发射线圈方向
        receDirectionXYZ = this->configRece_XYZ;//接收线圈方向
    }else{
        emitDirectionXYZ = this->configEmit_XYZ.row(idC);//发射线圈方向
        receDirectionXYZ = this->configRece_XYZ.row(idC);//接收线圈方向
    }
    /*除以一次场Hp转化为IP-OP,mu=mu0*/
    if(isMagnetic){/*IP*/
    paraC = -1.0*(4.0*M_PI*std::pow(this->configOffset(idC), 3.0))/this->magMomnent;/*1/Hp*/
    /*New 任意方向的收发线圈一次场AnyDirection, 使用线圈位置的最大场，不再是线圈位置的方向的场*/
    // greenFuncField(Eigen::Map<Eigen::Vector3d>(&emitDirectionXYZ[0]),Eigen::Map<Eigen::Vector3d> (&RTET_XYZ[0]),Eigen::Map<Eigen::Vector3cd> (&HpXYZ[0]), this->sigmaFullSpace, frequency, magMomnent, true);
    // Hp_single = std::abs(HpXYZ[0])>std::abs(HpXYZ[1])?HpXYZ[0]:HpXYZ[1];
    // Hp_single = std::abs(Hp_single)>std::abs(HpXYZ[2])?Hp_single:HpXYZ[2];
    // paraC =1.0/Hp_single;

    }else{/*OP*/
    kr = k*this->configOffset(idC);
    ikr= 1.0i*kr;
    paraC = -1.0*(4.0*M_PI*std::pow(this->configOffset(idC), 3.0))/(this->magMomnent*(1.0+ikr-kr*kr)*std::exp(-1.0*ikr));
    paraC = paraC/(1.0i*omega*mu);/*磁流源带来的一项*/
    /*New 任意方向的收发线圈一次场AnyDirection, 没有意义，因为不同的线圈都是用的同一个Hp*/
    // greenFuncField(Eigen::Map<Eigen::Vector3d>(&emitDirectionXYZ[0]),Eigen::Map<Eigen::Vector3d> (&RTET_XYZ[0]),Eigen::Map<Eigen::Vector3cd> (&HpXYZ[0]),this->sigmaFullSpace, frequency, magMomnent, true);
    // std::cout<<"    ETdir(ET):"<<emitDirectionXYZ.transpose()<<std::endl;
    // std::cout<<"    RTdir(RT):"<<receDirectionXYZ.transpose()<<std::endl;
    // std::cout<<"    HpField(RT):"<<HpXYZ.transpose()<<std::endl;
    // paraC =1.0/HpXYZ.dot(receDirectionXYZ);
    // Hp_single = std::abs(HpXYZ[0])>std::abs(HpXYZ[1])?HpXYZ[0]:HpXYZ[1];
    // Hp_single = std::abs(Hp_single)>std::abs(HpXYZ[2])?Hp_single:HpXYZ[2];
    // paraC =1.0/Hp_single;
    // paraC = paraC/(1.0i*omega*mu);
    // std::cout<<"    paraC(new):"<<paraC<<std::endl;
    
    }
    for(size_t idrho=0; idrho< rhoLen; ++idrho){
        volumRho =std::fabs(this->cylinGrid.rhoGrid[idrho+1] - this->cylinGrid.rhoGrid[idrho]);//rho方向长度
        lenRho = 0.5*(this->cylinGrid.rhoGrid[idrho+1] + this->cylinGrid.rhoGrid[idrho]);//该单元对应的半径rho
        for(size_t idphi=0; idphi< gridPhiLen; ++idphi){
            volumPhi = lenRho*std::fabs(this->cylinGrid.phiGrid[idphi+1]-this->cylinGrid.phiGrid[idphi]);//phi方向长度 partB

            for(size_t idz=0; idz< gridZLen; ++idz){
                volumZ = std::fabs(this->cylinGrid.zGrid[idz+1] - this->cylinGrid.zGrid[idz]);//z方向长度
                //===================================================================
                // 高斯积分
                //计算积分点坐标
                wrapGaussPt(Eigen::Map<Eigen::VectorXd> (&x0[0], intPtNum), 
                            Eigen::Map<Eigen::VectorXd> (&wrapRho[0], intPtNum),
                            this->cylinGrid.rhoGrid[idrho], this->cylinGrid.rhoGrid[idrho+1] );
                wrapGaussPt(Eigen::Map<Eigen::VectorXd> (&x0[0], intPtNum), 
                            Eigen::Map<Eigen::VectorXd> (&wrapPhi[0], intPtNum),
                            this->cylinGrid.phiGrid[idphi], this->cylinGrid.phiGrid[idphi+1] );
                wrapGaussPt(Eigen::Map<Eigen::VectorXd> (&x0[0], intPtNum), 
                            Eigen::Map<Eigen::VectorXd> (&wrapZ[0], intPtNum),
                            this->cylinGrid.zGrid[idz], this->cylinGrid.zGrid[idz+1] );
                // 使用三重高斯积分
                elemSens=0.0;
                //这里乘一个负号是因为公式里面敏感度函数输入是-r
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
                                        this->sigmaFullSpace, frequency, magMomnent, isMagnetic);
                            relaRece_XYZ = cellLoc_XYZ-receptor_XYZ;
                            greenFuncField(Eigen::Map<Eigen::Vector3d> (&receDirectionXYZ[0]),
                                        Eigen::Map<Eigen::Vector3d> (&relaRece_XYZ[0]),
                                        Eigen::Map<Eigen::Vector3cd> (&receCellField_XYZ[0]),
                                        this->sigmaFullSpace, frequency, 1.0, isMagnetic);
                            if(isMagnetic){/*IP*/
                            elemSens += w0[lpPhi]*w0[lpRho]*w0[lpZ]*emitCellField_XYZ.dot(receCellField_XYZ);
                            }else{/*OP*/
                            elemSens += w0[lpPhi]*w0[lpRho]*w0[lpZ]*(emitCellField_XYZ.dot(receCellField_XYZ));
                            }

                        }//lpGaussInt
                    }//lpGaussInt
                }//lpGaussInt
                /*这里需要乘上单元模型参数和一次场参数*/
                if(isMagnetic){/*IP*/
                this->sens3d[idC*rhoLen*this->lenPhiFFT*this->lenZFFT+idrho*this->lenPhiFFT*this->lenZFFT+idphi*this->lenZFFT+idz] = 
                            (elemSens*paraC*(volumRho*volumZ*volumPhi/8.0)*1e6).real();//1e6是
                            }else{/*OP*/
                this->sens3d[idC*rhoLen*this->lenPhiFFT*this->lenZFFT+idrho*this->lenPhiFFT*this->lenZFFT+idphi*this->lenZFFT+idz] = 
                            (elemSens*paraC*(volumRho*volumZ*volumPhi/8.0)*1e6).imag();//1e6是
                            }
            }//end for idz
        }//end for idphi
    }//end for idrho
}//endFor idChannel
}
void EMICylin::loadSens(COMPLEX128_t *inSensPtr, size_t configNum, size_t lenRho, size_t lenPhi, size_t lenZ){
    if(configNum== this->configNum && lenRho== this->lenRho && lenPhi== this->lenPhi && lenZ ==this->lenZ){
        size_t configShift = lenRho*lenPhi*lenZ;
        size_t layerShift = lenPhi*lenZ;
        size_t configShiftFFT = this->lenRho*this->lenPhiFFT*this->lenZFFT;
        size_t layerShiftFFT = this->lenPhiFFT*this->lenZFFT;
        for(size_t idC=0; idC<this->configNum;++idC){
            for(size_t idz=0;idz<lenRho;++idz){/*rho方向*/
                for(size_t idy=0;idy<lenPhi;++idy){/*phi方向*/
                    for(size_t idx=0;idx<lenZ;++idx){ /*z方向*/
                        this->sens3d[idC*configShiftFFT+idz*layerShiftFFT+idy*this->lenZFFT+idx]=inSensPtr[idC*configShift+idz*layerShift+idy*lenZ+idx];
                    }
                }
            }//endfor
        }//endfor
    }else{
        std::cout<<"ERROR Input inSensPtr size!"<<std::endl;
    }
}
// end Func
void EMICylin::getPredData(Eigen::Map<Eigen::MatrixXcd> outData, size_t configID, bool isIP){
    for(size_t idPhi=0; idPhi<this->lenPhi; ++idPhi){
        for(size_t idz=0; idz<this->lenZ; ++idz){
            /*这里idz和idPhi反了但是没错，因为python和Eigen的矩阵格式不一样。似乎*/
            outData(idz,idPhi)=this->predData[configID*this->lenPhiFFT*this->lenZFFT+idPhi*this->lenZFFT+idz+this->startShiftZ];
            /*需要偏移到测区this->startShiftZ*/
        // outData(idz,idC) = this->predData[idC*this->lenZ+idz];
    }}
};

/*inversion=============================================================*/
void EMICylin::setObsData(COMPLEX128_t* obsData, size_t configNum, size_t phiNum, size_t xNum)
{
    if(this->lenPhi != phiNum or this->lenZ != xNum or this->configNum!=configNum){
        std::cout<<"obsData shape is not equal to grid!!!"<<std::endl;
        return;
    }else{
        // obsData 应该是 (configNum, phiNum, xNum)的矩阵, channelN优先，xNum内存上连续
        size_t sizeAllData =this->configNum* this->lenPhiFFT* this->lenZFFT;
        size_t layerSize = this->lenPhiFFT* this->lenZFFT;
        if(!this->obsData){this->obsData = new COMPLEX128_t[sizeAllData]();}
        if(!this->obsDataFD){this->obsDataFD = new COMPLEX128_t[sizeAllData]();}
        for(size_t idC=0;idC<this->configNum;++idC){
            for(size_t idPhi=0; idPhi<this->lenPhi;++idPhi){
                for(size_t idX=0; idX<this->lenZ;++idX){
                    this->obsData[idC*layerSize+idPhi*this->lenZFFT+idX+this->startShiftZ] = obsData[idC*phiNum*xNum+idPhi*xNum+idX];
                    /*需要偏移到测区 this->startShiftZ*/
                }//endFor
            }//endFor
        }//endFor
        
        //转化到到频率域的傅里叶变换的plan
        int rank =2;
        int n[] = {(int) this->lenPhiFFT, (int) this->lenZFFT};
        int idist = n[0]*n[1], odist = n[0]*n[1];
        int istride  = 1, ostride =1; /* array is contiguous in memory */
        int *inembed = n, *onembed = n;
        int fftNUM_data = this->configNum; //只有一条线，转一下是一个下一行数据,只有装置类型数量的组数
        fftw_plan obsFFT = fftw_plan_many_dft(rank,  n,  fftNUM_data,
                                reinterpret_cast<fftw_complex*> (&this->obsData[0]), inembed,
                                istride,  idist,
                                reinterpret_cast<fftw_complex*> (&this->obsDataFD[0]), onembed,
                                ostride,  odist,
                                FFTW_FORWARD, FFTW_ESTIMATE);
        fftw_execute(obsFFT);
        /*既然设置了观测数据，那肯定是想要做反演了，把反演的FFT也初始化了*/
        int fftNUM_mod = (int) this->lenRho;
        if(!this->invMod3d){this->invMod3d = new COMPLEX128_t[this->lenRho*this->lenPhiFFT*this->lenZFFT]();}
        if(!this->invMod3dFD){this->invMod3dFD = new COMPLEX128_t[this->lenRho*this->lenPhiFFT*this->lenZFFT]();}
        this->invModIFFT = fftw_plan_many_dft(rank,  n,  fftNUM_mod,
                        reinterpret_cast<fftw_complex*> (&this->invMod3dFD[0]), inembed,
                        istride,  idist,
                        reinterpret_cast<fftw_complex*> (&this->invMod3d[0]), onembed,
                        ostride,  odist,
                        FFTW_BACKWARD, FFTW_MEASURE);
    }//endIF
}
void EMICylin::setLambda(double lambdaRho, double lambdaPhi, double lambdaX, double lambdaM){     
    this->lambdaRho = lambdaRho;//全局设置
    this->lambdaPhi = lambdaPhi;
    this->lambdaX = lambdaX;
    this->lambdaM = lambdaM;
}
// endFunc
void EMICylin::genDiracVec()
{
    //根据内部数据生成矩阵以及矩阵的频率
    this->diracVecX = new COMPLEX128_t[this->lenZFFT]();//filled zero
    this->diracVecXFD = new COMPLEX128_t[this->lenZFFT]();//filled zero
    this->diracVecPhi = new COMPLEX128_t[this->lenPhiFFT]();//filled zero
    this->diracVecPhiFD = new COMPLEX128_t[this->lenPhiFFT]();//filled zero
    // assign data to diracVec
    *(this->diracVecX+0) = 1.0;
    *(this->diracVecX+1) = -1.0;//s(1)=-1
    *(this->diracVecPhi+0) = 1.0;
    *(this->diracVecPhi+1) = -1.0;//s(1)=-1
    // gen Dirac func in freq domain
    fftw_plan planDiracX = fftw_plan_dft_1d(this->lenZFFT,
                        reinterpret_cast<fftw_complex*> (&this->diracVecX[0]), reinterpret_cast<fftw_complex*> (&this->diracVecXFD[0]),
                        FFTW_FORWARD,
                        FFTW_ESTIMATE);// FFTW_ESTIMATE. FFTW_MEASURE
    fftw_plan planDiracPhi = fftw_plan_dft_1d(this->lenPhiFFT,
                        reinterpret_cast<fftw_complex*> (&this->diracVecPhi[0]), reinterpret_cast<fftw_complex*> (&this->diracVecPhiFD[0]),
                        FFTW_FORWARD,
                        FFTW_ESTIMATE);// FFTW_ESTIMATE. FFTW_MEASURE
    fftw_execute(planDiracX);
    fftw_execute(planDiracPhi);
}//endFunc
void EMICylin::genSmoothMatrix(){
    //x方向是数组连续的元素做差
    size_t matSize = this->lenRho; /*不考虑模型中的零空间*/
    size_t rowSizeX = this->lenRho-1;
    this->matSmooth_L.resize(rowSizeX, matSize);
    // assign data
    for(size_t idrow=0; idrow<rowSizeX;++idrow){//没有最后一行
            this->matSmooth_L.coeffRef(idrow, idrow) += 1.0;
            this->matSmooth_L.coeffRef(idrow, idrow+1) += -1.0;
    }
    //L**2=> LTL
    this->matSmooth_LtL.resize(matSize,matSize);
    this->matSmooth_LtL.reserve(Eigen::VectorXi::Constant(matSize, 15));
    this->matSmooth_LtL = Eigen::SparseMatrix<COMPLEX128_t, Eigen::RowMajor>(this->matSmooth_L.transpose())*this->matSmooth_L;
}
// endFunc
void EMICylin::genRhoMatrix()
{
    size_t matSize =  this->lenRho;/*不考虑模型中的零空间*/
    this->matRho_D.resize(matSize,matSize);
    this->matRho_D.reserve(Eigen::VectorXi::Constant(matSize, 3));
    // assign data
    for(size_t idOut=0; idOut<this->lenRho; ++idOut){
        this->matRho_D.coeffRef(idOut,idOut) = this->cylinGrid.rhoGrid.coeffRef(idOut+1)-this->cylinGrid.rhoGrid.coeffRef(idOut);
    }
    //L**2=> LTL
    this->matRho_DtD = Eigen::SparseMatrix<COMPLEX128_t, Eigen::RowMajor>(this->matRho_D.transpose())*this->matRho_D;
}//endFunc

void EMICylin::inversion(){
    size_t modelSize = this->lenRho*this->lenPhiFFT*this->lenZFFT;
    /*初始化反演结果*/
    std::cout<<"初始化反演结果(置为0)..."<<std::endl;
    for(size_t idx=0; idx<modelSize; ++idx){
        this->invMod3dFD[idx]=0.0;
    }
    /*准备反演的正则化矩阵*/
    std::cout<<"准备反演的正则化矩阵genDiracVec..."<<std::endl;
    this->genDiracVec();
    std::cout<<"准备反演的正则化矩阵genSmoothMatrix..."<<std::endl;
    this->genSmoothMatrix();
    std::cout<<"准备反演的正则化矩阵genRhoMatrix..."<<std::endl;
    this->genRhoMatrix();
    std::cout<<"准备深度加权矩阵genMoreRegularization..."<<std::endl;
    this->genMoreRegularization();

    size_t matSize = this->lenRho;
    /*模型最小化约束<每个波数里面模型最小化>*/
    std::cout<<"模型最小化约束..."<<std::endl;
    this->regularMin = Eigen::MatrixXd::Identity(matSize,matSize);
    /*模型深度方向光滑*/
    std::cout<<"模型深度方向光滑..."<<std::endl;
    this->regularSmoothRho = Eigen::SparseMatrix<COMPLEX128_t, Eigen::RowMajor>(this->matRho_D.transpose()*this->matSmooth_LtL*this->matRho_D);
    /*另外两个方向的光滑项模型在每个波数中会改变，不在这里生成*/

    /*invert in freq domain*/
    //按顺序计算
    std::cout<<"按顺序计算各个波数..."<<std::endl;
    for(size_t idPhi=0; idPhi<this->lenPhiFFT; ++idPhi ){
        for(size_t idX=0; idX<this->lenZFFT; ++idX ){
            this->loopM = this->lambdaM;//微调
            this->loopX = this->lambdaX;
            this->loopPhi = this->lambdaPhi;
            this->loopRho = this->lambdaRho;
            this->invWaveNum(idPhi, idX);
            // this->multiParaInv_kxkyDomain(idPhi, idX);
        }
    }

    /*backward*/
    fftw_execute(this->invModIFFT);
    /*逆变换之后要除以变换矩阵大小; div the size of matrix;*/
    size_t modSize = this->lenRho*this->lenPhiFFT*this->lenZFFT;
    double IFFTdivValue = this->lenPhiFFT*this->lenZFFT;
    for(size_t idm =0; idm<modSize; ++idm){
        this->invMod3d[idm]/=IFFTdivValue;
    }
    this->regularMin.resize(0,0);//可以不重复生成的
    this->regularSmoothRho.resize(0,0);//
}

void EMICylin::invWaveNum(size_t idKPhi, size_t idKX){
    /*init inversion data*/
    size_t matSize = this->lenRho;
    size_t idShiftInEachLayer = idKPhi*this->lenZFFT+idKX;
    COMPLEX128_t* Gmat = new COMPLEX128_t[this->configNum*matSize]();/*该波数配置下的敏感度函数 Gx-y*/
    COMPLEX128_t* obsKFD = new COMPLEX128_t[this->configNum]();/*该波数配置下的观测数据*/
    /*赋值 Gmat 与 obsKFD*/
    size_t shiftLayer = this->lenPhiFFT*this->lenZFFT;
    size_t sensShiftChannel = this->lenRho*shiftLayer;/*每个通道是一个三维矩阵的敏感度*/
    for(size_t idC=0; idC<this->configNum; ++idC){
        for(size_t idRho=0; idRho<this->lenRho; ++idRho){
            *(Gmat+idC*this->lenRho+ idRho) = *(this->sens3dFD + idC*sensShiftChannel+idRho*shiftLayer+ idShiftInEachLayer);/*这个波数的敏感度矩阵*/
        }//endfor
        obsKFD[idC] = this->obsDataFD[idC*shiftLayer+idShiftInEachLayer];/*这个波数的观测数据*/
    }//endfor

    /*转化为eigen3矩阵*/
    Eigen::Map<Eigen::Matrix<COMPLEX128_t, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>> GmatEigen(Gmat,this->configNum, matSize); // trans to eigen3
    Eigen::Map<Eigen::Matrix<COMPLEX128_t, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>> obsKFDEigen(obsKFD, this->configNum, 1); // trans to eigen3

    // GmatEigen = GmatEigen*this->depthW;/*深度加权 depth Weight*/

    /*正则化矩阵项目*/
    Eigen::SparseMatrix<COMPLEX128_t, Eigen::RowMajor> reguMats = 
    this->loopPhi*this->loopPhi*this->diracVecPhiFD[idKPhi]*this->diracVecPhiFD[idKPhi]*this->matRho_DtD \
    + this->loopX*this->loopX*this->diracVecXFD[idKX]*this->diracVecXFD[idKX]*this->matRho_DtD \
    + this->loopRho*this->loopRho*this->matRho_D.transpose()*this->matSmooth_LtL*this->matRho_D \
    + this->loopM*this->loopM*this->matRho_DtD*this->regularMin;

    /*slove linSystem in MUMPS START*/ 
    Eigen::SparseMatrix<COMPLEX128_t> matA = (GmatEigen.transpose()*GmatEigen+reguMats);
    Eigen::Matrix<COMPLEX128_t, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> GT_dot_obs_FD;
    GT_dot_obs_FD = GmatEigen.transpose()*obsKFDEigen;
    COMPLEX128_t* outData= new COMPLEX128_t[matSize]();/*也是降维后的结果*/
    COMPLEX128_t* rhsData = GT_dot_obs_FD.data();
    /*############################################  method 2*/
    MUMPSEigen3(Eigen::Map<Eigen::SparseMatrix<COMPLEX128_t>>(matA.rows(),matA.cols(), 
                matA.nonZeros(), matA.outerIndexPtr(), matA.innerIndexPtr(), matA.valuePtr()),
                Eigen::Map<Eigen::VectorXcd>(outData, matSize),
                Eigen::Map<Eigen::VectorXcd>(rhsData, matSize),
                false);
    /*############################################  method end*/

    /*把反演结果组装还原到全局*/
    for(size_t idRho=0; idRho<this->lenRho; ++idRho){
        this->invMod3dFD[idRho*shiftLayer + idShiftInEachLayer] = outData[idRho];
    }

    /*输出各项的加权*/
    // double RMS_d, RMS_mx, RMS_mPhi, RMS_mRho, RMS_m;
    // Eigen::Map<Eigen::Matrix<COMPLEX128_t, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>> modFD(outData, this->configNum, 1);
    // RMS_d = (GmatEigen.transpose()*GmatEigen*modFD-GmatEigen.transpose()*obsKFDEigen).squaredNorm()/this->configNum;
    // RMS_mx = (this->diracVecXFD[idKPhi]*this->diracVecXFD[idKPhi]*this->matRho_DtD*modFD).squaredNorm()/this->configNum;
    // RMS_mPhi = (this->diracVecPhiFD[idKPhi]*this->diracVecPhiFD[idKPhi]*this->matRho_DtD*modFD).squaredNorm()/this->configNum;
    // RMS_mRho = (this->matRho_D.transpose()*this->matSmooth_LtL*this->matRho_D*modFD).squaredNorm()/this->configNum;
    // RMS_m = (this->matRho_DtD*this->depthW*this->regularMin*modFD).squaredNorm()/this->configNum;
    // std::cout<<"("<< idKPhi<<", "<<idKX<<"), RMS_d:"<<RMS_d<<", Rho:"<<RMS_mRho<<", Phi:"<<RMS_mPhi<<", x:"<<RMS_mx<<", m:"<<RMS_m<<std::endl;
    /*释放内存！！！*/
    delete[] Gmat;
    delete[] obsKFD;
    delete[] outData;
    matA.resize(0,0);
    GT_dot_obs_FD.resize(0,0);
    reguMats.resize(0,0);
}//endFunc
void EMICylin::invWaveNumLoop(size_t idKPhi, size_t idKX){
    /*init inversion data*/
    size_t matSize = this->lenRho;
    size_t idShiftInEachLayer = idKPhi*this->lenZFFT+idKX;
    COMPLEX128_t* Gmat = new COMPLEX128_t[this->configNum*matSize]();/*该波数配置下的敏感度函数 Gx-y*/
    COMPLEX128_t* obsKFD = new COMPLEX128_t[this->configNum]();/*该波数配置下的观测数据*/
    /*赋值 Gmat 与 obsKFD*/
    size_t shiftLayer = this->lenPhiFFT*this->lenZFFT;
    size_t sensShiftChannel = this->lenRho*shiftLayer;/*每个通道是一个三维矩阵的敏感度*/
    for(size_t idC=0; idC<this->configNum; ++idC){
        for(size_t idRho=0; idRho<this->lenRho; ++idRho){
            *(Gmat+idC*this->lenRho+ idRho) = *(this->sens3dFD + idC*sensShiftChannel+idRho*shiftLayer+ idShiftInEachLayer);/*这个波数的敏感度矩阵*/
        }//endfor
        obsKFD[idC] = this->obsDataFD[idC*shiftLayer+idShiftInEachLayer];/*这个波数的观测数据*/
    }//endfor

    /*转化为eigen3矩阵*/
    Eigen::Map<Eigen::Matrix<COMPLEX128_t, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>> GmatEigen(Gmat,this->configNum, matSize); // trans to eigen3
    Eigen::Map<Eigen::Matrix<COMPLEX128_t, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>> obsKFDEigen(obsKFD, this->configNum, 1); // trans to eigen3

    // GmatEigen = GmatEigen*this->depthW;/*深度加权 depth Weight*/

    /*正则化矩阵项目*/
    Eigen::SparseMatrix<COMPLEX128_t, Eigen::RowMajor> reguMats = 
    this->loopPhi*this->loopPhi*this->diracVecPhiFD[idKPhi]*this->diracVecPhiFD[idKPhi]*this->matRho_DtD \
    + this->loopX*this->loopX*this->diracVecXFD[idKX]*this->diracVecXFD[idKX]*this->matRho_DtD \
    + this->loopRho*this->loopRho*this->matRho_D.transpose()*this->matSmooth_LtL*this->matRho_D \
    + this->loopM*this->loopM*this->matRho_DtD*this->depthW*this->regularMin;

    /*slove linSystem in MUMPS START*/ 
    Eigen::SparseMatrix<COMPLEX128_t> matA = (GmatEigen.transpose()*GmatEigen+reguMats);
    Eigen::Matrix<COMPLEX128_t, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> GT_dot_obs_FD;
    GT_dot_obs_FD = GmatEigen.transpose()*obsKFDEigen;
    COMPLEX128_t* outData= new COMPLEX128_t[matSize]();/*也是降维后的结果*/
    COMPLEX128_t* rhsData = GT_dot_obs_FD.data();
    /*############################################  method 2*/
    MUMPSEigen3(Eigen::Map<Eigen::SparseMatrix<COMPLEX128_t>>(matA.rows(),matA.cols(), 
                matA.nonZeros(), matA.outerIndexPtr(), matA.innerIndexPtr(), matA.valuePtr()),
                Eigen::Map<Eigen::VectorXcd>(outData, matSize),
                Eigen::Map<Eigen::VectorXcd>(rhsData, matSize),
                false);
    /*############################################  method end*/

    /*把反演结果组装还原到全局*/
    for(size_t idRho=0; idRho<this->lenRho; ++idRho){
        this->invMod3dFD[idRho*shiftLayer + idShiftInEachLayer] = outData[idRho];
    }

    /*输出各项的加权*/
    double RMS_d, RMS_mx, RMS_mPhi, RMS_mRho, RMS_m, grow=4.0, increase = 0.3;
    Eigen::Map<Eigen::Matrix<COMPLEX128_t, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>> modFD(outData, this->configNum, 1);
    RMS_d = (GmatEigen.transpose()*GmatEigen*modFD-GmatEigen.transpose()*obsKFDEigen).squaredNorm()/this->configNum;
    RMS_mx = (this->diracVecXFD[idKPhi]*this->diracVecXFD[idKPhi]*this->matRho_DtD*modFD).squaredNorm()/this->configNum;
    RMS_mPhi = (this->diracVecPhiFD[idKPhi]*this->diracVecPhiFD[idKPhi]*this->matRho_DtD*modFD).squaredNorm()/this->configNum;
    RMS_mRho = (this->matRho_D.transpose()*this->matSmooth_LtL*this->matRho_D*modFD).squaredNorm()/this->configNum;
    RMS_m = (this->matRho_DtD*this->depthW*this->regularMin*modFD).squaredNorm()/this->configNum;
    /*动态调整lamda*/
    bool ReRUN = false;
    if (RMS_d>1e-4 or RMS_mPhi >1e-4 or RMS_mRho >1e-4 or RMS_m >1e-4){
        this->loopX*=increase;
        ReRUN=true;
    }
    if (RMS_d>1e-4 or RMS_mx >1e-4 or RMS_mRho >1e-4 or RMS_m >1e-4){
        this->loopPhi*=increase;
        ReRUN=true;
    }
    if (RMS_d>1e-4 or RMS_mx >1e-4 or RMS_mRho >1e-4 or RMS_m >1e-4){
        this->loopRho*=increase;
        ReRUN=true;
    }
    if (RMS_d>1e-4 or RMS_mx >1e-4 or RMS_mRho >1e-4 or RMS_m >1e-4){
        this->loopM*=increase;
        ReRUN=true;
    }
    if(RMS_mPhi >1e-4 ){this->loopPhi*=grow; ReRUN=true;}
    if(RMS_mRho >1e-4 ){this->loopRho*=grow; ReRUN=true;}
    if(RMS_m >1e-4 ){this->loopM*=grow; ReRUN=true;}
    if(RMS_mx >1e-4 ){this->loopX*=grow; ReRUN=true;}

    /*释放内存！！！*/
    delete[] Gmat;
    delete[] obsKFD;
    delete[] outData;
    matA.resize(0,0);
    GT_dot_obs_FD.resize(0,0);
    reguMats.resize(0,0);
    //在运行一遍：
    if (RMS_d<1e-6){
        ReRUN = false;
    }
    if (ReRUN){
        std::cout<<"("<< idKPhi<<", "<<idKX<<"), Rho:"<<this->loopRho<<", Phi:"<<this->loopPhi<<", x:"<<this->loopX<<", m:"<<this->loopM<<std::endl;
        std::cout<<"    RMS_d:"<<RMS_d<<", Rho:"<<RMS_mRho<<", Phi:"<<RMS_mPhi<<", x:"<<RMS_mx<<", m:"<<RMS_m<<std::endl;
        invWaveNum( idKPhi,  idKX);
        };
}//endFunc

void EMICylin::genMoreRegularization(){
    /*深度加权矩阵 Depth Weight*/
    this->depthW.resize(this->lenRho, this->lenRho);
    for(size_t idRho=0; idRho<this->lenRho;++idRho){
        this->depthW.coeffRef(idRho,idRho) = std::pow(0.5*(this->cylinGrid.rhoGrid[idRho+1]+this->cylinGrid.rhoGrid[idRho]), -4.0/2);
    }
}//endFunc genMoreRegularization

void EMICylin::multinaryInversion(){
    size_t modelSize = this->lenRho*this->lenPhiFFT*this->lenZFFT;
    size_t dataSize = this->configNum* this->lenPhiFFT*this->lenZFFT;
    /*初始化反演结果*/
    std::cout<<"初始化反演结果(置为0)..."<<std::endl;
    for(size_t idx=0; idx<modelSize; ++idx){
        this->invMod3dFD[idx]=0.0;
    }
    /*准备反演的正则化矩阵*/
    std::cout<<"准备反演的正则化矩阵genDiracVec..."<<std::endl;
    this->genDiracVec();
    std::cout<<"准备反演的正则化矩阵genSmoothMatrix..."<<std::endl;
    this->genSmoothMatrix();
    std::cout<<"准备反演的正则化矩阵genRhoMatrix..."<<std::endl;
    this->genRhoMatrix();
    std::cout<<"准备深度加权矩阵genMoreRegularization..."<<std::endl;
    this->genMoreRegularization();

    size_t matSize = this->lenRho;
    /*模型最小化约束<每个波数里面模型最小化>*/
    std::cout<<"模型最小化约束..."<<std::endl;
    this->regularMin = Eigen::MatrixXd::Identity(matSize,matSize);
    /*模型深度方向光滑*/
    std::cout<<"模型深度方向光滑..."<<std::endl;
    this->regularSmoothRho = Eigen::SparseMatrix<COMPLEX128_t, Eigen::RowMajor>(this->matRho_D.transpose()*this->matSmooth_LtL*this->matRho_D);
    /*另外两个方向的光滑项模型在每个波数中会改变，不在这里生成*/

    /*invert in freq domain*/
    //按顺序计算
    size_t maxLoop = 10;
    double RMSLoop = 0.0, endRMS = 1e-6;
    size_t modSize = this->lenRho*this->lenPhiFFT*this->lenZFFT;
    double IFFTdivValue = this->lenPhiFFT*this->lenZFFT;
    /*初始化 多元反演结果在mod3d 里面，和普通的反演代码用处不一样*/
    COMPLEX128_t* mod3d_Saved = new COMPLEX128_t[this->lenRho*this->lenPhiFFT*this->lenZFFT]();
    for(size_t idm =0; idm<modSize; ++idm){
            mod3d_Saved[idm] = this->mod3d[idm];
            this->mod3d[idm]=0.0;
    }
    //多元反演
    for(size_t idLoop=0; idLoop<maxLoop; ++idLoop){
        std::cout<<"    Loop:"<<idLoop<<std::endl;
        for(size_t idPhi=0; idPhi<this->lenPhiFFT; ++idPhi ){
            for(size_t idX=0; idX<this->lenZFFT; ++idX ){
                this->invWaveNum(idPhi, idX);
            }
        }
        /*backward*/
        fftw_execute(this->invModIFFT);
        /*逆变换之后要除以变换矩阵大小; div the size of matrix;*/
        for(size_t idm =0; idm<modSize; ++idm){
            this->invMod3d[idm]/=IFFTdivValue;
            this->mod3d[idm] += this->invMod3d[idm];
        }
        /*多元函数更新 更新this->mod3d为多元修正的模型，会覆盖掉，但是影响不大 */

        for(size_t idm =0; idm<modSize; ++idm){
            if (this->mod3d[idm].real() >0.01*0.4){
                this->mod3d[idm] = 0.5*this->mod3d[idm]+ 0.5*0.01;
            }else if(this->mod3d[idm].real() < -0.01*0.4){
                this->mod3d[idm] = 0.5*this->mod3d[idm]- 0.5*0.01;
            }else{
                this->mod3d[idm] = 0.5*this->mod3d[idm]+ 0.5*0.0;
            }//end if
        }//end For
        /*计算残差*/
        this->runPredData();/*更新this->predDataFD*/
        RMSLoop = 0.0;
        for(size_t idm =0; idm<dataSize; ++idm){
            this->obsDataFD[idm] -= this->predDataFD[idm];
            RMSLoop+= std::norm(this->obsDataFD[idm]);
        }
        RMSLoop/=dataSize;
        std::cout<<"        RMS:"<<RMSLoop<<std::endl;
         /*如果数据残差很小，就不继续迭代了*/
        if (RMSLoop<endRMS){std::cout<<"    达到收敛RMS:"<<RMSLoop<<std::endl;break;}
    }//end loop
    /*更新到真正的结果中,并还原mod3d*/
    for(size_t idm =0; idm<modSize; ++idm){
        this->invMod3d[idm] = this->mod3d[idm];
        this->mod3d[idm] = mod3d_Saved[idm];
    }
    this->regularMin.resize(0,0);//可以不重复生成的
    this->regularSmoothRho.resize(0,0);//
}//endFunc

void EMICylin::multiParaInv_kxkyDomain(size_t idKPhi, size_t idKX){
    /*init inversion data*/
    size_t matSize = this->lenRho;
    size_t idShiftInEachLayer = idKPhi*this->lenZFFT+idKX;
    COMPLEX128_t* Gmat = new COMPLEX128_t[this->configNum*matSize]();/*该波数配置下的敏感度函数 Gx-y*/
    COMPLEX128_t* obsKFD = new COMPLEX128_t[this->configNum]();/*该波数配置下的观测数据*/
    /*赋值 Gmat 与 obsKFD*/
    size_t shiftLayer = this->lenPhiFFT*this->lenZFFT;
    size_t sensShiftChannel = this->lenRho*shiftLayer;/*每个通道是一个三维矩阵的敏感度*/
    for(size_t idC=0; idC<this->configNum; ++idC){
        for(size_t idRho=0; idRho<this->lenRho; ++idRho){
            *(Gmat+idC*this->lenRho+ idRho) = *(this->sens3dFD + idC*sensShiftChannel+idRho*shiftLayer+ idShiftInEachLayer);/*这个波数的敏感度矩阵*/
        }//endfor
        obsKFD[idC] = this->obsDataFD[idC*shiftLayer+idShiftInEachLayer];/*这个波数的观测数据*/
    }//endfor

    /*转化为eigen3矩阵*/
    Eigen::Map<Eigen::Matrix<COMPLEX128_t, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>> Amat(Gmat,this->configNum, matSize); // trans to eigen3
    Eigen::Map<Eigen::Matrix<COMPLEX128_t, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>> yDelta(obsKFD, this->configNum, 1); // trans to eigen3


    Eigen::MatrixXcd Brho, Bphi, Bx, Bm, BtBrho, BtBphi, BtBx, BtBm;
    BtBrho = this->matRho_D.transpose()*this->matSmooth_LtL*this->matRho_D;
    BtBphi = this->diracVecPhiFD[idKPhi]*this->matRho_DtD;
    BtBx =this->diracVecXFD[idKX]*this->matRho_DtD;
    BtBm = this->matRho_DtD*this->depthW*this->regularMin;

    Brho.resize(matSize, matSize);Bphi.resize(matSize, matSize);
    Bx.resize(matSize, matSize);Bm.resize(matSize, matSize);
    getPowMatrix(Eigen::Map<Eigen::MatrixXcd> (&(Brho)(0), matSize, matSize), 
                Eigen::Map<Eigen::MatrixXcd> (&BtBrho(0), matSize, matSize));
    getPowMatrix(Eigen::Map<Eigen::MatrixXcd> (&(Bphi)(0), matSize, matSize), 
                Eigen::Map<Eigen::MatrixXcd> (&BtBphi(0), matSize, matSize));
    getPowMatrix(Eigen::Map<Eigen::MatrixXcd> (&(Bx)(0), matSize, matSize), 
                Eigen::Map<Eigen::MatrixXcd> (&BtBx(0), matSize, matSize));
    getPowMatrix(Eigen::Map<Eigen::MatrixXcd> (&(Bm)(0), matSize, matSize), 
                Eigen::Map<Eigen::MatrixXcd> (&BtBm(0), matSize, matSize));

    Eigen::SparseMatrix<COMPLEX128_t, Eigen::RowMajor> reguMats = this->loopPhi*BtBphi + this->loopX*BtBx + this->loopRho*this->matRho_D.transpose()*this->matSmooth_LtL*this->matRho_D + this->loopM*BtBm;


    /*slove linSystem in MUMPS START*/ 
    Eigen::SparseMatrix<COMPLEX128_t> totalMat = (Amat.transpose()*Amat+reguMats);
    Eigen::Matrix<COMPLEX128_t, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> GT_dot_obs_FD;
    GT_dot_obs_FD = Amat.transpose()*yDelta;
    COMPLEX128_t* xDeltaData= new COMPLEX128_t[matSize]();/*也是降维后的结果*/
    Eigen::Map<Eigen::Matrix<COMPLEX128_t, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>> xDelta(xDeltaData, this->configNum, 1);
    COMPLEX128_t* AtyDelta = GT_dot_obs_FD.data();
    /*############################################  method 2*/
    MUMPSEigen3(Eigen::Map<Eigen::SparseMatrix<COMPLEX128_t>>(totalMat.rows(),totalMat.cols(), 
                totalMat.nonZeros(), totalMat.outerIndexPtr(), totalMat.innerIndexPtr(), totalMat.valuePtr()),
                Eigen::Map<Eigen::VectorXcd>(xDeltaData, matSize),
                Eigen::Map<Eigen::VectorXcd>(AtyDelta, matSize),
                false);
    
    double F, Frho, Fphi, Fx, Fm, FxNorm, FyNorm;
    double Crho, Cphi, Cx, Cm;
    double D, T;
    double lrho,lPhi,lx,lm;
    lrho=this->loopRho;lPhi=this->loopPhi;lx=this->loopX;lm=this->loopM;
    Frho = (Brho*xDelta).squaredNorm();
    Fphi = (Bphi*xDelta).squaredNorm();
    Fx = (Bx*xDelta).squaredNorm();
    Fm = (Bm*xDelta).squaredNorm();
    F = (Amat*xDelta-yDelta).squaredNorm()+ lrho*Frho +lPhi*Fphi +lx*Fx +lm*Fm;
    FxNorm = xDelta.squaredNorm();
    FyNorm = yDelta.squaredNorm();

    double c2d2 = 1.0*1.0*1e-4*1e-4, cdelta=1e-4;
    bool ReRun = true;
    if ((Amat*xDelta-yDelta).squaredNorm()< cdelta){
        ReRun = false;
        return;
    }else{
        Crho = -Frho*lrho*lrho;
        Cphi = -Fphi*lPhi*lPhi;
        Cx = -Fx*lx*lx;
        Cm = -Fm*lm*lm;

        double beta =0;
        D = -std::pow(FyNorm -F -lrho*Frho -lPhi*Fphi -lx*Fx -lm*Fm, 2.0)/FxNorm;
        T = (FyNorm -F -lrho*Frho -lPhi*Fphi -lx*Fx -lm*Fm)/FxNorm -beta;
        
        this->loopRho = 2*Crho/(c2d2-FyNorm
                                -2*Cphi/lPhi
                                -2*Cx/lx
                                -2*Cm/lm
                                -D/(beta+T)-beta*D/(beta+T)/(beta+T));
        this->loopPhi = 2*Cphi/(c2d2-FyNorm
                            -2*Crho/lrho
                            -2*Cx/lx
                            -2*Cm/lm
                            -D/(beta+T)-beta*D/(beta+T)/(beta+T));
        this->loopX = 2*Cx/(c2d2-FyNorm
                            -2*Crho/lrho
                            -2*Cphi/lPhi
                            -2*Cm/lm
                            -D/(beta+T)-beta*D/(beta+T)/(beta+T));
        this->loopM = 2*Cm/(c2d2-FyNorm
                            -2*Crho/lrho
                            -2*Cphi/lPhi
                            -2*Cx/lx
                            -D/(beta+T)-beta*D/(beta+T)/(beta+T));
        if(std::abs(this->loopRho - lrho) <1e-6
            and std::abs(this->loopPhi - lPhi) <1e-6
            and std::abs(this->loopX - lx) <1e-6
            and std::abs(this->loopM - lm) <1e-6
            and this->loopRho <1e-6
            and this->loopPhi <1e-6
            and this->loopX <1e-6
            and this->loopM <1e-6){
                ReRun = false;
        }else{
            ReRun = true;
        }//endif
    }

    /*释放内存！！！*/
    delete[] Gmat;
    delete[] obsKFD;
    delete[] xDeltaData;
    delete[] AtyDelta;
    totalMat.resize(0,0);
    GT_dot_obs_FD.resize(0,0);
    reguMats.resize(0,0);

    if(ReRun){
        std::cout<<"("<< idKPhi<<", "<<idKX<<"):F(Ax-y):"<<(Amat*xDelta-yDelta).squaredNorm()<<std::endl;
        std::cout<<"    , Rho:"<<this->loopRho<<", Phi:"<<this->loopPhi<<", x:"<<this->loopX<<", m:"<<this->loopM<<std::endl;
        std::cout<<"    , F:"<<Frho<<",    "<<Fphi<<",    "<<Fx<<",  :"<<Fm<<std::endl;
    }//endif
}
} // end Namespace