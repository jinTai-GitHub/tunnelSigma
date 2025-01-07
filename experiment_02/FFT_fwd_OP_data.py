#############################################################
#计算数据以成图
#############################################################
import numpy as np
import warnings
warnings.filterwarnings("ignore")
from tkinter import Scale
import matplotlib.cm as cm
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import matplotlib
matplotlib.use('Agg') #生成非交互式png
plt.ioff() #禁用交互模式
import seaborn as sns #seaborn 绘图库
import pandas as pd
import sys,os
sys.path.append("/home/jintai/proj/tunnelSigma")
import include.cyLinear as cylinLib
from sources.evaluateLayerResponse import evaluateOP2 as eval
from tqdm import tqdm #for 进度条
import time

if __name__ == "__main__":
    saveDataName ='data/data01.npz'
    saveDataName = os.path.split(os.path.realpath(__file__))[0]+'/'+saveDataName
    # saveFigFile = "figures/data05_noair.png"
    ########################################################
    #参数设置 线圈方向
    centerPtXYZ = np.array([0, 0, 0],dtype=np.float64)#测点位置
    emitDirectionXYZ = np.array([0, .0, 1.0], dtype=np.float64)#发射线圈方向
    receDirectionHCP = np.array([0, .0, 1.0], dtype=np.float64)#接受线圈方向HCP
    receDirectionPERPx = np.array([1.0, .0, 0.0], dtype=np.float64)#接受线圈方向PERPx

    configNUm=4  #configuration 配置数量
    configOffset =np.array([1.0, 1.1, 2., 2.1], dtype=np.float64) #每组收发装置距离方向
    ########################################################
    configEmit = np.zeros((configNUm,3),dtype=np.float64) #每组收-装置位置方向
    configRece = np.zeros((configNUm,3),dtype=np.float64) #每组-发装置位置方向
    for idC in range(configNUm):
        configEmit[idC,:] =emitDirectionXYZ
        if idC%2: #奇数
            configRece[idC,:] =receDirectionPERPx
        else: #偶数
            configRece[idC,:] =receDirectionHCP
    ########################################################
    #参数设置 模型参数
    isIP= False #mode true 指现在计算IP
    isRUNMore=True #是否运行empymod验证
    IsPlot=False #是否绘制模型

    bgRhos = 100 #背景电阻率
    abRhos = 10 #异常电阻率
    bgMu = 1.0 #背景磁导率
    moreChi = 0.0 #异常磁化率
    abMu = 1.0+moreChi #异常磁导率

    bgRhosArray =  np.array([bgRhos, bgRhos, bgRhos, bgRhos], dtype=np.float64)
    bgMuArray = np.array([bgMu, bgMu, bgMu, bgMu], dtype=np.float64)
    modRhos = np.array([bgRhos, bgRhos, abRhos, bgRhos], dtype=np.float64)
    # Nphi= np.random.randint(61, 101)
    # Nz = np.random.randint(61, 101)
    Nphi= 181
    Nz = 201
    # 实验x:
    height = 0.2
    varXLen = 51
    varThickness = np.linspace(0.1, 5.1, varXLen)
    #grid
    rhoGrid = np.logspace(np.log10(0.01), np.log10(0.1), 5, dtype=np.float64)
    rhoGrid2 = np.logspace(np.log10(0.1), np.log10(0.5), 41, dtype=np.float64)
    rhoGrid3 = np.logspace(np.log10(0.5), np.log10(5.1), 81, dtype=np.float64)
    rhoGrid4 = np.logspace(np.log10(5.1), np.log10(15), 40, dtype=np.float64)
    rhoGrid  = np.concatenate([rhoGrid, rhoGrid2[1:], rhoGrid3[1:], rhoGrid4[1:]], axis=0)
    phiGrid = np.linspace(-np.pi, np.pi, Nphi, dtype=np.float64)
    zGrid = np.linspace(-25, 25, Nz, dtype=np.float64)
    #cylinder EMI gen
    frequency=9000
    cyLinEMI = cylinLib.cyEMICylin(rhoGrid= rhoGrid,
                                phiGrid=phiGrid,
                                zGrid=zGrid,
                                configEmit=configEmit,
                                configRece=configRece,
                                configOffset=configOffset,
                                sigmaFullSpace = 1.0/bgRhos,
                                frequency = frequency,
                                magMomnent = 1.0)
    SensFileName = os.path.split(os.path.realpath(__file__))[0]+'/'+"data/Sens01.npz"
    if not os.path.exists(SensFileName):
        print("Create senstive func...")
        cyLinEMI.genSens(isIP=isIP, intPtNum=3)
        SensMatrix4d = cyLinEMI.getSens()
        fileSens = np.savez(SensFileName, rhoGrid=rhoGrid, phiGrid=phiGrid, zGrid=zGrid, SensMatrix4d=SensMatrix4d,configOffset=configOffset,configEmit=configEmit, configRece=configRece,frequency=frequency, isIP=isIP)
        print(f"Finished senstive func... Saved in {SensFileName}")
    else:
        fileSens = np.load(SensFileName, allow_pickle=True)
        SensMatrix4d = fileSens["SensMatrix4d"]
        rhoGrid_load = fileSens["rhoGrid"]
        phiGrid_load = fileSens["phiGrid"]
        zGrid_load = fileSens["zGrid"]
        configOffset_load = fileSens["configOffset"]
        configEmit_load= fileSens["configEmit"]
        configRece_load= fileSens["configRece"]
        frequency_load= fileSens["frequency"]
        isIP_load = fileSens["isIP"]
        if (np.all(rhoGrid_load==rhoGrid) 
            and  np.all(phiGrid_load==phiGrid) 
            and np.all(zGrid_load==zGrid)
            and np.all(configOffset ==configOffset_load)
            and np.all(configEmit ==configEmit_load)
            and np.all(configRece ==configRece_load)
            and frequency_load ==frequency
            and isIP_load==isIP):
            cyLinEMI.loadSens(SensMatrix4d)
        else:
            print("Re-generate senstive func...")
            cyLinEMI.genSens(isIP=isIP, intPtNum=3)
            SensMatrix4d = cyLinEMI.getSens()
            fileSens =  np.savez(SensFileName, rhoGrid=rhoGrid, phiGrid=phiGrid, zGrid=zGrid, SensMatrix4d=SensMatrix4d,configOffset=configOffset,configEmit=configEmit, configRece=configRece, frequency=frequency, isIP=isIP)
            print(f"Finished senstive func... Saved in {SensFileName}")
    # print("generate senstive func...")
    # cyLinEMI.genSens(isIP, 3)
    # print("generate FFT transform...")
    cyLinEMI.initPredFFT()
    # print(varThickness)
    OPempymod = np.zeros((varXLen, configNUm), dtype= np.float64)
    OPIempymod = np.zeros((varXLen, configNUm), dtype= np.float64)
    OPMempymod = np.zeros((varXLen, configNUm), dtype= np.float64)
    OPCempymod = np.zeros((varXLen, configNUm), dtype= np.float64)
    OPemi = np.zeros((varXLen, configNUm), dtype= np.float64)
    print("evaluate...")
    for idNow, thickness in enumerate(varThickness):
        layerTop = height
        layerBottom = layerTop+thickness
        depth = np.array([-2, layerTop, layerBottom], dtype=np.float64)
        #设置模型emi模型中没有异常就是0
        modPara = np.zeros((np.size(rhoGrid)-1, np.size(phiGrid)-1, np.size(zGrid)-1),
                            dtype=np.complex128)
        for idrho in range(np.size(modPara, 0)):
            for idphi in range(np.size(modPara, 1)):#遍历每个单元
                    modR = (rhoGrid[idrho]*0.5+rhoGrid[idrho+1]*0.5) #单元中心半径
                    modPhi =  0.5*phiGrid[idphi]+0.5*phiGrid[idphi+1] #单元中心经度角
                    if(modPhi<np.pi and modPhi>0 and modR*np.sin(modPhi)>layerTop and modR*np.sin(modPhi)<layerBottom):
                        modPara[idrho,idphi,:]= 1.0/abRhos-1.0/bgRhos
        cyLinEMI.setModProperty(modPara)
        cyLinEMI.runPred()
        IPOPresponse = cyLinEMI.getPredData(isIP)
        OPemi[idNow,:] = np.real(IPOPresponse[:, (int)(Nphi/2) -1, (int)(Nz/2) -1])
        print(f"OPemi  Loop[{idNow}]: {OPemi[idNow,:]}")
        #empymod
        for idC in range(configNUm):
            if idC%2: #奇数 PERPx
                anglePhi = 0
                angleTheta = 0
            else: #偶数
                anglePhi =0
                angleTheta = 90
            (OPempymod[idNow,idC], OPIempymod[idNow,idC],
              OPMempymod[idNow,idC], OPCempymod[idNow,idC])=eval(depth=depth, 
                                                elecRhos=modRhos,
                                                bg_elecRhos=bgRhosArray, 
                                                magMu=bgMuArray,
                                                bg_magMu=bgMuArray,
                                                freq=9000, 
                                                src=np.array([0., 0., 0., 0, 90]),
                                                rec=np.array([configOffset[idC], 0., 0., anglePhi, angleTheta]) )
        print(f"OPempy Loop[{idNow}]: {OPIempymod[idNow,:]}")

    # np.savez(saveDataName,
    #         configNUm=configNUm,
    #         configOffset=configOffset,
    #         configEmit = configEmit,
    #         configRece =configRece,
    #         isIP = isIP,
    #         bgRhos = bgRhos,
    #         bgMu=bgMu,
    #         abRhos=abRhos,
    #         abMu=abMu,
    #         bgRhosArray = bgRhosArray,
    #         bgMuArray=bgMuArray,
    #         modRhos =modRhos,
    #         height = height,
    #         Nphi=Nphi,
    #         Nz = Nz,
    #         RhoGrid =rhoGrid,
    #         phiGrid = phiGrid,
    #         zGrid = zGrid,
    #         varXLen=varXLen,
    #         freq=9000,
    #         varThickness=varThickness,
    #         OPempymod =OPempymod,
    #         OPIempymod=OPIempymod,
    #         OPMempymod=OPMempymod,
    #         OPCempymod=OPCempymod,
    #         OPemi=OPemi,)


