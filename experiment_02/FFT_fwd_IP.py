#############################################################
#验证FFT正演的时候使用线性计算是否能正确计算IP_OP
#############################################################
import numpy as np
from tkinter import Scale
import matplotlib.cm as cm
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import matplotlib
matplotlib.use('Agg') #生成非交互式png
plt.ioff() #禁用交互模式
import seaborn as sns #seaborn 绘图库
import pandas as pd
import sys
sys.path.append("/home/jintai/proj/tunnelSigma")
import include.cyLinear as cylinLib
from sources.evaluateLayerResponse import evaluateIP
sys.path.append("/home/jintai/proj/linearInv")
from module.moduleTunnel import lineEMI as TunnelEMI  
centerPtXYZ = np.array([0,0,0],dtype=np.float64)
emitDirectionXYZ = np.array([0, .0, 1.0], dtype=np.float64)
receDirectionXYZ = np.array([1.0, .0, .0], dtype=np.float64)
configNUm=1
configEmit=np.zeros((configNUm,3),dtype=np.float64)
configRece=np.zeros((configNUm,3),dtype=np.float64)
configOffset=np.zeros(configNUm,dtype=np.float64)
for idC in range(np.size(configEmit,0)):
    configEmit[idC,:] =emitDirectionXYZ
    configRece[idC,:] =receDirectionXYZ
    configOffset[idC] =2.0
moreChi = 0.1
IPflag=True
bgRhos = 100
abRhos = 100
bgMu = 1.0
abMu = 1.0+moreChi
isRUNMore=True
IsPlot=False
print ("使用IP做验证,如果对, OP只需要切换成电场格林函数的3*3矩阵<已经完成>")
print ("计算次数 异常距离   empymod         (new)柱坐标       误差(%)")
Nphi= np.random.randint(61, 81)
Nz = np.random.randint(81, 101)
for idx in range(5):
    heightID = np.random.randint(2, 15)
    # heightID=16
    height = heightID*0.1
    rhoGrid = np.logspace(np.log10(0.1), np.log10(height), 41, dtype=np.float64)
    rhoGrid2 = np.logspace(np.log10(height), np.log10(10), 61, dtype=np.float64)
    rhoGrid  = np.append(rhoGrid, rhoGrid2[1:])
    phiGrid = np.linspace(-np.pi, np.pi, Nphi, dtype=np.float64)
    zGrid = np.linspace(-10, 10, Nz, dtype=np.float64)
    # 设置初始模型
    backgroundPara = 0
    modPara = np.zeros((np.size(rhoGrid)-1, np.size(phiGrid)-1, np.size(zGrid)-1), dtype=np.complex128)
    modPara +=backgroundPara
    plotPhi=[]
    plotRho=[]
    for idrho in range(np.size(modPara, 0)):
        for idphi in range(np.size(modPara, 1)):
                modR = (rhoGrid[idrho]*0.5+rhoGrid[idrho+1]*0.5)
                modPhi =  0.5*phiGrid[idphi]+0.5*phiGrid[idphi+1]
                if(modPhi<np.pi and modR>height and modR*np.sin(modPhi)>height):
                    modPara[idrho,idphi,:]=moreChi
                    plotPhi.append(modPhi)
                    plotRho.append(modR)
    if IsPlot:
        sns.set_theme(rc={"figure.dpi": 600})# # 绘制散点图
        df = pd.DataFrame({'r': np.array(plotRho), 'theta': np.array(plotPhi)})
        g = sns.FacetGrid(df,subplot_kws=dict(projection='polar'), height=4.5,
                        sharex=False, sharey=False, despine=False)
        # Draw a scatterplot onto each axes in the grid
        g.map(sns.scatterplot, "theta", "r")
        plt.savefig('test/figures/test_polar_scatterplot.png')# 保存图像
    ######################################################################################
    #empymod
    if isRUNMore:
        (IP_T, IP_I, IP_M, IP_C)=evaluateIP(depth=np.array([-10, 0, height]), 
                                            elecRhos=np.array([1e20, 1e20, bgRhos, abRhos]),
                                            bg_elecRhos=np.array([1e20, 1e20, bgRhos, bgRhos]), 
                                            magMu=np.array([1.0, 1.0, bgMu, abMu]),
                                            bg_magMu=np.array([1.0, 1.0, bgMu, bgMu]),
                                            freq=1e4, 
                                            src=np.array([0, 0, 0., 0, 90]),
                                            rec=np.array([2, 0, 0., 0, 0]) )
    ######################################################################################
    ######################################################################################
    #cylinderEMI
    cyLinEMI = cylinLib.cyEMICylin(rhoGrid= rhoGrid,
                                phiGrid=phiGrid,
                                zGrid=zGrid,
                                configEmit=configEmit,
                                configRece=configRece,
                                configOffset=configOffset,
                                sigmaFullSpace = 1e-20,
                                frequency =1e4,
                                magMomnent =1.0)
    cyLinEMI.setModProperty(modPara)
    cyLinEMI.genSens(IPflag, 3)
    cyLinEMI.initPredFFT()
    cyLinEMI.runPred()
    IPresponse = cyLinEMI.getPredData(True)
    IPOP = np.real(IPresponse[0, (int)(Nphi/2) +1 , (int)(Nz/2) +1])
    if IPflag:
        print ("{:<8.3f} {:<8.3f} {:<15.5f}  {:<15.5f} {:<15.5f}".format(idx, height, IP_M, IPOP, (IPOP/IP_M-1.0)*100))
    else:
        print("OP响应为: ", IPOP)
