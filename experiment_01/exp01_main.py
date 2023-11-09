import sys
import os
print(os.getcwd())
import numpy as np
sys.path.append(".")
import sources.evaluateLayerResponse as eval
import time
bgRhos = 100
bgMu = 1.0
freqList = [1000, 5000, 9000]
thicknessList = [0.5, 1.0, 2.0]
bgRhosList = [10, 100, 1000]
#异常层顶部深度
topAna = 5.5
depth = np.array([-2, 0, topAna, topAna+0.5])
src = np.array([0, 0, -0.2, 0, 90])
rec = np.array([2, 0, -0.2, 0, 90])
chi_lim = [-4, np.log10(.3)]
sigma_lim = [-2, 2]
saveDataName ='data/data05_noair.npz'
saveFigFile = "figures/data05_noair.png"

################################################################
saveDataName = os.path.split(os.path.realpath(__file__))[0]+'/'+saveDataName
saveFigFile = os.path.split(os.path.realpath(__file__))[0]+'/'+saveFigFile
print("start calculation...")
################################################################
################################################################
################################################################
# ylim = [-4, np.log10(.3)]

varibleList1 = np.logspace(chi_lim[0], chi_lim[1], 41)
varibleList2 = np.logspace(sigma_lim[0], sigma_lim[1], 41)
dataSize1 = np.size(varibleList1)
dataSize2 = np.size(varibleList2)
OP_T = np.zeros((dataSize1,dataSize2))
OP_I = np.zeros((dataSize1,dataSize2))
OP_M = np.zeros((dataSize1,dataSize2))
OP_C = np.zeros((dataSize1,dataSize2))
B = np.zeros((dataSize1,dataSize2))

plotDataList =[]
OPT_list = []
OPI_list = []
OPM_list = []
OPC_list = []

paraList_Freq = []
paraList_Thick = []
paraList_BgRho =[]
paraList_BgChi =[]
calculateID =0
BgChi =0.00
for idF in range(len(freqList)):
    freq=freqList[idF]
    for idT in range(len(thicknessList)):
        thickness = thicknessList[idT]
        depth = np.array([-2, 0, topAna, topAna+thickness])
        for idRhoBg in range(len(bgRhosList)):
            bgRhos = bgRhosList[idRhoBg]
            paraList_Freq.append(freq)
            paraList_Thick.append(thickness)
            paraList_BgRho.append(bgRhos)
            bgMu = 1.0 + BgChi
            paraList_BgChi.append(BgChi)
            print(f'calculation:{calculateID}, freq:{freq}, Thick:{thickness}, bgRhos:{bgRhos}, BgChi:{BgChi}')
            calculateID+=1
            time1 =time.time()
            for idx in range(dataSize1):
                magMu = np.array([bgMu, bgMu, bgMu,1.0+varibleList1[idx], bgMu])
                bg_magMu = np.array([bgMu, bgMu, bgMu, bgMu, bgMu])
                for idy in range(dataSize2):
                    elecRhos = np.array([bgRhos, bgRhos, bgRhos, bgRhos/varibleList2[idy], bgRhos])
                    bg_elecRhos = np.array([bgRhos, bgRhos, bgRhos, bgRhos, bgRhos])

                    (OP_T[idx,idy],OP_I[idx,idy],OP_M[idx,idy],OP_C[idx,idy]) =eval.evaluateOP(depth,elecRhos,bg_elecRhos,magMu,bg_magMu,freq,src,rec)
            plotDataTemp = 100*(np.abs(OP_I-OP_T-1e-10*np.min(OP_T))/np.abs(OP_T)).T
            OPT_list.append(OP_T.copy())
            OPI_list.append(OP_I.copy())
            OPM_list.append(OP_M.copy())
            OPC_list.append(OP_C.copy())
            if (idF==2 and  idT==0 and idRhoBg ==1):
                print(f"    save as Figure g: {calculateID-1}")
                plotDataFigC = plotDataTemp.copy()
            plotDataList.append(plotDataTemp.copy())
            time2 =time.time()
            # print('     耗时: %.4f s' % ((time2-time1)))

bgRhos = 100
freq = 9000
thickness =0.5
depth = np.array([-2, 0, topAna, topAna+thickness])
BgChiList = [0.0, 0.01, 0.1, 0.3]
for idBgChi in range(len(BgChiList)):
    BgChi = BgChiList[idBgChi]
    paraList_Freq.append(freq)
    paraList_Thick.append(thickness)
    paraList_BgRho.append(bgRhos)
    bgMu = 1.0 + BgChi
    paraList_BgChi.append(BgChi)
    print(f'calculation:{calculateID}, freq:{freq}, Thick:{thickness}, bgRhos:{bgRhos}, BgChi:{BgChi}')
    calculateID+=1
    time1 =time.time()
    for idx in range(dataSize1):
        magMu = np.array([bgMu, 1.0, bgMu, 1.0+varibleList1[idx], bgMu])
        bg_magMu = np.array([bgMu, 1.0, bgMu, bgMu, bgMu])
        for idy in range(dataSize2):
            elecRhos = np.array([bgRhos, 1e20, bgRhos, bgRhos/varibleList2[idy], bgRhos])
            bg_elecRhos = np.array([bgRhos, 1e20, bgRhos, bgRhos, bgRhos])

            (OP_T[idx,idy],OP_I[idx,idy],OP_M[idx,idy],OP_C[idx,idy]) =eval.evaluateOP(depth,elecRhos,bg_elecRhos,magMu,bg_magMu,freq,src,rec)
    plotDataTemp = 100*(np.abs(OP_I-OP_T-1e-10*np.min(OP_T))/np.abs(OP_T)).T
    OPT_list.append(OP_T.copy())
    OPI_list.append(OP_I.copy())
    OPM_list.append(OP_M.copy())
    OPC_list.append(OP_C.copy())
    plotDataList.append(plotDataTemp.copy())
    
np.savez(saveDataName, bgMu=bgMu, paraList_Freq=paraList_Freq, paraList_Thick=paraList_Thick,
         paraList_BgRho=paraList_BgRho,paraList_BgChi=paraList_BgChi, depth=depth, src=src, rec=src, chi_lim=chi_lim, sigma_lim=sigma_lim,plotDataFigC=plotDataFigC, plotDataList=plotDataList, OPT_list=OPT_list,OPI_list=OPI_list,OPM_list=OPM_list,OPC_list=OPC_list)

print(np.shape(paraList_Freq))
print(np.shape(paraList_Thick))
print(np.shape(paraList_BgRho))
print(np.shape(OP_C))
print(np.shape(OPC_list))
print(np.shape(plotDataList))
print("Finished generate Data: ", saveDataName)

# os.system('python '+ runFigFile)
from exp01_fig01 import plotFigFullSpace
plotFigFullSpace(saveDataName, saveFigFile)