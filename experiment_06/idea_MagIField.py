# @2 我想通过实验说明：现在的实验通过实部和虚部去估计电导率异常是错误的，其原因是实部受到到磁化率影响严重。
# 问题是，高频情况下，这个结论是否正确？
import numpy as np
import numpy as np
import sys,os,timeit
sys.path.append("/home/jintai/proj/tunnelSigma")
import include.cyLinear as cylinLib
import mkl
mkl.get_max_threads()
import warnings
warnings.filterwarnings("ignore")#去掉warning的输出，因为一直显示库需要更新
import matplotlib as mpl
import matplotlib.cm as cm
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
plt.rc('font', family='Times New Roman')
import pandas as pd
import numpy as np
import empymod
# @2 我想通过实验说明：现在的实验通过实部和虚部去估计电导率异常是错误的，其原因是实部受到到磁化率影响严重。
# 问题是，高频情况下，这个结论是否正确？
# 为此，我实验了在不同频率，不同收发距下，某距离的异常层（边界探测问题）计算得到了响应
# 观察在不同的异常层电导率情况下，实部虚部的组成情况，
# 也就是观测不同情况下，IP中 IP_I, IP_M的组成，
# 以及 OP中 OP_I, OP_M的组成情况
#先考虑线圈简单的摆放，之后再考虑复杂的试试

if __name__=="__main__":
    saveDataName ='data/idea_Mag.npz'
    saveDataName = os.path.split(os.path.realpath(__file__))[0]+'/'+saveDataName
    saveFigName ="figures/ideal_idea_Mag_LowFreq.png"
    saveFigName = os.path.split(os.path.realpath(__file__))[0]+'/'+saveFigName
    freqArray = np.logspace(1, 4, 41)# 1Hz-1000MHz(1,000,000,000)
    print(f"freqArray:{[f'{x:.2f}' for x in freqArray[:3]]}...{[f'{x:.2f}' for x in freqArray[-3:]]}")
    offsetArray = np.linspace(0.5, 10, 41)

    configNUm=1
    #empymod 计算IPOP
    from sources.evaluateLayerResponse import evaluateField as eval
    NFreq = np.size(freqArray)
    Noffset = np.size(offsetArray)
    H_TIMCB = []
    for idx in range(5):
        H_TIMCB.append(np.zeros((Noffset, NFreq), dtype=np.complex128))
    elecRhos = np.array([100, 10, 10], dtype=np.float64)
    bg_elecRhos = np.array([100, 100, 100], dtype=np.float64)
    magMu = np.array([1, 1.01, 1.01], dtype=np.float64)
    bg_magMu = np.array([1, 1, 1], dtype=np.float64)
    depth = np.array([0.5, 3])
    for idF in range(np.size(freqArray)):
        frequency = freqArray[idF]
        for idRT in range(np.size(offsetArray)):
            srcLoc = np.zeros((configNUm,5),dtype=np.float64)
            recLoc = np.zeros((configNUm,5),dtype=np.float64)
            for idx in range(configNUm):
                srcLoc[idx, 0:3]=[-0.5*offsetArray[idRT], 0, 0]
                recLoc[idx, 0:3]=[0.5*offsetArray[idRT], 0, 0]
                srcLoc[idx, 3:]=[0,90]
                recLoc[idx, 3:]=[0,90]
                (H_TIMCB[0][idRT, idF], H_TIMCB[1][idRT, idF],
                H_TIMCB[2][idRT, idF], H_TIMCB[3][idRT, idF],
                H_TIMCB[4][idRT, idF])=eval(depth=depth, 
                                                elecRhos=elecRhos,
                                                bg_elecRhos=bg_elecRhos, 
                                                magMu=magMu,
                                                bg_magMu=bg_magMu,
                                                freq=frequency, 
                                                src=srcLoc[idx],
                                                rec=recLoc[idx])
    
    freqID =-5
    offID = 0
    print(f"freq: {freqArray[freqID]}, offset:{offsetArray[offID]}")
    print(f"OP: {H_TIMCB[0][offID,freqID]}, \n"
          +f"{H_TIMCB[1][offID,freqID]},  \n"
          +f"{H_TIMCB[2][offID,freqID]},  \n"
          +f"{H_TIMCB[3][offID,freqID]},  \n"
          +f"{H_TIMCB[4][offID,freqID]},  \n")
    
    Nrow = 2 # 1行
    Ncol = 4 # 5列
    #绘图数据预处理
    plotReal=[]
    plotImag=[]
    for idx in range(Ncol):
        plotReal.append(np.log10(np.abs(np.real(H_TIMCB[idx]))))
        plotReal.append(np.log10(np.abs(np.imag(H_TIMCB[idx]))))
    vMaxReal = np.max([np.max(x) for x in plotReal])
    vMaxImag = np.max([np.max(x) for x in plotImag])
    vMinReal = np.min([np.min(x) for x in plotReal])
    vMinImag = np.min([np.min(x) for x in plotImag])

    fig = plt.figure(figsize=(3*Ncol, 3*Nrow), dpi=300)
    fig.suptitle(f"depth:{depth}, elecRhos:{elecRhos}, bg_elecRhos:{bg_elecRhos}, magMu:{magMu}")
    rowspan = 5 #控制图大小
    colspan = 2 #
    FigureShape = (Nrow*rowspan+Nrow-1, Ncol*colspan+Ncol-1)
    coutourLevel=50
    xGrid, yGrid = np.meshgrid(freqArray, offsetArray)
    cmap = cm.get_cmap('RdBu_r',coutourLevel)
    newCmap = cmap(np.linspace(0,1,256))#色标分片
    cmap = mcolors.ListedColormap(newCmap[50:200])#截取(去掉太红太蓝的)
    normReal = plt.colors.Normalize(vmin=vMinReal, vmax=vMaxReal)
    normImag = plt.colors.Normalize(vmin=vMinImag, vmax=vMaxImag)
    
    #将颜色映射到 vmin~vmax 之间
    axList = []
    acfList =[]
    figureID = ['(a)', '(b)', '(c)', '(d)', '(e)', '(f)', '(g)', '(h)']
    colName = ['Total', 'Induction', 'Magnetization', 'Coupling', "Background"]
    xLabel = []

    ##############################################################
    #fig OP

    for idRow in range(Nrow):
        for idCol in range(Ncol): 
            axList.append(
                        plt.subplot2grid(shape=FigureShape,
                        loc=(idRow*rowspan+idRow, idCol*colspan+idCol), 
                        rowspan=rowspan, 
                        colspan=colspan,)
                        )
            axThis = axList[-1]
            if idRow==0: #real
                acfList.append(axThis.contourf(yGrid, xGrid, plotReal[idCol], levels=coutourLevel, cmap=cmap, norm=normReal) )
                acfThis = acfList[-1]
            else: #Imag
                acfList.append(axThis.contourf(yGrid, xGrid, plotImag[idCol], levels=coutourLevel, cmap=cmap, norm=normImag) )
                acfThis = acfList[-1]
            



            if idRow==0:
                axThis.text(2, np.max(freqArray)*1.2, colName[idCol],  color='k', size=12,)
            if idRow== 1:
                axThis.set_xlabel(r"RT-spacing (m)", labelpad = -1.)
            if idCol== 0:
                axThis.set_ylabel(r"Frequency (Hz)", labelpad = -1.)
            axThis.set_yscale('log')
            axThis.set_xscale('log')
            axThis.grid()



    fig.savefig(saveFigName, bbox_inches = 'tight')
    np.savez(saveDataName,
        H_TIMCB=H_TIMCB,
        freqArray=freqArray,
        offsetArray=offsetArray,
        depth=depth,
        elecRhos=elecRhos,
        bg_elecRhos=bg_elecRhos,
        magMu=magMu,
        bg_magMu=bg_magMu,
        )