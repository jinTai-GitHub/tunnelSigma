#%%
# 这个文件再一次测试了linearEMI 和empymod计算的误差

#%%
import numpy as np
import sys,os,timeit
sys.path.append("/home/jintai/proj/tunnelSigma")
import include.cyLinear as cylinLib
import mkl
mkl.get_max_threads()
import warnings
warnings.filterwarnings("ignore")#去掉warning的输出，因为一直显示库需要更新
#%%
import matplotlib as mpl
import matplotlib.cm as cm
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
# import myTool.myColor as diyColor
# import seaborn as sns
import pandas as pd
import numpy as np
import empymod
plt.rc('font', family='Times New Roman')
def polarFigure(fig, ax1, thetaGrid, rGrid, vals, SubFigName, SubFigLoc, ifTitle, yLabT, yLabLoc, ifyLabel):
    #绘制模型的切片 圆形那个吧
    levelsN  =50
    cmap = cm.get_cmap('RdBu_r',levelsN)
    newCmap = cmap(np.linspace(0, 1, 256))#色标分片
    cmap = mcolors.ListedColormap(newCmap[10:240])#截取(去掉太红太蓝的)
    if (np.min(vals)<0.0 and np.max(vals) >0.0):
        norm = mcolors.TwoSlopeNorm(vmin=np.min(vals), vcenter=0., vmax=np.max(vals))
        acf1 = ax1.contourf(thetaGrid, rGrid, vals, levels=levelsN, cmap=cmap,norm=norm)#图
    else:
        acf1 = ax1.contourf(thetaGrid, rGrid, vals, levels=levelsN, cmap=cmap)#图

    clb =fig.colorbar(acf1, ax=ax1,fraction=0.05,
                    location='right', pad=0.05,)
    # clb.ax.set_title(r'$\Delta \sigma$ (S/m)', fontdict={'fontsize': 10})
    if ifTitle:
        ax1.text(SubFigLoc[0], SubFigLoc[1], SubFigName,  color='k', size=16,)
    if ifyLabel:
        ax1.text(yLabLoc[0], yLabLoc[1], yLabT,  color='k', size=16, rotation=90)
    # ax1.set_xlabel(r"$\rho$(m)", labelpad = 0.)
    # ax1.set_ylabel(r"$\phi$($\circ$)", labelpad = -10.)
    ax1.tick_params(axis='y', colors=(0,0,0,0))# 透明刻度值
    ax1.tick_params(axis='x', pad  = -1., )

    ax1.set_theta_direction('counterclockwise')
    ax1.set_theta_zero_location('W')
    # ax1.set_thetagrids([0,45,90,135,225, 270, 315])
    ax1.set_thetagrids([0,45,135,225,315])
    ax1.set_rlim(np.min(rGrid), np.max(rGrid))#设置极径范围
    ax1.set_rlabel_position(180)#半径标签的角度位置
    ax1.set_rscale('linear')
    # ax1.set_rgrids(np.arange(2., np.max(yGrid), 2))#半径网格的位置
    ax1.grid(visible=True, color = 'gray', linestyle = '--', linewidth = 0.4, axis='y')
def getFieldFromIPOP(obsData, srcLoc5d, recLoc5d, sigmaFullSpace, magMomnent):
    obsField = np.zeros(np.shape(obsData), dtype=np.complex128)
    obsSecField = np.zeros(np.shape(obsData), dtype=np.complex128)
    configNUm = np.size(obsData, axis=0)
    if isIP:
        obsSecField = obsData.copy()
    else:
        obsSecField = 1j*obsData.copy() #因为OP是二次场的虚部，是实数, 所以乘上1j表示虚部
    #附属的参数paraC_IP，paraC_OP
    paraC_IP = np.zeros(configNUm, dtype=np.complex128)
    paraC_OP = np.zeros(configNUm, dtype=np.complex128)
    M_epsilon0 = 8.854187816292039e-12
    omega = np.pi*2*frequency
    mu = 1*4*np.pi*1e-7
    k = np.sqrt(-1j*omega*mu*sigmaFullSpace +omega*omega *mu *M_epsilon0)
    configOffset = np.zeros(configNUm, dtype=np.float64)
    for idx in range(configNUm):
        configOffset[idx] = np.linalg.norm(srcLoc5d[idx, 0:3]- recLoc5d[idx, 0:3])
        #paraC_IP 简化了
        paraC_IP[idx]=-1.0*(4.0*np.pi*configOffset[idx]**3)/magMomnent
        kr=k*configOffset[idx]
        ikr=1j*kr
        paraC_OP[idx] = -1.0*(4.0*np.pi*configOffset[idx]**3)/(magMomnent*(1.0+ikr-kr*kr)*np.exp(-1.0*ikr))
        if isIP:
            obsSecField[idx,:,:] *=1.0/paraC_IP[idx]*1e-6
        else:
            obsSecField[idx,:,:] *=1.0/paraC_OP[idx]*1e-6
    # 计算出一次场并加入obsData
    Hp = np.zeros(configNUm,dtype=np.complex128)
    for idx in range(configNUm):
        Hp[idx] = empymod.loop(srcLoc5d[idx], recLoc5d[idx],
                        depth=[0], res=[1/sigmaFullSpace, 1/sigmaFullSpace], freqtime=frequency, mrec=True, verb=0)
        if isIP:
            obsField[idx,:,:] = obsSecField[idx,:,:] + np.real(Hp[idx])
        else:
            obsField[idx,:,:] = obsSecField[idx,:,:] + 1.0j*np.imag(Hp[idx])
    if isIP:
        return (np.real(obsField), np.real(obsSecField))
    else:
        return (np.imag(obsField), np.imag(obsSecField))
#%%
if __name__ == "__main__":
    saveDataName ='data/forwardData01.npz'
    saveDataName = os.path.split(os.path.realpath(__file__))[0]+'/'+saveDataName
    #生成一个基础的模型
    # emitDirectionXYZ = np.array([1., 0., 1.0], dtype=np.float64)#发射线圈方向
    # receDirectionHCP = np.array([1, 0.0, -1.0], dtype=np.float64)#接受线圈方向HCP
    # receDirectionPERPx = np.array([1.0, .0, 0.0], dtype=np.float64)#接受线圈方向PERPx
    # receDirectionMore = np.array([1.0, 0.0, 3.0], dtype=np.float64)#接受线圈方向PERPx

    configNUm=4  #configuration 配置数量
    ########################################################
    #收发装置位置
    configOffset =np.array([1., 1.1, 2, 2.1], dtype=np.float64) #每组收发装置距离方向    
    configEmit = np.zeros((configNUm,3),dtype=np.float64) #每组收-装置位置方向
    configRece = np.zeros((configNUm,3),dtype=np.float64) #每组-发装置位置方向
    srcLoc = np.zeros((configNUm,5),dtype=np.float64)
    recLoc = np.zeros((configNUm,5),dtype=np.float64)
    for idx in range(configNUm):
        srcLoc[idx,0:3]=[-0.5*configOffset[idx], 0, 0]
        recLoc[idx,0:3]=[0.5*configOffset[idx], 0, 0]
    ########################################################
    #收发线圈方向
    for idC in range(configNUm):
        configEmit[idC,:] =np.array([0.0, 0.0, 1.0], dtype=np.float64)#接受线圈方向01
        srcLoc[idC, 3:]=[0, 90]
    if False:
        configRece[0,:] = np.array([0, 0, 1], dtype=np.float64)#接受线圈方向01
        configRece[1,:] = np.array([0, 1, 0], dtype=np.float64)#接受线圈方向02
        configRece[2,:] = np.array([0, 0, 1], dtype=np.float64)#接受线圈方向03
        configRece[3,:] = np.array([0, 1., 0], dtype=np.float64)#接受线圈方向04 
        recLoc[0, 3:] = [0, 90] #HCP #经度x方向为0，y方向为90，纬度90在北极
        recLoc[1, 3:] = [0, 0] #PERPx
        recLoc[2, 3:] = [0, 90]
        recLoc[3, 3:] = [0, 0]
    if True: #DULEM21s
        angle1 =0
        angle2 =90
        configRece[0,:] = np.array([0, 0, 1], dtype=np.float64)#接受线圈方向01
        configRece[1,:] = np.array([np.cos(angle1/180*np.pi), np.sin(angle1/180*np.pi), 0], dtype=np.float64)#接受线圈方向02
        configRece[2,:] = np.array([0, 0, 1], dtype=np.float64)#接受线圈方向03
        configRece[3,:] = np.array([np.cos(angle2/180*np.pi), np.sin(angle2/180*np.pi), 0], dtype=np.float64)#接受线圈方向04
        recLoc[0, 3:] = [0, 90]
        recLoc[1, 3:] = [angle1, 0]
        recLoc[2, 3:] = [0, 90]
        recLoc[3, 3:] = [angle2, 0]
    print(f"\tsrcLoc:\n{srcLoc}")
    print(f"\trecLoc:\n{recLoc}")
    NPhi = 91
    Nx = 121
    #这里必须是(-pi，pi)
    phiGrid = np.linspace(-1.0*np.pi, np.pi, NPhi, dtype=np.float64)
    zGrid = np.linspace(-15, 15, Nx, dtype=np.float64)
    rhoGrid0 = np.logspace(np.log10(0.01), np.log10(0.1), 5, dtype=np.float64)
    rhoGrid2 = np.logspace(np.log10(0.1), np.log10(0.5), 11, dtype=np.float64)
    rhoGrid3 = np.linspace(0.5, 8.5, 81, dtype=np.float64)
    rhoGrid4 = np.logspace(np.log10(8.5), np.log10(12), 30, dtype=np.float64)
    rhoGrid  = np.concatenate([rhoGrid0, rhoGrid2[1:], rhoGrid3[1:], rhoGrid4[1:]], axis=0)


    bgSigma = 0.01
    abSigma = 0.1
    abSigma2 = 0.001
    bgRhos = 1./bgSigma #背景电阻率
    abRhos = 1./abSigma  #异常电阻率
    abRhos2 = 1./abSigma2 #异常电阻率
    print(f"背景电阻：{bgRhos}, 异常电阻1:{abRhos},异常电阻2:{abRhos2}")

    bgMu = 1.0 #背景磁导率
    moreChi = 0.0 #异常磁化率
    abMu = 1.0+moreChi #异常磁导率
    isIP = False
    #%%
    magMomnent = 1.0
    frequency = 9000
    sigmaFullSpace = 1.0/bgRhos
    cyLinEMI = cylinLib.cyEMICylin(rhoGrid= rhoGrid,
                                phiGrid=phiGrid,
                                zGrid=zGrid,
                                configEmit=configEmit,
                                configRece=configRece,
                                configOffset=configOffset,
                                sigmaFullSpace = sigmaFullSpace,
                                frequency = frequency,
                                magMomnent = magMomnent)
    #%%
    SensFileName = os.path.split(os.path.realpath(__file__))[0]+'/'+"data/invSens02.npz"
    if not os.path.exists(SensFileName):
        print("Create senstive func...")
        cyLinEMI.genSens(isIP=isIP, intPtNum=3)
        SensMatrix4d = cyLinEMI.getSens()
        fileSens = np.savez(SensFileName, rhoGrid=rhoGrid, phiGrid=phiGrid, zGrid=zGrid, SensMatrix4d=SensMatrix4d, configRece = configRece, configEmit=configEmit, 
        configOffset = configOffset, frequency=frequency, isIP=isIP)
        print(f"Finished senstive func... Saved in {SensFileName}")
    else:
        fileSens = np.load(SensFileName, allow_pickle=True)
        SensMatrix4d = fileSens["SensMatrix4d"]
        rhoGrid_load = fileSens["rhoGrid"]
        phiGrid_load = fileSens["phiGrid"]
        zGrid_load = fileSens["zGrid"]
        isIP_load = fileSens["isIP"]
        freq_load = fileSens["frequency"]
        configRece_load =fileSens["configRece"]
        configEmit_load =fileSens["configEmit"]
        configOffset_load = fileSens["configOffset"]
        if (np.all(rhoGrid_load==rhoGrid) 
            and  np.all(phiGrid_load==phiGrid) 
            and np.all(zGrid_load==zGrid)
            and np.all(configRece_load == configRece)
            and np.all(configEmit_load == configEmit)
            and np.all(configOffset_load == configOffset)
            and freq_load == frequency
            and isIP_load==isIP):
            cyLinEMI.loadSens(SensMatrix4d)
        else:
            print("Re-generate senstive func...")
            cyLinEMI.genSens(isIP=isIP, intPtNum=3)
            SensMatrix4d = cyLinEMI.getSens()
            fileSens = np.savez(SensFileName, rhoGrid=rhoGrid, phiGrid=phiGrid, zGrid=zGrid, SensMatrix4d=SensMatrix4d, configRece = configRece, configEmit=configEmit,
            configOffset = configOffset, frequency=frequency, isIP=isIP)
            print(f"Finished senstive func... Saved in {SensFileName}")
    print("generate FFT transform...")
    cyLinEMI.initPredFFT()
    #%%
    model = np.zeros((np.size(rhoGrid)-1, np.size(phiGrid)-1, np.size(zGrid)-1),
                    dtype=np.complex128)
    print(f"模型大小:{np.shape(model)}")

    #取一个层状模型
    depth = [0.2, 5.1]
    for idrho in range(np.size(model, 0)):
        for idphi in range(np.size(model, 1)):#遍历每个单元
                modR = (rhoGrid[idrho]*0.5+rhoGrid[idrho+1]*0.5) #单元中心半径
                modPhi =  0.5*phiGrid[idphi]+0.5*phiGrid[idphi+1] #单元中心经度角
                Z = modR*np.sin(modPhi) # 高度
                # if(modPhi<np.pi and Z>0.5 and Z<2):
                if(modPhi<np.pi and Z>depth[0] and Z<depth[1]):
                    model[idrho, idphi, :]= 1.0/abRhos-1.0/bgRhos
    #%%
    #plotModel
    if False:
        Nrow = 1 # 1行
        Ncol = 5 # 5列
        sliceID = np.linspace(0, Nx-2, Ncol, endpoint= True, dtype=np.int32)
        print(sliceID)
        saveFigFileModel = os.path.split(os.path.realpath(__file__))[0]+'/'+f"figures/s{0:2d}_model.png"
        fig = plt.figure(figsize=(3*Ncol, 3*Nrow), dpi=300)
        rowspan = 3 #控制图大小
        colspan = 3 #
        FigureShape = (Nrow*rowspan+Nrow-1, Ncol*colspan+Ncol-1)
        rhoCenterArr = 0.5*rhoGrid[0:-1]+0.5*rhoGrid[1:]
        phiCenterArr = 0.5*phiGrid[0:-1]+0.5*phiGrid[1:]
        thetaGrid2d,rGrid2d= np.meshgrid(phiCenterArr,rhoCenterArr)
        for idCol in range(Ncol):
            for idRow in range(Nrow):
                # print(f"Loc:({idRow*rowspan+idRow},{idCol*colspan+idCol})")
                ax1 = plt.subplot2grid(shape=FigureShape,
                                loc=(idRow*rowspan+idRow, idCol*colspan+idCol), 
                                rowspan=rowspan, 
                                colspan=colspan,
                                projection='polar')
                pltData = np.real(model[:, :, sliceID[idCol]])
                polarFigure(fig,ax1,
                        thetaGrid2d, rGrid2d, pltData,
                        f"x={zGrid[sliceID[idCol]]:.2f} m", (np.pi*3.2/2, np.max(rhoGrid)*1.3), (idRow==0),
                        f"model", (np.pi*0.12, np.max(rhoGrid)*1.8), (idCol==0))
        fig.savefig(saveFigFileModel, bbox_inches = 'tight')
    #%%
    cyLinEMI.setModProperty(model)
    print("Start Forward...")
    cyLinEMI.runPred()
    obsData = cyLinEMI.getPredData(isIP)
    print("Finished Forward...")
    print(f"linIPOP id:{0}, Field:{obsData[0, (int)(NPhi/2) +1, (int)(Nx/2) +1]}")
    #计算出观测磁场的纯二次场
    obsField = np.zeros(np.shape(obsData), dtype=np.complex128)
    obsSecField = np.zeros(np.shape(obsData), dtype=np.complex128)
    if isIP:
        obsSecField = obsData.copy()
    else:
        obsSecField = 1j*obsData.copy() #因为OP是二次场的虚部，是实数, 所以乘上1j表示虚部
    #附属的参数paraC_IP，paraC_OP
    paraC_IP = np.zeros(configNUm,dtype=np.complex128)
    paraC_OP = np.zeros(configNUm,dtype=np.complex128)
    M_epsilon0 = 8.854187816292039e-12
    omega = np.pi*2*frequency
    mu = 1*4*np.pi*1e-7
    k = np.sqrt(-1j*omega*mu*sigmaFullSpace +omega*omega *mu *M_epsilon0)
    for idx in range(configNUm):
        paraC_IP[idx]=-1.0*(4.0*np.pi*configOffset[idx]**3)/magMomnent
        kr=k*configOffset[idx]
        ikr=1j*kr
        paraC_OP[idx] = -1.0*(4.0*np.pi*configOffset[idx]**3)/(magMomnent*(1.0+ikr-kr*kr)*np.exp(-1.0*ikr))
        if isIP:
            obsSecField[idx,:,:] *=1.0/paraC_IP[idx]*1e-6
        else:
            obsSecField[idx,:,:] *=1.0/paraC_OP[idx]*1e-6
    # 计算出一次场并加入obsData
    import empymod
    Hp = np.zeros(configNUm,dtype=np.complex128)
    HField= np.zeros(configNUm,dtype=np.complex128)
    empyIPOP = np.zeros(configNUm,dtype=np.complex128)
    for idx in range(configNUm):
        Hp[idx] = empymod.loop(srcLoc[idx], recLoc[idx],
                        depth=[0], res=[1/sigmaFullSpace, 1/sigmaFullSpace], freqtime=frequency, mrec=True, verb=0)
        HpTemp = empymod.loop([srcLoc[idx,0], srcLoc[idx,1], srcLoc[idx,2], 0,90],
                               [recLoc[idx,0], recLoc[idx,1], recLoc[idx,2], 0,90],
                        depth=[0], res=[1/sigmaFullSpace, 1/sigmaFullSpace], freqtime=frequency, mrec=True, verb=0)
        HField[idx] = empymod.loop(srcLoc[idx],recLoc[idx],
                        depth=depth, res=[1/sigmaFullSpace, abRhos, 1/sigmaFullSpace], freqtime=frequency, mrec=True, verb=0)
        empyIPOP[idx] = 1e6*np.imag((HField[idx]-Hp[idx]))/np.real(HpTemp)
        if isIP:
            obsField[idx,:,:] = obsSecField[idx,:,:]+np.real(Hp[idx])
        else:
            obsField[idx,:,:] = obsSecField[idx,:,:]+1.0j*np.imag(Hp[idx])
    #empymod 计算IPOP
    from sources.evaluateLayerResponse import evaluateOP2 as eval
    OPempymod = np.zeros(configNUm, dtype=np.complex128)
    OPIempymod = np.zeros(configNUm, dtype=np.complex128)
    OPMempymod = np.zeros(configNUm, dtype=np.complex128)
    OPCempymod = np.zeros(configNUm, dtype=np.complex128)
    elecRhos = np.array([1/sigmaFullSpace, abRhos, 1/sigmaFullSpace])
    bg_elecRhos = np.array([1/sigmaFullSpace, 1/sigmaFullSpace, 1/sigmaFullSpace])
    print(f"\t elecRhos:{elecRhos}\n\t bg_elecRhos:{bg_elecRhos}")
    for idx in range(configNUm):
        (OPempymod[idx], OPIempymod[idx],
        OPMempymod[idx], OPCempymod[idx])=eval(depth=depth, 
                                        elecRhos=np.array([1/sigmaFullSpace, abRhos, 1/sigmaFullSpace]),
                                        bg_elecRhos=np.array([1/sigmaFullSpace, 1/sigmaFullSpace, 1/sigmaFullSpace]), 
                                        magMu=np.array([1, 1, 1]),
                                        bg_magMu=np.array([1, 1, 1]),
                                        freq=frequency, 
                                        src=srcLoc[idx],
                                        rec=recLoc[idx])
    #调用函数实验：
    (HField_func, secHField_func) = getFieldFromIPOP(obsData = obsData,
                                        srcLoc5d = srcLoc,
                                        recLoc5d =  recLoc,
                                        sigmaFullSpace = sigmaFullSpace,
                                        magMomnent=magMomnent)
    idx=3
    print("========================\n\toutLog:")
    if isIP:
        print("\t计算的是IP, 实部")
    else:
        print("\t计算的是OP, 虚部")
    print(f"srcLoc:{srcLoc[idx]}, configEmit:{configEmit[idx]} ")
    print(f"recLoc:{recLoc[idx]}, configRece:{configRece[idx]}")
    print(f"depth:{depth}")
    print(f"--------------------------------")
    print(f"一次场      id:{idx}, Field:{Hp[idx]}")
    print(f"异常场      id:{idx}, Field :{HField[idx]}")
    print(f"线性异常场  id:{idx}, Field:{obsField[idx, (int)(NPhi/2) -1, (int)(Nx/2) -1]}")
    print(f"线性异常场F id:{idx}, Field:{HField_func[idx, (int)(NPhi/2) -1, (int)(Nx/2) -1]}")
    print(f"--------------------------------")
    print(f"二次场      id:{idx}, Field :{HField[idx]-Hp[idx]}")
    print(f"线性二次场  id:{idx}, Field:{obsSecField[idx, (int)(NPhi/2) -1, (int)(Nx/2) -1]}")
    print(f"线性异常场F id:{idx}, Field:{secHField_func[idx, (int)(NPhi/2) -1, (int)(Nx/2) -1]}")
    print(f"--------------------------------")
    print(f"linIPOP id:{idx}, Field:{np.real(obsData[idx, (int)(NPhi/2) -1, (int)(Nx/2) -1]) }")
    print(f"emIPOP  id:{idx}, Field :{empyIPOP[idx]}")
    print(f"emIPOP2 id:{idx}, Field :{OPempymod[idx]}, OPIempymod:{OPIempymod[idx]}")
    print(f"敏感度函数---------------------------")
    print(f"sensMat id:{idx}, Field:{SensMatrix4d[0, 0, 0, 0]}")
    
    if False:
        np.savez(saveDataName,
                rhoGrid=rhoGrid,
                phiGrid=phiGrid,
                zGrid=zGrid,
                configNUm=configNUm,
                configOffset=configOffset,
                configEmit = configEmit,
                configRece =configRece,
                isIP = isIP,
                model = model,
                obsData =obsData,
                obsField =obsField,
                Hp =Hp,
                paraC_IP=paraC_IP,
                paraC_OP=paraC_OP,
                freq=9000)
    print(f"obsData:{np.real(obsData[:,(int)(NPhi/2) -1, (int)(Nx/2) -1])}")
    print(f"obsField:{np.imag(obsField[:,(int)(NPhi/2) -1, (int)(Nx/2) -1])}")
    # print(f"Hp:{Hp}")
    forOP = np.real(np.array([np.sum(model*SensMatrix4d[0,:,:,:]),
             np.sum(model*SensMatrix4d[1,:,:,:]),
             np.sum(model*SensMatrix4d[2,:,:,:]),
             np.sum(model*SensMatrix4d[3,:,:,:])], dtype=np.complex128))
    print(f"OPIempymod:{np.real(OPIempymod)}")
    print(f"dotOP:{forOP}")