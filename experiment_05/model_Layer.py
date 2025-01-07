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
def obsFigure(fig, ax1, depthGrid, phiGrid, vals, SubFigName):
    levelsN  =50
    cmap = cm.get_cmap('RdBu_r',levelsN)
    newCmap = cmap(np.linspace(0, 1, 256))#色标分片
    cmap = mcolors.ListedColormap(newCmap[10:240])#截取(去掉太红太蓝的)
    acf1 = ax1.contourf(depthGrid, phiGrid, vals, levels=levelsN, cmap=cmap,)#图
    clb =fig.colorbar(acf1, ax=ax1)
    clb.ax.set_title(r'$\Delta \sigma$ [S/m]',fontdict={'fontsize': 10})
    ax1.set_xlabel(r"X(m)", labelpad = -1.)
    ax1.invert_yaxis()
    ax1.set_ylabel(r"$\phi$($\circ$)", labelpad = -1.)
    ax1.set_xlim([-25,25])
    ax1.set_title(f"Slice at X={depthGrid[int(np.size(depthGrid,0)/2+1), int(np.size(depthGrid,1)/2+1)]}m")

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
    saveFigFileModel = os.path.split(os.path.realpath(__file__))[0]+'/'+f"figures/s{0:2d}_mod_Layer.png"
    #读取model
    modFileName = os.path.split(os.path.realpath(__file__))[0]+'/'+"data/mod_Layer.npz"
    modelFile = np.load(modFileName, allow_pickle=True)
    rhoNodeArray = modelFile['rhoNodeArray']
    phiNodeArray = modelFile['phiNodeArray']
    depthNodeArray = modelFile['depthNodeArray']
    cylinMod3d =  modelFile['cylinMod3d']
    sigmaFullSpace = modelFile['sigmaFullSpace']
    layerSigmaList = modelFile['layerSigmaList']
    depth=modelFile['depth']
    SensFileName = modFileName.split("npz")[0]+"_sens.npz"
    Nrho = np.size(rhoNodeArray)
    Nphi = np.size(phiNodeArray)
    Ndepth = np.size(depthNodeArray)
    print(f"{'='*40}\n"
            f"\tload Mod: {modFileName};\n"
            +f"\tload sens:{SensFileName};\n"
            +f"\trhoNodeArray size:{np.shape(rhoNodeArray)};\n"
            +f"\tphiNodeArray size:{np.shape(phiNodeArray)};\n"
            +f"\tdepthNodeArray size:{np.shape(depthNodeArray)};\n"
            +f"\tmodel shape: {np.shape(cylinMod3d)}")
    #%%生成一个基础的模型
    configNUm=4  #configuration 配置数量
    configOffset =np.array([1., 1.5, 2., 2.5], dtype=np.float64) #每组收发装置距离方向
    configEmit = np.zeros((configNUm,3),dtype=np.float64) #每组收-装置位置方向
    configRece = np.zeros((configNUm,3),dtype=np.float64) #每组-发装置位置方向
    for idC in range(configNUm):
        configEmit[idC,:] =np.array([0.0, 0.0, 1.0], dtype=np.float64)#接受线圈方向01
    configRece[0,:] = np.array([-1, 1, .0], dtype=np.float64)#接受线圈方向01
    configRece[1,:] = np.array([-1., 0., 1], dtype=np.float64)#接受线圈方向02
    configRece[2,:] = np.array([-1, -1, .0], dtype=np.float64)#接受线圈方向03
    configRece[3,:] = np.array([-1., 0., -1], dtype=np.float64)#接受线圈方向04    
    #计算出empymod方向
    srcLoc = np.zeros((configNUm,5),dtype=np.float64)
    recLoc = np.zeros((configNUm,5),dtype=np.float64)
    for idx in range(configNUm):
        srcLoc[idx,0:3]=[-0.5*configOffset[idx], 0, 0]
        recLoc[idx,0:3]=[0.5*configOffset[idx], 0, 0]
    srcLoc[:, 3:] = [0, 90]#经度x方向为0，y方向为90，纬度90在北极
    recLoc[0, 3:] = [180-45, 0]
    recLoc[1, 3:] = [180, 45]
    recLoc[2, 3:] = [180+45, 0]
    recLoc[3, 3:] = [180, -45]
    if True:
        configRece[0,:] = np.array([0, 0, 1], dtype=np.float64)#接受线圈方向01
        configRece[1,:] = np.array([1, 0, 0], dtype=np.float64)#接受线圈方向02
        configRece[2,:] = np.array([0, 0, 1], dtype=np.float64)#接受线圈方向03
        configRece[3,:] = np.array([1.,0., 0], dtype=np.float64)#接受线圈方向04
        recLoc[0, 3:] = [0, 90]
        recLoc[1, 3:] = [0,0]
        recLoc[2, 3:] = [0, 90]
        recLoc[3, 3:] = [0,0]
    print(f"\tsrcLoc:\n{srcLoc}")
    print(f"\trecLoc:\n{recLoc}")


    #%%
    magMomnent = 1.0
    frequency = 9000
    isIP = False
    cyLinEMI = cylinLib.cyEMICylin(rhoGrid= rhoNodeArray,
                                phiGrid=phiNodeArray,
                                zGrid=depthNodeArray,
                                configEmit=configEmit,
                                configRece=configRece,
                                configOffset=configOffset,
                                sigmaFullSpace = sigmaFullSpace,
                                frequency = frequency,
                                magMomnent = magMomnent)
    
    #%%
    if not os.path.exists(SensFileName):
        print("Create senstive func...")
        cyLinEMI.genSens(isIP=isIP, intPtNum=3)
        SensMatrix4d = cyLinEMI.getSens()
        fileSens = np.savez(SensFileName, rhoNodeArray=rhoNodeArray, phiNodeArray=phiNodeArray, depthNodeArray=depthNodeArray, SensMatrix4d=SensMatrix4d, configRece = configRece,
        configOffset = configOffset,configEmit=configEmit, frequency=frequency, isIP=isIP)
        print(f"Finished senstive func... Saved in {SensFileName}")
    else:
        fileSens = np.load(SensFileName, allow_pickle=True)
        SensMatrix4d = fileSens["SensMatrix4d"]
        rhoGrid_load = fileSens["rhoNodeArray"]
        phiGrid_load = fileSens["phiNodeArray"]
        zGrid_load = fileSens["depthNodeArray"]
        isIP_load = fileSens["isIP"]
        freq_load = fileSens["frequency"]
        configRece_load =fileSens["configRece"]
        configEmit_load =fileSens["configEmit"]
        configOffset_load = fileSens["configOffset"]
        if (np.all(rhoGrid_load==rhoNodeArray) 
            and  np.all(phiGrid_load==phiNodeArray) 
            and np.all(zGrid_load==depthNodeArray)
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
            fileSens = np.savez(SensFileName, rhoNodeArray=rhoNodeArray, phiNodeArray=phiNodeArray, depthNodeArray=depthNodeArray, SensMatrix4d=SensMatrix4d, configRece = configRece,
            configOffset = configOffset,configEmit=configEmit, frequency=frequency, isIP=isIP)
            print(f"Finished senstive func... Saved in {SensFileName}")
    print("generate FFT transform...")
    cyLinEMI.initPredFFT()


    #%% plotModel
    if False:
        Nrow = 1 # 1行
        Ncol = 5 # 5列
        sliceID = np.linspace(0, Ndepth-2, Ncol, endpoint= True, dtype=np.int32)
        print(sliceID)
        fig = plt.figure(figsize=(3*Ncol, 3*Nrow), dpi=300)
        rowspan = 3 #控制图大小
        colspan = 3 #
        FigureShape = (Nrow*rowspan+Nrow-1, Ncol*colspan+Ncol-1)
        rhoCenterArr = 0.5*rhoNodeArray[0:-1]+0.5*rhoNodeArray[1:]
        phiCenterArr = 0.5*phiNodeArray[0:-1]+0.5*phiNodeArray[1:]
        thetaGrid2d,rGrid2d= np.meshgrid(phiCenterArr,rhoCenterArr)
        for idCol in range(Ncol):
            for idRow in range(Nrow):
                # print(f"Loc:({idRow*rowspan+idRow},{idCol*colspan+idCol})")
                ax1 = plt.subplot2grid(shape=FigureShape,
                                loc=(idRow*rowspan+idRow, idCol*colspan+idCol), 
                                rowspan=rowspan, 
                                colspan=colspan,
                                projection='polar')
                pltData = np.real(cylinMod3d[:, :, sliceID[idCol]])
                polarFigure(fig,ax1,
                        thetaGrid2d, rGrid2d, pltData,
                        f"x={depthNodeArray[sliceID[idCol]]:.2f} m", (np.pi*3.2/2, np.max(rhoNodeArray)*1.3), (idRow==0),
                        f"model", (np.pi*0.12, np.max(rhoNodeArray)*1.8), (idCol==0))
        fig.savefig(saveFigFileModel, bbox_inches = 'tight')
    
    #%%
    cylinMod3d -=sigmaFullSpace
    model = np.zeros((np.size(rhoNodeArray)-1, np.size(phiNodeArray)-1, np.size(depthNodeArray)-1),
                    dtype=np.complex128)
    print(f"模型大小:{np.shape(model)}")
    #取一个层状模型
    abRhos = 10
    for idrho in range(np.size(model, 0)):
        for idphi in range(np.size(model, 1)):#遍历每个单元
                modR = (rhoNodeArray[idrho]*0.5+rhoNodeArray[idrho+1]*0.5) #单元中心半径
                modPhi =  0.5*phiNodeArray[idphi]+0.5*phiNodeArray[idphi+1] #单元中心经度角
                Z = modR*np.sin(modPhi) # 高度
                if(modPhi>0 and Z>depth[0] and Z<depth[1]):
                    model[idrho, idphi, :]= 1.0/abRhos-sigmaFullSpace
    print(np.max(model))
    print(np.min(model))
    cyLinEMI.setModProperty(cylinMod3d.astype(np.complex128))
    print("Start Forward...")
    cyLinEMI.runPred()
    obsData = cyLinEMI.getPredData(isIP)
    print("Finished Forward...")
    #计算出观测磁场的纯二次场
    (HField_func, secHField_func) = getFieldFromIPOP(obsData = obsData,
                                        srcLoc5d = srcLoc,
                                        recLoc5d =  recLoc,
                                        sigmaFullSpace = sigmaFullSpace,
                                        magMomnent=magMomnent)
    #%%
    #empymod 计算IPOP
    from sources.evaluateLayerResponse import evaluateOP2 as eval
    OPempymod = np.zeros(configNUm, dtype=np.complex128)
    OPIempymod = np.zeros(configNUm, dtype=np.complex128)
    OPMempymod = np.zeros(configNUm, dtype=np.complex128)
    OPCempymod = np.zeros(configNUm, dtype=np.complex128)
    elecRhos = 1.0/layerSigmaList
    bg_elecRhos = np.zeros(np.shape(elecRhos))+1.0/sigmaFullSpace
    magMu = np.ones(np.shape(elecRhos))
    bg_magMu = np.ones(np.shape(elecRhos))
    # depth = np.array([0.2, 3])
    for idx in range(configNUm):
        (OPempymod[idx], OPIempymod[idx],
        OPMempymod[idx], OPCempymod[idx])=eval(depth=depth, 
                                        elecRhos=elecRhos,
                                        bg_elecRhos=bg_elecRhos, 
                                        magMu=magMu,
                                        bg_magMu=bg_magMu,
                                        freq=frequency, 
                                        src=srcLoc[idx],
                                        rec=recLoc[idx])
        
    #调用函数实验：
    idx=0
    print("========================\n\toutLog:")
    if isIP:
        print("\t计算的是IP, 实部")
    else:
        print("\t计算的是OP, 虚部")
    print(f"\tdepth:{depth}, frequency:{frequency}")
    print(f"\telecRhos:{elecRhos}")
    print(f"\tbg_elecRhos:{bg_elecRhos}")
    print(f"\tsrcLoc:{srcLoc[idx]}, configEmit:{configEmit[idx]} ")
    print(f"\trecLoc:{recLoc[idx]}, configRece:{configRece[idx]}")
    print(f"\t--------------------------------")
    print(f"\t线性异常场F id:{idx}, Field:{HField_func[idx, (int)(Nphi/2) +1, (int)(Ndepth/2) +1]}")
    print(f"\t--------------------------------")
    print(f"\t线性异常场F id:{idx}, Field:{secHField_func[idx, (int)(Nphi/2) +1, (int)(Ndepth/2) +1]}")
    print(f"\t--------------------------------")
    print(f"\tlinIPOP id:{idx}, Field:{np.real(obsData[idx, (int)(Nphi/2) +1, (int)(Ndepth/2) +1]) }")
    print(f"\tempyOP  id:{idx}, Field :{OPempymod[idx]}")
    if False:
        np.savez(saveDataName,
                rhoNodeArray=rhoNodeArray,
                phiNodeArray=phiNodeArray,
                depthNodeArray=depthNodeArray,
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