#%%
import numpy as np
import sys,os,timeit
sys.path.append("/home/jintai/proj/tunnelSigma")
import include.cyLinear as cylinLib

#%%
if __name__ == "__main__":
    saveDataName ='data/invData01.npz'
    saveDataName = os.path.split(os.path.realpath(__file__))[0]+'/'+saveDataName
    #生成一个基础的模型
    emitDirectionXYZ = np.array([0, .0, 1.0], dtype=np.float64)#发射线圈方向
    receDirectionHCP = np.array([0, .0, 1.0], dtype=np.float64)#接受线圈方向HCP
    receDirectionPERPx = np.array([1.0, .0, 0.0], dtype=np.float64)#接受线圈方向PERPx

    configNUm=4  #configuration 配置数量
    configOffset =np.array([1., 1.1, 2., 2.1], dtype=np.float64) #每组收发装置距离方向
    ########################################################
    configEmit = np.zeros((configNUm,3),dtype=np.float64) #每组收-装置位置方向
    configRece = np.zeros((configNUm,3),dtype=np.float64) #每组-发装置位置方向
    for idC in range(configNUm):
        configEmit[idC,:] =emitDirectionXYZ
        if idC%2: #奇数
            configRece[idC,:] =receDirectionPERPx
        else: #偶数
            configRece[idC,:] =receDirectionHCP
    NPhi = 181
    Nx = 201
    phiGrid = np.linspace(0.0, np.pi*2, NPhi, dtype=np.float64)
    zGrid = np.linspace(-25, 25, Nx, dtype=np.float64)
    rhoGrid = np.logspace(np.log10(0.01), np.log10(0.1), 5, dtype=np.float64)
    rhoGrid2 = np.logspace(np.log10(0.1), np.log10(0.5), 41, dtype=np.float64)
    rhoGrid3 = np.logspace(np.log10(0.5), np.log10(5.1), 81, dtype=np.float64)
    rhoGrid4 = np.logspace(np.log10(5.1), np.log10(15), 40, dtype=np.float64)
    rhoGrid  = np.concatenate([rhoGrid, rhoGrid2[1:], rhoGrid3[1:], rhoGrid4[1:]], axis=0)

    bgRhos = 100 #背景电阻率
    abRhos = 10 #异常电阻率
    bgMu = 1.0 #背景磁导率
    moreChi = 0.0 #异常磁化率
    abMu = 1.0+moreChi #异常磁导率
    isIP = False
    #%%
    cyLinEMI = cylinLib.cyEMICylin(rhoGrid= rhoGrid,
                                phiGrid=phiGrid,
                                zGrid=zGrid,
                                configEmit=configEmit,
                                configRece=configRece,
                                configOffset=configOffset,
                                sigmaFullSpace = 1.0/bgRhos,
                                frequency = 9000,
                                magMomnent = 1.0)
    #%%
    SensFileName = os.path.split(os.path.realpath(__file__))[0]+'/'+"data/invSens01.npz"
    if not os.path.exists(SensFileName):
        print("Create senstive func...")
        cyLinEMI.genSens(isIP=isIP, intPtNum=3)
        SensMatrix4d = cyLinEMI.getSens()
        fileSens = np.savez(SensFileName, rhoGrid=rhoGrid, phiGrid=phiGrid, zGrid=zGrid, SensMatrix4d=SensMatrix4d, isIP=isIP)
        print(f"Finished senstive func... Saved in {SensFileName}")
    else:
        fileSens = np.load(SensFileName, allow_pickle=True)
        SensMatrix4d = fileSens["SensMatrix4d"]
        rhoGrid_load = fileSens["rhoGrid"]
        phiGrid_load = fileSens["phiGrid"]
        zGrid_load = fileSens["zGrid"]
        isIP_load = fileSens["isIP"]
        if (np.all(rhoGrid_load==rhoGrid) 
            and  np.all(phiGrid_load==phiGrid) 
            and np.all(zGrid_load==zGrid)
            and isIP_load==isIP):
            cyLinEMI.loadSens(SensMatrix4d)
        else:
            print("Re-generate senstive func...")
            cyLinEMI.genSens(isIP=isIP, intPtNum=3)
            SensMatrix4d = cyLinEMI.getSens()
            fileSens = np.savez(SensFileName, rhoGrid=rhoGrid, phiGrid=phiGrid, zGrid=zGrid, SensMatrix4d=SensMatrix4d, isIP=isIP)
            print(f"Finished senstive func... Saved in {SensFileName}")
    print("generate FFT transform...")
    cyLinEMI.initPredFFT()
    #%%
    model = np.zeros((np.size(rhoGrid)-1, np.size(phiGrid)-1, np.size(zGrid)-1),
                    dtype=np.complex128)
    print(f"模型大小:{np.shape(model)}")
    #取一个台型异常做实验
    # model[80:110, 25:65, 80:120]= 1.0/abRhos-1.0/bgRhos
    for idrho in range(np.size(model, 0)):
        for idphi in range(np.size(model, 1)):#遍历每个单元
                modR = (rhoGrid[idrho]*0.5+rhoGrid[idrho+1]*0.5) #单元中心半径
                modPhi =  0.5*phiGrid[idphi]+0.5*phiGrid[idphi+1] #单元中心经度角
                if(modPhi<np.pi and modR*np.sin(modPhi)>2.0 and modR*np.sin(modPhi)<3.0 and modR<5.0):
                    model[idrho,idphi, 20:40]= 1.0/abRhos-1.0/bgRhos
                    model[idrho,idphi, 70:130]= 1.0/abRhos-1.0/bgRhos
                    model[idrho,idphi, 160:180]= 1.0/abRhos-1.0/bgRhos
                    # model[idrho,idphi, :]= 1.0/abRhos-1.0/bgRhos
    cyLinEMI.setModProperty(model)
    print("Start Forward...")
    cyLinEMI.runPred()
    obsData = cyLinEMI.getPredData(isIP)
    print("Finished Forward...")
    #%%反演
    print("setObsData...")
    cyLinEMI.setObsData(obsData)
    print("setLambda...")
    cyLinEMI.setLambda(lambdaRho=10.0,  lambdaPhi=10.0,  lambdaX=1.0,  lambdaM=1.0)
    print("inversion...")
    cyLinEMI.inversion()
    print("getInvMod...")
    invMod = cyLinEMI.getInvMod()
    #%%重建数据并保存
    print("ReConstruceMod...")
    cyLinEMI.setModProperty(invMod)
    print("ReRun...")
    cyLinEMI.runPred()
    reConstructData = cyLinEMI.getPredData(isIP)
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
            invMod =invMod,
            obsData =obsData,
            reConstructData=reConstructData,
            freq=9000)
    print(f"obsData:{np.real(obsData[:,(int)(NPhi/2) +1, (int)(Nx/2) +1])}")
    print(f"reConstructData:{np.real(reConstructData[:,(int)(NPhi/2) +1, (int)(Nx/2) +1])}")
    forOP = [np.sum(model*SensMatrix4d[0,:,:,:]),
             np.sum(model*SensMatrix4d[1,:,:,:]),
             np.sum(model*SensMatrix4d[2,:,:,:]),
             np.sum(model*SensMatrix4d[3,:,:,:])]
    print(f"frowardOP:{forOP}")
    #%%
    # os.system("python -u  '/home/jintai/proj/tunnelSigma/experiment_03/plotFunc.py' ")