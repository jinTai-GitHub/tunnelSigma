#%%
import numpy as np
import sys,os,timeit
sys.path.append("/home/jintai/proj/tunnelSigma")
import include.cyLinear as cylinLib
import mkl
mkl.get_max_threads()
def genCylinderMod(xNodeArray, yNodeArray, zNodeArray, XYZmod3d,
                rhoNodeArray, phiNodeArray, depthNodeArray):
    cylinMod3d = np.zeros((np.size(rhoNodeArray)-1, np.size(phiNodeArray)-1, np.size(depthNodeArray)-1), dtype=np.float64)
    #遍历柱坐标系网格的每个节点，看它对应直角坐标系的哪个位置
    count=0
    for idRho in range(np.size(rhoNodeArray)-1):
        rhoCenter = 0.5*(rhoNodeArray[idRho] +rhoNodeArray[idRho+1])
        for idPhi in range(np.size(phiNodeArray)-1):
            phiCenter = 0.5*(phiNodeArray[idPhi] +phiNodeArray[idPhi+1])
            xCenter = rhoCenter*np.cos(phiCenter)
            yCenter = rhoCenter*np.sin(phiCenter)
            xIndex = np.where(xNodeArray>xCenter)[0][0]-1
            yIndex = np.where(yNodeArray>yCenter)[0][0]-1
            for idDepth in range(np.size(depthNodeArray)-1):
                depthCenter = 0.5*(depthNodeArray[idDepth] +depthNodeArray[idDepth+1])
                zIndex = np.where(zNodeArray>depthCenter)[0][0]-1
                cylinMod3d[idRho, idPhi, idDepth] = XYZmod3d[zIndex, yIndex, xIndex]
    return cylinMod3d
#%%
if __name__ == "__main__":
    saveDataName ='data/invData02.npz'
    saveDataName = os.path.split(os.path.realpath(__file__))[0]+'/'+saveDataName
    #生成一个基础的模型
    emitDirectionXYZ = np.array([1., 0., 1.0], dtype=np.float64)#发射线圈方向
    receDirectionHCP = np.array([1, 0.0, -1.0], dtype=np.float64)#接受线圈方向HCP
    receDirectionPERPx = np.array([1.0, .0, 0.0], dtype=np.float64)#接受线圈方向PERPx
    receDirectionMore = np.array([1.0, 0.0, 3.0], dtype=np.float64)#接受线圈方向PERPx

    configNUm=4  #configuration 配置数量
    configOffset =np.array([1., 1.5, 2., 2.5], dtype=np.float64) #每组收发装置距离方向
    ########################################################
    configEmit = np.zeros((configNUm,3),dtype=np.float64) #每组收-装置位置方向
    configRece = np.zeros((configNUm,3),dtype=np.float64) #每组-发装置位置方向

    for idC in range(configNUm):
        configEmit[idC,:] =np.array([1, 0.0, 0.0], dtype=np.float64)#接受线圈方向01
    configRece[0,:] = np.array([-1, 0.5, .0], dtype=np.float64)#接受线圈方向01
    configRece[1,:] = np.array([-1., 0., 0.5], dtype=np.float64)#接受线圈方向02
    configRece[2,:] = np.array([-1, -0.5, .0], dtype=np.float64)#接受线圈方向03
    configRece[3,:] = np.array([-1., 0., -0.5], dtype=np.float64)#接受线圈方向04 
    NPhi = 91
    Nx = 121
    phiGrid = np.linspace(-np.pi, np.pi, NPhi, dtype=np.float64)
    zGrid = np.linspace(-15, 15, Nx, dtype=np.float64)
    # rhoGrid = np.logspace(np.log10(0.01), np.log10(0.1), 5, dtype=np.float64)
    rhoGrid2 = np.logspace(np.log10(0.1), np.log10(0.5), 11, dtype=np.float64)
    rhoGrid3 = np.linspace(0.5, 8.5, 81, dtype=np.float64)
    rhoGrid4 = np.logspace(np.log10(8.5), np.log10(12), 30, dtype=np.float64)
    rhoGrid  = np.concatenate([rhoGrid2, rhoGrid3[1:], rhoGrid4[1:]], axis=0)

    bgRhos = 1./0.05 #背景电阻率
    abRhos = 1./0.06  #异常电阻率
    abRhos2 = 1./0.06  #异常电阻率
    # bgRhos = 1./5 #背景电阻率
    # abRhos = 1./6  #异常电阻率
    # abRhos2 = 1./4  #异常电阻率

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
    SensFileName = os.path.split(os.path.realpath(__file__))[0]+'/'+"data/invSens02.npz"
    if not os.path.exists(SensFileName):
        print("Create senstive func...")
        cyLinEMI.genSens(isIP=isIP, intPtNum=3)
        SensMatrix4d = cyLinEMI.getSens()
        fileSens = np.savez(SensFileName, rhoGrid=rhoGrid, phiGrid=phiGrid, zGrid=zGrid, SensMatrix4d=SensMatrix4d, configRece = configRece, configEmit=configEmit,  isIP=isIP)
        print(f"Finished senstive func... Saved in {SensFileName}")
    else:
        fileSens = np.load(SensFileName, allow_pickle=True)
        SensMatrix4d = fileSens["SensMatrix4d"]
        rhoGrid_load = fileSens["rhoGrid"]
        phiGrid_load = fileSens["phiGrid"]
        zGrid_load = fileSens["zGrid"]
        isIP_load = fileSens["isIP"]
        configRece_load =fileSens["configRece"]
        configEmit_load =fileSens["configEmit"]
        if (np.all(rhoGrid_load==rhoGrid) 
            and  np.all(phiGrid_load==phiGrid) 
            and np.all(zGrid_load==zGrid)
            and np.all(configRece_load == configRece)
            and np.all(configEmit_load == configEmit)
            and isIP_load==isIP):
            cyLinEMI.loadSens(SensMatrix4d)
        else:
            print("Re-generate senstive func...")
            cyLinEMI.genSens(isIP=isIP, intPtNum=3)
            SensMatrix4d = cyLinEMI.getSens()
            fileSens = np.savez(SensFileName, rhoGrid=rhoGrid, phiGrid=phiGrid, zGrid=zGrid, SensMatrix4d=SensMatrix4d, configRece = configRece, configEmit=configEmit, isIP=isIP)
            print(f"Finished senstive func... Saved in {SensFileName}")
    print("generate FFT transform...")
    cyLinEMI.initPredFFT()
    #%%
    model = np.zeros((np.size(rhoGrid)-1, np.size(phiGrid)-1, np.size(zGrid)-1),
                    dtype=np.complex128)
    print(f"模型大小:{np.shape(model)}")

        #%% 3D two cubes
    if True:
        Nx = Ny= Nz = 400
        xNodeArray = np.linspace(-20, 20, Nx+1)
        yNodeArray = np.linspace(-20, 20, Ny+1)
        zNodeArray = np.linspace(-20, 20, Nz+1) # 钻进方向
        sigmaFullSpace = 1/10
        ZYXmod3d = np.zeros((Nz,Ny,Nx), dtype=np.float64)
        cubeA_RangeXYZ = np.array([[-1, 1], [-3, -1], [-6, -4]])
        cubeA_sigma = 1
        cubeB_RangeXYZ = np.array([[-1, 1], [1, 3], [4, 6]])
        cubeB_sigma = 1/3
        #cubeA
        xIDmin =np.where(xNodeArray < cubeA_RangeXYZ[0,0])[0][-1]
        xIDmax =np.where(xNodeArray > cubeA_RangeXYZ[0,1])[0][0]-1

        yIDmin =np.where(yNodeArray < cubeA_RangeXYZ[1,0])[0][-1]
        yIDmax =np.where(yNodeArray > cubeA_RangeXYZ[1,1])[0][0]-1

        zIDmin=np.where(zNodeArray < cubeA_RangeXYZ[2,0])[0][-1]+1
        zIDmax=np.where(zNodeArray > cubeA_RangeXYZ[2,1])[0][0]-1

        print(f"xRange:[{xNodeArray[xIDmin]},{xNodeArray[xIDmax]}]\n\t"
              +f"yRange:[{yNodeArray[yIDmin]},{yNodeArray[yIDmax]}]\n\t"
              +f"zRange:[{zNodeArray[zIDmin]},{zNodeArray[zIDmax]}]")

        ZYXmod3d[zIDmin:zIDmax,yIDmin:yIDmax,xIDmin:xIDmax] = cubeA_sigma
        #cube B
        xIDmin =np.where(xNodeArray < cubeB_RangeXYZ[0,0])[0][-1]
        xIDmax =np.where(xNodeArray > cubeB_RangeXYZ[0,1])[0][0]-1

        yIDmin =np.where(yNodeArray < cubeB_RangeXYZ[1,0])[0][-1]
        yIDmax =np.where(yNodeArray > cubeB_RangeXYZ[1,1])[0][0]-1

        zIDmin=np.where(zNodeArray < cubeB_RangeXYZ[2,0])[0][-1]+1
        zIDmax=np.where(zNodeArray > cubeB_RangeXYZ[2,1])[0][0]-1
        print(f"xRange:[{xNodeArray[xIDmin]},{xNodeArray[xIDmax]}]\n\t"
              +f"yRange:[{yNodeArray[yIDmin]},{yNodeArray[yIDmax]}]\n\t"
              +f"zRange:[{zNodeArray[zIDmin]},{zNodeArray[zIDmax]}]")
        ZYXmod3d[zIDmin:zIDmax,yIDmin:yIDmax,xIDmin:xIDmax] = cubeB_sigma
        cylinMod3d = genCylinderMod(xNodeArray, yNodeArray, zNodeArray, ZYXmod3d,
                    rhoGrid, phiGrid, zGrid)
    
    cyLinEMI.setModProperty(model)
    print("Start Forward...")
    cyLinEMI.runPred()
    obsData = cyLinEMI.getPredData(isIP)
    print("Finished Forward...")
    #%%反演
    print("setObsData...")
    cyLinEMI.setObsData(obsData)
    print("setLambda...")
    # data2 一个变，其他为1
    # data3 一个变，其他为10
    # data4 rho 10-500 ，其他 1
    # data5 rho 10-100, 其他1
    # data6 rho=50， lm 0.01-20, 其他1
    # data7 rho=10， lm 1, phi,x 一个变，一个为1
    # exp 7 , rho=10, phi=10, m=1, x=1
    # cyLinEMI.setLambda(lambdaRho=6.0,  lambdaPhi=1.5,  lambdaX=6,  lambdaM=0.3)
    # cyLinEMI.setLambda(lambdaRho=1e2,  lambdaPhi=1e2,  lambdaX=1e2,  lambdaM=0.3)
    # cyLinEMI.setLambda(lambdaRho=50,  lambdaPhi=5,  lambdaX=5,  lambdaM=0.3)
    # cyLinEMI.setLambda(lambdaRho = 10,  lambdaPhi =0.5,  lambdaX = 0.5,  lambdaM = 1)
    cyLinEMI.setLambda(lambdaRho=10.,  lambdaPhi=10.,  lambdaX=1.,  lambdaM=1.)
    print("inversion...")
    cyLinEMI.inversion()
    # cyLinEMI.multinaryInversion()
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