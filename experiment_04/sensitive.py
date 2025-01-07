import numpy as np
import sys,os,timeit
sys.path.append("/home/jintai/proj/tunnelSigma")
import include.cyLinear as cylinLib
##########################################################
###
if __name__=="__main__":
    #生成一个基础的模型
    configNUm=4  #configuration 配置数量
    configOffset =np.array([1., 1., 2., 2.], dtype=np.float64) #每组收发装置距离方向
    ########################################################
    ##装置参数
    configEmit = np.zeros((configNUm,3),dtype=np.float64) #每组收-装置位置方向
    configRece = np.zeros((configNUm,3),dtype=np.float64) #每组-发装置位置方向
    if False:
        for idC in range(configNUm):
            configEmit[idC,:] = np.array([0., 0., 1.0], dtype=np.float64)#发射线圈方向
        configRece[0,:] = np.array([0., 0.0, 1.0], dtype=np.float64)#接受线圈方向01
        configRece[1,:] = np.array([1.0, 0., .0], dtype=np.float64)#接受线圈方向02
        configRece[2,:] = np.array([0., 0.0, 1.0], dtype=np.float64)#接受线圈方向03
        configRece[3,:] = np.array([1.0, 0., .0], dtype=np.float64)#接受线圈方向04
    else:
        for idC in range(configNUm):
            configEmit[idC,:] = np.array([1., 0., 0.0], dtype=np.float64)#发射线圈方向
        configRece[0,:] = np.array([1,  0, 0.], dtype=np.float64)#接受线圈方向01
        configRece[1,:] = np.array([0., 1, 0.], dtype=np.float64)#接受线圈方向02
        configRece[2,:] = np.array([1,  0, 0.], dtype=np.float64)#接受线圈方向03
        configRece[3,:] = np.array([0., 1, 0.], dtype=np.float64)#接受线圈方向04
    ########################################################
    ##网格参数
    NPhi = 91
    Nx = 121
    phiGrid = np.linspace(-np.pi, np.pi, NPhi, dtype=np.float64)
    zGrid = np.linspace(-15, 15, Nx, dtype=np.float64)
    # rhoGrid = np.logspace(np.log10(0.01), np.log10(0.1), 5, dtype=np.float64)
    rhoGrid2 = np.logspace(np.log10(0.1), np.log10(0.5), 11, dtype=np.float64)
    rhoGrid3 = np.linspace(0.5, 8.5, 81, dtype=np.float64)
    rhoGrid4 = np.logspace(np.log10(8.5), np.log10(12), 30, dtype=np.float64)
    rhoGrid  = np.concatenate([rhoGrid2, rhoGrid3[1:], rhoGrid4[1:]], axis=0)
    ########################################################
    ##模型参数
    bgRhos = 100 #背景电阻率
    abRhos = 10 #异常电阻率
    abRhos2 = 1000    
    bgMu = 1.0 #背景磁导率
    moreChi = 0.0 #异常磁化率
    abMu = 1.0+moreChi #异常磁导率
    isIP = False
    ########################################################
    ##生成系统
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
    ########################################################
    ##计算敏感度函数
    SensFileName = os.path.split(os.path.realpath(__file__))[0]+'/'+"data/sensData_XY.npz"
    if True:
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
    if False:
        SensFileName = os.path.split(os.path.realpath(__file__))[0]+'/'+"data/sensData_XY.npz"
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
    ########################################################
    ##绘制敏感度切片
    