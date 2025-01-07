import numpy as np
import os,sys
# 根据笛卡尔坐标系的模型生成柱坐标模型
#XYZmod3d 为(Nz, Ny, Nx)
#cylinMod3d (Nrho, Nphi, Ndep)
#数组为节点数组（长度比模型对应维度+1
#x轴对应 phi=0, y轴对应 phi=90, 
# y轴指向深部 z轴指向前进方向
#笛卡尔坐标系模型应该比坐标系大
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
                # count+=1
                # if not count % 100000:
                #     print(f"{count}:cylinGrid :{depthCenter}")
                #     print(f"{count}:xyzGrid   :{zNodeArray[zIndex]}")
    return cylinMod3d
if __name__=="__main__":
    #%% 褶皱模型
    Nx = Ny= Nz = 400
    xNodeArray = np.linspace(-20, 20, Nx+1)
    yNodeArray = np.linspace(-20, 20, Ny+1)
    zNodeArray = np.linspace(-20, 20, Nz+1) # 钻进方向

    NPhi = 121
    Ndepth = 201
    phiNodeArray = np.linspace(-1.0*np.pi, np.pi, NPhi, dtype=np.float64)
    depthNodeArray = np.linspace(-20, 20, Ndepth, dtype=np.float64)
    rhoGrid2 = np.logspace(np.log10(0.1), np.log10(0.5), 11, dtype=np.float64)
    rhoGrid3 = np.linspace(0.5, 8.5, 81, dtype=np.float64)
    rhoGrid4 = np.logspace(np.log10(8.5), np.log10(12), 31, dtype=np.float64)
    rhoNodeArray  = np.concatenate([rhoGrid2, rhoGrid3[1:], rhoGrid4[1:]], axis=0)
    NRho = np.size(rhoNodeArray)-1
    bgSigma = 1.0/100
    abSigma = 1.0/10
    sigmaFullSpace = bgSigma
    abSigmaList = np.array([abSigma])
    NLayer = 3
    XYZmod3d = np.zeros((Nz,Ny,Nx), dtype=np.float64)

    
    #%% 2D 褶皱
    if False:
        #计算分界线位置
        zCenterArray = 0.5*(zNodeArray[1:]+zNodeArray[0:-1])
        yCenterArray = np.zeros((NLayer-1, Nz-1),dtype=np.float64)
        for idz in range(Nz-1):
            if zCenterArray[idz] > 15 or zCenterArray[idz] <-15:
                yCenterArray[0,idz] = 1
                yCenterArray[1,idz] = 2
            else:
                yCenterArray[0,idz] = np.cos(np.pi*zCenterArray[idz]/15)*2 -1
                yCenterArray[1,idz] = np.cos(np.pi*zCenterArray[idz]/15)*2 +1
        #给模型赋值
        for idz in range(Nz-1):
            zCenter = 0.5*(zNodeArray[idz]+zNodeArray[idz+1])
            for idy in range(Ny-1):
                yCenter = 0.5*(yNodeArray[idy]+yNodeArray[idy+1])
                if (yCenter >yCenterArray[0,idz] 
                    and yCenter <yCenterArray[1,idz]):
                    XYZmod3d[idz, idy,:]=abSigma
                else:
                    XYZmod3d[idz, idy,:]=bgSigma

        cylinMod3d = genCylinderMod(xNodeArray, yNodeArray, zNodeArray, XYZmod3d,
                    rhoNodeArray, phiNodeArray, depthNodeArray)
        print(f"cylinder grid Shape:{np.shape(cylinMod3d)}")
        modFileName = os.path.split(os.path.realpath(__file__))[0]+'/'+"data/mod_fold.npz"
        np.savez(modFileName,
                rhoNodeArray=rhoNodeArray,
                phiNodeArray=phiNodeArray,
                depthNodeArray=depthNodeArray,
                cylinMod3d = cylinMod3d,
                sigmaFullSpace = sigmaFullSpace,
                abSigmaList = abSigmaList,)
    
    #%% 1D layer model
    if False:
        depth = np.array([3, 5])
        layerSigmaList = np.array([0.01, 0.1, 0.01],dtype=np.float64)
        #首先等于最后一层，然后看是否是前面的层
        XYZmod3d[:,:,:]= layerSigmaList[-1]
        #给模型赋值
        count1= 0
        for idz in range(Nz-1):
            zCenter = 0.5*(zNodeArray[idz]+zNodeArray[idz+1])
            for idy in range(Ny-1):
                yCenter = 0.5*(yNodeArray[idy]+yNodeArray[idy+1])
                for idL in range( np.size(depth)):
                    if yCenter<depth[idL]:
                        XYZmod3d[idz, idy, :] = layerSigmaList[idL]
                        count1+=1
                        if not count1% 10000:
                            print(f"count1:{count1}: z:{zCenter}, y:{yCenter},para:{layerSigmaList[idL]}")
                        break #退出这层for
        cylinMod3d = genCylinderMod(xNodeArray, yNodeArray, zNodeArray, XYZmod3d,
                    rhoNodeArray, phiNodeArray, depthNodeArray)
        print(f"cylinder grid Shape:{np.shape(cylinMod3d)}")
        modFileName = os.path.split(os.path.realpath(__file__))[0]+'/'+"data/mod_Layer.npz"
        np.savez(modFileName,
                rhoNodeArray=rhoNodeArray,
                phiNodeArray=phiNodeArray,
                depthNodeArray=depthNodeArray,
                cylinMod3d = cylinMod3d,
                sigmaFullSpace = sigmaFullSpace,
                depth=depth,
                layerSigmaList = layerSigmaList,)
    
    #%% 3D two cubes
    if True:
        modFileName = os.path.split(os.path.realpath(__file__))[0]+'/'+"data/mod_cubes_20m.npz" 
        sigmaFullSpace = 1/10
        ZYXmod3d = sigmaFullSpace+np.zeros((Nz,Ny,Nx), dtype=np.float64)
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
                    rhoNodeArray, phiNodeArray, depthNodeArray)
        print(f"min cylinMod3d:{np.min(cylinMod3d)}")
        print(f"max cylinMod3d:{np.max(cylinMod3d)}")
        np.savez(modFileName,
                rhoNodeArray=rhoNodeArray,
                phiNodeArray=phiNodeArray,
                depthNodeArray=depthNodeArray,
                cylinMod3d = cylinMod3d,
                sigmaFullSpace = sigmaFullSpace,
                cubeA_RangeXYZ = cubeA_RangeXYZ,
                cubeB_RangeXYZ =cubeB_RangeXYZ,
                )