import numpy as np
import os, sys
def coordTrans(cylindricalArray):
    pass

def genPlot3d_C_L(xGrid2d, yGrid2d, zGrid2d, vGrid2d, file,isClockwise=False, isNew=False):
    """xGrid2d, yGrid2d, zGrid2d为节点坐标网格\n
    vGrid2d为单元中心值，比节点网格数量小
    """
    workType = "a"
    if isNew:
        workType="w"
    with open(file, workType, encoding='utf-8') as f:  # 打开文件
        for idRow in range(np.size(vGrid2d,0)):
            for idCol in range(np.size(vGrid2d,1)):
                # f.write自带文件关闭功能，不需要再写f.close()
                f.write(f">  -Z{vGrid2d[idRow,idCol]}\n")
                if isClockwise:
                    f.write(f" {xGrid2d[idRow,idCol]:.6f} {yGrid2d[idRow,idCol]:.6f} {zGrid2d[idRow,idCol]:.6f}\n")
                    f.write(f" {xGrid2d[idRow+1,idCol]:.6f} {yGrid2d[idRow+1,idCol]:.6f} {zGrid2d[idRow+1,idCol]:.6f}\n")
                    f.write(f" {xGrid2d[idRow+1,idCol+1]:.6f} {yGrid2d[idRow+1,idCol+1]:.6f} {zGrid2d[idRow+1,idCol+1]:.6f}\n")
                    f.write(f" {xGrid2d[idRow,idCol+1]:.6f} {yGrid2d[idRow,idCol+1]:.6f} {zGrid2d[idRow,idCol+1]:.6f}\n")
                else:
                    f.write(f" {xGrid2d[idRow,idCol]:.6f} {yGrid2d[idRow,idCol]:.6f} {zGrid2d[idRow,idCol]:.6f}\n")
                    f.write(f" {xGrid2d[idRow,idCol+1]:.6f} {yGrid2d[idRow,idCol+1]:.6f} {zGrid2d[idRow,idCol+1]:.6f}\n")
                    f.write(f" {xGrid2d[idRow+1,idCol+1]:.6f} {yGrid2d[idRow+1,idCol+1]:.6f} {zGrid2d[idRow+1,idCol+1]:.6f}\n")
                    f.write(f" {xGrid2d[idRow+1,idCol]:.6f} {yGrid2d[idRow+1,idCol]:.6f} {zGrid2d[idRow+1,idCol]:.6f}\n")

if __name__ == "__main__":
    saveDataName = "/home/jintai/proj/tunnelSigma/experiment_03/data/invData01.npz"
    file = np.load(saveDataName, allow_pickle=True)
    #grid node information
    rhoGrid = file["rhoGrid"]#半径
    phiGrid = file["phiGrid"]#经度
    zGrid = file["zGrid"]#深度
    #observe data
    obsData =file["obsData"]
    reConstructData=file["reConstructData"]
    #model
    model = file["model"]
    invMod =file["invMod"]
    #cylinder Slice
    phiGrid3d, rhoGrid3d, zGrid3d = np.meshgrid(phiGrid, rhoGrid, zGrid)
    print(f"rhoGrid:{np.shape(rhoGrid)},phiGrid:{np.shape(phiGrid)},zGrid:{np.shape(zGrid)}")
    print(f"phiGrid3d:{np.shape(phiGrid3d)}")
    print(f"model:{np.shape(model)}")
    xGrid3d = rhoGrid3d*np.cos(phiGrid3d)
    yGrid3d = rhoGrid3d*np.sin(phiGrid3d)
    
    genPlot3d_C_L(xGrid3d[:, :, 100],
                    yGrid3d[:,:,100],
                    zGrid3d[:,:,100],
                    np.real(model[:,:,100]), 
                    "/home/jintai/proj/tunnelSigma/experiment_03/data/mySlip_3d.gmt",
                    isClockwise=False, isNew=True)
    rhoID=80
    genPlot3d_C_L(xGrid3d[rhoID, 20:121, :],
                    yGrid3d[rhoID, 20:121, :],
                    zGrid3d[rhoID, 20:121, :],
                    np.real(model[rhoID,20:120,:]),
                    "/home/jintai/proj/tunnelSigma/experiment_03/data/mySlip_3d.gmt",isClockwise=True, isNew=False)
    rhoID=60
    genPlot3d_C_L(xGrid3d[rhoID, 20:121, :],
                    yGrid3d[rhoID, 20:121, :],
                    zGrid3d[rhoID, 20:121, :],
                    np.real(model[rhoID,20:120,:]),
                    "/home/jintai/proj/tunnelSigma/experiment_03/data/mySlip_3d.gmt",isClockwise=True, isNew=False)
    rhoID=120
    genPlot3d_C_L(xGrid3d[rhoID, 20:121, :],
                    yGrid3d[rhoID, 20:121, :],
                    zGrid3d[rhoID, 20:121, :],
                    np.real(model[rhoID,20:120,:]),
                    "/home/jintai/proj/tunnelSigma/experiment_03/data/mySlip_3d.gmt",isClockwise=True, isNew=False)
    print(f"invMod_max:{np.max(np.real(model))},min:{np.min(np.real(model))}")
    #run shell gmt
    os.system("cd /home/jintai/proj/tunnelSigma/experiment_03/data && bash ./gmtPlot.sh")