import numpy as np
import os, sys
import pandas as pd
if __name__ == "__main__":
    saveDataName = "/home/jintai/proj/tunnelSigma/experiment_03/data/invData01.npz"
    file = np.load(saveDataName, allow_pickle=True)
    #grid node information
    Node_rhoGrid = file["rhoGrid"]#半径
    Node_phiGrid = file["phiGrid"]#经度
    Node_zGrid = file["zGrid"]#深度
    #observe data
    obsData =file["obsData"]
    reConstructData=file["reConstructData"]
    #model
    model = file["model"]
    invMod =file["invMod"]
    #cylinder Slice
    rhoGrid = 0.5*Node_rhoGrid[0:-1]+0.5*Node_rhoGrid[1:]
    phiGrid = (0.5*Node_phiGrid[0:-1]+0.5*Node_phiGrid[1:])*180/np.pi
    zGrid = 0.5*Node_zGrid[0:-1]+0.5*Node_zGrid[1:]

    phiGrid3d, rhoGrid3d, zGrid3d = np.meshgrid(phiGrid, rhoGrid, zGrid)
    # rhoGrid3d, phiGrid3d, zGrid3d = np.meshgrid( rhoGrid, phiGrid, zGrid)
    print(f"rhoGrid:{np.shape(rhoGrid)},phiGrid:{np.shape(phiGrid)},zGrid:{np.shape(zGrid)}")
    print(f"phiGrid3d:{np.shape(phiGrid3d)}")
    print(f"model:{np.shape(model)}")
    xGrid3d = rhoGrid3d*np.cos(phiGrid3d/np.pi)
    yGrid3d = rhoGrid3d*np.sin(phiGrid3d/np.pi)
    
    print(f"invMod_max:{np.max(np.real(model))},min:{np.min(np.real(model))}")

    path = "/home/jintai/proj/tunnelSigma/experiment_03/data/"
    rhoID=120
    xFrame = pd.DataFrame(xGrid3d[rhoID, :, :])
    yFrame = pd.DataFrame(yGrid3d[rhoID, :, :])
    zFrame = pd.DataFrame(zGrid3d[rhoID, :, :])
    vFrame = pd.DataFrame(np.real(model[rhoID, :, :]))
    xFrame.to_csv(path+'s1_col02x.txt', sep='\t', header = None, index=False)
    yFrame.to_csv(path+'s1_col03y.txt', sep='\t', header = None, index=False)
    zFrame.to_csv(path+'s1_col01z.txt', sep='\t', header = None, index=False)
    vFrame.to_csv(path+'s1_col04v.txt', sep='\t', header = None, index=False)
    # xArray = xGrid3d[rhoID, 0:50, :].reshape(-1,1)
    # yArray = yGrid3d[rhoID, 0:50, :].reshape(-1,1)
    # zArray = zGrid3d[rhoID, 0:50, :].reshape(-1,1)
    # vArray = np.real(zGrid3d[rhoID, 0:50, :].reshape(-1,1))
    # print(np.shape(vArray))
    # combatData = np.concatenate([xArray,yArray,zArray,zArray], axis=1)
    # print(np.shape(combatData))
    # dataFrame = pd.DataFrame(combatData)
    # dataFrame.to_csv(path+'combat.txt', sep='\t', header = None, index=False)