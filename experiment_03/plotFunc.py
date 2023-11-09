#%%
import numpy as np
import sys, os
import time
import matplotlib as mpl
import matplotlib.cm as cm
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import myTool.myColor as diyColor
import seaborn as sns
import pandas as pd
import numpy as np
plt.rc('font', family='Times New Roman')

#%%
def sliceFigure(fig,ax1, xGrid, yGrid, vals, SubFigName):
    levelsN  =50
    cmap = cm.get_cmap('RdBu_r',levelsN)
    newCmap = cmap(np.linspace(0, 1, 256))#色标分片
    cmap = mcolors.ListedColormap(newCmap[10:240])#截取(去掉太红太蓝的)
    acf1 = ax1.contourf(xGrid, yGrid, vals, levels=levelsN, cmap=cmap,)#图
    clb =fig.colorbar(acf1, ax=ax1)
    clb.ax.set_title(r'$\Delta \Sigma$ [S/m]',fontdict={'fontsize': 10})
    # ax1.annotate(SubFigName, SubFigLoc, color='k',size=16,)
    ax1.set_xlabel(r"$\rho$(m)", labelpad = -1.)
    ax1.invert_yaxis()
    ax1.set_ylabel(r"$\phi$($\circ$)", labelpad = -1.)
    ax1.set_title(f"Slice at X={xGrid[int(np.size(xGrid,0)/2+1), int(np.size(xGrid,1)/2+1)]}m")
def sliceModel(fig,ax1, xGrid, yGrid, vals, SubFigName):
    levelsN  =50
    cmap = cm.get_cmap('RdBu_r',levelsN)
    newCmap = cmap(np.linspace(0, 1, 256))#色标分片
    cmap = mcolors.ListedColormap(newCmap[10:240])#截取(去掉太红太蓝的)
    acf1 = ax1.contourf(xGrid, yGrid, vals, levels=levelsN, cmap=cmap,)#图
    clb =fig.colorbar(acf1, ax=ax1)
    clb.ax.set_title(r'$\Delta \Sigma$ [S/m]',fontdict={'fontsize': 10})
    ax1.set_xlabel(r"X(m)", labelpad = -1.)
    ax1.invert_yaxis()
    ax1.set_ylabel(r"$\phi$($\circ$)", labelpad = -1.)
    ax1.set_xlim([-25,25])
    ax1.set_title(f"Slice at X={xGrid[int(np.size(xGrid,0)/2+1), int(np.size(xGrid,1)/2+1)]}m")

#%%
if __name__=="__main__":
    saveDataName = os.path.split(os.path.realpath(__file__))[0]+'/'+"data/invData01.npz"
    saveFigFile = os.path.split(os.path.realpath(__file__))[0]+'/'+"figures/data01.png"
    file = np.load(saveDataName, allow_pickle=True)
    rhoGrid = file["rhoGrid"]
    phiGrid = file["phiGrid"]
    zGrid = file["zGrid"]
    obsData =file["obsData"]
    reConstructData=file["reConstructData"]
    model = file["model"]
    invMod =file["invMod"]
    cellRhoGRid = 0.5*rhoGrid[0:-1]+0.5*rhoGrid[1:]
    cellPhiGRid = (0.5*phiGrid[0:-1]+0.5*phiGrid[1:])*180/np.pi
    cellZGRid = 0.5*zGrid[0:-1]+0.5*zGrid[1:]
    yGrid, xGrid = np.meshgrid(cellPhiGRid, cellRhoGRid)# 是yGrid,xGrid=meshgrtid(xCoord,yCoord)
    obsYGrid, obsXGrid = np.meshgrid(cellZGRid, cellPhiGRid)

    fig, ax = plt.subplots(figsize=(4,3),dpi=600)
    sliceFigure(fig,ax, xGrid, yGrid, np.real(model[:, :, 101]), "(a)")
    fig.savefig(os.path.split(os.path.realpath(__file__))[0]+'/figures/'+"model_(a).png",
                        bbox_inches = 'tight')
    #%%
    fig, ax = plt.subplots(figsize=(4,3),dpi=600)
    sliceFigure(fig,ax, xGrid, yGrid, np.real(invMod[:, :, 101]), "(b)")
    fig.savefig(os.path.split(os.path.realpath(__file__))[0]+'/figures/'+"modelInv_(b).png",
                        bbox_inches = 'tight')
    #%%
    fig, ax = plt.subplots(figsize=(4,3),dpi=600)
    sliceModel(fig,ax, obsYGrid, obsXGrid, np.real(obsData[3, :, :]), "(c)")
    fig.savefig(os.path.split(os.path.realpath(__file__))[0]+'/figures/'+"obsData_(c).png",
                        bbox_inches = 'tight')
    
    fig, ax = plt.subplots(figsize=(4,3),dpi=600)
    sliceModel(fig,ax, obsYGrid, obsXGrid, np.real(reConstructData[3, :, :]), "(d)")
    fig.savefig(os.path.split(os.path.realpath(__file__))[0]+'/figures/'+"reConstructData_(d).png",
                        bbox_inches = 'tight')
    #%%
    print(f"invMod maxValue:{np.max(np.real(invMod))}")
    print(f"rePredOP maxValue:{np.max(np.real(reConstructData))}")