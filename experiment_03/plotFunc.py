#%%
import numpy as np
import sys, os
import time
import matplotlib as mpl
import matplotlib.cm as cm
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
# import myTool.myColor as diyColor
# import seaborn as sns
import pandas as pd
import numpy as np
plt.rc('font', family='Times New Roman')

#%%
def sliceFigure(fig,ax1, xGrid, yGrid, vals, SubFigName, SubFigLoc):
    #绘制模型的切片
    levelsN  =50
    cmap = cm.get_cmap('RdBu_r',levelsN)
    newCmap = cmap(np.linspace(0, 1, 256))#色标分片
    # vmin = -0.2
    # vmax = 0.8
    # print(f"np.min(vals):{np.min(vals)}")
    # print(f"np.max(vals):{np.max(vals)}")
    cmap = mcolors.ListedColormap(newCmap[10:240])#截取(去掉太红太蓝的)
    # bounds = np.linspace(-0.01, 0.01, 11)
    # norm = mpl.colors.BoundaryNorm(bounds, cmap.N, extend='max')
    if (np.min(vals)<0.0 and np.max(vals) >0.0):
        norm = mcolors.TwoSlopeNorm(vmin=np.min(vals), vcenter=0., vmax=np.max(vals))
        acf1 = ax1.contourf(xGrid, yGrid, vals, levels=levelsN, cmap=cmap,norm=norm)#图
    else:
        acf1 = ax1.contourf(xGrid, yGrid, vals, levels=levelsN, cmap=cmap)#图
    clb =fig.colorbar(acf1, ax=ax1,
                    location='right', pad=0.1,)
    clb.ax.set_title(r'$\Delta \sigma$ (S/m)', fontdict={'fontsize': 10})
    # clb.set_ticks(np.arange(-0.01,0.011, 0.002))
    # clb.update_ticks()
    ax1.text(SubFigLoc[0], SubFigLoc[1], SubFigName,  color='k', size=16,)

    # ax1.set_xlabel(r"$\rho$(m)", labelpad = 0.)
    # ax1.set_ylabel(r"$\phi$($\circ$)", labelpad = -10.)
    ax1.tick_params(axis='y', colors=(0,0,0,0))# 透明刻度值
    ax1.tick_params(axis='x', pad  = -1., )

    ax1.set_theta_direction('counterclockwise')
    ax1.set_theta_zero_location('W')
    ax1.set_thetagrids([0,45,90,135,225, 270, 315])
    ax1.set_rlim(np.min(yGrid), np.max(yGrid))#设置极径范围
    ax1.set_rlabel_position(180)#半径标签的角度位置
    ax1.set_rscale('linear')
    # ax1.set_rgrids(np.arange(2., np.max(yGrid), 2))#半径网格的位置
    ax1.grid(visible=True, color = 'gray', linestyle = '--', linewidth = 0.4, axis='y')

    # ax1.set_title(f"Slice at X={SubFigName}m")
def obsFigure(fig,ax1, xGrid, yGrid, vals, SubFigName):
    levelsN  =50
    cmap = cm.get_cmap('RdBu_r',levelsN)
    newCmap = cmap(np.linspace(0, 1, 256))#色标分片
    cmap = mcolors.ListedColormap(newCmap[10:240])#截取(去掉太红太蓝的)
    acf1 = ax1.contourf(xGrid, yGrid, vals, levels=levelsN, cmap=cmap,)#图
    clb =fig.colorbar(acf1, ax=ax1)
    clb.ax.set_title(r'$\Delta \sigma$ [S/m]',fontdict={'fontsize': 10})
    ax1.set_xlabel(r"X(m)", labelpad = -1.)
    ax1.invert_yaxis()
    ax1.set_ylabel(r"$\phi$($\circ$)", labelpad = -1.)
    ax1.set_xlim([-25,25])
    ax1.set_title(f"Slice at X={xGrid[int(np.size(xGrid,0)/2+1), int(np.size(xGrid,1)/2+1)]}m")

#%%
if __name__=="__main__":
    saveDataName = os.path.split(os.path.realpath(__file__))[0]+'/'+"data/invData02.npz"
    saveFigFile = os.path.split(os.path.realpath(__file__))[0]+'/'+"figures/data02.png"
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

    modelNode = np.zeros((np.size(model,0), np.size(model,1)+1, np.size(model,2)),dtype=np.complex128)
    modelNode[:,0:-1,:] = model
    modelNode[:,-1,:] = 0.5*model[:,-1,:]+ 0.5*model[:,0,:]

    invModNode = np.zeros(np.shape(modelNode),dtype=np.complex128)
    invModNode[:,0:-1,:] =invMod
    invModNode[:,-1,:] = 0.5*invMod[:,-1,:]+ 0.5*invMod[:,0,:]
    maxr = np.max(cellRhoGRid)
    r, theta = np.meshgrid(cellRhoGRid, phiGrid)
    print(f"shape(model):{np.shape(model)}")
    print(f"shape(theta):{np.shape(theta)}")
    #%%
    sliceModID = int(np.size(model,2)/2)+1
    fig, ax = plt.subplots(figsize=(4,3),dpi=600,subplot_kw=dict(projection='polar'))
    sliceFigure(fig,ax,
                theta, r, np.real(modelNode[:, :, sliceModID]).T,
                "(a)", (np.pi*7/4, maxr*1.3))
    fig.savefig(os.path.split(os.path.realpath(__file__))[0]+'/figures/'+"model_(a).png",
                        bbox_inches = 'tight')
    #%%
    fig, ax = plt.subplots(figsize=(4,3),dpi=600,subplot_kw=dict(projection='polar'))
    sliceFigure(fig,ax, 
                theta, r, np.real(invModNode[:, :, sliceModID]).T, 
                "(b)", (np.pi*7/4, maxr*1.3))
    fig.savefig(os.path.split(os.path.realpath(__file__))[0]+'/figures/'+"modelInv_(b).png",
                        bbox_inches = 'tight')
    #%%
    fig, ax = plt.subplots(figsize=(4,3),dpi=600,subplot_kw=dict(projection='polar'))
    sliceFigure(fig,ax, 
                theta, r, np.real(invModNode[:, :, 90]).T, 
                "(e)", (np.pi*7/4, maxr*1.3))
    fig.savefig(os.path.split(os.path.realpath(__file__))[0]+'/figures/'+"modelInv_(e).png",
                        bbox_inches = 'tight')
    #%%
    fig, ax = plt.subplots(figsize=(4,3),dpi=600)
    obsFigure(fig,ax, obsYGrid, obsXGrid, np.real(obsData[3, :, :]), "(c)")
    fig.savefig(os.path.split(os.path.realpath(__file__))[0]+'/figures/'+"obsData_(c).png",
                        bbox_inches = 'tight')
    
    fig, ax = plt.subplots(figsize=(4,3),dpi=600)
    obsFigure(fig,ax, obsYGrid, obsXGrid, np.real(reConstructData[3, :, :]), "(d)")
    fig.savefig(os.path.split(os.path.realpath(__file__))[0]+'/figures/'+"reConstructData_(d).png",
                        bbox_inches = 'tight')
    #%%
    print(f"invMod maxValue:{np.max(np.real(invMod))}")
    print(f"rePredOP maxValue:{np.max(np.real(reConstructData))}")