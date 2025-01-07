import numpy as np
import sys, os
import time
import matplotlib as mpl
import matplotlib.cm as cm
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import pandas as pd
import numpy as np
plt.rc('font', family='Times New Roman')

def sliceFigure(fig,ax1, xGrid, yGrid, vals, SubFigName, SubFigLoc, ifTitle, yLabT, yLabLoc, ifyLabel):
    #绘制模型的切片 圆形那个吧
    levelsN  =50
    cmap = cm.get_cmap('RdBu_r',levelsN)
    newCmap = cmap(np.linspace(0, 1, 256))#色标分片
    cmap = mcolors.ListedColormap(newCmap[10:240])#截取(去掉太红太蓝的)
    if (np.min(vals)<0.0 and np.max(vals) >0.0):
        norm = mcolors.TwoSlopeNorm(vmin=np.min(vals), vcenter=0., vmax=np.max(vals))
        acf1 = ax1.contourf(xGrid, yGrid, vals, levels=levelsN, cmap=cmap,norm=norm)#图
    else:
        acf1 = ax1.contourf(xGrid, yGrid, vals, levels=levelsN, cmap=cmap)#图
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
    ax1.set_rlim(np.min(yGrid), np.max(yGrid))#设置极径范围
    ax1.set_rlabel_position(180)#半径标签的角度位置
    ax1.set_rscale('linear')
    # ax1.set_rgrids(np.arange(2., np.max(yGrid), 2))#半径网格的位置
    ax1.grid(visible=True, color = 'gray', linestyle = '--', linewidth = 0.4, axis='y')

def rectSlice(fig,ax1, xGrid, yGrid, vals, SubFigName, SubFigLoc, ifTitle, yLabT, yLabLoc, ifyLabel,ifXtick,ifYtick):
    levelsN  =50
    cmap = cm.get_cmap('RdBu_r',levelsN)
    newCmap = cmap(np.linspace(0, 1, 256))#色标分片
    cmap = mcolors.ListedColormap(newCmap[10:240])#截取(去掉太红太蓝的)
    if (np.min(vals)<0.0 and np.max(vals) >0.0):
        norm = mcolors.TwoSlopeNorm(vmin=np.min(vals), vcenter=0., vmax=np.max(vals))
        acf1 = ax1.contourf(xGrid, yGrid, vals, levels=levelsN, cmap=cmap,norm=norm)#图
    else:
        acf1 = ax1.contourf(xGrid, yGrid, vals, levels=levelsN, cmap=cmap)#图
    # acf1 = ax1.contourf(xGrid, yGrid, vals, levels=levelsN, cmap=cmap,)#图
    clb =fig.colorbar(acf1, ax=ax1)
    # clb.ax.set_title(r'sens',fontdict={'fontsize': 10})
    # ax1.set_xlabel(r"X(m)", labelpad = -1.)
    # ax1.set_ylabel(r"$\phi$($\circ$)", labelpad = -1.)
    
    ax1.set_xticks(np.arange(0,361,90))
    ax1.set_yticks(np.arange(-15,16,5))
    
    ax1.set_ylim([-15,15])
    ax1.set_xlim([0,360])
    ax1.invert_yaxis()
    if ifTitle:
        ax1.text(SubFigLoc[0], SubFigLoc[1], SubFigName,  color='k', size=16,)
    if ifyLabel:
        ax1.text(yLabLoc[0], yLabLoc[1], yLabT,  color='k', size=16, rotation=90)
    if not ifXtick:
        ax1.tick_params(axis='x', colors=(0,0,0,0))# 透明刻度值
    if not ifYtick:
        ax1.tick_params(axis='y', colors=(0,0,0,0))# 透明刻度值    
def phiSliceFig(fig,ax1, xGrid, yGrid, vals, SubFigName, SubFigLoc, ifTitle, yLabT, yLabLoc, ifyLabel ,ifXtick,ifYtick):
    levelsN  =50
    cmap = cm.get_cmap('RdBu_r',levelsN)
    newCmap = cmap(np.linspace(0, 1, 256))#色标分片
    cmap = mcolors.ListedColormap(newCmap[10:240])#截取(去掉太红太蓝的)
    if (np.min(vals)<0.0 and np.max(vals) >0.0):
        norm = mcolors.TwoSlopeNorm(vmin=np.min(vals), vcenter=0., vmax=np.max(vals))
        acf1 = ax1.contourf(xGrid, yGrid, vals, levels=levelsN, cmap=cmap,norm=norm)#图
    else:
        acf1 = ax1.contourf(xGrid, yGrid, vals, levels=levelsN, cmap=cmap)#图
    # acf1 = ax1.contourf(xGrid, yGrid, vals, levels=levelsN, cmap=cmap,)#图
    clb =fig.colorbar(acf1, ax=ax1)
    # clb.ax.set_title(r'sens',fontdict={'fontsize': 10})
    ax1.set_xticks(np.arange(0,15,3))
    ax1.set_yticks(np.arange(-15,16,5))
    ax1.set_ylim([-15,15])
    ax1.set_xlim([0, 12])
    ax1.invert_yaxis()
    if ifTitle:
        ax1.text(SubFigLoc[0], SubFigLoc[1], SubFigName,  color='k', size=16,)
    if ifyLabel:
        ax1.text(yLabLoc[0], yLabLoc[1], yLabT,  color='k', size=16, rotation=90)
    if not ifXtick:
        ax1.tick_params(axis='x', colors=(0,0,0,0))# 透明刻度值
    if not ifYtick:
        ax1.tick_params(axis='y', colors=(0,0,0,0))# 透明刻度值  
if __name__ =="__main__":
    configID = 1
    saveDataName = os.path.split(os.path.realpath(__file__))[0]+'/'+"data/sensData_XY.npz"
    saveFigFileZ = os.path.split(os.path.realpath(__file__))[0]+'/'+f"figures/XY{configID:2d}_z.png"
    saveFigFilePhi = os.path.split(os.path.realpath(__file__))[0]+'/'+f"figures/XY{configID:2d}_phi.png"
    saveFigFileRho = os.path.split(os.path.realpath(__file__))[0]+'/'+f"figures/XY{configID:2d}_Rho.png"
    fileSens = np.load(saveDataName, allow_pickle=True)
    SensMatrix4d = fileSens["SensMatrix4d"]
    rhoGrid_load = fileSens["rhoGrid"]
    phiGrid_load = fileSens["phiGrid"]
    zGrid_load = fileSens["zGrid"]
    isIP_load = fileSens["isIP"]
    configRece_load =fileSens["configRece"]
    configEmit_load =fileSens["configEmit"]
    print(f"shape(SensMatrix4d):{np.shape(SensMatrix4d)}")
    print(f"shape(rhoGrid_load):{np.shape(rhoGrid_load)}")
    print(f"shape(phiGrid_load):{np.shape(phiGrid_load)}")
    print(f"shape(zGrid_load):{np.shape(zGrid_load)}")

    rhoArr = 0.5*rhoGrid_load[0:-1]+0.5*rhoGrid_load[1:]
    zArr = 0.5*zGrid_load[0:-1]+0.5*zGrid_load[1:]
    phiArr = phiGrid_load.copy()
    spSens = np.shape(SensMatrix4d)
    newSens = np.zeros((spSens[0], spSens[1], spSens[2]+1,spSens[3]), dtype=np.complex128)
    newSens[:,:,:-1,:] = SensMatrix4d
    newSens[:,:, -1,:]  = 0.5*SensMatrix4d[:,:,-1,:]+ 0.5*SensMatrix4d[:,:,0,:]
    print(f"shape(newSens):{np.shape(newSens)}")
    rGrid, thetaGrid= np.meshgrid(rhoArr, phiArr)
    maxr = np.max(rhoArr)
    ###################################################
    ### prepare
    sliceLoc = np.linspace(-5, 5, 7)+0.2
    sliceIdx = []
    for idx in range(np.size(sliceLoc)):
        sliceIdx.append(np.abs(zArr-sliceLoc[idx]).argmin())
    fig = plt.figure(figsize=(2.7*np.size(sliceIdx), 2.7*spSens[0]), dpi=600)
    fig.suptitle(f"EmitDir:{configEmit_load[0]}")
    Ncol = np.size(sliceIdx)
    Nrow = spSens[0]
    rowspan = 4
    colspan = 4
    FigureShape = (Nrow*rowspan+Nrow-1, Ncol*colspan+Ncol-1)
    ###################################################
    ### 圆形切片
    for idCol in range(np.size(sliceLoc)):
        for idRow in range(spSens[0]):
            # print(f"Loc:({idRow*rowspan+idRow},{idCol*colspan+idCol})")
            ax1 = plt.subplot2grid(shape=FigureShape,
                            loc=(idRow*rowspan+idRow, idCol*colspan+idCol), 
                            rowspan=rowspan, 
                            colspan=colspan,
                            projection='polar')
            pltData = np.real(newSens[idRow, :,:, sliceIdx[idCol]]).T
            # pltData[np.where(pltData>0.)] /= np.max(pltData[np.where(pltData>0.)])
            # pltData[np.where(pltData<0.)] /= np.max(np.abs(pltData[np.where(pltData<0.)]))
            sliceFigure(fig,ax1,
                    thetaGrid, rGrid, pltData,
                    f"x={sliceLoc[idCol]:.2f} m", (np.pi*3.2/2, maxr*1.3), (idRow==0),
                    f"RT:{configRece_load[idRow]}", (np.pi*0.12, maxr*1.8), (idCol==0))
    # plt.show()
    fig.savefig(saveFigFileZ, bbox_inches = 'tight')
    ###################################################
    ### rho切片
    if True:
        rhoSlice = np.linspace(0.5,5.5, 5)
        Ncol = np.size(rhoSlice)
        rhoIdx = []
        for idx in range(np.size(rhoSlice)):
            rhoIdx.append(np.abs(rhoArr-rhoSlice[idx]).argmin())
        fig = plt.figure(figsize=(2.7*np.size(rhoIdx), 2.7*spSens[0]), dpi=600)
        fig.suptitle(f"EmitDir:{configEmit_load[0]}")
        phiCellArr = (0.5*phiGrid_load[0:-1]+0.5*phiGrid_load[1:])*180/np.pi
        yGrid, xGrid = np.meshgrid(zArr, phiCellArr)
        rowspan = 6
        colspan = 4
        FigureShape = (Nrow*rowspan+Nrow-1, Ncol*colspan+Ncol-1)
        for idCol in range(np.size(rhoIdx)):
            for idRow in range(spSens[0]):
                ax1 = plt.subplot2grid(shape=FigureShape,
                                loc=(idRow*rowspan+idRow, idCol*colspan+idCol), 
                                rowspan=rowspan, 
                                colspan=colspan)
                pltData = np.real(SensMatrix4d[idRow, rhoIdx[idCol],:,: ])
                # pltData[np.where(pltData>0.)] /= np.max(pltData[np.where(pltData>0.)])
                # pltData[np.where(pltData<0.)] /= np.max(np.abs(pltData[np.where(pltData<0.)]))
                rectSlice(fig,ax1,
                        xGrid, yGrid, pltData,
                        rf"$\rho$={rhoSlice[idCol]:.2f} m", (160, -18), (idRow==0),
                        f" {configRece_load[idRow]}", (-150, 5), (idCol==0),
                        (idRow==(spSens[0]-1)), (idCol==0), )
        # plt.show()
        fig.savefig(saveFigFileRho, bbox_inches = 'tight')
    ###################################################
    ### phi切片
    if True:
        phiSlice = np.linspace(0, 360, 7)[:-1]
        Ncol = np.size(phiSlice)
        phiIdx = []
        for idx in range(np.size(phiSlice)):
            phiIdx.append(np.abs(phiCellArr-phiCellArr[idx]).argmin())
        fig = plt.figure(figsize=(2.7*np.size(phiIdx), 2.7*spSens[0]), dpi=600)
        fig.suptitle(f"EmitDir:{configEmit_load[0]}")
        yGrid, xGrid = np.meshgrid(zArr, rhoArr)
        rowspan = 6
        colspan = 4
        FigureShape = (Nrow*rowspan+Nrow-1, Ncol*colspan+Ncol-1)
        for idCol in range(np.size(phiIdx)):
            for idRow in range(spSens[0]):
                ax1 = plt.subplot2grid(shape=FigureShape,
                                loc=(idRow*rowspan+idRow, idCol*colspan+idCol), 
                                rowspan=rowspan, 
                                colspan=colspan)
                pltData = np.real(SensMatrix4d[idRow, :,phiIdx[idCol],: ])
                pltData[np.where(pltData>0.)] = pltData[np.where(pltData>0.)]**(1/4)
                pltData[np.where(pltData<0.)] = -1*(-1*pltData[np.where(pltData<0.)])**(1/4)
                phiSliceFig(fig,ax1,
                        xGrid, yGrid, pltData,
                        rf"$\phi$={phiSlice[idCol]:.2f} $\circ$", (4, -18), (idRow==0),
                        f" {configRece_load[idRow]}", (-5, 5), (idCol==0),
                        (idRow==(spSens[0]-1)), (idCol==0), )
        # plt.show()
        fig.savefig(saveFigFilePhi, bbox_inches = 'tight')