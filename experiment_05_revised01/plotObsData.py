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
def polarFigure(fig, ax1, rhoGrid, phiGrid, vals, SubFigName, SubFigLoc, ifTitle, yLabT, yLabLoc, ifyLabel):
    #绘制模型的切片 圆形那个吧
    # ax1 = plt.subplot2grid(shape=FigureShape,
    #                        loc=(idRow*rowspan+idRow, idCol*colspan+idCol), 
    #                         rowspan=rowspan, 
    #                         colspan=colspan,
    #                         projection='polar')
    levelsN  =50
    cmap = cm.get_cmap('RdBu_r',levelsN)
    newCmap = cmap(np.linspace(0, 1, 256))#色标分片
    cmap = mcolors.ListedColormap(newCmap[10:240])#截取(去掉太红太蓝的)
    if (np.min(vals)<0.0 and np.max(vals) >0.0):
        norm = mcolors.TwoSlopeNorm(vmin=np.min(vals), vcenter=0., vmax=np.max(vals))
        acf1 = ax1.contourf(rhoGrid, phiGrid, vals, levels=levelsN, cmap=cmap,norm=norm)#图
    else:
        acf1 = ax1.contourf(rhoGrid, phiGrid, vals, levels=levelsN, cmap=cmap)#图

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
    ax1.set_rlim(np.min(phiGrid), np.max(phiGrid))#设置极径范围
    ax1.set_rlabel_position(180)#半径标签的角度位置
    ax1.set_rscale('linear')
    # ax1.set_rgrids(np.arange(2., np.max(yGrid), 2))#半径网格的位置
    ax1.grid(visible=True, color = 'gray', linestyle = '--', linewidth = 0.4, axis='y')

if __name__ =="__main__":
    saveFigName ='figures/mod_cubes_A.npz'
    saveFigName = os.path.split(os.path.realpath(__file__))[0]+'/'+saveFigName
    #读取model
    loadDataFiles = os.path.split(os.path.realpath(__file__))[0]+'/'+"data/mod_cubes.npz"
    dataLoaded = np.load(loadDataFiles, allow_pickle=True)
    rhoNodeArray = dataLoaded['rhoNodeArray']
    depthNodeArray = dataLoaded['depthNodeArray']
    configNUm = dataLoaded['configNUm']
    configOffset = dataLoaded['configOffset']
    configEmit = dataLoaded['configEmit']
    configRece = dataLoaded['configRece']
    isIP = dataLoaded['isIP']
    cylinMod3d = dataLoaded['model']
    HField_func = dataLoaded['HField_func']
    secHField_func =dataLoaded['secHField_func']
    obsIPOP = dataLoaded['obsIPOP']
    freq =dataLoaded['freq']


    