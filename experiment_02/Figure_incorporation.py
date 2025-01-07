#%%
import numpy as np
import sys, os
import time
import matplotlib as mpl
import matplotlib.cm as cm
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import myTool.myColor as diyColor
import pandas as pd
import numpy as np
import plotFunc
plt.rc('font', family='Times New Roman')
#%%
if __name__== "__main__":
    saveDataName = os.path.split(os.path.realpath(__file__))[0]+'/'+"data/data01.npz"
    saveFigFile = os.path.split(os.path.realpath(__file__))[0]+'/'+"figures/data01.png"
    file = np.load(saveDataName, allow_pickle=True)
    # print(file.files)
    xCoord = file["varThickness"]
    OPemi = file["OPemi"]
    OPIempymod = file["OPIempymod"]
    channelName=["HCP1.0", "PERPx1.1", "HCP2.0", "PERPx2.1"]
    # colorList4 = [diyColor.keqin[0].rgbaNorm,
    #                 diyColor.keqin[2].rgbaNorm,
    #                 diyColor.keqin[4].rgbaNorm,
    #                 diyColor.keqin[7].rgbaNorm]
    colorList4 = [diyColor.colorGroup1[0].hex,
                    diyColor.colorGroup1[2].hex,
                    diyColor.colorGroup1[-3].hex,
                    diyColor.colorGroup1[8].hex]
    #%%
    ##=======================================
    ## figure a
    ##=======================================
    fig = plt.figure(figsize=(8,7),dpi=600)
    FigureShape = (13, 13)
    ax1 = plt.subplot2grid(shape=FigureShape,
                            loc=(0,0), 
                            rowspan=3, 
                            colspan=9, )
    plotFunc.plotFigure01(fig,ax1, xVals=xCoord, yVal_EMI=OPemi, colorList=colorList4, yVal_Ana=OPIempymod, channelName=channelName)
    ax1.tick_params(axis='x', colors=(0,0,0,0))# 透明刻度值

    ##=======================================
    ## figure b
    ##=======================================
    ax1 = plt.subplot2grid(shape=FigureShape,
                            loc=(3,0), 
                            rowspan=3, 
                            colspan=9, )
    plotFunc.plotFigure02(fig,ax1, xVals=xCoord, yVal_EMI=OPemi, yVal_Ana=OPIempymod,colorList=colorList4, channelName=channelName)
    ax1.tick_params(axis='x', colors=(0,0,0,0))# 透明刻度值

    ##=======================================
    ## figure c
    ##=======================================
    ax1 = plt.subplot2grid(shape=FigureShape,
                            loc=(6,0), 
                            rowspan=3, 
                            colspan=9, )
    plotFunc.plotFigure03(fig,ax1, xVals=xCoord, yVal_EMI=OPemi, yVal_Ana=OPIempymod,colorList=colorList4, channelName=channelName)
    ax1.tick_params(axis='x', colors=(0,0,0,0))# 透明刻度值
    ##=======================================
    ## figure d
    ##=======================================
    #模型组
    ax1 = plt.subplot2grid(shape=FigureShape,
                            loc=(9,0), 
                            rowspan=3, 
                            colspan=9, )
    # polorPlotMod(fig, ax, modsColorID2D, modColorVec4, rhoGrid, phiGrid, zGrid)
    depth = [ 0.3, 4.3]
    thickVals = np.linspace(0.1, 5.1, 51)
    plotFunc.plotRecMod(fig, ax1, figName='(d)', abLayerTop=0.3, thickVals=thickVals,
                        LayerColors=[diyColor.colorGroup1[0].hex,
                            diyColor.colorGroup1[-3].hex,
                            diyColor.colorGroup1[0].hex])
    retangleX = [4.3, 4.5, 4.5, 4.3, 4.3]
    retangleY = [7.8, 7.8, -2.6, -2.6, 7.8]
    axSub = ax1
    axSub.plot(retangleX, retangleY,'-',c=diyColor.colorGroup1[3].hex,linewidth = 3,)
    ##=======================================
    ## figure e
    ##=======================================
    ax1 = plt.subplot2grid(shape=FigureShape,
                            loc=(6,9), 
                            rowspan=6, 
                            colspan=2, )
    plotFunc.smallMod(fig, ax1,figName='(e)', yRange=[-2.5 , 5.8], depth = [ 0.3, 4.4], 
            LayerColors=[diyColor.colorGroup1[0].hex,
                            diyColor.colorGroup1[-3].hex,
                            diyColor.colorGroup1[0].hex])
    axSub2 = ax1
    # 跨图图标
    from matplotlib.text import OffsetFrom
    bbox_args = dict(boxstyle="round", fc="lightgreen")
    arrow_args = dict(arrowstyle="fancy", color='r')
    ax1.annotate('',
                xy=(1.02, 4.3), xycoords=axSub2.transData,#跨子图设置
                xytext=(4.5, 5.4), textcoords=axSub.transData,
                bbox=bbox_args,
                arrowprops=dict(connectionstyle="arc3,rad=0.2",
                                **arrow_args,
                                ))
    fig.savefig(os.path.split(os.path.realpath(__file__))[0]+'/figures/'+"incorepration_01.png",
                    bbox_inches = 'tight')