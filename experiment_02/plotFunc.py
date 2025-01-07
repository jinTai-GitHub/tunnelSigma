import numpy as np
import sys, os
import time
import matplotlib as mpl
import matplotlib.cm as cm
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import myTool.myColor as diyColor
# import seaborn as sns
import pandas as pd
import numpy as np
plt.rc('font', family='Times New Roman')
def plotLayerMod(fig,ax, depth, mods, xlabelTxt='Model', ylabelTxt='Delpth[m]'):
    mods = np.array(mods)
    depth = np.array(depth)
    depthExtend = np.concatenate([np.array([7/6*depth[0]-depth[-1]/6]), depth])
    depthExtend = np.concatenate([depthExtend, np.array([7/6*depth[-1]-depth[0]/6])])
    mpl.rcParams['lines.linewidth'] = 2

    ax.plot([mods[0], mods[0]], [depthExtend[0], depthExtend[1]], color='k')
    for idx in range(np.size(mods)-1):
        ax.plot([mods[idx-1], mods[idx]], [depthExtend[idx], depthExtend[idx]], color='k')
        ax.plot([mods[idx], mods[idx]], [depthExtend[idx], depthExtend[idx+1]], color='k')


    # ax.xaxis.set_ticks_position('top')            #将X坐标轴移到上面
    ax.set_xticks([])#移除刻度线(数值)
    ax.invert_yaxis()                            #反转Y坐标轴
    secax = ax.secondary_xaxis('top')
    secax.set_xlabel(xlabelTxt, fontsize=15)
    

    ax.set_ylabel(ylabelTxt, fontsize=15)
    # ax.set_title(title ,fontsize=18)
    ax.set_xlim((np.min(mods)*0.5, np.max(mods)*1.5))
    ax.xaxis.set_tick_params(labelsize=12)
    ax.yaxis.set_tick_params(labelsize=12)
    # fig.xticks(fontsize=10)
    # ax.xaxis.yticks(fontsize=10)
    return None

#绘制测量值
def plotFigure01(fig, ax1, xVals, yVal_EMI, yVal_Ana,colorList,channelName):
    levelsN= 100
    cmap = cm.get_cmap('RdBu_r',levelsN)
    markerChannel = ['s','o', '^', '>']
    for idc in range(np.size(channelName)):
        ax1.plot(xVals, yVal_EMI[:,idc], label=channelName[idc], color=colorList[idc])
        ax1.scatter(xVals, yVal_Ana[:,idc], marker=markerChannel[idc], s=12, color=colorList[idc], label='Analysis solution')
    ax1.set_xlabel("Thickness of anomalous layer(m)")
    ax1.set_ylabel("OP (ppm)", labelpad=0.)
    ax1.legend(fontsize='small',
            markerscale =1, scatterpoints=1,
            loc=3,
            frameon=False,
            bbox_to_anchor=(1, -0.5),
            borderaxespad=0)
    ax1.annotate('(a)', (0.35, 3000), color='k',size=15,)
    ax1.grid()
    ax1.set_xlim([np.min(xVals), np.max(xVals)])
    ax1.set_ylim([np.min(yVal_Ana)-200, np.max(yVal_Ana)+200])
    ax1.tick_params(axis='x', colors=(0,0,0,0))# 透明刻度值

#绘制绝对误差
def plotFigure02(fig, ax1, xVals, yVal_EMI, yVal_Ana,colorList,channelName):
    markerChannel = ['s','o', '^', '>']
    for idc in range(np.size(channelName)):
        ax1.plot(xVals, yVal_EMI[:,idc]-yVal_Ana[:,idc],color=colorList[idc], label= channelName[idc])
        ax1.scatter(xVals, yVal_EMI[:,idc]-yVal_Ana[:,idc], marker=markerChannel[idc], s=12, color=colorList[idc], )
    ax1.set_xlabel("Thickness of third layer(m)")
    ax1.set_ylabel("Absolute Error \n (ppm)",labelpad=-1.)
    ax1.annotate('(b)', (0.35, 13), color='k',size=15,)
    ax1.grid(axis='both')
    ax1.set_xlim([np.min(xVals),np.max(xVals)])
    # ax1.set_ylim([np.min(yVal_EMI-yVal_Ana)-5, np.max(yVal_EMI-yVal_Ana)+5])
    ax1.set_ylim([-40, 20])
    ax1.tick_params(axis='x', colors=(0,0,0,0))# 透明刻度值
def plotFigure03(fig, ax1, xVals, yVal_EMI, yVal_Ana,colorList,channelName):
    markerChannel = ['s','o', '^', '>']
    for idc in range(np.size(channelName)):
        fabsArray = 100*np.abs(yVal_EMI/yVal_Ana-1.0)
        ax1.plot(xVals, fabsArray[:,idc],color=colorList[idc], label= channelName[idc])
        ax1.scatter(xVals, fabsArray[:,idc], marker=markerChannel[idc], s=12,color=colorList[idc],)
    ax1.set_xlabel("Thickness of third layer(m)")
    ax1.set_ylabel("Relative Error \n (%)",labelpad=-1.)
    ax1.annotate('(c)', (0.35, 1.6), color='k',size=15,)
    ax1.grid(axis='both')
    ax1.set_xlim([np.min(xVals),np.max(xVals)])
    ax1.set_ylim([0, np.max(fabsArray)+0.2])
    ax1.tick_params(axis='x', colors=(0,0,0,0))# 透明刻度值
def polorPlotMod(fig, ax, depth, LayerColors):
    radius = 25
    x = np.linspace(-1.0*radius, depth[0], 21)
    depth = np.array(depth)
    depthExtend = np.append(-radius, depth)
    depthExtend = np.append(depthExtend, radius)
    for idx in range(np.size(depthExtend)-1):
        ySec = np.linspace(depthExtend[idx], depthExtend[idx+1], 51)
        xSecLeft = np.sqrt(radius**2 - ySec*ySec)
        fillPolyX = np.concatenate([xSecLeft, -1.0*xSecLeft[::-1]])
        fillPolyY = np.concatenate([ySec, ySec[::-1]])
        ax.fill(fillPolyX, fillPolyY,color= LayerColors[idx])
    ax.invert_yaxis()
    ax.set_xlim([-3, 3])
    ax.set_ylim([-2, 6])
def plotRecMod(fig, ax1, figName, abLayerTop, thickVals, LayerColors):
    yTop = -3
    yBot = 8
    #填充各层
    ax1.fill_between(thickVals, yTop, y2= abLayerTop, color=LayerColors[0])#6495ED
    ax1.fill_between(thickVals, y1=abLayerTop+thickVals*0, y2= abLayerTop+thickVals, color=LayerColors[1])
    ax1.fill_between(thickVals, y1=abLayerTop+thickVals, y2= yBot, color=LayerColors[2])

    #测线
    ax1.plot(thickVals, thickVals*0, '--', linewidth = 1, label ='measuring line', color='w')
    ax1.text(thickVals[int(np.size(thickVals)/3)], -0.3, 'EMI sensors', color='w')
    #上层
    ax1.text(2.5, -2.0, fr'$\chi_0$ = {0.0}, $\sigma_0$ = {0.001} S/m',c='w')
    #红色
    ax1.text(2.5, 1.8, fr'$\chi_a$ = {0.0}, $\sigma_a$ = {0.1} S/m',c='w')
    #下层
    ax1.text(2.5, 6.0, fr'$\chi_0$ = {0.0}, $\sigma_0$ = {0.001} S/m',c='w')

    ax1.annotate(figName, (0.35, -1.5), color='w',size=14,)
    ax1.set_xlim([np.min(thickVals),np.max(thickVals)])
    ax1.set_ylim([yTop,yBot])
    ax1.set_xlabel("Thickness of second layer(m)")
    ax1.set_ylabel('Depth(m)', labelpad = 7.)
    ax1.invert_yaxis()
    # retangleX = [2.95,3.05,3.05,2.95,2.95]
    # retangleY = [9.8,9.8,0.2,0.2,9.8]
    # ax1.plot(retangleX, retangleY,'-',c=myColor.colorGroup1[3].hex,linewidth = 2,)

def smallMod(fig, ax1,figName, yRange, depth, LayerColors):
    xRange = [0, 3]
    xCoord = np.linspace(xRange[0], xRange[1], 15)
    #上界面
    yTop = np.random.random(np.size(xCoord))*0.2+yRange[1]-0.2
    yTop[0]=yTop[-1]= yRange[1]
    #下界面
    yBot = np.random.random(np.size(xCoord))*0.2+yRange[0]
    yBot[0]=yBot[-1]= yRange[0]
    #绘制上下界面
    ax1.plot(xCoord, yTop,'w-',)
    ax1.plot(xCoord, yBot,'w-',)
    #绘制两个线圈
    def plotCircle(x0,y0,a,b):
        s = np.linspace(0,np.pi*2,51)
        y = y0+b*np.sin(s)
        x = x0+a*np.cos(s)
        return x,y
    tx,ty = plotCircle(0.5,-0.3, 0.3, 0.15)
    rx,ry = plotCircle(2.5,-0.3, 0.3, 0.15)
    ax1.plot(tx,ty,'w-',)#绘制两个线圈
    ax1.plot(rx,ry,'w-',)#绘制两个线圈
    #设置显示范围
    ax1.set_xlim(xRange)
    ax1.set_ylim(yRange)
    #填充
    ax1.fill_between(xCoord, y1=yBot, y2=depth[0], color=LayerColors[0])
    for idx in range(np.size(depth)-1):
        ax1.fill_between(xCoord, y1=depth[idx], y2=depth[idx+1], color=LayerColors[idx+1])
    ax1.fill_between(xCoord, y1=depth[-1], y2=yTop, color=LayerColors[-1])

    #文本起始位置
    ax1.annotate('', xy=(0.4, -0.3), xytext=(2.6, -0.3), arrowprops=dict(arrowstyle="<->", color='w'))
    ax1.text(1.1, -0.35,'2.0 m', fontdict={'size':10,'color':'w'}) #文本起始位置
    ax1.annotate('Tx', (0.3, -0.5), c='w')
    ax1.annotate('Rx', (2.3, -0.5), c='w')
    ax1.annotate(figName, (0.1, -1.5), color='w',size=14,)
    #层参数标注
    ax1.annotate(r'$\sigma_a$', (1, depth[0]+0.5), color='w',size=12,)
    ax1.annotate(r'$\chi_a$=$\chi_0$', (1, depth[0]+1.5), color='w',size=12,)

    # #背景参数标注
    ax1.annotate(r'$\sigma_0$', (1, -1.2), color='w',size=12,)
    ax1.annotate(r'$\chi_0$', (2, -1.2), color='w',size=12,)
    # ax1.annotate(r'Reference model', (0.,-2.5), color='k',size=12,)
    # ax1.annotate(r'$\sigma_0$', (1,2), color='w',size=12,)
    # ax1.annotate(r'$\chi_0$', (2,2), color='w',size=12,)
    # ax1.annotate(r'$\sigma_0$', (1.5, 1.5), color='w',size=12,)
    ax1.yaxis.tick_right()
    ax1.yaxis.set_label_position("right")
    ax1.set_ylabel('Depth(m)')
    ax1.invert_yaxis()
    ax1.set_xticks([])#移除刻度线(数值)
    ax1.spines['right'].set_visible(True)
    ax1.spines['top'].set_visible(False)
    ax1.spines['bottom'].set_visible(False)
    ax1.tick_params(bottom=False,top=False,left=False,right=True)#移除刻度线(小尖尖)

#%%
if __name__== "__main__":
    if False:
        saveDataName = os.path.split(os.path.realpath(__file__))[0]+'/'+"data/data01.npz"
        saveFigFile = os.path.split(os.path.realpath(__file__))[0]+'/'+"figures/data01.png"
        file = np.load(saveDataName, allow_pickle=True)
        # print(file.files)
        xCoord = file["varThickness"]
        OPemi = file["OPemi"]
        OPIempymod = file["OPIempymod"]
        channelName=["HCP1.0", "PERPx1.1", "HCP2.0", "PERPx2.1"]
        # print(f"shape:OPemi:{np.shape(OPemi)}, OPIempymod:{np.shape(OPIempymod)}")
        colorList4 = [diyColor.keqin[0].rgbaNorm,
                        diyColor.keqin[2].rgbaNorm,
                        diyColor.keqin[4].rgbaNorm,
                        diyColor.keqin[7].rgbaNorm]
        #绘制曲线
        fig,ax = plt.subplots(figsize=(4,2),dpi=600)
        plotFigure01(fig,ax, xVals=xCoord, yVal_EMI=OPemi, colorList=colorList4, yVal_Ana=OPIempymod, channelName=channelName)
        ax.tick_params(axis='x', colors=(0,0,0,1))# 黑色刻度值
        fig.savefig(os.path.split(os.path.realpath(__file__))[0]+'/figures/'+"data01_(a).png",
                        bbox_inches = 'tight')
        #绝对误差
        fig,ax = plt.subplots(figsize=(4,2),dpi=600)
        plotFigure02(fig,ax, xVals=xCoord, yVal_EMI=OPemi, yVal_Ana=OPIempymod,colorList=colorList4, channelName=channelName)
        ax.tick_params(axis='x', colors=(0,0,0,1))# 黑色刻度值
        fig.savefig(os.path.split(os.path.realpath(__file__))[0]+'/figures/'+"data01_(b).png",
                        bbox_inches = 'tight')
        #相对误差
        fig,ax = plt.subplots(figsize=(4,2),dpi=600)
        plotFigure03(fig,ax, xVals=xCoord, yVal_EMI=OPemi, yVal_Ana=OPIempymod,colorList=colorList4, channelName=channelName)
        ax.tick_params(axis='x', colors=(0,0,0,1))# 黑色刻度值
        fig.savefig(os.path.split(os.path.realpath(__file__))[0]+'/figures/'+"data01_(c).png",
                        bbox_inches = 'tight')
        #模型组
        fig, ax = plt.subplots(figsize=(4,2),dpi=600)
        # polorPlotMod(fig, ax, modsColorID2D, modColorVec4, rhoGrid, phiGrid, zGrid)
        depth = [ 0.3, 4.3]
        thickVals = np.linspace(0.1, 5.1, 51)
        plotRecMod(fig, ax, figName='(d)', abLayerTop=0.3, thickVals=thickVals,
                    LayerColors=[diyColor.keqin[4].rgbaNorm,
                                diyColor.keqin[1].rgbaNorm,
                                diyColor.keqin[4].rgbaNorm])
        fig.savefig(os.path.split(os.path.realpath(__file__))[0]+'/figures/'+"data01_(d).png",
                        bbox_inches = 'tight')
        #模型切片
        fig, ax = plt.subplots(figsize=(1.1, 3.),dpi=600)
        smallMod(fig, ax,figName='(e)', yRange=[-2.5 , 5.8], depth = [ 0.3, 4.3], 
                LayerColors=[diyColor.keqin[4].rgbaNorm,
                    diyColor.keqin[1].rgbaNorm,
                    diyColor.keqin[4].rgbaNorm])
        fig.savefig(os.path.split(os.path.realpath(__file__))[0]+'/figures/'+"data01_(e).png",
                        bbox_inches = 'tight')
    #plotLayerMod
    if True:
        fig,ax = plt.subplots(figsize=(6,6),dpi=300)
        modRhos = [50, 70, 20, 50]
        depth = [10, 80, 100]
        plotLayerMod(fig, ax, depth, modRhos, xlabelTxt=r'$\rho$ ($Omega$ $\bullet$ m)', ylabelTxt='Delpth(m)')
        fig.savefig(os.path.split(os.path.realpath(__file__))[0]+'/figures/'+"plotFunc.eps",
                    bbox_inches = 'tight')
#%%