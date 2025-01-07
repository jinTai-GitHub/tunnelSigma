import sys, os
sys.path.append(".") 
import time
import numpy as np
sys.path.append(".")
import sources.myColor as myColor   
from tkinter import Scale
import matplotlib as mpl
import matplotlib.cm as cm
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import matplotlib
plt.rc('font', family='Times New Roman')

def plotFigVerAir(saveDataName, saveFigFile):
    saveDataName ='data/data01.npz'
    saveDataName = os.path.split(os.path.realpath(__file__))[0]+'/'+saveDataName
    saveFigFile = 'figures/exp01_fig_data01.png'
    saveFigFile = os.path.split(os.path.realpath(__file__))[0]+'/'+saveFigFile

    file = np.load(saveDataName, allow_pickle=True)
    bgMu=file['bgMu']
    print(f"bgMu:{bgMu}")
    paraList_Freq=file['paraList_Freq']
    paraList_Thick=file['paraList_Thick']
    paraList_BgRho=file['paraList_BgRho']
    src=file['src']
    rec=file['rec']
    chi_lim=file['chi_lim']
    sigma_lim=file['sigma_lim']
    plotDataFigC = file['plotDataFigC']
    plotDataList=file['plotDataList']
    OPT_list=file['OPT_list']
    OPI_list=file['OPI_list']
    OPM_list=file['OPM_list']
    OPC_list=file['OPC_list']
    depth = file['depth']
    # idF = 9*(3-1)+3*0+1
    idF = 19
    # print(paraList_Freq, paraList_Thick, paraList_BgRho)
    print(f'mainPlot Para:')
    print(f'    calculation___freq:{paraList_Freq[idF]}, Thick:{paraList_Thick[idF]}, bgRhos:{paraList_BgRho[idF]}')
    OP_M = np.real(OPM_list[idF].T)#要翻转才是画的结果
    OP_T = np.real(OPT_list[idF].T)
    OP_I = np.real(OPI_list[idF].T)
    OP_C = np.real(OPC_list[idF].T)

    print(np.shape(OPT_list))
    print(np.shape(OP_T))

    plotDataFigC = 100*(np.abs(OP_I-OP_T-1e-10*np.min(OP_T))/np.abs(OP_T+1e-10*np.min(OP_T)))
    # plotDataFigC = plotDataList[idF]
    # print(plotDataList[idF]==plotDataFigC)

    varibleList1 = np.logspace(chi_lim[0], chi_lim[1], 41)
    varibleList2 = np.logspace(sigma_lim[0], sigma_lim[1], 41)
    #################################################
    from tkinter import Scale
    import matplotlib.cm as cm
    import matplotlib.colors as mcolors
    import matplotlib.pyplot as plt
    from matplotlib import lines
    import matplotlib.pyplot as plt
    from matplotlib import patches
    plt.rc('font', family='Times New Roman')
    def plotCircle(x0,y0,a,b):
        s = np.linspace(0,np.pi*2,51)
        y = y0+b*np.sin(s)
        x = x0+a*np.cos(s)
        return x,y
    #################################################
    fig = plt.figure(figsize=(10.5,9),dpi=600)
    FigureShape = (3,15)
    #=====================================
    #Figure a model 背景
    #=====================================
    ax1 = plt.subplot2grid(shape=FigureShape,
                            loc=(0,0), 
                            rowspan=1, 
                            colspan=2, )
    xRange = [0, 3]
    yRange = [-3.5 , 2.2]

    xTopBot = np.linspace(xRange[0], xRange[1], 15)
    yTop = np.random.random(np.size(xTopBot))*0.2+yRange[1]-0.2
    yTop[0]=yTop[-1]= yRange[1]
    yBot = np.random.random(np.size(xTopBot))*0.2+yRange[0]
    yBot[0]=yBot[-1]= yRange[0]

    tx,ty = plotCircle(0.5,-0.3, 0.3, 0.1)
    rx,ry = plotCircle(2.5,-0.3, 0.3, 0.1)
    ax1.plot(tx,ty,'k-',)
    ax1.plot(rx,ry,'k-',)

    ax1.plot(xTopBot, xTopBot*0-2,'k-',)
    ax1.plot(xTopBot, xTopBot*0+0.,'k-',)
    ax1.plot(xTopBot, yTop,'k-',)
    ax1.plot(xTopBot, yBot,'k-',)

    ax1.set_xlim(xRange)
    ax1.set_ylim(yRange) 

    ax1.fill_between(xTopBot, y1=yBot, y2=-2, color=myColor.colorGroup1[0].hex)
    ax1.fill_between(xTopBot, y1=0, y2=depth[2], color=myColor.colorGroup1[0].hex)
    ax1.fill_between(xTopBot, y1=depth[2], y2=depth[3], color=myColor.colorGroup1[-2].hex)
    ax1.fill_between(xTopBot, y1=depth[3], y2=yTop, color=myColor.colorGroup1[0].hex)

    ax1.annotate('', xy=(0.4, -0.3), xytext=(2.6, -0.3), arrowprops=dict(arrowstyle="<->", color=myColor.colorGroup1[1].hex))#文本起始位置
    ax1.text(1.1, -0.35,'2.0 m', fontdict={'size':10,'color':'k'}) #文本起始位置
    ax1.annotate('Tx', (0.3, -0.5))
    ax1.annotate('Rx', (2.3, -0.5))
    ax1.annotate('(a)', (0.1, -3.), color='w',size=14,)
    #层参数标注
    ax1.annotate(r'$\sigma_0$', (1, depth[2]+0.3), color='w',size=12,)
    ax1.annotate(r'$\chi_0$', (2, depth[2]+0.3), color='w',size=12,)
    #背景参数标注
    ax1.annotate(r'$\sigma_0$', (1,-2.2), color='w',size=12,)
    ax1.annotate(r'$\chi_0$', (2,-2.2), color='w',size=12,)
    # ax1.annotate(r'$\sigma_0$', (1.5, 1.5), color='w',size=12,)
    ax1.set_ylabel('Depth(m)')
    ax1.invert_yaxis()
    ax1.set_xticks([])#移除刻度线(数值)
    axisThis = plt.gca()
    axisThis.spines['right'].set_visible(True)
    axisThis.spines['top'].set_visible(False)
    axisThis.spines['bottom'].set_visible(False)
    # ax1.set_yticks([])#移除刻度线(数值)
    # ax1.yaxis.tick_right()
    ax1.tick_params(bottom=False,top=False,left=True,right=False)#移除刻度线(小尖尖)

    #=====================================
    #Figure b model abnomal
    #=====================================
    ax1 = plt.subplot2grid(shape=FigureShape,
                            loc=(1,0), 
                            rowspan=1, 
                            colspan=2, )
    xRange = [0, 3]
    yRange = [-3.5 , 2.2]

    tx,ty = plotCircle(0.5,-0.3, 0.3, 0.1)
    rx,ry = plotCircle(2.5,-0.3, 0.3, 0.1)
    ax1.plot(tx,ty,'k-',)
    ax1.plot(rx,ry,'k-',)

    ax1.plot(xTopBot, xTopBot*0-2,'k-',)
    ax1.plot(xTopBot, xTopBot*0+0.,'k-',)
    # ax1.plot(xTopBot, xTopBot*0+0.3,'k-',)
    # ax1.plot(xTopBot, xTopBot*0+0.8,'k-',)
    ax1.plot(xTopBot, yTop,'k-',)
    ax1.plot(xTopBot, yBot,'k-',)

    ax1.set_xlim(xRange)
    ax1.set_ylim(yRange) 


    ax1.fill_between(xTopBot, y1=yBot, y2=-2, color=myColor.colorGroup1[0].hex)
    ax1.fill_between(xTopBot, y1=0, y2=depth[2], color=myColor.colorGroup1[0].hex)
    ax1.fill_between(xTopBot, y1=depth[2], y2=depth[3], color=myColor.colorGroup1[-3].hex)
    ax1.fill_between(xTopBot, y1=depth[3], y2=yTop, color=myColor.colorGroup1[0].hex)

    ax1.annotate('', xy=(0.4, -0.3), xytext=(2.6, -0.3), arrowprops=dict(arrowstyle="<->", color=myColor.colorGroup1[1].hex))#文本起始位置
    ax1.text(1.1, -0.35,'2.0 m', fontdict={'size':10,'color':'k'}) #文本起始位置
    ax1.annotate('Tx', (0.3, -0.5))
    ax1.annotate('Rx', (2.3, -0.5))
    ax1.annotate('(b)', (0.1, -3.), color='w',size=14,)
    #层参数标注
    ax1.annotate(r'$\sigma_a$', (1, depth[2]+0.3), color='w',size=12,)
    ax1.annotate(r'$\chi_a$', (2, depth[2]+0.3), color='w',size=12,)
    #背景参数
    ax1.annotate(r'$\sigma_0$', (1,-2.2), color='w',size=12,)
    ax1.annotate(r'$\chi_0$', (2,-2.2), color='w',size=12,)
    # ax1.annotate(r'$\sigma_0$', (1.5, 1.5), color='w',size=12,)
    axisThis = plt.gca()
    axisThis.spines['right'].set_visible(True)
    axisThis.spines['top'].set_visible(False)
    axisThis.spines['bottom'].set_visible(False)
    ax1.invert_yaxis()
    ax1.set_ylabel('Depth(m)')
    ax1.set_xticks([])#移除刻度线(数值)
    # ax1.set_yticks([])#移除刻度线(数值)
    # ax1.yaxis.tick_right()
    ax1.tick_params(bottom=False,top=False,left=True,right=False)#移除刻度线(小尖尖)
    #=====================================
    #Figure c OPT
    #=====================================
    ax1 = plt.subplot2grid(shape=FigureShape,
                            loc=(0,3), 
                            rowspan=1, 
                            colspan=5, )
    levelsN=100
    xGrid,yGrid = np.meshgrid(varibleList1,varibleList2)
    cmap = cm.get_cmap('RdBu_r',levelsN)
    newCmap = cmap(np.linspace(0,1,256))#色标分片
    cmap = mcolors.ListedColormap(newCmap[50:200])#截取(去掉太红太蓝的)

    acf1 = ax1.contourf(yGrid, xGrid, OP_T, levels=levelsN, cmap=cmap)#图
    ax1.annotate(r'(c) IP$_T$', (1.5e-2, 1.45e-1), color='k',size=14,)
    clb=fig.colorbar(acf1, ax=ax1)
    clb.ax.set_title(r'IP$_T$(ppm)',fontdict={'fontsize': 10})
    ax1.set_ylabel(r"$\chi_a$ (SI)", labelpad = -1.)
    ax1.set_xlabel(r"$\sigma_a / \sigma_0 $", labelpad = -1.)
    ax1.set_xscale('log'), ax1.set_yscale('log'), ax1.grid()

    #=====================================
    #Figure d OPC
    #=====================================
    ax1 = plt.subplot2grid(shape=FigureShape,
                            loc=(1,3), 
                            rowspan=1, 
                            colspan=5, )
    levelsN=100
    xGrid,yGrid = np.meshgrid(varibleList1,varibleList2)
    cmap = cm.get_cmap('RdBu_r',levelsN)
    newCmap = cmap(np.linspace(0,1,256))#色标分片
    cmap = mcolors.ListedColormap(newCmap[50:200])#截取(去掉太红太蓝的)

    acf1 = ax1.contourf(yGrid, xGrid, OP_C, levels=levelsN, cmap=cmap)#图
    ax1.annotate(r'(d) IP$_C$', (1.5e-2, 1.45e-1), color='w',size=14,)
    clb=fig.colorbar(acf1, ax=ax1)
    clb.ax.set_title(r'IP$_C$(ppm)',fontdict={'fontsize': 10})
    ax1.set_ylabel(r"$\chi_a$ (SI)", labelpad = -1.)
    ax1.set_xlabel(r"$\sigma_a / \sigma_0 $", labelpad = -1.)
    ax1.set_xscale('log'), ax1.set_yscale('log'), ax1.grid()
    #=====================================
    #Figure e OPM
    #=====================================
    ax1 = plt.subplot2grid(shape=FigureShape,
                            loc=(0,9), 
                            rowspan=1, 
                            colspan=5, )
    levelsN=100
    xGrid,yGrid = np.meshgrid(varibleList1,varibleList2)
    cmap = cm.get_cmap('RdBu_r',levelsN)
    newCmap = cmap(np.linspace(0,1,256))#色标分片
    cmap = mcolors.ListedColormap(newCmap[50:200])#截取(去掉太红太蓝的)

    acf1 = ax1.contourf(yGrid, xGrid, OP_M, levels=levelsN, cmap=cmap)#图
    ax1.annotate(r'(e) IP$_M$', (1.5e-2, 1.45e-1), color='k',size=14,)
    clb=fig.colorbar(acf1, ax=ax1)
    clb.ax.set_title(r'IP$_M$(ppm)',fontdict={'fontsize': 10})
    ax1.set_ylabel(r"$\chi_a$ (SI)", labelpad = -1.)
    ax1.set_xlabel(r"$\sigma_a / \sigma_0 $", labelpad = -1.)
    ax1.set_xscale('log'), ax1.set_yscale('log'), ax1.grid()
    #=====================================
    #Figure f OPI
    #=====================================
    ax1 = plt.subplot2grid(shape=FigureShape,
                            loc=(1,9), 
                            rowspan=1, 
                            colspan=5, )
    levelsN=100
    xGrid,yGrid = np.meshgrid(varibleList1,varibleList2)
    cmap = cm.get_cmap('RdBu_r',levelsN)
    newCmap = cmap(np.linspace(0,1,256))#色标分片
    cmap = mcolors.ListedColormap(newCmap[50:200])#截取(去掉太红太蓝的)

    acf1 = ax1.contourf(yGrid, xGrid, OP_I, levels=levelsN, cmap=cmap)#图
    ax1.annotate(r'(f) IP$_I$', (1.5e-2, 1.45e-1), color='w',size=14,)
    clb=fig.colorbar(acf1, ax=ax1)
    clb.ax.set_title(r'IP$_I$(ppm)',fontdict={'fontsize': 10})
    ax1.set_ylabel(r"$\chi_a$ (SI)", labelpad = -1.)
    ax1.set_xlabel(r"$\sigma_a / \sigma_0 $", labelpad = -1.)
    ax1.set_xscale('log'), ax1.set_yscale('log'), ax1.grid()

    #=====================================
    #Figure g RD
    #=====================================
    ax1 = plt.subplot2grid(shape=FigureShape,
                            loc=(2,0), 
                            rowspan=1, 
                            colspan=5, )
    levelsN=100
    xGrid,yGrid = np.meshgrid(varibleList1,varibleList2)
    cmap = cm.get_cmap('RdBu_r',levelsN)
    newCmap = cmap(np.linspace(0,1,256))#色标分片
    cmap = mcolors.ListedColormap(newCmap[50:200])#截取(去掉太红太蓝的)


    cc1 = ax1.contour(yGrid, xGrid, plotDataFigC, linewidths = 2.,colors='k', linestyles='-',levels=[5],extend='both')#线,画出values = 0和5的那一条等值线
    acf1 = ax1.contourf(yGrid, xGrid, plotDataFigC, levels=levelsN, cmap=cmap)#图
    def invLgX(x):
        return 1.0/x
    ax1.text(x=1.5e-2,y=5e-2,s=r'Relative Difference >5%',
            fontdict=dict(fontsize=12, color='k',family='Times New Roman',),#字体属性字典
            #添加文字背景色
            bbox={'facecolor': '#74C476', #填充色
                'edgecolor':'r',#外框色
                'alpha': 0.5, #框透明度
                'pad': 2,#本文与框周围距离 
                }
    )
    ax1.text(x=2.4e0,y=1.1e-4,s=r'Relative Difference <5%',rotation=55,
            fontdict=dict(fontsize=12, color='k',family='Times New Roman',),#字体属性字典
            #添加文字背景色
            bbox={'facecolor': '#74C476', #填充色
                'edgecolor':'r',#外框色
                'alpha': 0.5, #框透明度
                'pad': 2,#本文与框周围距离 
                }
    )
    ax1.annotate('(g) ', (1.5e-2, 1.45e-1), color='w',size=14,)
    fig.colorbar(acf1, ax=ax1, label= r'Relative Difference (%)')
    ax1.set_ylabel(r"$\chi_a$ (SI)", labelpad = -1.)
    ax1.set_xlabel(r"$\sigma_a / \sigma_0 $", labelpad = -1.)
    ax1.set_xscale('log')
    ax1.set_yscale('log')
    # ax1.set_title(r"relative Error")
    ax1.grid()

    #=====================================
    #Figure h
    #=====================================
    axh = plt.subplot2grid(shape=FigureShape, 
                        loc=(2,6), 
                            rowspan=1, 
                            colspan=4, )
    levelsN=100
    xGrid,yGrid = np.meshgrid(varibleList1,varibleList2)
    cmap = cm.get_cmap('RdBu_r',levelsN)
    newCmap = cmap(np.linspace(0,1,256))#色标分片
    cmap = mcolors.ListedColormap(newCmap[50:200])#截取(去掉太红太蓝的)
    plotIDs=[19, 10, 1, 22, 25, 18, 20]
    FreqColors =[]
    handles =[]
    handles.append( lines.Line2D([0], [0], marker='', lw=3, c='k', linestyle='-',
                            label=rf'f=9000Hz, d=0.5m, $\sigma_0$=0.01 S/m,') )
    handles.append( lines.Line2D([0], [0], marker='', lw=3, c='w', linestyle='-',
                            label=r'$\chi_0$ = 0.0 [SI]'))
    cc1 = axh.contour(yGrid, xGrid, plotDataList[plotIDs[0]],
                    linewidths = 2., linestyles='-', colors = 'k', levels=[5],extend='both')

    handles.append( lines.Line2D([0], [0], marker='', lw=3, c='#F46F43', linestyle='-',
                            label=r'f=9000Hz, $\bf{'+'d=1.0m} $, $\sigma_0$=0.01 S/m') )
    cc1 = axh.contour(yGrid, xGrid, plotDataList[plotIDs[3]],
                    linewidths =2., linestyles='-', colors = '#F46F43', levels=[5],extend='both')#线

    handles.append( lines.Line2D([0], [0], marker='', lw=3, c='#CF3D3E', linestyle='-',
                            label=r'f=9000Hz,$\bf{'+'d=2.0m}$,  $\sigma_0$=0.01 S/m') )
    cc1 = axh.contour(yGrid, xGrid, plotDataList[plotIDs[4]],
                    linewidths = 2., linestyles='-', colors = '#CF3D3E', levels=[5],extend='both')#线


    handles.append( lines.Line2D([0], [0], marker='', lw=3, c='#80A6E2', linestyle='-',
                            label=r'$\bf{'+'f=5000Hz}$, d=0.5m, $\sigma_0$=0.01 S/m') )
    cc1 = axh.contour(yGrid, xGrid, plotDataList[plotIDs[1]],
                    linewidths = 2., linestyles='-', colors = '#80A6E2', levels=[5],extend='both')


    handles.append( lines.Line2D([0], [0], marker='', lw=3, c= '#6C91C2', linestyle='-',
                            label=r'$\bf{'+'f=1000Hz}$, d=0.5m, $\sigma_0$=0.01 S/m') )
    cc1 = axh.contour(yGrid, xGrid, plotDataList[plotIDs[2]],
                    linewidths = 2., linestyles='-', colors = '#6C91C2', levels=[5],extend='both')


    handles.append( lines.Line2D([0], [0], marker='', lw=2, c='k', linestyle='--',
                            label=r'f=9000Hz, d=0.5m, $\bf{\sigma_0=0.1 S/m}$') )
    cc1 = axh.contour(yGrid, xGrid, plotDataList[plotIDs[5]],
                    linewidths = 2., linestyles='--', colors = 'k', levels=[5],extend='both')

    handles.append( lines.Line2D([0], [0], marker='', lw=2, c='k', linestyle='-.',
                            label=r'f=9000Hz, d=0.5m, $\bf{\sigma_0=0.001 S/m}$') )
    cc1 = axh.contour(yGrid, xGrid, plotDataList[plotIDs[6]],
                    linewidths = 2., linestyles='-.', colors = 'k', levels=[5],extend='both')
    #磁化率
    # handles.append( plt.scatter([0], [0],  marker='s', c = 'k',
    #                  label=r'f=9000Hz, d=0.5m, $\sigma_0$=0.01 S/m,') )
    # handles.append( plt.scatter([0], [0],  marker='s', c = 'w',
    #                  label=r'$\bf{\chi_0 = 0.1 [SI]}$'))
    # cc1 = axh.contour(yGrid, xGrid, plotDataList[28],
    #                    linewidths = 5., linestyles=':', colors = 'k', levels=[5],extend='both')

    axh.text(x=1.5e-2,y=5e-2,s=r'Relative Difference >5%',
            fontdict=dict(fontsize=12, color='k',family='Times New Roman',),#字体属性字典
            #添加文字背景色
            bbox={'facecolor': '#74C476', #填充色
                'edgecolor':'r',#外框色
                'alpha': 0.5, #框透明度
                'pad': 2,#本文与框周围距离 
                })
    axh.annotate('(h)', (1.5e-2, 1.45e-1), color='k',size=14,)
    # acf1 = ax1.contourf(yGrid, xGrid, plotDataList[2], levels=levelsN, cmap=cmap)#图
    axh.set_ylabel(r"$\chi_a$ (SI)", labelpad = -1.)
    axh.set_xlabel(r"$\sigma_a / \sigma_0 $", labelpad = -1.)
    axh.set_xscale('log')
    axh.set_yscale('log')
    axh.grid()


    #=====================================
    #Figure legend
    #=====================================
    #a. 定义线图例
    # 方法1
    plotIDs=[19,10,1, 22, 25, 18, 20]
    ax1 = plt.subplot2grid(shape=FigureShape, 
                        loc=(2,10), 
                            rowspan=1, 
                            colspan=5, )
    ax1.legend(handles=handles, mode='expand', ncol=1,frameon=False, borderaxespad=0)
    ax1.axis('off') # 去掉坐标刻度

    plt.savefig(saveFigFile, bbox_inches = 'tight')

#绘制比较远那个
def plotFigFullSpace_fig05(saveDataName, saveFigFile):
    # saveDataName = os.path.split(os.path.realpath(__file__))[0]+'/'+saveDataName
    # saveFigFile = os.path.split(os.path.realpath(__file__))[0]+'/'+saveFigFile
    file = np.load(saveDataName, allow_pickle=True)
    bgMu=file['bgMu']
    print(f"bgMu:{bgMu}")
    paraList_Freq=file['paraList_Freq']
    paraList_Thick=file['paraList_Thick']
    paraList_BgRho=file['paraList_BgRho']
    src=file['src']
    rec=file['rec']
    chi_lim=file['chi_lim']
    sigma_lim=file['sigma_lim']
    plotDataFigC = file['plotDataFigC']
    plotDataList=file['plotDataList']
    OPT_list=file['OPT_list']
    OPI_list=file['OPI_list']
    OPM_list=file['OPM_list']
    OPC_list=file['OPC_list']
    depth = file['depth']
    # idF = 9*(3-1)+3*0+1
    idF = 19
    # print(paraList_Freq, paraList_Thick, paraList_BgRho)
    print(f'mainPlot Para:')
    print(f'    calculation___freq:{paraList_Freq[idF]}, Thick:{paraList_Thick[idF]}, bgRhos:{paraList_BgRho[idF]}')
    OP_M = np.real(OPM_list[idF].T)#要翻转才是画的结果
    OP_T = np.real(OPT_list[idF].T)
    OP_I = np.real(OPI_list[idF].T)
    OP_C = np.real(OPC_list[idF].T)

    print(np.shape(OPT_list))
    print(np.shape(OP_T))

    plotDataFigC = 100*(np.abs(OP_I-OP_T-1e-10*np.min(OP_T))/np.abs(OP_T+1e-10*np.min(OP_T)))
    # plotDataFigC = plotDataList[idF]
    # print(plotDataList[idF]==plotDataFigC)

    varibleList1 = np.logspace(chi_lim[0], chi_lim[1], 41)
    varibleList2 = np.logspace(sigma_lim[0], sigma_lim[1], 41)
    #################################################
    from tkinter import Scale
    import matplotlib.cm as cm
    import matplotlib.colors as mcolors
    import matplotlib.pyplot as plt
    from matplotlib import lines
    import matplotlib.pyplot as plt
    from matplotlib import patches
    plt.rc('font', family='Times New Roman')
    def plotCircle(x0,y0,a,b):
        s = np.linspace(0,np.pi*2,51)
        y = y0+b*np.sin(s)
        x = x0+a*np.cos(s)
        return x,y
    #################################################
    fig = plt.figure(figsize=(10.5,9),dpi=600)
    FigureShape = (3,15)
    #=====================================
    #Figure a model 背景
    #=====================================
    ax1 = plt.subplot2grid(shape=FigureShape,
                            loc=(0,0), 
                            rowspan=1, 
                            colspan=2, )
    xRange = [0, 3]
    yRange = [-2.5 , 2.8]
    yRange = [-2.5 , 7]
    xTopBot = np.linspace(xRange[0], xRange[1], 15)
    yTop = np.random.random(np.size(xTopBot))*0.2+yRange[1]-0.2
    yTop[0]=yTop[-1]= yRange[1]
    yBot = np.random.random(np.size(xTopBot))*0.2+yRange[0]
    yBot[0]=yBot[-1]= yRange[0]

    tx,ty = plotCircle(0.5,-0.3, 0.3, 0.2)
    rx,ry = plotCircle(2.5,-0.3, 0.3, 0.2)
    ax1.plot(tx,ty,'w-',)#绘制两个线圈
    ax1.plot(rx,ry,'w-',)#绘制两个线圈

    # ax1.plot(xTopBot, xTopBot*0-2,'k-',)#空气层上边界
    # ax1.plot(xTopBot, xTopBot*0+0.,'k-',)#空气层下边界
    ax1.plot(xTopBot, yTop,'w-',)
    ax1.plot(xTopBot, yBot,'w-',)

    ax1.set_xlim(xRange)
    ax1.set_ylim(yRange) 

    ax1.fill_between(xTopBot, y1=yBot, y2=depth[0], color=myColor.colorGroup1[1].hex)
    ax1.fill_between(xTopBot, y1=depth[0], y2=depth[1], color=myColor.colorGroup1[1].hex)
    ax1.fill_between(xTopBot, y1=depth[1], y2=depth[2], color=myColor.colorGroup1[1].hex)
    ax1.fill_between(xTopBot, y1=depth[2], y2=depth[3], color=myColor.colorGroup1[-2].hex)
    ax1.fill_between(xTopBot, y1=depth[3], y2=yTop, color=myColor.colorGroup1[1].hex)

    ax1.annotate('', xy=(0.4, -0.3), xytext=(2.6, -0.3), arrowprops=dict(arrowstyle="<->", color='w'))#文本起始位置
    ax1.text(1.1, -0.35,'2.0 m', fontdict={'size':10,'color':'w'}) #文本起始位置
    ax1.annotate('Tx', (0.3, -0.5), c='w')
    ax1.annotate('Rx', (2.3, -0.5), c='w')
    ax1.annotate('(a)', (0.1, -1.5), color='w',size=14,)
    #层参数标注
    ax1.annotate(r'$\sigma_a$', (1, depth[2]+0.3), color='w',size=12,)
    ax1.annotate(r'$\chi_a$', (2, depth[2]+0.3), color='w',size=12,)
    #背景参数标注
    # ax1.annotate(r'$\sigma_0$', (1,-1.2), color='w',size=12,)
    # ax1.annotate(r'$\chi_0$', (2,-1.2), color='w',size=12,)
    ax1.annotate(r'Reference model', (0.,-2.5), color='k',size=12,)

    ax1.annotate(r'$\sigma_0$', (1,2), color='w',size=12,)
    ax1.annotate(r'$\chi_0$', (2,2), color='w',size=12,)
    # ax1.annotate(r'$\sigma_0$', (1.5, 1.5), color='w',size=12,)
    ax1.set_ylabel('Depth(m)')
    ax1.invert_yaxis()
    ax1.set_xticks([])#移除刻度线(数值)
    axisThis = plt.gca()
    axisThis.spines['right'].set_visible(True)
    axisThis.spines['top'].set_visible(False)
    axisThis.spines['bottom'].set_visible(False)
    ax1.tick_params(bottom=False,top=False,left=True,right=False)#移除刻度线(小尖尖)

    #=====================================
    #Figure b model abnomal
    #=====================================
    ax1 = plt.subplot2grid(shape=FigureShape,
                            loc=(1,0), 
                            rowspan=1, 
                            colspan=2, )
    xRange = [0, 3]
    yRange = [-2.5 , 2.8]
    yRange = [-2.5 , 7]

    xTopBot = np.linspace(xRange[0], xRange[1], 15)
    yTop = np.random.random(np.size(xTopBot))*0.2+yRange[1]-0.2
    yTop[0]=yTop[-1]= yRange[1]
    yBot = np.random.random(np.size(xTopBot))*0.2+yRange[0]
    yBot[0]=yBot[-1]= yRange[0]

    tx,ty = plotCircle(0.5,-0.3, 0.3, 0.2)
    rx,ry = plotCircle(2.5,-0.3, 0.3, 0.2)
    ax1.plot(tx,ty,'w-',)#绘制两个线圈
    ax1.plot(rx,ry,'w-',)#绘制两个线圈

    # ax1.plot(xTopBot, xTopBot*0-2,'k-',)#空气层上边界
    # ax1.plot(xTopBot, xTopBot*0+0.,'k-',)#空气层下边界
    ax1.plot(xTopBot, yTop,'w-',)
    ax1.plot(xTopBot, yBot,'w-',)

    ax1.set_xlim(xRange)
    ax1.set_ylim(yRange) 

    ax1.fill_between(xTopBot, y1=yBot, y2=depth[0], color=myColor.colorGroup1[1].hex)
    ax1.fill_between(xTopBot, y1=depth[0], y2=depth[1], color=myColor.colorGroup1[1].hex)
    ax1.fill_between(xTopBot, y1=depth[1], y2=depth[2], color=myColor.colorGroup1[1].hex)
    ax1.fill_between(xTopBot, y1=depth[2], y2=depth[3], color=myColor.colorGroup1[-2].hex)
    ax1.fill_between(xTopBot, y1=depth[3], y2=yTop, color=myColor.colorGroup1[1].hex)

    ax1.annotate('', xy=(0.4, -0.3), xytext=(2.6, -0.3), arrowprops=dict(arrowstyle="<->", color='w'))#文本起始位置
    ax1.text(1.1, -0.35,'2.0 m', fontdict={'size':10,'color':'w'}) #文本起始位置
    ax1.annotate('Tx', (0.3, -0.5), c='w')
    ax1.annotate('Rx', (2.3, -0.5), c='w')
    ax1.annotate('(b)', (0.1, -1.5), color='w',size=14,)
    #层参数标注
    ax1.annotate(r'$\sigma_x$', (1, depth[2]+0.3), color='w',size=12,)
    ax1.annotate(r'$\chi_x$', (2, depth[2]+0.3), color='w',size=12,)
    #背景参数标注
    # ax1.annotate(r'$\sigma_0$', (1,-1.2), color='w',size=12,)
    # ax1.annotate(r'$\chi_0$', (2,-1.2), color='w',size=12,)
    ax1.annotate(r'Experimental model', (0,-2.5), color='k',size=12,)
    ax1.annotate(r'$\sigma_0$', (1,2), color='w',size=12,)
    ax1.annotate(r'$\chi_0$', (2,2), color='w',size=12,)
    # ax1.annotate(r'$\sigma_0$', (1.5, 1.5), color='w',size=12,)
    ax1.set_ylabel('Depth(m)')
    ax1.invert_yaxis()
    ax1.set_xticks([])#移除刻度线(数值)
    axisThis = plt.gca()
    axisThis.spines['right'].set_visible(True)
    axisThis.spines['top'].set_visible(False)
    axisThis.spines['bottom'].set_visible(False)
    ax1.tick_params(bottom=False,top=False,left=True,right=False)#移除刻度线(小尖尖)
    #=====================================
    #Figure c OPT
    #=====================================
    ax1 = plt.subplot2grid(shape=FigureShape,
                            loc=(0,3), 
                            rowspan=1, 
                            colspan=5, )
    levelsN=100
    xGrid,yGrid = np.meshgrid(varibleList1,varibleList2)
    cmap = cm.get_cmap('RdBu_r',levelsN)
    newCmap = cmap(np.linspace(0,1,256))#色标分片
    cmap = mcolors.ListedColormap(newCmap[50:200])#截取(去掉太红太蓝的)

    acf1 = ax1.contourf(yGrid, xGrid, OP_T, levels=levelsN, cmap=cmap)#图
    ax1.annotate(r'(c) IP$_T$', (1.5e-2, 1.45e-1), color='w',size=14,)
    ax1.annotate(r'     $\sigma_x$=$\sigma_a$', (1.5e-2, 6e-2), color='w',size=14,)
    ax1.annotate(r'     $\chi_x$=$\chi_a$', (1.5e-2, 2.5e-2), color='w',size=14,)
      
    clb=fig.colorbar(acf1, ax=ax1)
    clb.ax.set_title(r'IP$_T$(ppm)',fontdict={'fontsize': 10})
    ax1.set_ylabel(r"$\chi_a$ (SI)", labelpad = -1.)
    ax1.set_xlabel(r"$\sigma_a / \sigma_0 $", labelpad = -1.)
    ax1.set_xscale('log'), ax1.set_yscale('log'), ax1.grid()

    #=====================================
    #Figure d OPC
    #=====================================
    ax1 = plt.subplot2grid(shape=FigureShape,
                            loc=(1,3), 
                            rowspan=1, 
                            colspan=5, )
    levelsN=100
    xGrid,yGrid = np.meshgrid(varibleList1,varibleList2)
    cmap = cm.get_cmap('RdBu_r',levelsN)
    newCmap = cmap(np.linspace(0,1,256))#色标分片
    cmap = mcolors.ListedColormap(newCmap[50:200])#截取(去掉太红太蓝的)

    acf1 = ax1.contourf(yGrid, xGrid, OP_C, levels=levelsN, cmap=cmap)#图
    ax1.annotate(r'(d) IP$_C$', (1.5e-2, 1.45e-1), color='w',size=14,)
    clb=fig.colorbar(acf1, ax=ax1)
    clb.ax.set_title(r'IP$_C$(ppm)',fontdict={'fontsize': 10})
    ax1.set_ylabel(r"$\chi_a$ (SI)", labelpad = -1.)
    ax1.set_xlabel(r"$\sigma_a / \sigma_0 $", labelpad = -1.)
    ax1.set_xscale('log'), ax1.set_yscale('log'), ax1.grid()
    #=====================================
    #Figure e OPM
    #=====================================
    ax1 = plt.subplot2grid(shape=FigureShape,
                            loc=(0,9), 
                            rowspan=1, 
                            colspan=5, )
    levelsN=100
    xGrid,yGrid = np.meshgrid(varibleList1,varibleList2)
    cmap = cm.get_cmap('RdBu_r',levelsN)
    newCmap = cmap(np.linspace(0,1,256))#色标分片
    cmap = mcolors.ListedColormap(newCmap[50:200])#截取(去掉太红太蓝的)

    acf1 = ax1.contourf(yGrid, xGrid, OP_M, levels=levelsN, cmap=cmap)#图
    ax1.annotate(r'(e) IP$_M$', (1.5e-2, 1.45e-1), color='k',size=14,)
    ax1.annotate(r'     $\sigma_x$ = $\sigma_0$', (1.5e-2, 6e-2), color='k',size=14,)
    ax1.annotate(r'     $\chi_x$ = $\chi_a$', (1.5e-2, 2.5e-2), color='k',size=14,)
    clb=fig.colorbar(acf1, ax=ax1)
    clb.ax.set_title(r'IP$_M$(ppm)',fontdict={'fontsize': 10})
    ax1.set_ylabel(r"$\chi_a$ (SI)", labelpad = -1.)
    ax1.set_xlabel(r"$\sigma_a / \sigma_0 $", labelpad = -1.)
    ax1.set_xscale('log'), ax1.set_yscale('log'), ax1.grid()
    #=====================================
    #Figure f OPI
    #=====================================
    ax1 = plt.subplot2grid(shape=FigureShape,
                            loc=(1,9), 
                            rowspan=1, 
                            colspan=5, )
    levelsN=100
    xGrid,yGrid = np.meshgrid(varibleList1,varibleList2)
    cmap = cm.get_cmap('RdBu_r',levelsN)
    newCmap = cmap(np.linspace(0,1,256))#色标分片
    cmap = mcolors.ListedColormap(newCmap[50:200])#截取(去掉太红太蓝的)

    acf1 = ax1.contourf(yGrid, xGrid, OP_I, levels=levelsN, cmap=cmap)#图
    ax1.annotate(r'(f) IP$_I$', (1.5e-2, 1.45e-1), color='w',size=14,)
    ax1.annotate(r'     $\sigma_x$ = $\sigma_a$', (1.5e-2, 6e-2), color='w',size=14,)
    ax1.annotate(r'     $\chi_x$ = $\chi_0$', (1.5e-2, 2.5e-2), color='w',size=14,)
    clb=fig.colorbar(acf1, ax=ax1)
    clb.ax.set_title(r'IP$_I$(ppm)',fontdict={'fontsize': 10})
    ax1.set_ylabel(r"$\chi_a$ (SI)", labelpad = -1.)
    ax1.set_xlabel(r"$\sigma_a / \sigma_0 $", labelpad = -1.)
    ax1.set_xscale('log'), ax1.set_yscale('log'), ax1.grid()

    #=====================================
    #Figure g RD
    #=====================================
    ax1 = plt.subplot2grid(shape=FigureShape,
                            loc=(2,0), 
                            rowspan=1, 
                            colspan=5, )
    levelsN=100
    xGrid,yGrid = np.meshgrid(varibleList1,varibleList2)
    cmap = cm.get_cmap('RdBu_r',levelsN)
    newCmap = cmap(np.linspace(0,1,256))#色标分片
    cmap = mcolors.ListedColormap(newCmap[50:200])#截取(去掉太红太蓝的)

    bounds = np.linspace(0, 10, 101)
    norm = mpl.colors.BoundaryNorm(bounds, cmap.N, extend='max')

    plotDataFigC[np.where(plotDataFigC>10)]=10

    cc1 = ax1.contour(yGrid, xGrid, plotDataFigC, linewidths = 2.,colors='k', linestyles='-',levels=[5],extend='both')#线,画出values = 0和5的那一条等值线
    acf1 = ax1.contourf(yGrid, xGrid, plotDataFigC, levels=levelsN, cmap=cmap, norm=norm)#图
    def invLgX(x):
        return 1.0/x
    ax1.text(x=1.5e-2,y=5e-2,s=r'Relative Difference >5%',
            fontdict=dict(fontsize=12, color='k',family='Times New Roman',),#字体属性字典
            #添加文字背景色
            bbox={'facecolor': '#74C476', #填充色
                'edgecolor':'r',#外框色
                'alpha': 0.5, #框透明度
                'pad': 2,#本文与框周围距离 
                }
    )
    ax1.text(x=2.4e0,y=1.1e-4,s=r'Relative Difference <5%',rotation=65,
            fontdict=dict(fontsize=12, color='k',family='Times New Roman',),#字体属性字典
            #添加文字背景色
            bbox={'facecolor': '#74C476', #填充色
                'edgecolor':'r',#外框色
                'alpha': 0.5, #框透明度
                'pad': 2,#本文与框周围距离 
                }
    )
    ax1.annotate('(g) ', (1.5e-2, 1.45e-1), color='w',size=14,)
    
    cb1=fig.colorbar(mpl.cm.ScalarMappable(norm=norm, cmap=cmap),
                ax=ax1, orientation='vertical',
                label= r'Relative Difference (%)')
    tick_locator = mpl.ticker.MaxNLocator(nbins=10) # colorbar上的刻度值个数
    cb1.locator = tick_locator
    cb1.set_ticks(range(11))
    # fig.colorbar(acf1, ax=ax1, label= r'Relative Difference (%)')
    ax1.set_ylabel(r"$\chi_a$ (SI)", labelpad = -1.)
    ax1.set_xlabel(r"$\sigma_a / \sigma_0 $", labelpad = -1.)
    ax1.set_xscale('log')
    ax1.set_yscale('log')
    # ax1.set_title(r"relative Error")
    ax1.grid()

    #=====================================
    #Figure h
    #=====================================
    axh = plt.subplot2grid(shape=FigureShape, 
                        loc=(2,6), 
                            rowspan=1, 
                            colspan=4, )
    levelsN=100
    xGrid,yGrid = np.meshgrid(varibleList1,varibleList2)
    cmap = cm.get_cmap('RdBu_r',levelsN)
    newCmap = cmap(np.linspace(0,1,256))#色标分片
    cmap = mcolors.ListedColormap(newCmap[50:200])#截取(去掉太红太蓝的)
    plotIDs=[19, 10, 1, 22, 25, 18, 20]
    FreqColors =[]
    handles =[]
    handles.append( lines.Line2D([0], [0], marker='', lw=3, c='k', linestyle='-',
                            label=rf'f=9000Hz, d=0.5m, $\sigma_0$=0.01 S/m,') )
    handles.append( lines.Line2D([0], [0], marker='', lw=3, c='w', linestyle='-',
                            label=r'$\chi_0$ = 0.0 [SI]'))
    cc1 = axh.contour(yGrid, xGrid, plotDataList[plotIDs[0]],
                    linewidths = 2., linestyles='-', colors = 'k', levels=[5],extend='both')

    handles.append( lines.Line2D([0], [0], marker='', lw=3, c='#F46F43', linestyle='-',
                            label=r'f=9000Hz, $\bf{'+'d=1.0m} $, $\sigma_0$=0.01 S/m') )
    cc1 = axh.contour(yGrid, xGrid, plotDataList[plotIDs[3]],
                    linewidths =2., linestyles='-', colors = '#F46F43', levels=[5],extend='both')#线

    handles.append( lines.Line2D([0], [0], marker='', lw=3, c='#CF3D3E', linestyle='-',
                            label=r'f=9000Hz,$\bf{'+'d=2.0m}$,  $\sigma_0$=0.01 S/m') )
    cc1 = axh.contour(yGrid, xGrid, plotDataList[plotIDs[4]],
                    linewidths = 2., linestyles='-', colors = '#CF3D3E', levels=[5],extend='both')#线


    handles.append( lines.Line2D([0], [0], marker='', lw=3, c='#80A6E2', linestyle='-',
                            label=r'$\bf{'+'f=5000Hz}$, d=0.5m, $\sigma_0$=0.01 S/m') )
    cc1 = axh.contour(yGrid, xGrid, plotDataList[plotIDs[1]],
                    linewidths = 2., linestyles='-', colors = '#80A6E2', levels=[5],extend='both')


    handles.append( lines.Line2D([0], [0], marker='', lw=3, c= '#6C91C2', linestyle='-',
                            label=r'$\bf{'+'f=1000Hz}$, d=0.5m, $\sigma_0$=0.01 S/m') )
    cc1 = axh.contour(yGrid, xGrid, plotDataList[plotIDs[2]],
                    linewidths = 2., linestyles='-', colors = '#6C91C2', levels=[5],extend='both')


    handles.append( lines.Line2D([0], [0], marker='', lw=2, c='k', linestyle='--',
                            label=r'f=9000Hz, d=0.5m, $\bf{\sigma_0=0.1 S/m}$') )
    cc1 = axh.contour(yGrid, xGrid, plotDataList[plotIDs[5]],
                    linewidths = 2., linestyles='--', colors = 'k', levels=[5],extend='both')

    handles.append( lines.Line2D([0], [0], marker='', lw=2, c='k', linestyle='-.',
                            label=r'f=9000Hz, d=0.5m, $\bf{\sigma_0=0.001 S/m}$') )
    cc1 = axh.contour(yGrid, xGrid, plotDataList[plotIDs[6]],
                    linewidths = 2., linestyles='-.', colors = 'k', levels=[5],extend='both')
    
    axh.text(x=1.5e-2,y=5e-2,s=r'Relative Difference >5%',
            fontdict=dict(fontsize=12, color='k',family='Times New Roman',),#字体属性字典
            #添加文字背景色
            bbox={'facecolor': '#74C476', #填充色
                'edgecolor':'r',#外框色
                'alpha': 0.5, #框透明度
                'pad': 2,#本文与框周围距离 
                })
    axh.annotate('(h)', (1.5e-2, 1.45e-1), color='k',size=14,)
    # acf1 = ax1.contourf(yGrid, xGrid, plotDataList[2], levels=levelsN, cmap=cmap)#图
    axh.set_ylabel(r"$\chi_a$ (SI)", labelpad = -1.)
    axh.set_xlabel(r"$\sigma_a / \sigma_0 $", labelpad = -1.)
    axh.set_xscale('log')
    axh.set_yscale('log')
    axh.grid()


    #=====================================
    #Figure legend
    #=====================================
    #a. 定义线图例
    # 方法1
    plotIDs=[19,10,1, 22, 25, 18, 20]
    ax1 = plt.subplot2grid(shape=FigureShape, 
                        loc=(2,10), 
                            rowspan=1, 
                            colspan=5, )
    ax1.legend(handles=handles, mode='expand', ncol=1,frameon=False, borderaxespad=0)
    ax1.axis('off') # 去掉坐标刻度

    plt.savefig(saveFigFile, bbox_inches = 'tight')

def plotFigFullSpace(saveDataName, saveFigFile):
    # saveDataName = os.path.split(os.path.realpath(__file__))[0]+'/'+saveDataName
    # saveFigFile = os.path.split(os.path.realpath(__file__))[0]+'/'+saveFigFile
    file = np.load(saveDataName, allow_pickle=True)
    bgMu=file['bgMu']
    print(f"bgMu:{bgMu}")
    paraList_Freq=file['paraList_Freq']
    paraList_Thick=file['paraList_Thick']
    paraList_BgRho=file['paraList_BgRho']
    src=file['src']
    rec=file['rec']
    chi_lim=file['chi_lim']
    sigma_lim=file['sigma_lim']
    plotDataFigC = file['plotDataFigC']
    plotDataList=file['plotDataList']
    OPT_list=file['OPT_list']
    OPI_list=file['OPI_list']
    OPM_list=file['OPM_list']
    OPC_list=file['OPC_list']
    depth = file['depth']
    # idF = 9*(3-1)+3*0+1
    idF = 19
    # print(paraList_Freq, paraList_Thick, paraList_BgRho)
    print(f'mainPlot Para:')
    print(f'    calculation___freq:{paraList_Freq[idF]}, Thick:{paraList_Thick[idF]}, bgRhos:{paraList_BgRho[idF]}')
    OP_M = np.real(OPM_list[idF].T)#要翻转才是画的结果
    OP_T = np.real(OPT_list[idF].T)
    OP_I = np.real(OPI_list[idF].T)
    OP_C = np.real(OPC_list[idF].T)

    print(np.shape(OPT_list))
    print(np.shape(OP_T))

    plotDataFigC = 100*(np.abs(OP_I-OP_T-1e-10*np.min(OP_T))/np.abs(OP_T+1e-10*np.min(OP_T)))
    # plotDataFigC = plotDataList[idF]
    # print(plotDataList[idF]==plotDataFigC)

    varibleList1 = np.logspace(chi_lim[0], chi_lim[1], 41)
    varibleList2 = np.logspace(sigma_lim[0], sigma_lim[1], 41)
    #################################################
    from tkinter import Scale
    import matplotlib.cm as cm
    import matplotlib.colors as mcolors
    import matplotlib.pyplot as plt
    from matplotlib import lines
    import matplotlib.pyplot as plt
    from matplotlib import patches
    plt.rc('font', family='Times New Roman')
    def plotCircle(x0,y0,a,b):
        s = np.linspace(0,np.pi*2,51)
        y = y0+b*np.sin(s)
        x = x0+a*np.cos(s)
        return x,y
    #################################################
    fig = plt.figure(figsize=(10.5,9),dpi=600)
    FigureShape = (3,15)
    #=====================================
    #Figure a model 背景
    #=====================================
    ax1 = plt.subplot2grid(shape=FigureShape,
                            loc=(0,0), 
                            rowspan=1, 
                            colspan=2, )
    xRange = [0, 3]
    yRange = [-2.5 , 2.8]
    # yRange = [-2.5 , 7]
    xTopBot = np.linspace(xRange[0], xRange[1], 15)
    yTop = np.random.random(np.size(xTopBot))*0.2+yRange[1]-0.2
    yTop[0]=yTop[-1]= yRange[1]
    yBot = np.random.random(np.size(xTopBot))*0.2+yRange[0]
    yBot[0]=yBot[-1]= yRange[0]

    tx,ty = plotCircle(0.5,-0.3, 0.3, 0.15)
    rx,ry = plotCircle(2.5,-0.3, 0.3, 0.15)
    ax1.plot(tx,ty,'w-',)#绘制两个线圈
    ax1.plot(rx,ry,'w-',)#绘制两个线圈

    # ax1.plot(xTopBot, xTopBot*0-2,'k-',)#空气层上边界
    # ax1.plot(xTopBot, xTopBot*0+0.,'k-',)#空气层下边界
    ax1.plot(xTopBot, yTop,'w-',)
    ax1.plot(xTopBot, yBot,'w-',)

    ax1.set_xlim(xRange)
    ax1.set_ylim(yRange) 

    ax1.fill_between(xTopBot, y1=yBot, y2=depth[0], color=myColor.colorGroup1[1].hex)
    ax1.fill_between(xTopBot, y1=depth[0], y2=depth[1], color=myColor.colorGroup1[1].hex)
    ax1.fill_between(xTopBot, y1=depth[1], y2=depth[2], color=myColor.colorGroup1[1].hex)
    ax1.fill_between(xTopBot, y1=depth[2], y2=depth[3], color=myColor.colorGroup1[-2].hex)
    ax1.fill_between(xTopBot, y1=depth[3], y2=yTop, color=myColor.colorGroup1[1].hex)

    ax1.annotate('', xy=(0.4, -0.3), xytext=(2.6, -0.3), arrowprops=dict(arrowstyle="<->", color='w'))#文本起始位置
    ax1.text(1.1, -0.35,'2.0 m', fontdict={'size':10,'color':'w'}) #文本起始位置
    ax1.annotate('Tx', (0.3, -0.5), c='w')
    ax1.annotate('Rx', (2.3, -0.5), c='w')
    ax1.annotate('(a)', (0.1, -1.5), color='w',size=14,)
    #层参数标注
    ax1.annotate(r'$\sigma_a$', (1, depth[2]+0.3), color='w',size=12,)
    ax1.annotate(r'$\chi_a$', (2, depth[2]+0.3), color='w',size=12,)
    #背景参数标注
    ax1.annotate(r'$\sigma_0$', (1,-1.2), color='w',size=12,)
    ax1.annotate(r'$\chi_0$', (2,-1.2), color='w',size=12,)
    ax1.annotate(r'Reference model', (0.,-2.5), color='k',size=12,)

    # ax1.annotate(r'$\sigma_0$', (1,2), color='w',size=12,)
    # ax1.annotate(r'$\chi_0$', (2,2), color='w',size=12,)
    # ax1.annotate(r'$\sigma_0$', (1.5, 1.5), color='w',size=12,)
    ax1.set_ylabel('Depth(m)')
    ax1.invert_yaxis()
    ax1.set_xticks([])#移除刻度线(数值)
    axisThis = plt.gca()
    axisThis.spines['right'].set_visible(True)
    axisThis.spines['top'].set_visible(False)
    axisThis.spines['bottom'].set_visible(False)
    ax1.tick_params(bottom=False,top=False,left=True,right=False)#移除刻度线(小尖尖)

    #=====================================
    #Figure b model abnomal
    #=====================================
    ax1 = plt.subplot2grid(shape=FigureShape,
                            loc=(1,0), 
                            rowspan=1, 
                            colspan=2, )
    xRange = [0, 3]
    yRange = [-2.5 , 2.8]
    # yRange = [-2.5 , 7]

    xTopBot = np.linspace(xRange[0], xRange[1], 15)
    yTop = np.random.random(np.size(xTopBot))*0.2+yRange[1]-0.2
    yTop[0]=yTop[-1]= yRange[1]
    yBot = np.random.random(np.size(xTopBot))*0.2+yRange[0]
    yBot[0]=yBot[-1]= yRange[0]

    tx,ty = plotCircle(0.5,-0.3, 0.3, 0.15)
    rx,ry = plotCircle(2.5,-0.3, 0.3, 0.15)
    ax1.plot(tx,ty,'w-',)#绘制两个线圈
    ax1.plot(rx,ry,'w-',)#绘制两个线圈

    # ax1.plot(xTopBot, xTopBot*0-2,'k-',)#空气层上边界
    # ax1.plot(xTopBot, xTopBot*0+0.,'k-',)#空气层下边界
    ax1.plot(xTopBot, yTop,'w-',)
    ax1.plot(xTopBot, yBot,'w-',)

    ax1.set_xlim(xRange)
    ax1.set_ylim(yRange) 

    ax1.fill_between(xTopBot, y1=yBot, y2=depth[0], color=myColor.colorGroup1[1].hex)
    ax1.fill_between(xTopBot, y1=depth[0], y2=depth[1], color=myColor.colorGroup1[1].hex)
    ax1.fill_between(xTopBot, y1=depth[1], y2=depth[2], color=myColor.colorGroup1[1].hex)
    ax1.fill_between(xTopBot, y1=depth[2], y2=depth[3], color=myColor.colorGroup1[-2].hex)
    ax1.fill_between(xTopBot, y1=depth[3], y2=yTop, color=myColor.colorGroup1[1].hex)

    ax1.annotate('', xy=(0.4, -0.3), xytext=(2.6, -0.3), arrowprops=dict(arrowstyle="<->", color='w'))#文本起始位置
    ax1.text(1.1, -0.35,'2.0 m', fontdict={'size':10,'color':'w'}) #文本起始位置
    ax1.annotate('Tx', (0.3, -0.5), c='w')
    ax1.annotate('Rx', (2.3, -0.5), c='w')
    ax1.annotate('(b)', (0.1, -1.5), color='w',size=14,)
    #层参数标注
    ax1.annotate(r'$\sigma_x$', (1, depth[2]+0.3), color='w',size=12,)
    ax1.annotate(r'$\chi_x$', (2, depth[2]+0.3), color='w',size=12,)
    #背景参数标注
    ax1.annotate(r'$\sigma_0$', (1,-1.2), color='w',size=12,)
    ax1.annotate(r'$\chi_0$', (2,-1.2), color='w',size=12,)
    ax1.annotate(r'Experimental model', (0,-2.5), color='k',size=12,)
    # ax1.annotate(r'$\sigma_0$', (1,2), color='w',size=12,)
    # ax1.annotate(r'$\chi_0$', (2,2), color='w',size=12,)
    # ax1.annotate(r'$\sigma_0$', (1.5, 1.5), color='w',size=12,)
    ax1.set_ylabel('Depth(m)')
    ax1.invert_yaxis()
    ax1.set_xticks([])#移除刻度线(数值)
    axisThis = plt.gca()
    axisThis.spines['right'].set_visible(True)
    axisThis.spines['top'].set_visible(False)
    axisThis.spines['bottom'].set_visible(False)
    ax1.tick_params(bottom=False,top=False,left=True,right=False)#移除刻度线(小尖尖)
    #=====================================
    #Figure c OPT
    #=====================================
    ax1 = plt.subplot2grid(shape=FigureShape,
                            loc=(0,3), 
                            rowspan=1, 
                            colspan=5, )
    levelsN=100
    xGrid,yGrid = np.meshgrid(varibleList1,varibleList2)
    cmap = cm.get_cmap('RdBu_r',levelsN)
    newCmap = cmap(np.linspace(0,1,256))#色标分片
    cmap = mcolors.ListedColormap(newCmap[50:200])#截取(去掉太红太蓝的)

    acf1 = ax1.contourf(yGrid, xGrid, OP_T, levels=levelsN, cmap=cmap)#图
    ax1.annotate(r'(c) IP$_T$', (1.5e-2, 1.45e-1), color='w',size=14,)
    ax1.annotate(r'     $\sigma_x$=$\sigma_a$', (1.5e-2, 6e-2), color='w',size=14,)
    ax1.annotate(r'     $\chi_x$=$\chi_a$', (1.5e-2, 2.5e-2), color='w',size=14,)
      
    clb=fig.colorbar(acf1, ax=ax1)
    clb.ax.set_title(r'IP$_T$(ppm)',fontdict={'fontsize': 10})
    ax1.set_ylabel(r"$\chi_a$ (SI)", labelpad = -1.)
    ax1.set_xlabel(r"$\sigma_a / \sigma_0 $", labelpad = -1.)
    ax1.set_xscale('log'), ax1.set_yscale('log'), ax1.grid()

    #=====================================
    #Figure d OPC
    #=====================================
    ax1 = plt.subplot2grid(shape=FigureShape,
                            loc=(1,3), 
                            rowspan=1, 
                            colspan=5, )
    levelsN=100
    xGrid,yGrid = np.meshgrid(varibleList1,varibleList2)
    cmap = cm.get_cmap('RdBu_r',levelsN)
    newCmap = cmap(np.linspace(0,1,256))#色标分片
    cmap = mcolors.ListedColormap(newCmap[50:200])#截取(去掉太红太蓝的)

    acf1 = ax1.contourf(yGrid, xGrid, OP_C, levels=levelsN, cmap=cmap)#图
    ax1.annotate(r'(d) IP$_C$', (1.5e-2, 1.45e-1), color='w',size=14,)
    clb=fig.colorbar(acf1, ax=ax1)
    clb.ax.set_title(r'IP$_C$(ppm)',fontdict={'fontsize': 10})
    ax1.set_ylabel(r"$\chi_a$ (SI)", labelpad = -1.)
    ax1.set_xlabel(r"$\sigma_a / \sigma_0 $", labelpad = -1.)
    ax1.set_xscale('log'), ax1.set_yscale('log'), ax1.grid()
    #=====================================
    #Figure e OPM
    #=====================================
    ax1 = plt.subplot2grid(shape=FigureShape,
                            loc=(0,9), 
                            rowspan=1, 
                            colspan=5, )
    levelsN=100
    xGrid,yGrid = np.meshgrid(varibleList1,varibleList2)
    cmap = cm.get_cmap('RdBu_r',levelsN)
    newCmap = cmap(np.linspace(0,1,256))#色标分片
    cmap = mcolors.ListedColormap(newCmap[50:200])#截取(去掉太红太蓝的)

    acf1 = ax1.contourf(yGrid, xGrid, OP_M, levels=levelsN, cmap=cmap)#图
    ax1.annotate(r'(e) IP$_M$', (1.5e-2, 1.45e-1), color='k',size=14,)
    ax1.annotate(r'     $\sigma_x$ = $\sigma_0$', (1.5e-2, 6e-2), color='k',size=14,)
    ax1.annotate(r'     $\chi_x$ = $\chi_a$', (1.5e-2, 2.5e-2), color='k',size=14,)
    clb=fig.colorbar(acf1, ax=ax1)
    clb.ax.set_title(r'IP$_M$(ppm)',fontdict={'fontsize': 10})
    ax1.set_ylabel(r"$\chi_a$ (SI)", labelpad = -1.)
    ax1.set_xlabel(r"$\sigma_a / \sigma_0 $", labelpad = -1.)
    ax1.set_xscale('log'), ax1.set_yscale('log'), ax1.grid()
    #=====================================
    #Figure f OPI
    #=====================================
    ax1 = plt.subplot2grid(shape=FigureShape,
                            loc=(1,9), 
                            rowspan=1, 
                            colspan=5, )
    levelsN=100
    xGrid,yGrid = np.meshgrid(varibleList1,varibleList2)
    cmap = cm.get_cmap('RdBu_r',levelsN)
    newCmap = cmap(np.linspace(0,1,256))#色标分片
    cmap = mcolors.ListedColormap(newCmap[50:200])#截取(去掉太红太蓝的)

    acf1 = ax1.contourf(yGrid, xGrid, OP_I, levels=levelsN, cmap=cmap)#图
    ax1.annotate(r'(f) IP$_I$', (1.5e-2, 1.45e-1), color='w',size=14,)
    ax1.annotate(r'     $\sigma_x$ = $\sigma_a$', (1.5e-2, 6e-2), color='w',size=14,)
    ax1.annotate(r'     $\chi_x$ = $\chi_0$', (1.5e-2, 2.5e-2), color='w',size=14,)
    clb=fig.colorbar(acf1, ax=ax1)
    clb.ax.set_title(r'IP$_I$(ppm)',fontdict={'fontsize': 10})
    ax1.set_ylabel(r"$\chi_a$ (SI)", labelpad = -1.)
    ax1.set_xlabel(r"$\sigma_a / \sigma_0 $", labelpad = -1.)
    ax1.set_xscale('log'), ax1.set_yscale('log'), ax1.grid()

    #=====================================
    #Figure g RD
    #=====================================
    ax1 = plt.subplot2grid(shape=FigureShape,
                            loc=(2,0), 
                            rowspan=1, 
                            colspan=5, )
    levelsN=100
    xGrid,yGrid = np.meshgrid(varibleList1,varibleList2)
    cmap = cm.get_cmap('RdBu_r',levelsN)
    newCmap = cmap(np.linspace(0,1,256))#色标分片
    cmap = mcolors.ListedColormap(newCmap[50:200])#截取(去掉太红太蓝的)

    bounds = np.linspace(0, 10, 101)
    norm = mpl.colors.BoundaryNorm(bounds, cmap.N, extend='max')

    plotDataFigC[np.where(plotDataFigC>10)]=10

    cc1 = ax1.contour(yGrid, xGrid, plotDataFigC, linewidths = 2.,colors='k', linestyles='-',levels=[5], extend='both')#线,画出values = 0和5的那一条等值线
    acf1 = ax1.contourf(yGrid, xGrid, plotDataFigC, levels=levelsN, cmap=cmap, norm=norm)#图
    def invLgX(x):
        return 1.0/x
    ax1.text(x=1.5e-2,y=5e-2,s=r'Relative Difference >5%',rotation=15,
            fontdict=dict(fontsize=12, color='k',family='Times New Roman',),#字体属性字典
            #添加文字背景色
            bbox={'facecolor': '#74C476', #填充色
                'edgecolor':'r',#外框色
                'alpha': 0.5, #框透明度
                'pad': 2,#本文与框周围距离 
                }
    )
    ax1.text(x=2.4e0,y=1.1e-4,s=r'Relative Difference <5%',rotation=65,
            fontdict=dict(fontsize=12, color='k',family='Times New Roman',),#字体属性字典
            #添加文字背景色
            bbox={'facecolor': '#74C476', #填充色
                'edgecolor':'r',#外框色
                'alpha': 0.5, #框透明度
                'pad': 2,#本文与框周围距离 
                }
    )
    ax1.annotate('(g) ', (1.5e-2, 1.45e-1), color='w',size=14,)
    
    cb1=fig.colorbar(mpl.cm.ScalarMappable(norm=norm, cmap=cmap),
                ax=ax1, orientation='vertical',
                label= r'Relative Difference (%)')
    tick_locator = mpl.ticker.MaxNLocator(nbins=10) # colorbar上的刻度值个数
    cb1.locator = tick_locator
    cb1.set_ticks(range(11))
    # fig.colorbar(acf1, ax=ax1, label= r'Relative Difference (%)')
    ax1.set_ylabel(r"$\chi_a$ (SI)", labelpad = -1.)
    ax1.set_xlabel(r"$\sigma_a / \sigma_0 $", labelpad = -1.)
    ax1.set_xscale('log')
    ax1.set_yscale('log')
    # ax1.set_title(r"relative Error")
    ax1.grid()

    #=====================================
    #Figure h
    #=====================================
    axh = plt.subplot2grid(shape=FigureShape, 
                        loc=(2,6), 
                            rowspan=1, 
                            colspan=4, )
    levelsN=100
    xGrid,yGrid = np.meshgrid(varibleList1,varibleList2)
    cmap = cm.get_cmap('RdBu_r',levelsN)
    newCmap = cmap(np.linspace(0,1,256))#色标分片
    cmap = mcolors.ListedColormap(newCmap[50:200])#截取(去掉太红太蓝的)
    plotIDs=[19, 10, 1, 22, 25, 18, 20]
    FreqColors =[]
    handles =[]
    #取近似的，绘制曲线，而不是等值线
    xlineCoord = np.logspace(-2, 2, 41)
    ylineCoord =np.zeros((7,41))
    order = [0, 3, 4, 1, 2, 5, 6]
    colorList = ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd", "#8c564b", "#e377c2"]
    markersList = ["", "s", "D", "^", "v", ">", "<"]
    # markersList = ["", "", "", "", "", "", ""]
    lineStyleList= ['-', '--','--', '-.','-.', ':', ':']
    from scipy.interpolate import griddata
    for idx in range(np.size(ylineCoord,0)):
        values = plotDataList[plotIDs[order[idx]]]
        for idv in range(41):
            inter_x = varibleList1
            inter_y = values[idv,:]
            ylineCoord[idx, idv] = griddata(inter_y, inter_x, 5., method='linear')#插值得到

    #黑色线，字太多用两个
    idLine=0
    handles.append( lines.Line2D([0], [0], marker=markersList[idLine], lw=3, c='k', linestyle=lineStyleList[idLine],
                            label=rf'f=9000Hz, d=0.5m, $\sigma_0$=0.01 S/m,') )
    handles.append( lines.Line2D([0], [0], marker='', lw=3, c='w', linestyle=lineStyleList[idLine],
                            label=r'$\chi_0$ = 0.0 [SI]'))
    axh.loglog(xlineCoord[::2], ylineCoord[idLine,::2], linewidth = 3., marker = markersList[idLine], markerfacecolor=colorList[idLine], markersize=4, linestyle=lineStyleList[idLine], color = colorList[idLine])
    cc1 = axh.contour(yGrid, xGrid, plotDataList[plotIDs[idLine]],
                     linewidths = 2., linestyles=lineStyleList[idLine], colors = colorList[idLine], levels=[5], extend='both')

    #
    idLine=1
    handles.append( lines.Line2D([0], [0], marker=markersList[idLine], lw=3, c=colorList[idLine], linestyle=lineStyleList[idLine],
                            label=r'f=9000Hz, $\bf{'+'d=1.0m} $, $\sigma_0$=0.01 S/m') )
    axh.loglog(xlineCoord[::2], ylineCoord[idLine,::2], linewidth = 3., marker = markersList[idLine], markerfacecolor=colorList[idLine], markersize=4, linestyle=lineStyleList[idLine], color = colorList[idLine])
    cc1 = axh.contour(yGrid, xGrid, plotDataList[plotIDs[idLine]],
                     linewidths = 2., linestyles=lineStyleList[idLine], colors = colorList[idLine], levels=[5], extend='both')
    # cc1 = axh.contour(yGrid, xGrid, plotDataList[plotIDs[3]],
    #                 linewidths =2., linestyles='-', colors = '#F46F43', levels=[5],extend='both')#线



    idLine=2
    handles.append( lines.Line2D([0], [0], lw=3, marker=markersList[idLine], c=colorList[idLine], linestyle=lineStyleList[idLine],
                            label=r'f=9000Hz,$\bf{'+'d=2.0m}$,  $\sigma_0$=0.01 S/m') )
    axh.loglog(xlineCoord[::2], ylineCoord[idLine,::2], linewidth = 3., marker = markersList[idLine], markerfacecolor=colorList[idLine], markersize=4, linestyle=lineStyleList[idLine], color = colorList[idLine])
    cc1 = axh.contour(yGrid, xGrid, plotDataList[plotIDs[idLine]],
                     linewidths = 2., linestyles=lineStyleList[idLine], colors = colorList[idLine], levels=[5], extend='both')
    # cc1 = axh.contour(yGrid, xGrid, plotDataList[plotIDs[4]],
    #                 linewidths = 2., linestyles='-', colors = '#CF3D3E', levels=[5],extend='both')#线


    idLine=3
    handles.append( lines.Line2D([0], [0], lw=3, marker=markersList[idLine], c=colorList[idLine], linestyle=lineStyleList[idLine],
                            label=r'$\bf{'+'f=5000Hz}$, d=0.5m, $\sigma_0$=0.01 S/m') )
    axh.loglog(xlineCoord[::2], ylineCoord[idLine,::2], linewidth = 3., marker = markersList[idLine], markerfacecolor=colorList[idLine], markersize=4, linestyle=lineStyleList[idLine], color = colorList[idLine])
    cc1 = axh.contour(yGrid, xGrid, plotDataList[plotIDs[idLine]],
                     linewidths = 2., linestyles=lineStyleList[idLine], colors = colorList[idLine], levels=[5], extend='both')
    # handles.append( lines.Line2D([0], [0], marker='', lw=3, c='#80A6E2', linestyle='-',
    #                         label=r'$\bf{'+'f=5000Hz}$, d=0.5m, $\sigma_0$=0.01 S/m') )
    # cc1 = axh.contour(yGrid, xGrid, plotDataList[plotIDs[1]],
    #                 linewidths = 2., linestyles='-', colors = '#80A6E2', levels=[5],extend='both')

    idLine=4
    handles.append( lines.Line2D([0], [0], lw=3, marker=markersList[idLine], c=colorList[idLine], linestyle=lineStyleList[idLine],
                            label=r'$\bf{'+'f=1000Hz}$, d=0.5m, $\sigma_0$=0.01 S/m') )
    axh.loglog(xlineCoord[::2], ylineCoord[idLine,::2], linewidth = 3., marker = markersList[idLine], markerfacecolor=colorList[idLine], markersize=4, linestyle=lineStyleList[idLine], color = colorList[idLine])
    cc1 = axh.contour(yGrid, xGrid, plotDataList[plotIDs[idLine]],
                     linewidths = 2., linestyles=lineStyleList[idLine], colors = colorList[idLine], levels=[5], extend='both')
    # handles.append( lines.Line2D([0], [0], marker='', lw=3, c= '#6C91C2', linestyle='-',
    #                         label=r'$\bf{'+'f=1000Hz}$, d=0.5m, $\sigma_0$=0.01 S/m') )
    # cc1 = axh.contour(yGrid, xGrid, plotDataList[plotIDs[2]],
    #                 linewidths = 2., linestyles='-', colors = '#6C91C2', levels=[5],extend='both')

    idLine=5
    handles.append( lines.Line2D([0], [0], lw=3, marker=markersList[idLine], c=colorList[idLine], linestyle=lineStyleList[idLine],
                            label=r'f=9000Hz, d=0.5m, $\bf{\sigma_0=0.1 S/m}$') )
    axh.loglog(xlineCoord[::2], ylineCoord[idLine,::2], linewidth = 3., marker = markersList[idLine], markerfacecolor=colorList[idLine], markersize=4, linestyle=lineStyleList[idLine], color = colorList[idLine])
    cc1 = axh.contour(yGrid, xGrid, plotDataList[plotIDs[idLine]],
                     linewidths = 2., linestyles=lineStyleList[idLine], colors = colorList[idLine], levels=[5], extend='both')
    # handles.append( lines.Line2D([0], [0], marker='', lw=2, c='k', linestyle='--',
    #                         label=r'f=9000Hz, d=0.5m, $\bf{\sigma_0=0.1 S/m}$') )
    # cc1 = axh.contour(yGrid, xGrid, plotDataList[plotIDs[5]],
    #                 linewidths = 2., linestyles='--', colors = 'k', levels=[5],extend='both')


    idLine=6
    handles.append( lines.Line2D([0], [0], lw=3, marker=markersList[idLine], c=colorList[idLine], linestyle=lineStyleList[idLine],
                            label=r'f=9000Hz, d=0.5m, $\bf{\sigma_0=0.001 S/m}$') )
    axh.loglog(xlineCoord[::2], ylineCoord[idLine,::2], linewidth = 3., marker = markersList[idLine], markerfacecolor=colorList[idLine], markersize=4, linestyle=lineStyleList[idLine], color = colorList[idLine])
    cc1 = axh.contour(yGrid, xGrid, plotDataList[plotIDs[idLine]],
                     linewidths = 2., linestyles=lineStyleList[idLine], colors = colorList[idLine], levels=[5], extend='both')
    # handles.append( lines.Line2D([0], [0], marker='', lw=2, c='k', linestyle='-.',
    #                         label=r'f=9000Hz, d=0.5m, $\bf{\sigma_0=0.001 S/m}$') )
    # cc1 = axh.contour(yGrid, xGrid, plotDataList[plotIDs[6]],
    #                 linewidths = 2., linestyles='-.', colors = 'k', levels=[5],extend='both')
    
    axh.text(x=1.4e-2,y=5e-2,s=r'Relative Difference >5%',rotation=18,
            fontdict=dict(fontsize=12, color='k',family='Times New Roman',),#字体属性字典
            #添加文字背景色
            bbox={'facecolor': '#74C476', #填充色
                'edgecolor':'r',#外框色
                'alpha': 0.5, #框透明度
                'pad': 2,#本文与框周围距离 
                })
    axh.annotate('(h)', (1.5e-2, 1.45e-1), color='k',size=14,)
    # acf1 = ax1.contourf(yGrid, xGrid, plotDataList[2], levels=levelsN, cmap=cmap)#图
    axh.set_ylabel(r"$\chi_a$ (SI)", labelpad = -1.)
    axh.set_xlabel(r"$\sigma_a / \sigma_0 $", labelpad = -1.)
    axh.set_xscale('log')
    axh.set_yscale('log')
    axh.grid()


    #=====================================
    #Figure legend
    #=====================================
    #a. 定义线图例
    # 方法1
    plotIDs=[19,10,1, 22, 25, 18, 20]
    ax1 = plt.subplot2grid(shape=FigureShape, 
                        loc=(2,10), 
                            rowspan=1, 
                            colspan=5, )
    ax1.legend(handles=handles, mode='expand', ncol=1,frameon=False, borderaxespad=0)
    ax1.axis('off') # 去掉坐标刻度

    plt.savefig(saveFigFile, bbox_inches = 'tight')


if __name__=="__main__":
    saveDataName = os.path.split(os.path.realpath(__file__))[0]+'/'+"data/data04_noair.npz"
    saveFigFile = os.path.split(os.path.realpath(__file__))[0]+'/'+"figures/data04_noair.png"
    plotFigFullSpace(saveDataName, saveFigFile)
