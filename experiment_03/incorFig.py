import numpy as np
import sys, os
import time
import matplotlib as mpl
import matplotlib.cm as cm
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
# import myTool.myColor as diyColor
import numpy as np
import plotFunc 
plt.rc('font', family='Times New Roman')

if __name__=="__main__":
    incorID = 6
    saveDataName = os.path.split(os.path.realpath(__file__))[0]+'/'+"data/invData02.npz"
    saveFigFile = os.path.split(os.path.realpath(__file__))[0]+'/'+f"figures/incorepration{incorID:1d}.png"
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

    r, theta = np.meshgrid(cellRhoGRid, phiGrid)
    maxr = np.max(cellRhoGRid)*1.2
    ###################################################
    ### prepare
    fig = plt.figure(figsize=(7*0.8, 11*0.8), dpi=300)
    Nx = Ny=6
    FigureShape = (Ny*3+2, Nx*2+2)
    sliceModID = [30, int(np.size(model,2)/2)+1, 90]
    
    ###################################################
    ### figure a
    ax1 = plt.subplot2grid(shape=FigureShape,
                            loc=(0,0), 
                            rowspan=Ny, 
                            colspan=Nx,
                            projection='polar')
    plotFunc.sliceFigure(fig,ax1,
                theta, r, np.real(modelNode[:, :, sliceModID[0]]).T,
                "(a)", (np.pi*7/4, maxr*1.3))
    ###################################################
    ### figure b
    ax1 = plt.subplot2grid(shape=FigureShape,
                            loc=(Ny+1,0), 
                            rowspan=Ny, 
                            colspan=Nx,
                            projection='polar')
    plotFunc.sliceFigure(fig,ax1,
                theta, r, np.real(modelNode[:, :, sliceModID[1]]).T,
                "(b)", (np.pi*7/4, maxr*1.3))
    ###################################################
    ### figure c
    ax1 = plt.subplot2grid(shape=FigureShape,
                            loc=(2*Ny+2,0), 
                            rowspan=Ny, 
                            colspan=Nx,
                            projection='polar')
    plotFunc.sliceFigure(fig,ax1,
                theta, r, np.real(modelNode[:, :, sliceModID[2]]).T,
                "(c)", (np.pi*7/4, maxr*1.3))
    ###################################################
    ### figure d
    ax1 = plt.subplot2grid(shape=FigureShape,
                            loc=(0, Nx+2), 
                            rowspan=Ny, 
                            colspan=Nx,
                            projection='polar')
    plotFunc.sliceFigure(fig,ax1,
                theta, r, np.real(invModNode[:, :, sliceModID[0]]).T,
                "(d)", (np.pi*7/4, maxr*1.3))
    ###################################################
    ### figure e
    ax1 = plt.subplot2grid(shape=FigureShape,
                            loc=(Ny+1, Nx+2), 
                            rowspan=Ny, 
                            colspan=Nx,
                            projection='polar')
    plotFunc.sliceFigure(fig,ax1,
                theta, r, np.real(invModNode[:, :, sliceModID[1]]).T,
                "(e)", (np.pi*7/4, maxr*1.3))
    ###################################################
    ### figure f
    ax1 = plt.subplot2grid(shape=FigureShape,
                            loc=(2*Ny+2, Nx+2), 
                            rowspan=Ny, 
                            colspan=Nx,
                            projection='polar')
    plotFunc.sliceFigure(fig,ax1,
                theta, r, np.real(invModNode[:, :, sliceModID[2]]).T,
                "(f)", (np.pi*7/4, maxr*1.3))
    # plt.show()
    fig.savefig(saveFigFile,
                        bbox_inches = 'tight')
