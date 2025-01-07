#和其他的一些计算方式的计算准确性做对比。好像代码不一定对
import empymod
import numpy as np
import time
import sys
sys.path.append("/home/jintai/proj/tunnelSigma")
import include.cyLinear as cySig
sys.path.append("/home/jintai/proj/jintaiLib/")
from coordTrans import coordTransCy as myTrans
from magDipole.magDipoleXYZ import magDipoleXYZCy as magXYZ
from magDipole.magDipoleSpherical import magDipoleSphericalCy as magSph
from magDipole.magDipoleCylinderical import magDipoleCylindericalCy as magCylin


########################################################
Sloc = np.array([0., 0., 0.],dtype=np.double)
sDir = np.array([0., 0., 1.],dtype=np.double)
tabLen=5
distance = np.linspace(1, 2.5, tabLen)
print ("这个运行起来没什么用, cyField的功能性比别的函数都要高了")
rotMat = myTrans.rodrigues_rotation(np.array([0,1,0], dtype=np.float64), -90/180*np.pi)
rotMatInv = myTrans.rodrigues_rotation(np.array([0,1,0], dtype=np.float64), 90/180*np.pi)
# for idx in range(tabLen):
#     # Rloc = np.array([distance[idx], 0.5*distance[idx]*distance[idx], 0.8*np.sin(20*distance[idx])],dtype=np.float64)
#     Rloc = np.array([distance[idx], 0.5*distance[idx], 0.5* distance[idx]],dtype=np.float64)
#     # Rloc = np.array([-1.57735, -0.42265,  0.57735],dtype=np.float64)
#     cyField=cySig.greenFuncField(sDir, Rloc, sigmaFullSpace=1e-8, frequency=1e4, magMomnent=1.0, outMagField=False)

#     HpEmpy = empymod.loop(np.array([Sloc[0], Sloc[1], Sloc[2], 0, 90]),
#                       np.array([Rloc[0], Rloc[1], Rloc[2], 90, 0]),
#                       depth=[], res=1e8, freqtime=1e4, mrec=False, verb=0)
#     outType = 1
#     print ("{:<8.3f} {:<20.5f} {:<20.5f}".format(distance[idx], cyField[outType], HpEmpy))

Ex = empymod.loop(np.array([0, 0, 0, 45, 45]),
                    np.array([3, 2, 3, 0, 0]),
                    depth=[], res=1e8, freqtime=1e4, mrec=False, verb=0)
Ey = empymod.loop(np.array([0, 0, 0, 45, 45]),
                    np.array([3, 2, 3, 90, 0]),
                    depth=[], res=1e8, freqtime=1e4, mrec=False, verb=0)
Ez = empymod.loop(np.array([0, 0, 0, 45, 45]),
                    np.array([3, 2, 3, 0, 90]),
                    depth=[], res=1e8, freqtime=1e4, mrec=False, verb=0)
print(f"Exyz:{Ex},{Ey},{Ez}")

Ex = empymod.loop(np.array([3, 2, 3, 0, 0]),
                    np.array([0, 0, 0, 45, 45]),
                    depth=[], res=1e8, freqtime=1e4, mrec=False, verb=0)
Ey = empymod.loop(np.array([3, 2, 3, 90, 0]),
                    np.array([0, 0, 0, 45, 45]),
                    depth=[], res=1e8, freqtime=1e4, mrec=False, verb=0)
Ez = empymod.loop(np.array([3, 2, 3, 0, 90]),
                    np.array([0, 0, 0, 45, 45]),
                    depth=[], res=1e8, freqtime=1e4, mrec=False, verb=0)
print(f"Exyz:{Ex},{Ey},{Ez}")

# cyField=cySig.greenFuncField(np.array([1., 0., 0.],dtype=np.double),
#                             np.array([3., 2., 3.],dtype=np.double), 
#                             sigmaFullSpace=1e-8, frequency=1e4, magMomnent=1.0, outMagField=False)
# print(f"Exyz:{cyField}")
Ex = cySig.greenFuncField(np.array([0., 0., 1.],dtype=np.double),
                            np.array([128., 127., 128.],dtype=np.double), 
                            sigmaFullSpace=1e-9, frequency=1e4, magMomnent=1.0, outMagField=False)
# Ey = cySig.greenFuncField(np.array([.0, 0., 1.],dtype=np.double),
#                             np.array([128., 127., 128.],dtype=np.double), 
#                             sigmaFullSpace=1e-8, frequency=1e4, magMomnent=1.0, outMagField=False)
# Ez = cySig.greenFuncField(np.array([0., 0., 1.],dtype=np.double),
#                             np.array([128., 127., 128.],dtype=np.double), 
#                             sigmaFullSpace=1e-8, frequency=1e4, magMomnent=1.0, outMagField=False)
print(f"Exyz:{Ex[0]},{Ex[1]},{Ex[2]}")