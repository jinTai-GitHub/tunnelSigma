#测试函数greenFuncField计算的正确性
import numpy as np
import empymod
import sys
sys.path.append("/home/jintai/proj/tunnelSigma")
import include.cyLinear as cySig
testMagneticField = False
#########################################################
# 计算发射源参数
# sourceDirection = np.random.rand(3).astype(np.float64)
sourceDirection = np.array([0,0,1],dtype=np.float64)
phi = np.arctan2(sourceDirection[1],sourceDirection[0])/np.pi*180
rho = np.sqrt(sourceDirection[1]**2+sourceDirection[0]**2)
r = np.linalg.norm(sourceDirection)
theta = np.arctan2(sourceDirection[2], rho)/np.pi*180
#########################################################
# 计算接收点位置
# receiverXYZ = np.random.rand(3).astype(np.float64)*0.1
# receiverXYZ = 0.1*receiverXYZ/np.linalg.norm(receiverXYZ)
receiverXYZ = np.array([0.1, 0.4, 0.5],dtype=np.float64)
# data123 = np.array(    [9.7659e-04-1.6191e-06j,
#     1.9532e-03-3.2383e-06j ,
#     1.4100e-03-1.1705e-05j] )
# data2 =np.array(    [-9.7659e-04+1.6191e-06j,
#     1.9532e-03-3.2383e-06j ,
#     1.4100e-03-1.1705e-05j ])
# print(np.dot(data123,data2))
print(-5579.005088737421*np.cos(np.pi/6))
#########################################################
# 打印参数
print("phi (与x轴正向水平夹角) =", phi)
print('theta(与z轴正向垂直夹角)=',  theta)
print("greenFunc sol: ")
print("sourceDirXYZ: ", sourceDirection)
print("receiverXYZ: ", receiverXYZ)

#########################################################
# 开始计算cython Field
cyField=cySig.greenFuncField(sourceDirection, receiverXYZ, sigmaFullSpace=1e-2, frequency=9000, magMomnent=1.0, outMagField=testMagneticField)
# 计算 empymod Field
emField = np.zeros(3,dtype=np.complex128)
emField[0] = empymod.loop(np.array([0, 0, 0, phi, theta]),
                      np.array([receiverXYZ[0], receiverXYZ[1], receiverXYZ[2], 0, 0]),
                      depth=[2], res=[1e2, 1e2], freqtime=9000, mrec=testMagneticField, verb=0)
emField[1] = empymod.loop(np.array([0, 0, 0, phi, theta]),
                      np.array([receiverXYZ[0], receiverXYZ[1], receiverXYZ[2], 90, 0]),
                      depth=[2], res=[1e2, 1e2], freqtime=9000, mrec=testMagneticField, verb=0)
emField[2] = empymod.loop(np.array([0, 0, 0, phi, theta]),
                      np.array([receiverXYZ[0], receiverXYZ[1], receiverXYZ[2], 0, 90]),
                      depth=[2], res=[1e2, 1e2], freqtime=9000, mrec=testMagneticField, verb=0)


print("不论源朝向哪里,接收点处的场必定是三个场的叠加，两边结果始终一致说明计算是正确的: ")
if(testMagneticField):
    print("本次计算的是磁场（偶函数）：")
else:
    print("本次计算的是电场（奇函数）：")
for idx in range(3):
    print ("    {:<20.15e} {:<20.15e}".format(cyField[idx] , emField[idx]) )

