import numpy as np
import empymod
import numpy as np
import math 
def evaluateIP(depth, elecRhos,bg_elecRhos, magMu, bg_magMu, freq, src, rec):
    air_elecRhos = elecRhos*0+1e20
    Hp = empymod.loop(np.array([src[0], src[1], src[2],0,90]),
                      np.array([rec[0], rec[1], rec[2],0,90]),
                      depth=depth, res=air_elecRhos, freqtime=freq, mrec=True, verb=0)
    #全异常
    ab=66
    Htotal= empymod.loop(src, rec, depth, res=elecRhos, freqtime=freq, strength=1, mrec=True, verb=1, mpermH = magMu, mpermV =magMu)
    HpBackGround = empymod.loop(src, rec, depth, res=bg_elecRhos, freqtime=freq,strength=1, mrec=True, verb=1, mpermH = bg_magMu, mpermV =bg_magMu)
    IP_T = ((Htotal-HpBackGround)/Hp)*1e6

    #电异常
    Htotal = empymod.loop(src, rec, depth, res=elecRhos, freqtime=freq,strength=1, mrec=True, verb=1,mpermH = bg_magMu, mpermV =bg_magMu)
    HpBackGround = empymod.loop(src, rec,depth, res=bg_elecRhos, freqtime=freq,strength=1, mrec=True, verb=1, mpermH = bg_magMu, mpermV =bg_magMu)                                  
    IP_I = ((Htotal-HpBackGround)/Hp)*1e6

    #磁异常
    Htotal = empymod.loop(src, rec, depth, res=bg_elecRhos, freqtime=freq,strength=1, mrec=True, verb=1,mpermH = magMu, mpermV =magMu)
    HpBackGround = empymod.loop(src, rec, depth, res=bg_elecRhos, freqtime=freq,strength=1, mrec=True, verb=1,mpermH = bg_magMu, mpermV =bg_magMu)
    IP_M = ((Htotal-HpBackGround)/Hp)*1e6

    IP_C = IP_T-IP_I-IP_M
    return (np.real(IP_T), np.real(IP_I), np.real(IP_M), np.real(IP_C))
def evaluateOP(depth, elecRhos,bg_elecRhos, magMu, bg_magMu, freq, src, rec):
    air_elecRhos = elecRhos*0+1e20
    Hp = empymod.loop(np.array([src[0], src[1], src[2],0,90]),
                      np.array([rec[0], rec[1], rec[2],0,90]),
                      depth=depth, res=air_elecRhos, freqtime=freq, mrec=True, verb=0)
    #全异常
    ab=66
    Htotal= empymod.loop(src, rec, depth, res=elecRhos, freqtime=freq, strength=1, mrec=True, verb=1, mpermH = magMu, mpermV =magMu)
    HpBackGround = empymod.loop(src, rec, depth, res=bg_elecRhos, freqtime=freq,strength=1, mrec=True, verb=1, mpermH = bg_magMu, mpermV =bg_magMu)
    IP_T = ((Htotal-HpBackGround)/Hp)*1e6

    #电异常
    Htotal = empymod.loop(src, rec, depth, res=elecRhos, freqtime=freq,strength=1, mrec=True, verb=1,mpermH = bg_magMu, mpermV =bg_magMu)
    HpBackGround = empymod.loop(src, rec,depth, res=bg_elecRhos, freqtime=freq,strength=1, mrec=True, verb=1, mpermH = bg_magMu, mpermV =bg_magMu)                                  
    IP_I = ((Htotal-HpBackGround)/Hp)*1e6

    #磁异常
    Htotal = empymod.loop(src, rec, depth, res=bg_elecRhos, freqtime=freq,strength=1, mrec=True, verb=1,mpermH = magMu, mpermV =magMu)
    HpBackGround = empymod.loop(src, rec, depth, res=bg_elecRhos, freqtime=freq,strength=1, mrec=True, verb=1,mpermH = bg_magMu, mpermV =bg_magMu)
    IP_M = ((Htotal-HpBackGround)/Hp)*1e6

    IP_C = IP_T-IP_I-IP_M
    return (np.imag(IP_T), np.imag(IP_I), np.imag(IP_M), np.imag(IP_C))

def evaluateOP2(depth, elecRhos, bg_elecRhos, magMu, bg_magMu, freq, src, rec):
    air_elecRhos = elecRhos*0+1e20
    Hp = empymod.loop(np.array([src[0], src[1], src[2], 0, 90]),
                      np.array([rec[0], rec[1], rec[2], 0, 90]),
                      depth=depth, res=bg_elecRhos, freqtime=freq, mrec=True, verb=0)
    #全异常
    ab=66
    Htotal= empymod.loop(src, rec, depth, res=elecRhos, freqtime=freq, strength=1, mrec=True, verb=1, mpermH = magMu, mpermV =magMu)
    HpBackGround = empymod.loop(src, rec, depth, res=bg_elecRhos, freqtime=freq,strength=1, mrec=True, verb=1, mpermH = bg_magMu, mpermV =bg_magMu)
    IP_T = ((Htotal-HpBackGround)/Hp)*1e6

    #电异常
    Htotal = empymod.loop(src, rec, depth, res=elecRhos, freqtime=freq,strength=1, mrec=True, verb=1,mpermH = bg_magMu, mpermV =bg_magMu)
    HpBackGround = empymod.loop(src, rec,depth, res=bg_elecRhos, freqtime=freq,strength=1, mrec=True, verb=1, mpermH = bg_magMu, mpermV =bg_magMu)                                  
    IP_I = ((Htotal-HpBackGround)/Hp)*1e6

    #磁异常
    Htotal = empymod.loop(src, rec, depth, res=bg_elecRhos, freqtime=freq,strength=1, mrec=True, verb=1,mpermH = magMu, mpermV =magMu)
    HpBackGround = empymod.loop(src, rec, depth, res=bg_elecRhos, freqtime=freq,strength=1, mrec=True, verb=1,mpermH = bg_magMu, mpermV =bg_magMu)
    IP_M = ((Htotal-HpBackGround)/Hp)*1e6

    IP_C = IP_T-IP_I-IP_M
    return (np.imag(IP_T), np.imag(IP_I), np.imag(IP_M), np.imag(IP_C))

def evaluateIP2(depth, elecRhos,bg_elecRhos, magMu, bg_magMu, freq, src, rec):
    air_elecRhos = elecRhos*0+1e20
    Hp = empymod.loop(np.array([src[0], src[1], src[2],0,90]),
                      np.array([rec[0], rec[1], rec[2],0,90]),
                      depth=depth, res=bg_elecRhos, freqtime=freq, mrec=True, verb=0)
    #全异常
    ab=66
    Htotal= empymod.loop(src, rec, depth, res=elecRhos, freqtime=freq, strength=1, mrec=True, verb=1, mpermH = magMu, mpermV =magMu)
    HpBackGround = empymod.loop(src, rec, depth, res=bg_elecRhos, freqtime=freq,strength=1, mrec=True, verb=1, mpermH = bg_magMu, mpermV =bg_magMu)
    IP_T = ((Htotal-HpBackGround)/Hp)*1e6

    #电异常
    Htotal = empymod.loop(src, rec, depth, res=elecRhos, freqtime=freq,strength=1, mrec=True, verb=1,mpermH = bg_magMu, mpermV =bg_magMu)
    HpBackGround = empymod.loop(src, rec,depth, res=bg_elecRhos, freqtime=freq,strength=1, mrec=True, verb=1, mpermH = bg_magMu, mpermV =bg_magMu)                                  
    IP_I = ((Htotal-HpBackGround)/Hp)*1e6

    #磁异常
    Htotal = empymod.loop(src, rec, depth, res=bg_elecRhos, freqtime=freq,strength=1, mrec=True, verb=1,mpermH = magMu, mpermV =magMu)
    HpBackGround = empymod.loop(src, rec, depth, res=bg_elecRhos, freqtime=freq,strength=1, mrec=True, verb=1,mpermH = bg_magMu, mpermV =bg_magMu)
    IP_M = ((Htotal-HpBackGround)/Hp)*1e6

    IP_C = IP_T-IP_I-IP_M
    return (np.real(IP_T), np.real(IP_I), np.real(IP_M), np.real(IP_C))

def evaluateField(depth, elecRhos, bg_elecRhos, magMu, bg_magMu, freq, src, rec):
# 返回 touple (H_total, H_elec, H_mag, H_coup, H_bg)
    Hp = empymod.loop(np.array([src[0], src[1], src[2], 0,90]),
                      np.array([rec[0], rec[1], rec[2], 0,90]),
                      depth=depth, res=bg_elecRhos, freqtime=freq, mrec=True, verb=0)
    #全异常
    ab=66
    H_total= empymod.loop(src, rec, depth, res=elecRhos, freqtime=freq, strength=1, mrec=True, verb=1, mpermH = magMu, mpermV =magMu)
    H_bg = empymod.loop(src, rec, depth, res=bg_elecRhos, freqtime=freq,strength=1, mrec=True, verb=1, mpermH = bg_magMu, mpermV =bg_magMu)
    #电异常
    H_elec = empymod.loop(src, rec, depth, res=elecRhos, freqtime=freq,strength=1, mrec=True, verb=1,mpermH = bg_magMu, mpermV =bg_magMu)       
    # IP_I = ((H_elec-HpBackGround)/Hp)*1e6
    #磁异常
    H_mag= empymod.loop(src, rec, depth, res=bg_elecRhos, freqtime=freq,strength=1, mrec=True, verb=1,mpermH = magMu, mpermV =magMu)
    H_coup = H_total - H_elec - H_mag
    H_total_sec = H_total-H_bg
    H_elec_sec = H_elec-H_bg
    H_mag_sec = H_mag-H_bg
    H_coup_sec = H_total_sec-H_elec_sec-H_mag_sec

    # if (not math.isfinite(np.real(H_coup_sec))) or (not math.isfinite(np.imag(H_coup_sec))) :
    #     print(f"    find unfinite: H_total_sec:{H_total_sec}, H_elec_sec:{H_elec_sec},H_mag_sec:{H_mag_sec}, H_coup_sec:{H_coup_sec}, H_bg:{H_bg}")
    #返回一次场没什么意义，基本长一样
    # return (H_total, H_elec, H_mag, H_coup, H_bg)
    return (H_total_sec, H_elec_sec, H_mag_sec, H_coup_sec, H_bg)


def evaluateIPOP(depth, elecRhos, bg_elecRhos, magMu, bg_magMu, freq, src, rec):
# 返回 touple (H_total, H_elec, H_mag, H_coup, H_bg)
    Hp = empymod.loop(np.array([src[0], src[1], src[2], 0,90]),
                      np.array([rec[0], rec[1], rec[2], 0,90]),
                      depth=depth, res=bg_elecRhos, freqtime=freq, mrec=True, verb=0)
    #全异常
    ab=66
    H_total= empymod.loop(src, rec, depth, res=elecRhos, freqtime=freq, strength=1, mrec=True, verb=1, mpermH = magMu, mpermV =magMu)
    H_bg = empymod.loop(src, rec, depth, res=bg_elecRhos, freqtime=freq,strength=1, mrec=True, verb=1, mpermH = bg_magMu, mpermV =bg_magMu)
    #电异常
    H_elec = empymod.loop(src, rec, depth, res=elecRhos, freqtime=freq,strength=1, mrec=True, verb=1,mpermH = bg_magMu, mpermV =bg_magMu)       
    # IP_I = ((H_elec-HpBackGround)/Hp)*1e6
    #磁异常
    H_mag= empymod.loop(src, rec, depth, res=bg_elecRhos, freqtime=freq,strength=1, mrec=True, verb=1,mpermH = magMu, mpermV =magMu)
    H_coup = H_total - H_elec - H_mag
    H_total_sec = H_total-H_bg
    H_elec_sec = H_elec-H_bg
    H_mag_sec = H_mag-H_bg
    H_coup_sec = H_total_sec-H_elec_sec-H_mag_sec

    recHzp = [rec[0],rec[1],rec[2],0, 90]
    srcHzp = [src[0],src[1],src[2],0, 90]
    Hzp = empymod.loop(srcHzp, recHzp, depth, res=bg_elecRhos, freqtime=freq,strength=1, mrec=True, verb=1, mpermH = bg_magMu, mpermV =bg_magMu)

    return (H_total_sec/Hzp*1e6, H_elec_sec/Hzp*1e6, H_mag_sec/Hzp*1e6, H_coup_sec/Hzp*1e6, H_bg/Hzp*1e6)


def evalDoD(elecRho, bg_elecRho, abMu, bgMu, freq, src, rec, depthRange, RelaError, maxLoop=20):
    #注意H_total 均匀空间的场，在平面内只有只有一个分量z，所以最好是有夹角探测
    elecRhos = [bg_elecRho, elecRho]
    bg_elecRhos =[bg_elecRho, bg_elecRho]
    magMu = [abMu, bgMu]
    bg_magMu =[abMu, bgMu]
    errorFlag = np.zeros(2)
    # 计算初始值
    for idx in range(2):
        depth=[depthRange[idx]]
        H_total= empymod.loop(src, rec, depth, res=elecRhos, freqtime=freq, strength=1, mrec=True, verb=1, mpermH = magMu, mpermV =magMu)
        H_bg = empymod.loop(src, rec, depth, res=bg_elecRhos, freqtime=freq,strength=1, mrec=True, verb=1, mpermH = bg_magMu, mpermV =bg_magMu)
        error = np.abs(H_total-H_bg)/np.abs(H_bg)
        errorFlag[idx] = error-RelaError
        # print(H_total,H_bg, errorFlag[idx])
    #二分法
    loopID=0
    while (depthRange[1]-depthRange[0]>0.1 and loopID<maxLoop):
        depth=[np.mean(depthRange)]
        H_total= empymod.loop(src, rec, depth, res=elecRhos, freqtime=freq, strength=1, mrec=True, verb=1, mpermH = magMu, mpermV =magMu)
        H_bg = empymod.loop(src, rec, depth, res=bg_elecRhos, freqtime=freq,strength=1, mrec=True, verb=1, mpermH = bg_magMu, mpermV =bg_magMu)
        nowErrorFlag = np.abs(H_total-H_bg)/np.abs(H_bg)-RelaError
        if (errorFlag[1]*nowErrorFlag >0.):#同号，说明应该更新到右边去
            depthRange[1]=depth[0]
        else:
            depthRange[0]=depth[0]
        loopID+=1
    if loopID>=maxLoop:
        print(f"meet max loop, DoDRange:{depthRange},out:{np.mean(depthRange)}")
    DoD = np.mean(depthRange)
    return DoD

def evalDoD_PS(elecRho, bg_elecRho, abMu, bgMu, freq, src, rec, depthRange, RelaError, maxLoop=20):
    #注意H_total 均匀空间的场，在平面内只有只有一个分量z，所以最好是有夹角探测
    errorAngle = RelaError # 度数（0-360)
    elecRhos = [bg_elecRho, elecRho]
    bg_elecRhos =[bg_elecRho, bg_elecRho]
    magMu = [abMu, bgMu]
    bg_magMu =[abMu, bgMu]
    errorFlag = np.zeros(2)
    # 计算初始值
    for idx in range(2):
        depth=[depthRange[idx]]
        H_total= empymod.loop(src, rec, depth, res=elecRhos, freqtime=freq, strength=1, mrec=True, verb=1, mpermH = magMu, mpermV =magMu)
        H_bg = empymod.loop(src, rec, depth, res=bg_elecRhos, freqtime=freq,strength=1, mrec=True, verb=1, mpermH = bg_magMu, mpermV =bg_magMu)
        error = np.arctan(np.imag(H_total)/np.real(H_total))-np.arctan(np.imag(H_bg)/np.real(H_bg))
        error = error/np.pi*180
        errorFlag[idx] = error-errorAngle
        # print(H_total,H_bg, errorFlag[idx])
    #二分法
    loopID=0
    while (np.abs(depthRange[1]-depthRange[0])>1 and loopID<maxLoop):
        depth=[np.mean(depthRange)]
        H_total= empymod.loop(src, rec, depth, res=elecRhos, freqtime=freq, strength=1, mrec=True, verb=1, mpermH = magMu, mpermV =magMu)
        H_bg = empymod.loop(src, rec, depth, res=bg_elecRhos, freqtime=freq,strength=1, mrec=True, verb=1, mpermH = bg_magMu, mpermV =bg_magMu)
        error = np.arctan(np.imag(H_total)/np.real(H_total))-np.arctan(np.imag(H_bg)/np.real(H_bg))
        error = error/np.pi*180
        nowErrorFlag = error-errorAngle
        if (errorFlag[1]*nowErrorFlag >0.):#同号，说明应该更新到右边去
            depthRange[1]=depth[0]
        else:
            depthRange[0]=depth[0]
        loopID+=1
    if loopID>=maxLoop:
        print(f"meet max loop, DoDRange:{depthRange},out:{np.mean(depthRange)}")
    DoD = np.mean(depthRange)
    return DoD