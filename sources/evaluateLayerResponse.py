import numpy as np
import empymod
import numpy as np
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
