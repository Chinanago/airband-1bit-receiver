"""サンプラのヒステリシスと130MHzでの帯域低下が、どこまで許されるか"""
from e2e import recv
A=lambda d:[(130e6,d,1000,.8)]
for d in(-110,-100):
    for h in(0,5e-3,10e-3,20e-3,50e-3): print(d,"dBm  ヒステリシス全幅 %.0f mV: SN %.1f dB"%(h*1e3,recv(A(d),130e6,hy=h)[0]),flush=True)
    for a in(.5,.3,.1): print(d,"dBm  入力が %.1f 倍に減衰: SN %.1f dB"%(a,recv(A(d),130e6,att=a)[0]),flush=True)
