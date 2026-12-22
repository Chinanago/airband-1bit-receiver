"""アンテナ→減衰器→アンプ3段→フィルタ→70MS/s 1bit→復調 の通し計算(要 ngspice)"""
import numpy as np, subprocess, json
from scipy import signal, optimize
from gen import net; from run_ac import run, db
FS=70e6; M=16; GRID=FS/(8*M); D1=12; D2=24; OS=16; FH=FS*OS
N=int(FS*.02); N-=N%(8*D1*D2); rng=np.random.default_rng(3); t=np.arange(N*OS)/FH; ts=t[::OS]
pk=lambda dbm: np.sqrt(2)*np.sqrt(10**(dbm/10)*1e-3*50)
bits=((np.arange(256)[:,None]>>np.arange(8)[None,:])&1)*2-1
def fold(f): r=f%FS; return min(r,FS-r)
def demod(b,f):
    fa=fold(f);k=int(round(fa/GRID));fr=fa-k*GRID;d=2*np.pi*k/(8*M)
    lut=np.exp(-2j*np.pi*np.arange(M)/M)[:,None]*(bits*np.exp(-1j*d*np.arange(8))).sum(1)[None,:]
    by=np.packbits(b.astype(np.uint8),bitorder="little"); z=lut[(np.arange(by.size)*k)%M,by]
    for _ in range(3): z=np.convolve(z,np.ones(D1))[:z.size]
    z=z[D1-1::D1];f1=FS/8/D1; z=z*np.exp(-2j*np.pi*fr*np.arange(z.size)/f1)
    z=signal.lfilter(signal.firwin(301,3400,fs=f1),1,z)[::D2]; a=np.abs(z)[30:]; a-=a.mean(); fa=f1/D2
    sp=np.abs(np.fft.rfft(a*np.hanning(a.size)))**2; q=np.fft.rfftfreq(a.size,1/fa); T=np.abs(q-1000)<160; B=(q>300)&(q<3400)
    return 10*np.log10(sp[T].sum()/sp[B&~T].sum())
fr=np.fft.rfftfreq(N*OS,1/FH)/1e6; cache={}
def H(vc):
    if vc not in cache:
        f,v,_=run(vc,vc); w=v[0]; cache[vc]=np.interp(fr,f,w.real,0,0)+1j*np.interp(fr,f,w.imag,0,0)
    return cache[vc]
def gain(vc,q=130.): return abs(np.interp(q,fr,H(vc)))
def slicer(v,h):
    """1bit判定。h: ヒステリシス全幅[V](直前の出力側にしきい値がずれる)"""
    if h==0: return v>0
    o=np.empty(v.size,bool); b=1.
    for i,x in enumerate(v.tolist()):
        b=1. if x+b*h/2>0 else -1.; o[i]=b>0
    return o
def recv(sigs,ft,vc=None,dith=None,ffn=2e-3,off=0.,hy=0.,att=1.):
    p=sum(pk(d)*(1+(m if m<=1 else 0)) for f,d,fm,m in sigs)
    if vc is None:                                  # AGC: FF入力ピーク 0.15V 以下になる制御電圧
        for vc in (5,3,2.5,2.2,2.0,1.8,1.6,1.4,1.2,1.1,1.0):
            if max(sum(pk(d)*(1+(m if m<=1 else 0))*gain(vc,f/1e6) for f,d,fm,m in sigs),0)<.15: break
    x=np.zeros(N*OS)
    for f,d,fm,m in sigs: x+=pk(d)*(np.cos(2*np.pi*f*t+m*np.sin(2*np.pi*fm*t)) if m>1 else (1+m*np.cos(2*np.pi*fm*t))*np.cos(2*np.pi*f*t+rng.uniform(0,6.28)))
    # アンテナ端換算雑音: kT50(整合時) × NF(4.0dB+減衰器損失1.3dB→損失はHに含むのでNF 4.0+1.3)
    sg=np.sqrt(4e-21*10**(5.3/10)*50*FH/2); x+=sg*rng.standard_normal(x.size)
    y=np.fft.irfft(np.fft.rfft(x)*H(vc),x.size)[::OS]
    nz=2.0e-5*gain(vc)*np.sqrt(20/560)          # 雑音の目安
    sp_=sum(pk(d)*(1+(m if m<=1 else 0))*gain(vc,f/1e6) for f,d,fm,m in sigs)
    if dith is None: dith=1.3*np.percentile(np.abs(y),99.9) if sp_>1.5*max(nz,2e-3) else 0.
    tri=dith*(4*np.abs((ts*0.7771e6)%1-.5)-1)
    return demod(slicer(y*att+tri+off+ffn*rng.standard_normal(N),hy),ft),vc,1e3*np.std(y),1e3*np.abs(y).max(),1e3*dith
if __name__=="__main__":
    h=np.abs(H(5))**2; z=(fr>105)&(fr<=140); print("帯域外から折り返す雑音の割合: %.1f%%"%(100*h[~z].sum()/h.sum()))
    S=lambda *a,**k: "SN %.1f dB (Vc=%.1fV, FF入力 rms %.1f mV, peak %.0f mV, ディザ±%.0f mV)"%recv(*a,**k)
    A=lambda f,d,fm=1000,m=.8:(f,d,fm,m)
    for d in(-110,-100,-95,-90,-80,-70,-50,-30,-18): print("130MHz",d,"dBm:",S([A(130e6,d)],130e6),flush=True)
    for o in(5e-3,10e-3,20e-3): print(f"-100dBm, しきい値ずれ{o*1e3:.0f}mV:",S([A(130e6,-100)],130e6,off=o))
    print("130MHz -100dBm + 80MHz FM局 -30dBm:",S([A(130e6,-100),(80.0e6,-30,3000,25.)],130e6))
    for d in(-80,-70,-60): print(f"130MHz -100dBm + 150MHz業務無線 {d}dBm:",S([A(130e6,-100),(150.0e6,d,2000,.8)],130e6),flush=True)
    for d in(-90,-80): print(f"136MHz -100dBm + 144MHz {d}dBm:",S([A(136e6,-100),(144.0e6,d,2000,.8)],136e6),flush=True)
