"""compare_rate.py 180 が保存した1bitデータをVerilog回路に流し、復調後のSN比を求める(要 iverilog)"""
import numpy as np,subprocess
from scipy import signal
b=np.load("../sim/bits.npy").astype(np.uint8); open("rf.txt","w").write("\n".join(map(str,b)))
f=50e6; d=2*np.pi*f/180e6; L=[]
for m in range(32):
    p=2*np.pi*m/32+d*np.arange(8); I=np.round(7*np.cos(p)).astype(int)&15; Q=np.round(7*np.sin(p)).astype(int)&15
    v=m<<64
    for k in range(8): v|=(int(I[k])<<(4*k))|(int(Q[k])<<(32+4*k))
    L.append("%018x"%v)
L.append("%018x"%(int(round(8*f/180e6%1*2**24)))); open("cfg.txt","w").write("\n".join(L))
subprocess.run("iverilog -g2012 -o tb tb.v ddc.v && ./tb",shell=True,check=True)
w=[int(x,16) for x in open("out.txt") if "x" not in x]; w=np.array([[v>>28,v&(2**28-1)] for v in w],dtype=np.int64)
for _ in range(3): w=np.diff(w,axis=0)&(2**28-1)
w=(w+2**27)%2**28-2**27; z=(w[:,0]+1j*w[:,1])[5:]; fs=180e6/8/128
a=np.abs(signal.lfilter(signal.firwin(301,3400,fs=fs),1,z)[310:][::8]); a-=a.mean()
sp=np.abs(np.fft.rfft(a*np.hanning(a.size)))**2;q=np.fft.rfftfreq(a.size,8/fs);T=abs(q-1000)<160;B=(q>300)&(q<3400)
print("出力数",len(w),"Verilog回路の SN %.1f dB"%(10*np.log10(sp[T].sum()/sp[B&~T].sum())))
