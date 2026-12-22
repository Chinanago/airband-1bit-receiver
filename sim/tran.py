# 同じ回路をngspiceに書き出し、tanhで飽和する時間応答で照合
import subprocess,numpy as np
from stab import *
def spice(n,fn):
    inv={v:k for k,v in n.n.items()}; nm=lambda i:'0' if i<0 else inv[i]
    o=["* stability check"]; i=0
    for a,b,g in n.G: i+=1;o.append(f"R{i} {nm(a)} {nm(b)} {1/g:.6g}")
    for a,b,c in n.C: i+=1;o.append(f"C{i} {nm(a)} {nm(b)} {c:.6g}")
    for e in n.L:
        i+=1
        if e[0]=='g':
            _,o1,o2,c1,c2,g=e
            if nm(o1).startswith('p'): o.append(f"G{i} {nm(o1)} {nm(o2)} {nm(c1)} {nm(c2)} {g:.6g}")
            else: o.append(f"B{i} {nm(o1)} {nm(o2)} I={12e-3 if g>0 else -12e-3}*tanh(V({nm(c1)},{nm(c2)})*{abs(g)/12e-3:.6g})")
        else:
            a,b,l,r=e; o+= [f"L{i} {nm(a)} x{i} {l:.6g}",f"RL{i} x{i} {nm(b)} {r:.6g}"]
    o+=["Ikick 0 a1i PULSE(0 1u 1n 0.1n 0.1n 1n 1)",".options reltol=1e-4 abstol=1e-12 vntol=1n method=trap",".control",f"tran 20p 400n 0 20p",f"wrdata {fn} v(a3o)","quit",".endc",".end"]
    open(fn+".cir","w").write("\n".join(o)); r=subprocess.run(["ngspice","-b",fn+".cir"],capture_output=True,text=True)
    d=np.loadtxt(fn+".data" if False else fn+".data") if False else np.loadtxt(fn if __import__('os').path.exists(fn) else fn+".data"); return d
if __name__=="__main__":
    for nm,kw in [("A",dict(pad23=3)),("F",dict(pad23=3,supply="one")),("G",dict(pad23=3,scale=10)),("I",dict(kind="noplane",supply="shared"))]:
        ws=[]
        for s in [(a,b,c) for a in(1,-1) for b in(1,-1) for c in(1,-1)]:
            G,C=build(gdb=25.5,signs=s,**kw).mats(); l=eig(-G,C*1e9,right=False);l=l[np.isfinite(l)]*1e9;l=l[(abs(l)<2*np.pi*4e9)&(abs(l.imag)>1e6)];ws.append((l.real.max(),s))
        s=max(ws)[1]
        d=spice(build(gdb=25.5,signs=s,**kw),"tr_"+nm); v=d[:,1]; t=d[:,0]; e=v[t>300e-9]; e2=v[(t>60e-9)&(t<120e-9)]
        zc=np.sum(np.diff(np.sign(e-e.mean()))>0)/100e-9/1e6
        print(nm,s,f"固有値 {max(ws)[0]:.2e}/s  波形: 60-120ns {np.ptp(e2):.2e} Vpp → 300-400ns {np.ptp(e):.2e} Vpp  周波数 {zc:.0f} MHz")
