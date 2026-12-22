# 3共振器BPF(結合部に並列LCトラップ): 市販値へ丸め + 部品ばらつき
import numpy as np, itertools, json
from scipy.optimize import differential_evolution, minimize
Q=50; Z0=50
Ls=np.array([5.6,6.8,8.2,10,12,15,18,22,27,33,39,47,56,68,82,100,120,150,180,220])   # nH 0805CS系列
E24=np.array([1.0,1.1,1.2,1.3,1.5,1.6,1.8,2.0,2.2,2.4,2.7,3.0,3.3,3.6,3.9,4.3,4.7,5.1,5.6,6.2,6.8,7.5,8.2,9.1])
Cs=np.concatenate([E24,E24*10,E24[:10]*100])
def s21(p,f):
    # p=[L1,C1,La,Ca,L2,C2,Lb,Cb,L3,C3] nH,pF
    w=2*np.pi*f*1e6
    yL=lambda L:1/(1j*w*L*1e-9*(1-1j/Q)); yC=lambda C:1j*w*C*1e-12*(1-1j/400)
    A=np.ones_like(w,complex);B=0*A;C=0*A;D=A.copy()
    def sh(Y):
        nonlocal A,C; 
        A=A+B*Y; C=C+D*Y
    def se(Z):
        nonlocal B,D
        B=B+A*Z; D=D+C*Z
    sh(yL(p[0])+yC(p[1])); se(1/(yL(p[2])+yC(p[3]))); sh(yL(p[4])+yC(p[5])); se(1/(yL(p[6])+yC(p[7]))); sh(yL(p[8])+yC(p[9]))
    den=A+B/Z0+C*Z0+D
    return 20*np.log10(np.abs(2/den)), 20*np.log10(np.abs((A+B/Z0-C*Z0-D)/den)+1e-9)
fp=np.linspace(118,137,20); fm=np.linspace(76,95,20); hi=np.linspace(150,175,14); vh=np.array([200,300,470,600,900.])
def cost(x,r=False):
    p=np.exp(x); g,rl=s21(p,fp); a=s21(p,fm)[0]; h=s21(p,hi)[0]; v=s21(p,vh)[0]
    il=-g
    c=6*np.maximum(il-3.0,0).mean()+4*il.max()+0.15*np.maximum(rl+12,0).mean()
    c+=2.0*np.maximum(a+42,0).max()+1.6*np.maximum(h+26,0).max()+1.0*np.maximum(v+35,0).max()
    return c
lo=np.log([10,4,10,1,10,4,10,1,10,4]); up=np.log([68,150,220,60,68,150,220,60,68,150])
best=None
for sd in range(3):
    r=differential_evolution(cost,list(zip(lo,up)),seed=sd,maxiter=700,popsize=14,tol=1e-7,polish=True)
    if best is None or r.fun<best.fun: best=r
    print(sd,round(r.fun,2),np.round(np.exp(r.x),1),flush=True)
x=np.exp(best.x)
def near(a,v,k=2): return a[np.argsort(abs(np.log(a/v)))[:k]]
idxL=[0,2,4,6,8]; bestp=None
for comb in itertools.product(*[near(Ls,x[i]) for i in idxL]):
    p=x.copy()
    for i,L in zip(idxL,comb): p[i+1]*=p[i]/L; p[i]=L
    # Cを再最適化して丸め
    def f(lc):
        q=p.copy(); q[1::2]=np.exp(lc); return cost(np.log(q))
    r=minimize(f,np.log(p[1::2]),method="Nelder-Mead",options=dict(maxiter=600))
    c0=np.exp(r.x)
    for cc in itertools.product(*[near(Cs,c) for c in c0]):
        q=p.copy(); q[1::2]=cc; k=cost(np.log(q))
        if bestp is None or k<bestp[0]: bestp=(k,q)
p=bestp[1]; print("市販値 L1,C1,La,Ca,L2,C2,Lb,Cb,L3,C3 =",np.round(p,1),"cost",round(bestp[0],2))
for f in [76,80,85,90,95,105,108,113,118,122,126,130,134,137,143,146,150,156,162,175,220,470,900]:
    a,b=s21(p,np.array([float(f)])); print(f"{f:4d}MHz {a[0]:7.1f} dB  RL {b[0]:5.1f}")
rng=np.random.default_rng(0)
for tL,tC in [(.05,.05),(.02,.02)]:
    w=[];wf=[];wh=[]
    for _ in range(1500):
        q=p.copy(); q[0::2]*=1+tL*rng.uniform(-1,1,5); q[1::2]=q[1::2]*(1+tC*rng.uniform(-1,1,5))+0.3*rng.uniform(0,1,5)
        w.append(s21(q,fp)[0].min()); wf.append(s21(q,fm)[0].max()); wh.append(s21(q,hi)[0].max())
    print(f"ばらつきL±{tL*100:.0f}% C±{tC*100:.0f}%+寄生0-0.3pF: 帯域内の最悪損失 中央{np.median(w):.1f} 5%点{np.percentile(w,5):.1f} / FM帯 95%点{np.percentile(wf,95):.1f} / 150-175 95%点{np.percentile(wh,95):.1f}")
json.dump(list(map(float,p)),open("filt.json","w"))
