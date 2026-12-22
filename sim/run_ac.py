import subprocess,numpy as np,json
from gen import *
def run(vc1,vc2):
    n=net(vc1,vc2,"Vin ant0 0 DC 0 AC 2","ac lin 1801 50meg 950meg\nwrdata o_ac v(ff) v(a1) v(b1) v(c1) v(ant)\nop\nprint @v5[i]\nquit").replace("{TD/2}","0.64u").replace("{TD}","1.28u")
    open("ac.cir","w").write(n); r=subprocess.run(["ngspice","-b","ac.cir"],capture_output=True,text=True)
    if "rror" in r.stderr+r.stdout: print((r.stdout+r.stderr)[-900:])
    d=np.loadtxt("o_ac"); f=d[:,0]; v=[d[:,3*i+1]+1j*d[:,3*i+2] for i in range(5)]; 
    I=[l for l in r.stdout.splitlines() if "@v5" in l]
    return f/1e6,v,I
db=lambda x:20*np.log10(abs(x)+1e-15)
if __name__=="__main__":
    f,v,I=run(5,5); at=lambda x,q:np.interp(q,f,db(x))
    print("消費電流",I); print("総利得 (アンテナ→FF)"); 
    for q in (80,90,95,108,118,122,126,130,134,137,143,146,150,160,175,220,470,900): print(q,round(at(v[0],q),1),end=" | ")
    print("\n減衰器1 損失130MHz",round(at(v[1],130),2),"入力RL",round(20*np.log10(abs(np.interp(130,f,abs(v[4]-1)))),1))
    print("Vc[V]: 減衰器1 / アンテナ端反射 / 総利得(両方同じVc)")
    for vc in (5,3,2.5,2.2,2.0,1.8,1.6,1.4,1.2,1.0,.5,0):
        f,w,_=run(vc,vc); print(vc, round(at(w[1],130)-0,1), round(at(w[4]-1,130),1), round(at(w[0],130),1))
    np.save("H.npy",np.array([f,v[0],v[2],v[3]]))
