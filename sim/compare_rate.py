"""70MS/s と 180MS/s の比較。使い方: python3 compare_rate.py 70 | 180 | 180 one(フィルタ1個)  メモリ約2GB"""
import sys,numpy as np,subprocess,json
FSM=int(sys.argv[1]); one=len(sys.argv)>2
import gen, run_ac, re
if one:                      # 2つ目のフィルタを省く
    g0=gen.net; f1=lambda *a,**k:g0(*a,**k).replace("XF2 e2 f1 BPF","Rjj e2 f1 0.1"); gen.net=f1; run_ac.net=f1
s=open("e2e.py").read().split('if __name__')[0].replace("FS=70e6","FS=%de6"%FSM).replace("OS=16","OS=%d"%(1260//FSM)); s=s.replace("*.02)","*.0205)") 
if FSM==180: s=s.replace("N-=N%(8*D1*D2)","N=2304*1600")
exec(s)
A=lambda f,d,fm=1000,m=.8:(f,d,fm,m)
print(FSM,"MS/s", "フィルタ1個" if one else "フィルタ2個","利得 80/100/130/150/230MHz",[round(20*np.log10(gain(5,q))) for q in(80,100,130,150,230)])
def S(n,*a):
    r=[recv(*a) for _ in range(1)]; print("  %-34s SN %.1f dB  peak %.0f mV"%(n,np.mean([x[0] for x in r]),r[0][3]),flush=True)

C=[("-110",[A(130e6,-110)],130e6),("-100",[A(130e6,-100)],130e6),("-50",[A(130e6,-50)],130e6),
("-100+FM80 -30",[A(130e6,-100),(80.0e6,-30,3000,25.)],130e6),
("-100+150MHz -60",[A(130e6,-100),(150.0e6,-60,2000,.8)],130e6),("-100+150MHz -50",[A(130e6,-100),(150.0e6,-50,2000,.8)],130e6),
("-100+230MHz -50",[A(130e6,-100),(230.0e6,-50,2000,.8)],130e6),
("136 -100 + 144 -80",[A(136e6,-100),(144e6,-80,2000,.8)],136e6),("136 -100 + 144 -60",[A(136e6,-100),(144e6,-60,2000,.8)],136e6)]
if not one: C=C[3:]
for c in C: S(*c)
if not one:
    D0=demod
    def demod(b,f): np.save("bits.npy",b); return D0(b,f)
    S("bits -100",[A(130e6,-100)],130e6)
