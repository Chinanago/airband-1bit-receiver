# アンプ3段+フィルタ+寄生 の線形回路を組み、全固有値(極)の実部で発振判定
import numpy as np, json
FMAX=4e9   # 集中定数モデルとアンプの利得が意味を持つ範囲
from scipy.linalg import eig
F=json.load(open("field.json")); P=json.load(open("filt.json"))
def ceq(d,kind):      # 結合容量+相互インダクタンスを50Ω系で等価な容量[F]に換算
    a=np.array(F[kind]); y=np.log(a[:,1]*1e-15+a[:,2]*1e-12/(50*25)); return float(np.exp(np.interp(max(d,5),a[:,0],y)))
class Net:
    def __init__(s): s.n={'0':-1}; s.G=[];s.C=[];s.nl=0;s.L=[]
    def N(s,a):
        if a not in s.n: s.n[a]=len(s.n)-1
        return s.n[a]
    def R(s,a,b,r): s.G.append((s.N(a),s.N(b),1/r))
    def Cx(s,a,b,c): s.C.append((s.N(a),s.N(b),c))
    def Lx(s,a,b,l,r=0.02): s.L.append((s.N(a),s.N(b),l,r))
    def gm(s,o1,o2,c1,c2,g): s.L.append(('g',s.N(o1),s.N(o2),s.N(c1),s.N(c2),g))
    def mats(s):
        nn=len(s.n)-1; ls=[e for e in s.L if e[0]!='g']; m=nn+len(ls); G=np.zeros((m,m));C=np.zeros((m,m))
        def st(M,a,b,v):
            if a>=0:M[a,a]+=v
            if b>=0:M[b,b]+=v
            if a>=0 and b>=0:M[a,b]-=v;M[b,a]-=v
        for a,b,g in s.G: st(G,a,b,g)
        for a,b,c in s.C: st(C,a,b,c)
        for a in range(nn): G[a,a]+=1e-9; C[a,a]+=1e-16
        for k,(a,b,l,r) in enumerate(ls):
            i=nn+k
            if a>=0:G[a,i]+=1;G[i,a]-=1
            if b>=0:G[b,i]-=1;G[i,b]+=1
            G[i,i]+=r;C[i,i]+=l
        for e in s.L:
            if e[0]=='g':
                _,o1,o2,c1,c2,g=e
                for o,so in((o1,1),(o2,-1)):
                    for c,sc in((c1,1),(c2,-1)):
                        if o>=0 and c>=0:G[o,c]+=so*sc*g
        return G,C
def amp(n,k,inp,out,vcc,gdb,sign,lg1,lg2,common=0):
    g1,g2=f'g1{k}',f'g2{k}'
    ref='0'
    if common: n.Lx(f'gc{k}','0',common); ref=f'gc{k}'
    n.Lx(g1,ref,lg1); n.Lx(g2,ref,lg2)
    n.R(inp,g1,55); n.Cx(inp,out,10e-15)
    # 利得: 2極(各4.3GHz → 合成-3dB 約2.8GHz)
    p1,p2=f'p1{k}',f'p2{k}'
    for a in(p1,p2): n.R(a,'0',50); n.Cx(a,'0',1/(2*np.pi*4.3e9*50))
    n.gm(p1,'0',inp,g1,-1/50); n.gm(p2,'0',p1,'0',-1/50)
    n.R(out,vcc,50)                       # コレクタ負荷: 信号電流がVCCへ戻る(最悪側の仮定)
    n.gm(out,g2,p2,'0',sign*10**(gdb/20)/25)
def filt(n,k,a,b):
    p=P; q=50; w0=2*np.pi*130e6
    m=f'fm{k}'
    def tank(x,y,L,C):
        n.Lx(x,y,L*1e-9,w0*L*1e-9/q); n.Cx(x,y,C*1e-12)
    tank(a,'0',p[0],p[1]);tank(a,m,p[2],p[3]);tank(m,'0',p[4],p[5]);tank(m,b,p[6],p[7]);tank(b,'0',p[8],p[9])
def build(gdb,signs,kind="plane",nvia=(2,3),supply="filtered",pad23=0,scale=1.0,common=0,pitch=1.0):
    n=Net(); v=1.3e-9 if kind=="plane" else 15e-9
    lg1,lg2=v/nvia[0],v/nvia[1]
    n.R('ain','0',50)
    def cap(a,b,c): n.Lx(a,a+'_e',0.6e-9,0.05); n.Cx(a+'_e',b,c)
    cap('ain','a1i',1e-9)
    n.Lx('vs','0',50e-9 if supply!="filtered" else 20e-9,.05)
    n.Cx('vsb','0',10e-6); n.Lx('vs','vsb',3e-9,.01)
    for k in(1,2,3):
        if supply=="filtered":           # 10Ω+フェライトビーズ+470p/100n
            n.R('vs',f'vf{k}',10); n.Lx(f'vf{k}',f'v{k}',1e-6,.3); n.R(f'vf{k}',f'v{k}',600)
            decs=[(470e-12,.6e-9+v/2),(100e-9,.8e-9+v/2)]
        elif supply=="shared":           # 1本の電源線に直結、各段100nF
            n.Lx('vs' if k==3 else f'v{k+1}',f'v{k}',10e-9,.02); decs=[(100e-9,.8e-9+v)]
        else:                             # パスコン1個だけ
            n.Lx('vs' if k==3 else f'v{k+1}',f'v{k}',10e-9,.02); decs=[(100e-9,.8e-9+v)] if k==3 else []
        for j,(c,l) in enumerate(decs): n.Lx(f'v{k}',f'd{k}{j}',l,.05); n.Cx(f'd{k}{j}','0',c)
    amp(n,1,'a1i','a1o','v1',gdb,signs[0],lg1,lg2,common)
    cap('a1o','f1i',1e-9); filt(n,1,'f1i','f1o')
    n.R('f1o','t2',25); n.R('f1o','0',1500); n.R('t2','0',1500)     # 減衰器2(減衰最小=最悪)
    cap('t2','a2i',1e-9)
    amp(n,2,'a2i','a2o','v2',gdb,signs[1],lg1,lg2,common)
    if pad23:
        K=10**(pad23/20); rs=50*(K-1)/(K+1); rp=2*50*K/(K*K-1)
        cap('a2o','pa',1e-9); n.R('pa','pm',rs);n.R('pm','0',rp);n.R('pm','a3i',rs)
    else: cap('a2o','a3i',1e-9)
    amp(n,3,'a3i','a3o','v3',gdb,signs[2],lg1,lg2,common)
    cap('a3o','f2i',1e-9); filt(n,2,'f2i','ff'); n.R('ff','0',50); n.Cx('ff','0',7e-12)
    pos=dict(a1i=0,a1o=4,f1i=7,f1o=17,t2=21,a2i=24,a2o=28,a3i=34,a3o=38,f2i=41,ff=52)
    ks=list(pos)
    for i in range(len(ks)):
        for j in range(i+1,len(ks)):
            d=(pos[ks[j]]-pos[ks[i]])*pitch
            if d>=4: n.Cx(ks[i],ks[j],scale*ceq(d,kind))
    return n
def worst(**kw):
    w=(-1e99,0)
    for s in [(a,b,c) for a in(1,-1) for b in(1,-1) for c in(1,-1)]:
        G,C=build(signs=s,**kw).mats()
        lam=eig(-G,C*1e9,right=False); lam=lam[np.isfinite(lam)]*1e9; lam=lam[abs(lam)<2*np.pi*FMAX]
        lam=lam[abs(lam.imag)>2*np.pi*1e5]
        i=np.argmax(lam.real); 
        if lam[i].real>w[0]: w=(lam[i].real,abs(lam[i].imag)/2/np.pi/1e6)
    return w
def margin(**kw):
    prev=None
    for g in np.arange(5,60,.25):
        w=worst(gdb=g,**kw)
        if w[0]>0: return g-.25,w[1]
    return 60.,0
if __name__=="__main__":
    cases=[("A 推奨: 裏ベタGND, ビア2+3本, 段ごと電源フィルタ, 段間3dB",dict(pad23=3)),
     ("B Aから段間3dBパッドを抜く",dict()),
     ("C Aで各GNDピンのビア1本ずつ",dict(pad23=3,nvia=(1,1))),
     ("D Aで入出力GNDを1本のビアに共有",dict(pad23=3,common=1.3e-9)),
     ("E Aで電源フィルタなし(各段100nFのみ)",dict(pad23=3,supply="shared")),
     ("F Aでパスコンが全体で1個",dict(pad23=3,supply="one")),
     ("G Aで銅箔の結合が見積りの10倍",dict(pad23=3,scale=10)),
     ("H Aで間隔を半分に詰める",dict(pad23=3,pitch=.5)),
     ("I ユニバーサル基板相当(ベタGNDなし)",dict(kind="noplane",supply="shared"))]
    out=[]
    for nm,kw in cases:
        w=worst(gdb=25.5,**kw); m,fm=margin(**kw)
        out.append([nm,"発振" if (w[0]>0 or m<25.5) else "安定",round(w[1]),round(m-25.5,1),round(fm)])
        print(f"{nm:44s} {out[-1][1]}  余裕(1段あたり) {m-25.5:+5.1f} dB  最初に発振する周波数 {fm:.0f} MHz",flush=True)
    json.dump(out,open("stab.json","w"),ensure_ascii=False)
