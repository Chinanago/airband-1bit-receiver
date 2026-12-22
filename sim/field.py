# 銅箔パッド間の寄生結合: 3次元静電場(有限差分)で容量、ノイマン積分+鏡像で相互インダクタンス
import numpy as np, json
import scipy.sparse as sp, scipy.sparse.linalg as sla
def capmat(d, h=1.6, plane=True, er=4.4, dx=0.4):
    # 3mm×1.2mm の銅箔2枚、中心間隔 d [mm]。plane=False は裏ベタGNDなし(ユニバーサル基板相当)
    Lx=d+24; Ly=22; top=12; bot=0 if plane else 12
    nx,ny=int(Lx/dx),int(Ly/dx); nz=int((top+h+bot)/dx); kz0=int(bot/dx); kzt=kz0+int(round(h/dx))
    eps=np.ones(nz); eps[kz0:kzt]=er            # セル層ごとの誘電率
    idx=lambda i,j,k:i*ny*nz+j*nz+k
    N=nx*ny*nz
    I,J,K=np.meshgrid(np.arange(nx),np.arange(ny),np.arange(nz),indexing="ij")
    # ノードkは高さk*dx。周囲と(plane時)k=0は0V
    exy=np.empty(nz); exy[0]=eps[0]; exy[1:]=(eps[1:]+eps[:-1])/2
    ez=eps                                       # k と k+1 の間
    diag=(4*exy[K]+ez[K]+np.where(K>0,ez[np.maximum(K-1,0)],ez[0])).ravel()
    rows=[];cols=[];vals=[]
    def link(m,di,dj,dk,v):
        a=idx(I[m],J[m],K[m]); b=idx(I[m]+di,J[m]+dj,K[m]+dk); rows.extend([a,b]);cols.extend([b,a]);vals.extend([-v[m]]*2)
    link(I<nx-1,1,0,0,exy[K]); link(J<ny-1,0,1,0,exy[K]); link(K<nz-1,0,0,1,ez[K])
    A=sp.csr_matrix((np.concatenate(vals),(np.concatenate(rows),np.concatenate(cols))),shape=(N,N))+sp.diags(diag)
    x=(np.arange(nx)+.5)*dx-Lx/2; y=(np.arange(ny)+.5)*dx-Ly/2
    X,Y=np.meshgrid(x,y,indexing="ij")
    kpl=kzt if plane else kzt
    pads=[np.where((np.abs(X-s*d/2)<=1.5)&(np.abs(Y)<=.6)) for s in(-1,1)]
    ids=[idx(a,b,kpl) for a,b in pads]
    fixed=np.concatenate(ids); free=np.setdiff1d(np.arange(N),fixed)
    v=np.zeros(N); v[ids[0]]=1
    b=-(A[free][:,fixed]@v[fixed]); Af=A[free][:,free]
    M=sp.diags(1/Af.diagonal()); u,info=sla.cg(Af,b,rtol=1e-9,maxiter=5000,M=M)
    v[free]=u; q=A@v*8.854e-12*dx*1e-3
    return -q[ids[1]].sum(), q[ids[0]].sum()
def mutual(d,h=1.6,l=3.0,plane=True):
    s=np.linspace(-l/2,l/2,60); ds=(s[1]-s[0])*1e-3; S,T=np.meshgrid(s,s)
    r1=np.abs(S-T-d)*1e-3; m=(1/r1).sum()*ds*ds
    if plane: m-=(1/np.sqrt((S-T-d)**2+(2*h)**2)*1e3).sum()*ds*ds
    return 1e-7*m
via=lambda h,dia: 0.2*h*(np.log(4*h/dia)+1)          # nH
R={"via_nH_1.6mm_0.3":via(1.6,.3)}
for nm,pl in(("plane",True),("noplane",False)):
    R[nm]=[]
    for d in(5,8,12,18):
        c,cs=capmat(d,plane=pl); m=mutual(d,plane=pl)
        R[nm].append([d,c*1e15,m*1e12]); print(nm,f"間隔{d}mm: 結合容量 {c*1e15:.3f} fF, 相互L {m*1e12:.2f} pH, 自己容量 {cs*1e12:.2f} pF",flush=True)
print(R["via_nH_1.6mm_0.3"]); json.dump(R,open("field.json","w"))
