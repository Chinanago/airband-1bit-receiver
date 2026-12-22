import subprocess,numpy as np
from gen import net
for nm,vc in (("AGCなし Vc=5V",5),("AGCあり Vc=1.15V",1.15)):
    src=f"Vin ant0 0 DC 0 SIN(0 {2*0.0398} 130meg)"
    n=net(vc,vc,src,"tran 50p 1.6u 1.2u 50p\nwrdata o_tr v(ff) v(b1) v(d1) v(e1)\nquit").replace("{TD/2}","0.64u").replace("{TD}","1.28u").replace("Rd gp ff 2.7k","Rd gp ff 2.7k\n")
    open("tr.cir","w").write(n); subprocess.run(["ngspice","-b","tr.cir"],capture_output=True)
    d=np.loadtxt("o_tr"); t=d[:,0]; T=np.arange(1.2e-6,1.6e-6,50e-12)
    def H(c,k): 
        v=np.interp(T,t,d[:,c]); return 2*abs(np.mean(v*np.exp(-2j*np.pi*130e6*k*T)))
    print(nm,"基本波振幅[mV] 初段出力 %.1f / 2段出力 %.1f / 3段出力 %.1f / FF入力 %.1f ; 初段の3次高調波 %.1f%%"%(H(3,1)*1e3,H(5,1)*1e3,H(7,1)*1e3,H(1,1)*1e3,100*H(3,3)/H(3,1)))
