"""70MS/s版:アンプ3段(BGA2851想定)+1bitフリップフロップの全体チェーン模擬"""
import numpy as np, json
from scipy import signal
FS = 70e6; M = 16; GRID = FS/(8*M); D1 = 12; D2 = 24; DUR = 0.04
rng = np.random.default_rng(2)
N = int(FS*DUR); N -= N % (8*D1*D2)
t = np.arange(N)/FS
def fold(f):
    r = f % FS; return r if r <= FS/2 else FS - r
def vrms_dbm(p): return np.sqrt(10**(p/10)*1e-3*50)      # 50Ωでの実効電圧
def am(f, p_dbm, fm, m=.8):
    a = np.sqrt(2)*vrms_dbm(p_dbm)
    return a*(1+m*np.cos(2*np.pi*fm*t))*np.cos(2*np.pi*f*t+rng.uniform(0,6.28))
# アンプ:24.8dB(電圧17.4倍)、出力はtanhで±0.5Vに飽和(仮定)、段間フィルタ損失2.5dB
G = 10**(24.8/20); LOSS = 10**(-2.5/20); VSAT = 0.5
def amp(v): return VSAT*np.tanh(G*v/VSAT)
NF_SIGMA = 10.7e-3/(G**3*LOSS**2)      # 3段後で10.7mVrmsになる入力換算雑音(帯域35MHz近似)
def chain(v_ant, stages):
    v = v_ant + NF_SIGMA*rng.standard_normal(N)
    for i in range(stages):
        v = amp(v)
        if i == 0 or i == stages-1: v = v*LOSS
    return v
bits = ((np.arange(256)[:,None]>>np.arange(8)[None,:])&1)*2-1
def demod(b, f):
    fa = fold(f); k = int(round(fa/GRID)); fr = fa-k*GRID
    d = 2*np.pi*k/(8*M)
    lut = np.exp(-2j*np.pi*np.arange(M)/M)[:,None]*(bits*np.exp(-1j*d*np.arange(8))).sum(1)[None,:]
    by = np.packbits(b.astype(np.uint8), bitorder="little")
    z = lut[(np.arange(by.size)*k) % M, by]
    for _ in range(3): z = np.convolve(z, np.ones(D1))[:z.size]
    z = z[D1-1::D1]; fs1 = FS/8/D1
    z = z*np.exp(-2j*np.pi*fr*np.arange(z.size)/fs1)
    z = signal.lfilter(signal.firwin(255, 3400, fs=fs1), 1, z)[::D2]
    a = np.abs(z)[50:]; a -= a.mean(); fs_a = fs1/D2
    sp = np.abs(np.fft.rfft(a*np.hanning(a.size)))**2; fr_ = np.fft.rfftfreq(a.size, 1/fs_a)
    tone = np.abs(fr_-1000) < 60; band = (fr_>300)&(fr_<3400)
    return round(float(10*np.log10(sp[tone].sum()/sp[band&~tone].sum())), 1)
def ff(v, offset=0.0, dither=0.0):
    tri = dither*(4*np.abs(((t*0.7771e6) % 1)-0.5)-1) if dither else 0
    return (v + tri + offset + 2e-3*rng.standard_normal(N)) > 0   # 判定のあいまいさ2mVrms

F = 122.6e6; R = {}
far = am(F, -100, 1000)                      # 遠くの管制(-100dBm)
R["遠い局 -100dBm, 3段"] = demod(ff(chain(far,3)), F)
for off in [5e-3, 10e-3, 20e-3]:
    R[f"同上, しきい値ずれ {off*1e3:.0f}mV"] = demod(ff(chain(far,3), off), F)
vor = am(117.5e6, -100, 2000)*10**(-3/20)
R["118.3MHz -100dBm + VOR 117.5MHz 同レベル"] = demod(ff(chain(am(118.3e6,-100,1000)+vor,3)), 118.3e6)
local = am(130e6, -18, 2000)                 # 近くの強い局(-18dBm)
R["遠い局 + 130MHzに近くの強い局 -18dBm, 3段"] = demod(ff(chain(far+local,3)), F)
R["近くの強い局 -18dBm を聴く, 3段"] = demod(ff(chain(am(130e6,-18,1000),3)), 130e6)
R["近くの強い局 -18dBm を聴く, 1段+三角波ディザ0.3V"] = demod(ff(chain(am(130e6,-18,1000),1), dither=.3), 130e6)
R["上空の機体 -50dBm を聴く, 3段"] = demod(ff(chain(am(F,-50,1000),3)), F)
R["上空の機体 -50dBm を聴く, 1段+ディザ0.05V"] = demod(ff(chain(am(F,-50,1000),1), dither=.05), F)
R["上空の機体 -50dBm, 1段+ディザ, 130MHzに近くの強い局 -18dBm"] = demod(ff(chain(am(F,-50,1000)+local,1), dither=.3), F)
for k,v in R.items(): print(f"{v:6.1f} dB  {k}")
json.dump(R, open("chain70.json","w"), ensure_ascii=False, indent=1)
