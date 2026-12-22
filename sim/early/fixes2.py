import numpy as np, json
from airband_1bit import *
F = 122.6e6

def quantize_planes(x, planes, dither):
    """planes個のしきい値(±Aの範囲に等間隔)+段の幅の一様ディザ。1bitの面ごとにLUT処理して合計"""
    A = 1.05*np.max(np.abs(x))
    if planes == 1:
        thr = [0.0]; step = 2*A
    else:
        thr = list(np.linspace(-A, A, planes+2)[1:-1]); step = thr[1]-thr[0]
    d = 0
    if dither == "rand":
        d = (step/2 if planes>1 else A)*rng.uniform(-1,1,x.size)
    elif dither == "tri":
        ph = (np.arange(x.size)*0.7771e6/FS) % 1.0
        d = (step/2 if planes>1 else A)*(4*np.abs(ph-0.5)-1)
    return [(x+d) > t for t in thr]

def rx(sigs, sigma, planes, dither):
    n = n_samples(); x = make_rf(sigs, sigma, n)
    fa = alias(F); k = int(round(fa/GRID)); f_res = fa-k*GRID
    if planes == 0:
        z = ddc_exact(x, k*GRID)
    else:
        z = sum(ddc_lut(b, k) for b in quantize_planes(x, planes, dither))
    a, fs_a = back_end(z, f_res, 3)
    t,r = tone_db(a, fs_a, 1000)
    return round(float(10*np.log10(t/r)),1)

cases = {
 "希望波のみ CNR20": ([(F,1,1000,.8)], 20),
 "希望波のみ CNR40(近くの強い局)": ([(F,1,1000,.8)], 40),
 "CNR30 + 135MHzにAM波 +20dB": ([(F,1,1000,.8),(135e6,10,2000,.8)], 30),
 "CNR30 + 135MHzにAM波 +40dB": ([(F,1,1000,.8),(135e6,100,2000,.8)], 30),
 "CNR30 + 隣接+25kHzにAM波 +20dB": ([(F,1,1000,.8),(F+25e3,10,2000,.8)], 30),
}
configs = [("1bit",1,None),("1bit+乱数ディザ",1,"rand"),("1bit+三角波ディザ",1,"tri"),
           ("3bit(7面)+乱数ディザ",7,"rand"),("4bit(15面)+乱数ディザ",15,"rand"),("理想",0,None)]
tab = {}
for name,(sig,c) in cases.items():
    s = cnr_to_sigma(1,c)
    tab[name] = {lab: rx(sig, s, p, d) for lab,p,d in configs}
    print(name, tab[name], flush=True)
json.dump(tab, open("fixes2.json","w"), ensure_ascii=False, indent=1)
