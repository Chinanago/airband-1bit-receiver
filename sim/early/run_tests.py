import numpy as np, json
from airband_1bit import *

res = {}
# 1) LUT exactness
n = n_samples(); x = make_rf([(122.6e6, 1, 1000, .8)], 5, n)
k = int(round(alias(122.6e6)/GRID))
a = ddc_lut(x > 0, k); b = ddc_exact(np.where(x > 0, 1., -1.), k*GRID)
res["lut_max_err"] = float(np.max(np.abs(a-b)))
res["fs"] = FS; res["zone"] = [3*FS/1e6, 3.5*FS/1e6]; res["grid_kHz"] = GRID/1e3

F = 122.6e6
def snr(sigs, sigma, ob=True, order=3, f=1000, ref=None):
    a, fa = receive(sigs, sigma, F, ob, order)
    t, rest = tone_db(a, fa, f)
    out = 10*np.log10(t/rest)
    if ref is not None:
        t2, _ = tone_db(a, fa, ref); out = (out, 10*np.log10(t/t2))
    return out

# 2) sensitivity: 1bit vs float
sweep = []
for c in [0, 5, 10, 15, 20, 30, 40]:
    s = cnr_to_sigma(1, c)
    sweep.append((c, snr([(F,1,1000,.8)], s, True), snr([(F,1,1000,.8)], s, False)))
res["sweep"] = sweep

# 3) adjacent channel: interferer (2kHz tone) at +25k / +8.33k, levels 0/+20/+40 dB
s = cnr_to_sigma(1, 30); adj = []
for off in [8.33e3, 25e3, 100e3]:
    for lvl in [0, 20, 40]:
        A = 10**(lvl/20)
        for order in [1, 3]:
            _, rej = snr([(F,1,1000,.8),(F+off,A,2000,.8)], s, True, order, ref=2000)
            adj.append((off, lvl, order, rej))
res["adj"] = adj

# 4) strong signal elsewhere (130 MHz unmodulated carrier) -> 1bit suppression
strong = []
for lvl in [0, 10, 20, 30, 40]:
    A = 10**(lvl/20)
    strong.append((lvl, snr([(F,1,1000,.8),(130e6,A,0,0)], s, True), snr([(F,1,1000,.8),(130e6,A,0,0)], s, False)))
res["strong"] = strong

# 5) VOR at 117.5 MHz folds onto 118.3 MHz
s = cnr_to_sigma(1, 30); F2 = 118.3e6
vor = []
for att in [0, 20, 40]:
    A = 10**(-att/20)
    a_, fa = receive([(F2,1,1000,.8),(117.5e6,A,2000,.8)], s, F2)
    t, _ = tone_db(a_, fa, 1000); t2, _ = tone_db(a_, fa, 2000)
    vor.append((att, 10*np.log10(t/t2)))
res["vor"] = vor
json.dump(res, open("results.json","w"), indent=1)
print(json.dumps(res, indent=1))
