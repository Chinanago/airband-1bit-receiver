exec(open("chain70.py").read().split("F = 122.6e6; R = {}")[0])
def ffm(v, planes, span, dither):
    thr = np.linspace(-span, span, planes+2)[1:-1]; step = thr[1]-thr[0]
    d = step/2*(4*np.abs(((t*0.7771e6)%1)-0.5)-1)
    return [(v+d+2e-3*rng.standard_normal(N)) > th for th in thr]
def demod_multi(bl, f):
    # 面ごとのLUT処理は線形なので、和をとってから復調するのと同じ:ビット和を作って同じ関数に通す代わりに面ごと平均
    import itertools
    return demod_sum(bl, f)
def demod_sum(bl, f):
    fa = fold(f); k = int(round(fa/GRID)); fr = fa-k*GRID; d = 2*np.pi*k/(8*M)
    lut = np.exp(-2j*np.pi*np.arange(M)/M)[:,None]*(bits*np.exp(-1j*d*np.arange(8))).sum(1)[None,:]
    z = 0
    for b in bl:
        by = np.packbits(b.astype(np.uint8), bitorder="little"); z = z + lut[(np.arange(by.size)*k)%M, by]
    for _ in range(3): z = np.convolve(z, np.ones(D1))[:z.size]
    z = z[D1-1::D1]; fs1 = FS/8/D1
    z = z*np.exp(-2j*np.pi*fr*np.arange(z.size)/fs1)
    z = signal.lfilter(signal.firwin(255, 3400, fs=fs1), 1, z)[::D2]
    a = np.abs(z)[50:]; a -= a.mean(); fs_a = fs1/D2
    sp = np.abs(np.fft.rfft(a*np.hanning(a.size)))**2; fr_ = np.fft.rfftfreq(a.size, 1/fs_a)
    tone = np.abs(fr_-1000) < 60; band = (fr_>300)&(fr_<3400)
    return round(float(10*np.log10(sp[tone].sum()/sp[band&~tone].sum())), 1)
F = 122.6e6; local = am(130e6, -18, 2000)
print("近くの強い局を聴く, アンプ0段(直結)+ディザ0.3V:", demod(ff(chain(am(130e6,-18,1000),0), dither=.3), 130e6))
v = chain(am(F,-50,1000)+local, 1)
print("機体-50dBm+近くの強い局, 1段, 3bit(7面):", demod_sum(ffm(v, 7, 0.5, True), F))
print("機体-50dBm+近くの強い局, 1段, 4bit(15面):", demod_sum(ffm(v, 15, 0.5, True), F))
