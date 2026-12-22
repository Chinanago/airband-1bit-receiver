"""1bitアンダーサンプリング・エアバンド受信機(RP2040 PIO想定)のシミュレーション
  fs = 12MHz*131/10/4 = 39.3 MS/s, 第7ナイキストゾーン 3fs..3.5fs = 117.9..137.55 MHz
"""
import numpy as np
from scipy import signal

FS = 12e6 * 131 / 10 / 4          # 39.3 MS/s
M = 16                             # バイト先頭位相のスロット数
GRID = FS / (8 * M)                # 粗選局の刻み = fs/128
D1 = 12                            # 1段目間引き(バイト単位) -> fs/96 = 409.4 kS/s
D2 = 16                            # 2段目間引き -> 25.6 kS/s
DUR = 0.06                         # 秒
rng = np.random.default_rng(1)

def n_samples():
    n = int(FS * DUR)
    return n - n % (8 * D1 * D2)

def alias(f_rf):
    """ゾーン7(非反転)なら f-3fs、ゾーン6(反転)なら 3fs-f"""
    if f_rf >= 3 * FS:
        return f_rf - 3 * FS
    return 3 * FS - f_rf

def make_rf(sigs, sigma, n):
    """sigs: [(f_rf, 振幅, 変調トーン周波数, 変調度)]; サンプル列を直接生成(折り返しは自動)"""
    t = np.arange(n) / FS
    x = sigma * rng.standard_normal(n)
    for f, a, fm, m in sigs:
        env = a * (1 + m * np.cos(2 * np.pi * fm * t))
        x += env * np.cos(2 * np.pi * f * t + rng.uniform(0, 2 * np.pi))
    return x

def build_lut(k):
    """粗NCO周波数 k*fs/128。LUT[m, byte] = Σ_i s_i exp(-j(2πm/M + iΔ))"""
    delta = 2 * np.pi * k / (8 * M)
    bits = ((np.arange(256)[:, None] >> np.arange(8)[None, :]) & 1) * 2 - 1   # ±1, bit i = サンプル i
    base = (bits * np.exp(-1j * delta * np.arange(8))[None, :]).sum(axis=1)   # (256,)
    lut = np.exp(-1j * 2 * np.pi * np.arange(M) / M)[:, None] * base[None, :]
    return lut, k % M

def ddc_lut(bits01, k):
    """1bit列 -> バイト -> LUT表引き(ここまでが実機のコア0の処理)"""
    lut, step = build_lut(k)
    by = np.packbits(bits01.astype(np.uint8), bitorder="little")
    slot = (np.arange(by.size) * step) % M
    return lut[slot, by]                          # バイトごとの複素和 (fs/8)

def ddc_exact(x, f_nco):
    """比較用:浮動小数点で正確に周波数変換してバイトごとに足す"""
    n = np.arange(x.size)
    y = x * np.exp(-1j * 2 * np.pi * f_nco * n / FS)
    return y.reshape(-1, 8).sum(axis=1)

def decim(y, order):
    """CIC(移動和 order段)で D1 間引き"""
    for _ in range(order):
        y = np.convolve(y, np.ones(D1), mode="full")[: y.size]
    return y[D1 - 1 :: D1] if order else y

FIR = signal.firwin(255, 3400, fs=FS / 8 / D1)   # チャンネルフィルタ(音声帯域)

def back_end(z, f_res, order):
    """間引き -> 細かい周波数合わせ -> チャンネルフィルタ -> 間引き -> AM包絡線"""
    z = decim(z, order)
    fs1 = FS / 8 / D1
    z = z * np.exp(-1j * 2 * np.pi * f_res * np.arange(z.size) / fs1)
    z = signal.lfilter(FIR, 1, z)[::D2]
    a = np.abs(z)
    a = a[len(a) // 5 :]                          # フィルタの立ち上がりを捨てる
    return a - a.mean(), fs1 / D2

def tone_db(a, fs_a, f):
    """周波数 f のトーン電力 / 300-3400Hz の残り電力 [dB]"""
    w = np.hanning(a.size)
    sp = np.abs(np.fft.rfft(a * w)) ** 2
    fr = np.fft.rfftfreq(a.size, 1 / fs_a)
    tone = (np.abs(fr - f) < 60)
    band = (fr > 300) & (fr < 3400)
    return sp[tone].sum(), sp[band & ~tone].sum()

def receive(sigs, sigma, f_tune, one_bit=True, order=3):
    n = n_samples()
    x = make_rf(sigs, sigma, n)
    fa = alias(f_tune)
    inv = f_tune < 3 * FS                          # 反転ゾーンなら周波数符号が逆
    k = int(round(fa / GRID))
    f_res = fa - k * GRID
    if one_bit:
        z = ddc_lut(x > 0, k)
    else:
        z = ddc_exact(x, k * GRID)
    if inv:
        z, f_res = np.conj(z), -f_res
    return back_end(z, f_res, order)

def cnr_to_sigma(a, cnr_db, bw=8.33e3):
    """チャンネル(8.33kHz)内の搬送波対雑音比から雑音σを決める"""
    p_c = a ** 2 / 2
    return np.sqrt(p_c / 10 ** (cnr_db / 10) * (FS / 2) / bw)
