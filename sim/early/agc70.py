exec(open("chain70.py").read().split("F = 122.6e6; R = {}")[0])
exec(open("chain70b.py").read().split("F = 122.6e6; local")[0].split('exec(open("chain70.py")')[1].split("\n",1)[1])
GT = 3*24.8 - 5            # 3段+フィルタ損失の総利得 dB
VTGT = 0.15                # 最終段出力のピーク目標 [V](飽和0.5Vに余裕)
def rx_agc(v_ant, f, planes=1):
    # 1) RF AGC: 入力ピークから必要減衰量を決める(理想的な検波器を仮定、遅延AGC)
    pk_out = np.max(np.abs(v_ant))*10**(GT/20)
    att_db = max(0.0, 20*np.log10(pk_out/VTGT))
    v = v_ant*10**(-att_db/20) + NF_SIGMA*rng.standard_normal(N)   # 減衰器の後でアンプ雑音
    for i in range(3):
        v = amp(v)
        if i in (0, 2): v = v*LOSS
    # 2) 量子化器AGC: ディザ振幅を最強信号のピーク+雑音に追従
    span = 1.2*np.max(np.abs(v))
    if planes == 1:
        tri = span*(4*np.abs(((t*0.7771e6) % 1)-0.5)-1)
        b = [(v + tri + 2e-3*rng.standard_normal(N)) > 0]
    else:
        b = ffm(v, planes, span, True)
    return demod_sum(b, f), round(att_db, 1)
F = 122.6e6; club = lambda fm: am(130e6, -18, fm)
cases = [
 ("遠い管制 -100dBm のみ", am(F,-100,1000), F),
 ("上空の機体 -50dBm のみ", am(F,-50,1000), F),
 ("近くの強い局 -18dBm を聴く", club(1000), 130e6),
 ("機体 -50dBm を聴く(近くの強い局 -18dBm が同時送信中)", am(F,-50,1000)+club(2000), F),
 ("遠い管制 -100dBm を聴く(近くの強い局 -18dBm が同時送信中)", am(F,-100,1000)+club(2000), F),
]
R = {}
for name, v, f in cases:
    r1 = rx_agc(v, f, 1); r4 = rx_agc(v, f, 15)
    R[name] = {"減衰量dB": r1[1], "1bit+ディザ": r1[0], "4bit(15面)": r4[0]}
    print(name, R[name], flush=True)
json.dump(R, open("agc70.json","w"), ensure_ascii=False, indent=1)
