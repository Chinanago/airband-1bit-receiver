import json
P=json.load(open("filt.json"))
def bpf():
    w=2*3.14159265*130e6; r=lambda L:f"{w*L*1e-9/50:.4f}"
    L1,C1,La,Ca,L2,C2,Lb,Cb,L3,C3=P
    return f""".subckt BPF a b
L1 a 1 {L1}n
R1 1 0 {r(L1)}
C1 a 0 {C1}p
L2 a 2 {La}n
R2 2 m {r(La)}
C2 a m {Ca}p
L3 m 3 {L2}n
R3 3 0 {r(L2)}
C3 m 0 {C2}p
L4 m 4 {Lb}n
R4 4 b {r(Lb)}
C4 m b {Cb}p
L5 b 5 {L3}n
R5 5 0 {r(L3)}
C5 b 0 {C3}p
.ends"""
LIB="""* --- PINダイオード BAR64系: DCは普通のダイオード、RFは電流で決まる抵抗 12.5/I^0.78 [ohm, mA] ---
.model DPIN D(IS=5e-12 N=1.55 RS=1)
.subckt PIN a k
Ldc a x 100u
Vs x y 0
D1 y k DPIN
Crf a r 100n
Brf r k I=V(r,k)*pow(abs(I(Vs))*1000+1e-6,0.78)/12.5
Rl r k 1meg
Cj a k 0.25p
.ends
* --- pi型減衰器 (共通カソードBAR64-05 x2) vc=0V:最大減衰 5V:最小損失 ---
.subckt ATT in out vc v5
C1 in p 1n
C2 q out 1n
XD1 s p PIN
XD2 m p PIN
XD3 m q PIN
XD4 s q PIN
R1 p 0 560
R2 q 0 560
R3 vc vf 390
C3 vf 0 10n
L1 vf m 470n
Rq vf m 5k
R4 v5 s 1k
R5 s 0 430
C4 s 0 10n
.ends
* --- BGA2851 簡易モデル: 23.2dB, P1dB約-3dBm, 7mA, 帯域約2.8GHz ---
.subckt AMP in out vcc g1 g2
Rin in g1 55
Crev in out 10f
G1 0 p1 in g1 0.02
Rp1 p1 0 50
Cp1 p1 0 0.74p
G2 0 p2 p1 0 0.02
Rp2 p2 0 50
Cp2 p2 0 0.74p
Rc vcc c 50
B1 c g2 I=7m+7.5m*tanh(V(p2)*0.602/7.5m)
Rb c out 0.1
.ends
* --- 1段分: 電源フィルタ, パスコン, GNDビア ---
.subckt STAGE in out v5
Rs v5 a 10
Lb a v 1u
Rb a v 600
C1 v d1 470p
Le1 d1 0 1.25n
C2 v d2 100n
Le2 d2 0 1.45n
Lg1 g1 0 0.65n
Lg2 g2 0 0.43n
XA in out v g1 g2 AMP
.ends
"""
def net(vc1,vc2,src,ctrl,ant=True):
    return f"""* エアバンド1bit受信機 RF評価基板
{LIB}{bpf()}
V5 v5 0 5
Vc1 vc1 0 {vc1}
Vc2 vc2 0 {vc2}
{src}
Rs ant0 ant 50
XAT1 ant a1 vc1 v5 ATT
XU1 a1 b1 v5 STAGE
C10 b1 b2 1n
XF1 b2 c1 BPF
XAT2 c1 c2 vc2 v5 ATT
XU2 c2 d1 v5 STAGE
C11 d1 d2 1n
* 段間3dBパッド
Rp1 d2 0 300
Rp2 d2 d3 18
Rp3 d3 0 300
C12 d3 d4 1n
XU3 d4 e1 v5 STAGE
C13 e1 e2 1n
XF2 e2 f1 BPF
R20 f1 0 51
C20 f1 ff 1n
Cin ff 0 7p
* 1本のGPIOでバイアス+三角波ディザ
Vd gp 0 PULSE(0 3.3 0 1n 1n {{TD/2}} {{TD}}) DC 1.5 AC 0
Rd gp ff 2.7k
.control
{ctrl}
.endc
.end
"""
