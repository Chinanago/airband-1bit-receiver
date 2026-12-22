import uuid, json, re, math, csv
U=lambda:str(uuid.uuid4()); ROOT=U(); PRJ="airband_eval"
P=json.load(open("../sim/filt.json"))
def libsym(lib,name,new=None):
    s=open(f"/usr/share/kicad/symbols/{lib}.kicad_sym").read(); i=s.index(f'(symbol "{name}"'); d=0
    for j in range(i,len(s)):
        d+=(s[j]=='(')-(s[j]==')')
        if d==0: break
    t=s[i:j+1]; n=new or f"{lib}:{name}"; b=n.split(":")[1]
    t=t.replace(f'(symbol "{name}"',f'(symbol "{n}"',1).replace(f'"{name}_',f'"{b}_'); return n,t
def box(name,w,h,pins):   # pins:(num,name,type,x,y,ang)
    e='(effects (font (size 1.27 1.27)))'
    t=f'(symbol "ab:{name}" (pin_names (offset 0.6)) (in_bom yes) (on_board yes) (property "Reference" "U" (at 0 0 0) {e}) (property "Value" "{name}" (at 0 0 0) {e}) (property "Footprint" "" (at 0 0 0) (effects (font (size 1.27 1.27)) hide)) (property "Datasheet" "" (at 0 0 0) (effects (font (size 1.27 1.27)) hide)) (symbol "{name}_0_1" (rectangle (start {-w} {h}) (end {w} {-h}) (stroke (width 0.254) (type default)) (fill (type background)))) (symbol "{name}_1_1" '
    for n,nm,ty,x,y,a in pins: t+=f'(pin {ty} line (at {x} {y} {a}) (length 2.54) (name "{nm}" {e}) (number "{n}" {e})) '
    return "ab:"+name,t+"))"
G=2.54
LIB=dict([libsym("Device","R"),libsym("Device","C"),libsym("Device","L"),libsym("Device","FerriteBead"),libsym("Device","D_Dual_CommonCathode_AAK"),libsym("Connector","Conn_Coaxial"),libsym("74xx","74LS574","ab:74LCX574"),libsym("power","GND"),libsym("power","+5V"),libsym("power","+3V3"),
 libsym("power","PWR_FLAG"),
 box("BGA2851",5*G,3*G,[(6,"RF_IN","input",-6*G,0,0),(3,"RF_OUT","output",6*G,0,180),(1,"VCC","power_in",0,4*G,270),(4,"GND1","power_in",-3*G,-4*G,90),(2,"GND2","power_in",0,-4*G,90),(5,"GND2","power_in",3*G,-4*G,90)]),
 box("MCP6002",4*G,3*G,[(3,"A+","input",-5*G,2*G,0),(2,"A-","input",-5*G,G,0),(1,"A_OUT","output",5*G,2*G,180),(5,"B+","input",-5*G,-G,0),(6,"B-","input",-5*G,-2*G,0),(7,"B_OUT","output",5*G,-G,180),(8,"V+","power_in",0,4*G,270),(4,"V-","power_in",0,-4*G,90)]),
 box("HEADER_10",3*G,5.5*G,[(i+1,n,"passive",-4*G,(4.5-i)*G+0.0,0) for i,n in enumerate(["5V","GND","3V3","GND","CLK","GND","DATA","DITHER","AGC1","AGC2"])])])
pinre=re.compile(r'\(pin \w+ \w+ \(at ([-\d.]+) ([-\d.]+) [-\d.]+\).*?\(number "([^"]*)"',re.S)
PIN={k:{n:(float(x),float(y)) for x,y,n in pinre.findall(v)} for k,v in LIB.items()}
FP={"R":"Resistor_SMD:R_0603_1608Metric","C":"Capacitor_SMD:C_0603_1608Metric","L":"Inductor_SMD:L_0805_2012Metric","FerriteBead":"Inductor_SMD:L_0603_1608Metric","D_Dual_CommonCathode_AAK":"Package_TO_SOT_SMD:SOT-23","BGA2851":"Package_TO_SOT_SMD:SOT-363_SC-70-6_Handsoldering","MCP6002":"Package_SO:SOIC-8_3.9x4.9mm_P1.27mm","74LCX574":"Package_SO:TSSOP-20_4.4x6.5mm_P0.65mm","HEADER_10":"Connector_PinHeader_2.54mm:PinHeader_1x10_P2.54mm_Vertical"}
out=[];ends={};cnt={};bom=[];want={}
r2=lambda v:round(v,3)
def part(lib,x,y,rot=0,val="",ref=None,fp=None,note=""):
    base=lib.split(":")[1]; pw=lib.startswith("power")
    pre={"R":"R","C":"C","L":"L","FerriteBead":"FB","D_Dual_CommonCathode_AAK":"D","Conn_Coaxial":"J","HEADER_10":"J"}.get(base,"#PWR" if pw and base!="PWR_FLAG" else "#FLG" if pw else "U")
    cnt[pre]=cnt.get(pre,0)+1; ref=ref or f"{pre}{cnt[pre]:02d}" if pw else ref or f"{pre}{cnt[pre]}"
    x,y=r2(x),r2(y); fp=fp or FP.get(base,""); pins={}
    c,s=[(1,0),(0,1),(-1,0),(0,-1)][rot//90]
    for n,(px,py) in PIN[lib].items(): pins[n]=(r2(x+px*c-py*s),r2(y-(px*s+py*c)))
    tr=rot%180
    if base in("R","C","L","FerriteBead"):
        if tr: a,b=(x,y-2.9,""),(x,y+3.4,"")
        else: a,b=(x+2.3,y-1.1,"(justify left)"),(x+2.3,y+1.3,"(justify left)")
    elif base.startswith("D_"): a,b=(x,y-5.3,""),(x,y-3.2,"")
    elif base=="Conn_Coaxial": a,b=((x,y-5.6,""),(x,y-3.4,"")) if rot==0 else ((x-4,y+5,""),(x-4,y+7.2,""))
    elif base=="74LCX574": a,b=(x+3,y-17.5,"(justify left)"),(x+3,y+17.5,"(justify left)")
    elif base=="BGA2851": a,b=(x-12.7,y-10.8,"(justify left)"),(x-12.7,y-8.6,"(justify left)")
    elif base=="HEADER_10": a,b=(x,y-16.5,""),(x,y+16.5,"")
    elif base=="MCP6002": a,b=(x+2,y-9,"(justify left)"),(x+2,y+9.5,"(justify left)")
    else: a,b=(x,y,""),(x,y+(4.2 if base=="GND" else -4),"")
    f=lambda k,v,p,h="":f'(property "{k}" "{v}" (at {r2(p[0])} {r2(p[1])} {tr}) (effects (font (size 1.27 1.27)) {p[2]} {h}))'
    v=val or base
    t=f'(symbol (lib_id "{lib}") (at {x} {y} {rot}) (unit 1) (in_bom {"no" if pw else "yes"}) (on_board yes) (dnp no) (uuid {U()}) '
    t+=f("Reference",ref,a,"hide" if pw else "")+f("Value",v,b,"hide" if base in("PWR_FLAG",) else "")+f("Footprint",fp,(x,y,""),"hide")+f("Datasheet","~",(x,y,""),"hide")
    t+="".join(f'(pin "{n}" (uuid {U()}))' for n in PIN[lib])
    t+=f'(instances (project "{PRJ}" (path "/{ROOT}" (reference "{ref}") (unit 1)))))'
    out.append(t)
    for p in pins.values(): ends.setdefault(p,0); ends[p]+=1
    if not pw: bom.append((ref,v,fp.split(":")[-1],note))
    return pins
segs=[]
def wire(*pts):
    pts=[(r2(a),r2(b)) for a,b in pts]
    for p,q in zip(pts,pts[1:]):
        if p!=q: segs.append((p,q))
def lab(x,y,n,rot=0): out.append(f'(label "{n}" (at {r2(x)} {r2(y)} {rot}) (effects (font (size 1.27 1.27)) (justify {"right" if rot==180 else "left"} bottom)) (uuid {U()}))')
def text(x,y,s,sz=1.6): out.append(f'(text "{s}" (at {r2(x)} {r2(y)} 0) (effects (font (size {sz} {sz})) (justify left bottom)) (uuid {U()}))')
def gnd(p): part("power:GND",*p)
def R(x,y,v,rot=0,**k): return part("Device:R",x,y,rot,v,**k)
def C(x,y,v,rot=0,**k): return part("Device:C",x,y,rot,v,**k)
def L(x,y,v,rot=0,**k): return part("Device:L",x,y,rot,v,**k)
def ser(fn,x,y,v,**k):           # 直列部品: 左端(x,y)→右端x+10.16
    p=fn(x+5.08,y,v,90,**k); wire((x,y),p["1"]); wire(p["2"],(x+10.16,y)); return x+10.16
def sh(fn,x,y,v,**k):            # シャント部品: (x,y)→GND
    p=fn(x,y+5.08,v,0,**k); wire((x,y),p["1"]); gnd(p["2"])
def att(x,y,vc,tag):
    x=ser(C,x,y,"1n"); xp=x+7.62; wire((x,y),(xp,y)); xq=xp+22.86
    d1=part("Device:D_Dual_CommonCathode_AAK",xp,y-5.08,0,"BAR64-05"); d2=part("Device:D_Dual_CommonCathode_AAK",xq,y-5.08,0,"BAR64-05")
    yd=y-5.08; xm=xp+11.43
    wire((xp+7.62,yd),(xm,yd)); wire((xm,yd),(xq-7.62,yd))
    l=L(xm,yd-12.7,"470n"); wire((xm,yd),l["2"]); t=l["1"]
    wire(t,(xm,yd-22.86)); yt=yd-22.86
    p=R(xm-6.35,yt,"390",90); wire((xm,yt),p["2"]); wire(p["1"],(xm-15.24,yt)); lab(xm-15.24,yt,vc,180)
    wire((xm,yt),(xm+10.16,yt)); sh(C,xm+10.16,yt,"10n")
    for xx,sx in((xp-7.62,-1),(xq+7.62,1)):
        pass
    a=(xp-7.62,yd); wire(a,(a[0],yd-5.08)); lab(a[0],yd-5.08,tag,90)
    b=(xq+7.62,yd); wire(b,(b[0],yd-5.08)); lab(b[0],yd-5.08,tag,90)
    sh(R,xp,y,"560"); sh(R,xq,y,"560")
    wire((xp,y),(xp,y)); 
    wire((xq,y),(xq+5.08,y)); return ser(C,xq+5.08,y,"1n")
def bias(x,y,tag):
    part("power:+5V",x,y); p=R(x,y+5.08,"1k"); wire((x,y),p["1"]); wire(p["2"],(x,y+12.7)); yb=y+12.7
    lab(x,yb,tag,180); q=R(x,yb+5.08,"430"); wire((x,yb),q["1"]); gnd(q["2"])
    wire((x,yb),(x+10.16,yb)); sh(C,x+10.16,yb,"10n"); wire((x+10.16,yb),(x+20.32,yb)); sh(C,x+20.32,yb,"10n")
def stage(x,y):
    xa=x+17.78; p=part("ab:BGA2851",xa,y,0,"BGA2851"); wire((x,y),p["6"])
    for n in("4","2","5"): gnd(p[n])
    v=p["1"]; yv=v[1]-10.16; wire(v,(xa,yv)); 
    f=part("Device:FerriteBead",xa,yv-5.08,0,"600R@100M"); wire((xa,yv),f["2"]); r=R(xa,yv-12.7,"10"); wire(r["2"],f["1"]); part("power:+5V",*r["1"])
    wire((xa,yv),(xa+10.16,yv)); sh(C,xa+10.16,yv,"470p"); wire((xa+10.16,yv),(xa+20.32,yv)); sh(C,xa+20.32,yv,"100n")
    wire(p["3"],(xa+20.32,y)); return ser(C,xa+20.32,y,"1n")
def bpf(x,y):
    g=lambda v:f"{v:g}"
    def tank(x,l,c):
        sh(L,x,y,g(l)+"n",note="0805 Q>=50 2%"); wire((x,y),(x+10.16,y)); sh(C,x+10.16,y,g(c)+"p",note="C0G 2%"); return x+10.16
    def trap(x,l,c):
        wire((x,y),(x+7.62,y)); x+=7.62; e=ser(L,x,y,g(l)+"n",note="0805 Q>=50 2%"); yy=y-12.7
        q=C(x+5.08,yy,g(c)+"p",90,note="C0G 2%"); wire((x,y),(x,yy),q["1"]); wire(q["2"],(e,yy),(e,y)); wire((e,y),(e+5.08,y)); return e+5.08
    x=tank(x,P[0],P[1]); x=trap(x,P[2],P[3]); x=tank(x,P[4],P[5]); x=trap(x,P[6],P[7]); x=tank(x,P[8],P[9]); return x
def ufl(x,y,name):    # RF線(x,y)から上へテスト端子
    p=part("Connector:Conn_Coaxial",x+7.62,y-12.7,0,name,fp="Connector_Coaxial:U.FL_Hirose_U.FL-R-SMT-1_Vertical"); wire((x,y),(x,y-12.7),p["1"]); gnd(p["2"])
def smaL(x,y):
    p=part("Connector:Conn_Coaxial",x,y,180,"SMA ANT",fp="Connector_Coaxial:SMA_Amphenol_132289_EdgeMount"); return p
# ---- 1段目: アンテナ → 減衰器1 → アンプ1 → BPF1
Y1=78.74; x0=25.4
p=smaL(x0,Y1); 
wire(p["1"],(38.1,Y1)); part("power:GND",*p["2"],180) if False else None
yy=p["2"]; wire(yy,(yy[0],yy[1]-2.54),(yy[0]+7.62,yy[1]-2.54)); gnd((yy[0]+7.62,yy[1]-2.54))
text(25.4,33.02,"1) pi attenuator #1 (PIN diode, 1.3 to 50 dB)"); x=att(38.1,Y1,"VC1","SBIAS1")
text(x+27,33.02,"2) Amp 1 (23 dB)"); x=stage(x,Y1)
text(x+15,53.34,"3) Band-pass filter 1 (118-137 MHz)"); x=bpf(x+5.08,Y1) if not wire((x,Y1),(x+5.08,Y1)) else 0
xe=x; wire((x,Y1),(x+15.24,Y1)); lab(x+15.24,Y1,"RF_A",0); print("row1 end",x+15.24)
ufl(x+5.08,Y1,"TEST1")
# ---- 2段目
Y2=157.48; x=20.32; lab(x,Y2,"RF_A",180); wire((x,Y2),(x+2.54,Y2)); x=ser(R,x+2.54,Y2,"0 (cut)",note="段の切り離し用"); wire((x,Y2),(x+5.08,Y2)); x+=5.08
text(22.86,114.3,"4) pi attenuator #2"); x=att(x,Y2,"VC2","SBIAS2")
text(x+27,111.76,"5) Amp 2"); x=stage(x,Y2)
text(x+2,144.78,"6) 3 dB pad"); wire((x,Y2),(x+2.54,Y2)); x+=2.54; sh(R,x,Y2,"300"); wire((x,Y2),(x+7.62,Y2)); e=ser(R,x+7.62,Y2,"18"); 
wire((e,Y2),(e+2.54,Y2)); e+=2.54; sh(R,e,Y2,"300"); wire((e,Y2),(e+7.62,Y2)); x=ser(C,e+7.62,Y2,"1n")
text(x+27,111.76,"7) Amp 3"); x=stage(x,Y2); wire((x,Y2),(x+20.32,Y2)); ufl(x+5.08,Y2,"TEST2"); lab(x+20.32,Y2,"RF_B",0); print("row2 end",x+20.32)
# ---- 3段目
Y3=218.44; x=20.32; lab(x,Y3,"RF_B",180); wire((x,Y3),(x+2.54,Y3)); x=ser(R,x+2.54,Y3,"0 (cut)",note="段の切り離し用"); wire((x,Y3),(x+5.08,Y3)); x+=5.08
text(38.1,195.58,"8) Band-pass filter 2"); x=bpf(x,Y3); wire((x,Y3),(x+10.16,Y3)); x+=10.16; sh(R,x,Y3,"51"); wire((x,Y3),(x+7.62,Y3)); x=ser(C,x+7.62,Y3,"1n",note="ディザの積分も兼ねる")
wire((x,Y3),(x+5.08,Y3)); x+=5.08; r=R(x,Y3+5.08,"2k7"); wire((x,Y3),r["1"]); wire(r["2"],(x,Y3+12.7)); lab(x,Y3+12.7,"DITHER",270 if False else 0)
text(x+27,193.04,"9) 1-bit sampler"); xu=x+27.94; yu=Y3+12.7
u=part("ab:74LCX574",xu,yu,0,"74LCX574"); wire((x,Y3),u["2"])
part("power:+3V3",*u["20"]); gnd(u["10"])
xb=u["3"][0]-5.08
for n in "3456789": wire(u[n],(xb,u[n][1]))
wire((xb,u["3"][1]),(xb,u["9"][1])); wire(u["1"],(xb,u["1"][1])); wire((xb,u["9"][1]),(xb,u["1"][1])); wire((xb,u["1"][1]),(xb,u["1"][1]+5.08)); gnd((xb,u["1"][1]+5.08))
wire(u["11"],(xb-7.62,u["11"][1])); lab(xb-7.62,u["11"][1],"CLK",180)
e=ser(R,u["19"][0],u["19"][1],"33"); wire((e,u["19"][1]),(e+5.08,u["19"][1])); lab(e+5.08,u["19"][1],"DATA",0)
for n in("18","17","16","15","14","13","12"): out.append(f'(no_connect (at {u[n][0]} {u[n][1]}) (uuid {U()}))')
xc=xu+20.32; part("power:+3V3",xc,yu+5.08); wire((xc,yu+5.08),(xc,yu+7.62)); sh(C,xc,yu+7.62,"100n")
# ヘッダ
xh=xu+68.58; yh=218.44+1.27; h=part("ab:HEADER_10",xh,yh,0,"to XIAO RP2350"); text(xh-20,195.58,"10) MCU header")
for n,l in(("5","CLK"),("7","DATA"),("8","DITHER"),("9","PWM1"),("10","PWM2")): wire(h[n],(h[n][0]-7.62,h[n][1])); lab(h[n][0]-7.62,h[n][1],l,180)
xg=h["2"][0]-17.78
for n in("2","4","6"): wire(h[n],(xg,h[n][1]))
wire((xg,h["2"][1]),(xg,h["6"][1])); wire((xg,h["6"][1]),(xg,h["6"][1]+7.62)); gnd((xg,h["6"][1]+7.62))
wire(h["1"],(xg-5.08,h["1"][1])); part("power:+5V",xg-5.08,h["1"][1]); wire(h["3"],(xg-12.7,h["3"][1])); part("power:+3V3",xg-12.7,h["3"][1])
# 下段: 制御電圧・バイアス・電源
Y4=256.54
text(25.4,Y4-7.62,"11) AGC drive (PWM 0-3.3 V to 0-5 V)")
xo=96.52; yo=Y4+10.16; o=part("ab:MCP6002",xo,yo,0,"MCP6002"); part("power:+5V",*o["8"]); gnd(o["4"])
for pin,pw,xs in(("3","PWM1",25.4),("5","PWM2",25.4)):
    yy=o[pin][1]; xk=xs+(0 if pin=="3" else 25.4); lab(xk,yy,pw,180); e=ser(R,xk,yy,"10k"); wire((e,yy),o[pin]); sh(C,e+ (2.54 if pin=="3" else 2.54),yy,"10n")
for a,b,nm,dy in(("1","2","VC1",0),("7","6","VC2",0)):
    pass
for on,inn,nm,fb in(("1","2","VC1","FB1"),("7","6","VC2","FB2")):
    y0=o[on][1]; wire(o[on],(o[on][0]+25.4,y0)); lab(o[on][0]+25.4,y0,nm,0)
    wire(o[inn],(o[inn][0]-2.54,o[inn][1])); lab(o[inn][0]-2.54,o[inn][1],fb,180)
def fbnet(x,vc,fb):
    lab(x,Y4,vc,0); a=R(x,Y4+5.08,"10k"); wire((x,Y4),a["1"]); wire(a["2"],(x,Y4+12.7)); lab(x,Y4+12.7,fb,0); b=R(x,Y4+17.78,"20k"); wire((x,Y4+12.7),b["1"]); gnd(b["2"])
fbnet(147.32,"VC1","FB1"); fbnet(160.02,"VC2","FB2")
text(200.66,Y4-7.62,"12) Diode bias (1.5 V)"); bias(208.28,Y4,"SBIAS1"); bias(248.92,Y4,"SBIAS2")
YS=60.96
text(320.04,YS-7.62,"13) Supply"); part("power:+5V",327.66,YS); wire((327.66,YS),(327.66,YS+2.54)); sh(C,327.66,YS+2.54,"10u",fp="Capacitor_SMD:C_0805_2012Metric"); wire((327.66,YS+2.54),(342.90,YS+2.54)); sh(C,342.90,YS+2.54,"100n")
f=part("power:PWR_FLAG",350.52,YS+2.54); wire((342.90,YS+2.54),(350.52,YS+2.54))
part("power:+3V3",363.22,YS+2.54); wire((363.22,YS+2.54),(370.84,YS+2.54)); part("power:PWR_FLAG",370.84,YS+2.54); f=part("power:PWR_FLAG",381.00,YS+2.54); wire((381.00,YS+2.54),(381.00,YS+5.08)); gnd((381.00,YS+5.08))
# ---- 配線の分割(T字を端点で接続)と接続点
pts=set(ends)|{p for s in segs for p in s}
fin=set()
for a,b in segs:
    on=[p for p in pts if min(a[0],b[0])-1e-6<=p[0]<=max(a[0],b[0])+1e-6 and min(a[1],b[1])-1e-6<=p[1]<=max(a[1],b[1])+1e-6 and (abs(a[0]-b[0])<1e-6 and abs(p[0]-a[0])<1e-6 or abs(a[1]-b[1])<1e-6 and abs(p[1]-a[1])<1e-6)]
    on.sort(); fin|={(p,q) for p,q in zip(on,on[1:])}
deg=dict(ends)
for p,q in fin:
    out.append(f'(wire (pts (xy {p[0]} {p[1]}) (xy {q[0]} {q[1]})) (stroke (width 0) (type default)) (uuid {U()}))'); deg[p]=deg.get(p,0)+1; deg[q]=deg.get(q,0)+1
for p,d in deg.items():
    if d>=3: out.append(f'(junction (at {p[0]} {p[1]}) (diameter 0) (color 0 0 0 0) (uuid {U()}))')
doc=f'(kicad_sch (version 20230121) (generator eeschema) (uuid {ROOT}) (paper "A3") (title_block (title "1-bit undersampling airband receiver - RF evaluation board") (date "2026-12-22") (rev "0.1")) (lib_symbols {" ".join(LIB.values())}) '+"\n".join(out)+f' (sheet_instances (path "/" (page "1"))))'
open(f"{PRJ}.kicad_sch","w").write(doc)
json.dump({"meta":{"filename":f"{PRJ}.kicad_pro","version":1},"sheets":[[ROOT,""]]},open(f"{PRJ}.kicad_pro","w"))
g={}
for r,v,f,n in bom: g.setdefault((v,f,n),[]).append(r)
with open("bom_auto.csv","w",encoding="utf-8-sig",newline="") as fh:
    w=csv.writer(fh); w.writerow(["数量","値/型番","フットプリント","部品番号","備考"]); [w.writerow([len(r),v,f," ".join(r),n]) for (v,f,n),r in g.items()]
