// 180MS/s 1bit入力 → 1局分の周波数変換 + 3次積分(間引き128)。くし形(差分)はマイコン側
// clk90: 90MHz(両エッジで180MS/s), clk: 22.5MHz(clk90と同じPLL)
module front(input clk90, input clk, input rf, output reg [7:0] d);
  reg p=0,n0=0,n1=0; reg [7:0] s=0; initial d=0;
  always @(posedge clk90) begin p<=rf; n1<=n0; s<={p,n1,s[7:2]}; end
  always @(negedge clk90) n0<=rf;
  always @(posedge clk) d<=s;
endmodule
module ddc(input clk, input [7:0] d, input sck, input sdi, input we, input winc,
           output [3:0] q, output reg stb);
  reg [68:0] sh; always @(posedge sck) sh<={sh[67:0],sdi};
  reg [63:0] rom[0:31]; reg [23:0] inc=0; integer ii; initial for(ii=0;ii<32;ii=ii+1) rom[ii]=0;
  always @(posedge clk) begin if(we) rom[sh[68:64]]<=sh[63:0]; if(winc) inc<=sh[23:0]; end
  reg [23:0] ph=0; reg [63:0] c=0; reg [7:0] b=0;
  always @(posedge clk) begin ph<=ph+inc; c<=rom[ph[23:19]]; b<=d; end
  function signed [3:0] m(input [3:0] k,input s); m = s? k : ~k+4'd1; endfunction   // k=-7..7
  function signed [6:0] sum(input [31:0] k,input [7:0] s);
    reg signed [4:0] a0,a1,a2,a3; reg signed [5:0] e0,e1; begin
    a0=m(k[3:0],s[0])+m(k[7:4],s[1]);     a1=m(k[11:8],s[2])+m(k[15:12],s[3]);
    a2=m(k[19:16],s[4])+m(k[23:20],s[5]); a3=m(k[27:24],s[6])+m(k[31:28],s[7]);
    e0=a0+a1; e1=a2+a3; sum=e0+e1; end endfunction
  reg signed [6:0] xi=0,xq=0; reg signed [27:0] i1=0,i2=0,i3=0,q1=0,q2=0,q3=0;
  always @(posedge clk) begin xi<=sum(c[31:0],b); xq<=sum(c[63:32],b);
    i1<=i1+xi; i2<=i2+i1; i3<=i3+i2; q1<=q1+xq; q2<=q2+q1; q3<=q3+q2; end
  reg [6:0] n=0; reg [55:0] o; assign q=o[55:52];
  always @(posedge clk) begin n<=n+1; stb<=(n==0); if(n==0) o<={i3,q3}; else o<=o<<4; end
endmodule
module top(input clk90,input clk,input rf,input sck,input sdi,input we,input winc,output [3:0] q,output stb);
  wire [7:0] d; front f(clk90,clk,rf,d); ddc u(clk,d,sck,sdi,we,winc,q,stb); endmodule
