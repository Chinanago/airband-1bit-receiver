`timescale 1ps/1ps
module tb; reg clk90=0,clk=0,rf=0,sck=0,sdi=0,we=0,winc=0; wire [3:0] q; wire stb; reg mem[0:3686399]; reg [68:0] cfg[0:32];
 top t(clk90,clk,rf,sck,sdi,we,winc,q,stb); integer i,j,k,f,c; reg [55:0] w; reg on=0;
 initial begin $readmemb("rf.txt",mem); $readmemh("cfg.txt",cfg); f=$fopen("out.txt","w");
  for(i=0;i<33;i=i+1) begin for(j=68;j>=0;j=j-1) begin sdi=cfg[i][j]; #10 sck=1; #10 sck=0; end
    if(i==32) winc=1; else we=1; #10 clk=1; #10 clk=0; we=0; winc=0; end
  #5000; for(k=0;k<3686400;k=k+1) begin   // 1サンプル 5556ps
    if(k%8==4) clk=1; if(k%8==0) clk=0;
    rf=mem[k]; #2778 clk90=~k[0]; #2778; end
  $fclose(f); $finish; end
 // 出力: stbから14クロックで56bit
 reg [4:0] n=31; always @(negedge clk) begin if(stb) begin n=0; w={52'd0,q}; end else if(n<13) begin n=n+1; w={w[51:0],q}; if(n==13) $fwrite(f,"%h\n",w); end end
endmodule
