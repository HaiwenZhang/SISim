* Nonlinear transfer and harmonic analysis
.param mode=1
.option reltol=1e-7 vntol=1e-10
Vin a 0 sin(0 1 1k)
.if (mode>0)
Eamp b 0 VALUE='limit(v(a)*2,-1,1)'
.else
Eamp b 0 a 0 1
.endif
Bmix mix 0 V='v(a)+0.1*sin(4*pi*1000*time)'
R1 mix 0 1k
Epoly sq 0 POLY(1) a 0 0 0 1
Etab clip 0 TABLE {V(a)} = (-1,-0.5) (0,0) (1,0.5)
G1 0 out VALUE='v(a)*1m'
R2 out 0 1k
.tran 1u 2m
.probe tran v(*) watts=par('v(mix)*i(r1)')
.four 1k v(mix) v(b)
.end
