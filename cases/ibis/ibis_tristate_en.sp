* IBIS 3-state buffer enable/disable test (Apache-2.0)
B_ts pu pd pad din en
+ file="synthetic_si.ibs" model="SYN_3STATE_50" typ=typ
V_din din 0 DC 1.0
V_en en 0 PULSE(1.0 0.0 0.5n 10p 10p 1.5n 4n)
V_mid vmid 0 DC 0.5
R_bias pad vmid 200
.TRAN 5p 1.5n
.PROBE TRAN V(pad) V(en)
.END
