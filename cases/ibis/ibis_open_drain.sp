* IBIS Open_drain buffer with external pullup resistor (Apache-2.0)
B_od pu pd pad din
+ file="synthetic_si.ibs" model="SYN_OD_50" typ=typ
V_din din 0 PULSE(0.0 1.0 0.5n 10p 10p 1.5n 4n)
V_dd vdd 0 DC 1.0
R_pu vdd pad 50
.TRAN 5p 1.5n
.PROBE TRAN V(pad)
.END
