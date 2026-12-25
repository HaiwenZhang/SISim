* Hierarchical subcircuit with parameter override & internal node probe (Apache-2.0)
.PARAM r_top=50

.SUBCKT pi_link p1 p2 rval=100 cval=2p
R_a p1 mid rval
C_m mid 0 cval
R_b mid p2 rval
.ENDS pi_link

V1 in 0 PULSE(0 1.0 0.2n 20p 20p 2n 4n)
Xlink in out pi_link rval=r_top cval=4p
Rload out 0 100
.TRAN 5p 2n
.PROBE TRAN V(in) V(xlink.mid) V(out)
.END
