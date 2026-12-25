* Reference RLC pi-network matching rlc_pi_50ohm.s2p (Apache-2.0)
V1 src 0 PULSE(0 1.0 0.2n 50p 50p 2n 5n)
Rs src p1 50
C1 p1 0 1p
Rser p1 mid 10
Lser mid p2 2n
C2 p2 0 1p
Rl p2 0 50
.TRAN 5p 2.5n
.PROBE TRAN V(p1) V(p2)
.END
