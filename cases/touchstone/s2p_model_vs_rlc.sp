* Touchstone 2-port via .MODEL ... S + MNAME= vs RLC pi-network (Apache-2.0)
.MODEL pi_s2p S TSTONEFILE="rlc_pi_50ohm.s2p"
V1 src 0 PULSE(0 1.0 0.2n 50p 50p 2n 5n)
Rs src p1 50
S1 p1 p2 0 MNAME=pi_s2p
Rl p2 0 50
.TRAN 5p 2.5n
.PROBE TRAN V(p1) V(p2)
.END
