* Synthesized broadband SPICE subcircuit from Touchstone rlc_pi_50ohm.s2p (Apache-2.0)
.INC "synthesized_pi_subckt.sp"
V1 src 0 PULSE(0 1.0 0.2n 50p 50p 2n 5n)
Rs src p1 50
X1 p1 p2 pi_macro
Rl p2 0 50
.TRAN 5p 2.5n
.PROBE TRAN V(p1) V(p2)
.END
