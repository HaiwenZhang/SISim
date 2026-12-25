* Non-reciprocal 2-port Touchstone: verifies S21=0.8 vs S12=0.2 order preserved (Apache-2.0)
.MODEL nr_mod S TSTONEFILE="non_reciprocal.s2p"
* Forward drive: Port 1 driven (Thevenin 1V behind 50 Ohm -> matched a1=0.5/sqrt(50), V2_dc = 0.5*S21 = 0.4V)
Vf src_f 0 PULSE(0 1.0 0.1n 50p 50p 2n 5n)
Rs_f src_f f1 50
Sf f1 f2 0 MNAME=nr_mod
Rl_f f2 0 50
* Reverse drive: Port 2 driven (V1_dc = 0.5*S12 = 0.1V)
Vr src_r 0 PULSE(0 1.0 0.1n 50p 50p 2n 5n)
Rs_r src_r r2 50
Sr r1 r2 0 MNAME=nr_mod
Rl_r r1 0 50
.TRAN 5p 1.5n
.PROBE TRAN V(f2) V(r1)
.END
