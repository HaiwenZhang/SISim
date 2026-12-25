* RL inductor voltage step response vs analytic closed form (Apache-2.0)
V1 in 0 PULSE(0 1.0 0.5n 10p 10p 4n 10n)
R1 in out 50
L1 out 0 25n
.TRAN 5p 4n
.PROBE TRAN V(in) V(out)
.END
