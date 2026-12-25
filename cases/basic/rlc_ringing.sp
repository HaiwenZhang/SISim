* Series RLC underdamped ringing vs exact analytic formula (Apache-2.0)
V1 in 0 PULSE(0 1.0 0.5n 10p 10p 5n 10n)
R1 in n1 20
L1 n1 out 20n
C1 out 0 5p
.TRAN 5p 5n
.PROBE TRAN V(in) V(out)
.END
