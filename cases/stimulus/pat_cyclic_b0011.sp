* PAT cyclic repeat B0011: verifies 4th->5th bit falling edge at t=5ns (Apache-2.0)
.PAT P_CYC=B0011
V1 src 0 PAT (1.0 0.0 1n 100p 100p 1n P_CYC R=-1)
R1 src 0 50
.TRAN 5p 7n
.PROBE TRAN V(src)
.END
