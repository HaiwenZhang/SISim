* Error test: out-of-range PAT RB (Apache-2.0)
.PAT P1=B0101
V1 n1 0 PAT (1 0 0 10p 10p 1n P1 R=-1 RB=9)
R1 n1 0 50
.TRAN 5p 5n
.PROBE TRAN V(n1)
.END
