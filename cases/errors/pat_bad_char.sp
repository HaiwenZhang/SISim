* Error test: illegal character in PAT bit string (Apache-2.0)
.PAT P1=B01X0
V1 n1 0 PAT (1 0 0 10p 10p 1n P1 R=-1)
R1 n1 0 50
.TRAN 5p 5n
.PROBE TRAN V(n1)
.END
