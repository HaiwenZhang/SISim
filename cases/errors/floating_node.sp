* Error test: floating DC node between two capacitors -> singular matrix (Apache-2.0)
V1 a 0 DC 1.0
C1 a b 1p
C2 b 0 1p
.OP
.PROBE V(a) V(b)
.END
