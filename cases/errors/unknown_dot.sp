* Error test: unknown dot command (Apache-2.0)
.BOGUSCMD foo=1
V1 n1 0 DC 1
R1 n1 0 50
.OP
.PROBE V(n1)
.END
