* Error test: missing .INC file (Apache-2.0)
.INC "does_not_exist_12345.sp"
V1 n1 0 DC 1
R1 n1 0 50
.OP
.PROBE V(n1)
.END
