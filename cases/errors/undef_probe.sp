* Error test: undefined probe node (Apache-2.0)
V1 n1 0 DC 1
R1 n1 0 50
.OP
.PROBE V(no_such_node)
.END
