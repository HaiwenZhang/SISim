* Reusable clean Apache-2.0 connector subcircuit for joint link tests
.SUBCKT conn_pi p1 p2
C1 p1 0 0.3p
R1 p1 mid 2.0
L1 mid p2 0.8n
C2 p2 0 0.3p
.ENDS conn_pi
