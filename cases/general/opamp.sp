* Non-inverting amplifier with a closed-loop gain near two
.include 'opamp.inc'
V1 in 0 DC 1 AC 1
X1 in fb out opamp
Rf out fb 10k
Rg fb 0 10k
.op
.ac dec 10 1 10meg
.probe v(out)
.end
