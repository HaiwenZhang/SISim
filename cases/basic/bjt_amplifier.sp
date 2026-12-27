* Common-emitter amplifier with a fixed base bias
Vcc supply 0 5
Vbase base 0 DC 0.65 AC 1
Rc supply out 4.7k
Q1 out base 0 gain
.model gain NPN(IS=1e-15 BF=100 BR=1 VAF=100)
.ac lin 3 100 1k
.print ac vr(out) ir(Q1)
.meas ac gain_v FIND vr(out) AT=1k
.end
