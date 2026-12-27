* Half-wave rectifier with a resistive load
Vdrive in 0 SIN(0 5 1k)
D1 in out rect
.model rect D(IS=1e-14 N=1 RS=2)
Rload out 0 1k
.tran 2u 1m
.probe tran v(*) i(D1) p(Rload) p(Vdrive)
.meas tran peak FIND v(out) AT=250u
.meas tran reverse_v FIND v(out) AT=750u
.end
