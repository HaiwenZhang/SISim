* Current-controlled switch with a 0.37 mA threshold
Vdrive in 0 PWL(0 0 1u 1)
Rin in sense 1k
Vs sense 0 0
Vdd rail 0 1
Wload rail out Vs swmod
.model swmod CSW (IT=0.37m RON=1 ROFF=1g)
Rload out 0 1k
.tran 100n 1u
.probe v(out) i(vs)
.end
