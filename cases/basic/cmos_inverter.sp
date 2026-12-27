* Static transfer characteristic of a CMOS inverter
Vdd rail 0 3.3
Vin in 0 0
Mn out in 0 0 nch W=10u L=1u
Mp out in rail rail pch W=20u L=1u
.model nch NMOS (LEVEL=1 VTO=0.6 KP=100u LAMBDA=0.02)
.model pch PMOS (LEVEL=1 VTO=-0.6 KP=50u LAMBDA=0.02)
.dc Vin 0 3.3 0.05
.probe dc v(in) v(out) i(M*) p(Vdd)
.meas dc midpoint FIND v(out) AT=1.65
.meas dc high_v FIND v(out) AT=0.5
.meas dc low_v FIND v(out) AT=2.8
.end
