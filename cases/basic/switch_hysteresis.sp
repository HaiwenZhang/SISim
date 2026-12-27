* A 2 V threshold with 0.5 V hysteresis on each side
Vsupply rail 0 5
Vctrl control 0 PWL(0 0 4u 4 8u 0)
S1 rail out control 0 contact OFF
.model contact SW(RON=1 ROFF=1e9 VT=2 VH=0.5)
Rload out 0 1k
.tran 10n 8u
.probe tran v(control) v(out) i(S1)
.meas tran up FIND v(out) AT=2u
.meas tran down FIND v(out) AT=6u
.end
