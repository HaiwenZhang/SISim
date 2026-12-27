* Rising crossings at 0.5, 4.5, 9.5, 13.5 ns give periods of 4, 5, 4 ns
.param level=0.5
Vclk clk 0 PWL(0 0 1n 1 2n 0 4n 0 5n 1 6n 0 9n 0 10n 1 11n 0 13n 0 14n 1 15n 0)
Rload clk 0 1k
Vref ref 0 0.5
Rref ref 0 1k
.tran 10p 15n
.meas tran period_pp PPJITTER v(clk) VAL='level' EDGE=rise
.meas tran tie_pp PPJITTER v(clk) VAL=0.5 EDGE=rise TYPE=edge
.meas tran ref_pp PPJITTER v(clk) VAL=0.5 EDGE=rise TYPE=edge REF_FREQ=220meg
.meas tran both_pp PPJITTER v(clk) VAL=0.5 EDGE=cross TYPE=edge REF_FREQ=230meg
.meas tran fall_pp PPJITTER v(clk) VAL=0.5 EDGE=fall FROM=2n TO=12n
.meas tran slew DERIV v(clk) WHEN v(clk)=v(ref) RISE=2
.meas tran down DERIVATIVE ('v(clk)') AT=1.5n
.meas tran latest WHEN v(clk)=0.5 FROM=2n TO=11n RISE=1 REVERSE
.meas tran second_rev WHEN v(clk)=0.5 RISE=2 REVERSE
.meas tran span PARAM='latest - period_pp'
.end
