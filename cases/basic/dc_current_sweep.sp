* Current sweep
.param delta=0.4m
Iin 0 out 1m
Rout out 0 1k
.dc Iin START=1m STOP=-1m STEP='-delta'
.print dc v(out) i(iin) i(rout)
.meas dc mid FIND v(out) AT=0.5m
.meas dc res DERIV v(out) AT=0
.meas dc low MIN v(out)
.meas dc neg WHEN v(out)=-0.5 FALL=1
.end
