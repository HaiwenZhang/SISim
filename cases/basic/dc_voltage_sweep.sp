* DC transfer of a 1:2 voltage divider
Vsrc in 0 DC 0
Rtop in out 1k
Rbot out 0 1k
.dc Vsrc -1 1 0.1
.print dc v(in) v(out) i(Vsrc) i(Rtop) i(Rbot)
.meas dc neg WHEN v(out)=-0.25 RISE=1
.meas dc mid FIND i(Rtop) AT=0.75
.meas dc gain DERIV v(out) AT=0
.end
