* Divider and low-pass filter
.param rval=1k
V1 in 0 DC 1 AC 1
R1 in out 'rval'
R2 out 0 1k
C1 out 0 1n
.op
.tf v(out) V1
.dc rval 1k 3k 1k
.ac dec 10 1k 1meg sweep rval lin 2 1k 2k
.tran 1n 50n 5n 1u start=10n sweep data=loads
.data loads rval
1k
2k
.enddata
.probe v(in) v(out) i(R1)
.meas dc v2 find v(out) at=2k
.meas ac mag find v(out) at=1k
.end
