* PRBS7 B-group fine step (2.5ps) for step-halving convergence check (Apache-2.0)
Vstim src 0 LFSR (0 1 1n 100p 100p 1G 127 [7,6])
Rs src tx 50
T1 tx 0 rx 0 Z0=50 TD=250p
Rterm rx 0 50
Cload rx 0 20p
.OPTION POST=2
.TRAN 2.5p 140n
.PROBE TRAN V(src) V(tx) V(rx)
.END
