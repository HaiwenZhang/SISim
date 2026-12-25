PAT RC-loaded channel (Group B)
Vstim src 0 PAT (1 0 1n 100p 100p 1n B0010111100001010 R=-1)
Rs src tx 50
T1 tx 0 rx 0 Z0=50 TD=250p
Rterm rx 0 50
Cload rx 0 20p
.OPTION POST=2
.TRAN 5p 20n
.PROBE TRAN V(src) V(tx) V(rx)
.END
