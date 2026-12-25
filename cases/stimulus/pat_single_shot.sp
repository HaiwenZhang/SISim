* PAT single-shot R=0: holds final bit high without wrapping (Apache-2.0)
.PAT P_ONE=B0011
V1 src 0 PAT (1.0 0.0 1n 100p 100p 1n P_ONE R=0)
R1 src 0 50
.TRAN 5p 7n
.PROBE TRAN V(src)
.END
