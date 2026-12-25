* PAT High-Z ('Z') state: driver enters open-circuit so RC decays toward 0.5V bias (Apache-2.0)
.PAT P_HZ=B1Z0
V1 drv 0 PAT (1.0 0.0 0n 50p 50p 2n P_HZ R=0)
Vbias vmid 0 DC 0.5
Rpull drv vmid 500
Cpad drv 0 1p
.TRAN 5p 6n
.PROBE TRAN V(drv)
.END
