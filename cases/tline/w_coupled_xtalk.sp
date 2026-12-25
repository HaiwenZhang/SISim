* 2-line coupled W-element RLGC model: propagation + NEXT/FEXT crosstalk (Apache-2.0)
.MODEL coupled2 W MODELTYPE=RLGC N=2
+ L0 = 320n 80n 320n
+ C0 = 120p -25p 120p
+ R0 = 5 0 5
+ G0 = 0 0 0

Vagg agg_src 0 PULSE(0 1.0 0.2n 50p 50p 2n 5n)
Rs_agg agg_src agg_tx 50
Rs_vic 0 vic_tx 50
W1 agg_tx vic_tx 0 agg_rx vic_rx 0 RLGCMODEL=coupled2 N=2 L=0.05
Rl_agg agg_rx 0 50
Rl_vic vic_rx 0 50
.TRAN 5p 2.0n
.PROBE TRAN V(agg_tx) V(agg_rx) V(vic_tx) V(vic_rx)
.END
