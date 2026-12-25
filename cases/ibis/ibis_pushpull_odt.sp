* IBIS push-pull Output driver + Input receiver with [Add Submodel] 50-ohm ODT (Apache-2.0)
B_tx pu pd tx_pad tx_in
+ file="synthetic_si.ibs" model="SYN_OUT_50" typ=typ
V_in tx_in 0 PULSE(0 1.0 0.5n 20p 20p 1.5n 4n)
T_ch tx_pad 0 rx_pad 0 Z0=50 TD=200p
B_rx pc gc rx_pad rx_dig
+ file="synthetic_si.ibs" model="SYN_RX_ODT50" typ=typ
.TRAN 5p 2.5n
.PROBE TRAN V(tx_pad) V(rx_pad) V(rx_dig)
.END
