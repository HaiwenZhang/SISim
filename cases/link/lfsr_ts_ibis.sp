* Link combo 3: LFSR + Touchstone .s2p + IBIS Tx/Rx (Apache-2.0)
.MODEL trace_s2p S TSTONEFILE="../touchstone/rlc_pi_50ohm.s2p"
B_tx pu pd tx_pad tx_in en dig_tx
+ file="../ibis/synthetic_si.ibs" model="SYN_IO_50" typ=typ
V_en en 0 DC 1.0
V_in tx_in 0 LFSR (0 1.0 0.5n 30p 30p 2G 33 [7,6] rout=0)
S_ch tx_pad rx_pad 0 MNAME=trace_s2p
B_rx pc gc rx_pad rx_dig
+ file="../ibis/synthetic_si.ibs" model="SYN_RX_ODT50" typ=typ
.TRAN 5p 6n
.PROBE TRAN V(tx_pad) V(rx_pad)
.END
