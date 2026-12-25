* Differential IBIS + 4-port Touchstone link with V(rx_p) V(rx_n) V(rx_p,rx_n) identity check (Apache-2.0)
.MODEL diff_ch S TSTONEFILE="../touchstone/diff_channel.s4p"

B_txp pu1 pd1 tx_p in_p
+ file="../ibis/synthetic_si.ibs" model="SYN_OUT_50" typ=typ
B_txn pu2 pd2 tx_n in_n
+ file="../ibis/synthetic_si.ibs" model="SYN_OUT_50" typ=typ

V_inp in_p 0 LFSR (0 1.0 0.5n 25p 25p 2G 127 [7,6] rout=0)
V_inn in_n 0 LFSR (1.0 0 0.5n 25p 25p 2G 127 [7,6] rout=0)

S_diff tx_p tx_n rx_p rx_n 0 MNAME=diff_ch

B_rxp pc1 gc1 rx_p dig_p
+ file="../ibis/synthetic_si.ibs" model="SYN_RX_ODT50" typ=typ
B_rxn pc2 gc2 rx_n dig_n
+ file="../ibis/synthetic_si.ibs" model="SYN_RX_ODT50" typ=typ

.TRAN 5p 6n
.PROBE TRAN V(rx_p) V(rx_n) V(rx_p,rx_n) v_diff=par('v(rx_p) - v(rx_n)')
.END
