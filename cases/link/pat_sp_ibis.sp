* Link combo 5: PAT + .sp subcircuit + IBIS Tx/Rx (Apache-2.0)
.INC "conn_subckt.sp"
.PAT P_DATA=B01011001
B_tx pu pd tx_pad tx_in
+ file="../ibis/synthetic_si.ibs" model="SYN_OUT_50" typ=typ
V_in tx_in 0 PAT (1.0 0.0 0.5n 30p 30p 0.5n P_DATA R=-1)
X_conn tx_pad rx_pad conn_pi
B_rx pc gc rx_pad rx_dig
+ file="../ibis/synthetic_si.ibs" model="SYN_RX_ODT50" typ=typ
.TRAN 5p 6n
.PROBE TRAN V(tx_pad) V(rx_pad)
.END
