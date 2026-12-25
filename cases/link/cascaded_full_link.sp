* Full cascaded SI link: IBIS Tx -> RLC pkg -> Touchstone trace -> .sp connector -> IBIS Rx (Apache-2.0)
.INC "conn_subckt.sp"
.MODEL pcb_s2p S TSTONEFILE="../touchstone/rlc_pi_50ohm.s2p"

B_tx pu pd tx_die tx_in en dig_tx
+ file="../ibis/synthetic_si.ibs" model="SYN_IO_50" typ=typ
V_en en 0 DC 1.0
V_in tx_in 0 LFSR (0 1.0 0.5n 30p 30p 2G 75 [7,6] rout=0)

* RLC Tx package
R_pkg tx_die pkg_m 0.5
L_pkg pkg_m pkg_out 0.6n
C_pkg pkg_out 0 0.3p

* Touchstone PCB trace
S_pcb pkg_out pcb_out 0 MNAME=pcb_s2p

* .sp connector subcircuit
X_conn pcb_out rx_pad conn_pi

* IBIS Rx with ODT submodel
B_rx pc gc rx_pad rx_dig
+ file="../ibis/synthetic_si.ibs" model="SYN_RX_ODT50" typ=typ

.TRAN 5p 8n
.PROBE TRAN V(tx_die) V(pkg_out) V(pcb_out) V(rx_pad)
.END
