* 4-port differential Touchstone channel with differential probe (Apache-2.0)
.MODEL diff_s4p S TSTONEFILE="diff_channel.s4p"
Vp sp 0 PULSE(0 1.0 0.2n 50p 50p 2n 5n)
Vn sn 0 PULSE(1.0 0 0.2n 50p 50p 2n 5n)
Rsp sp tx_p 50
Rsn sn tx_n 50
Sdiff tx_p tx_n rx_p rx_n 0 MNAME=diff_s4p
Rlp rx_p 0 50
Rln rx_n 0 50
.TRAN 5p 2.0n
.PROBE TRAN V(rx_p) V(rx_n) V(rx_p,rx_n)
.END
