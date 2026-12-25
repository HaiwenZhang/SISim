* TDR open & short reflection test on ideal T-lines (Apache-2.0)
V1 src 0 PULSE(0 1.0 0.2n 20p 20p 4n 10n)
* Open-ended line (Gamma_L = +1 -> V_tx steps 0.5V then 1.0V at t = 0.2n + 2*0.5n = 1.2n)
Rs_open src tx_open 50
T_open tx_open 0 rx_open 0 Z0=50 TD=0.5n
R_huge rx_open 0 100MEG
* Short-ended line (Gamma_L = -1 -> V_tx steps 0.5V then 0.0V at t = 1.2n)
Rs_short src tx_short 50
T_short tx_short 0 rx_short 0 Z0=50 TD=0.5n
R_short rx_short 0 1m
.TRAN 5p 2.5n
.PROBE TRAN V(tx_open) V(rx_open) V(tx_short)
.END
