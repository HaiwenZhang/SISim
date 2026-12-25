* HSPICE G... FOSTER macromodel factor-of-2 real-pole verification (Apache-2.0)
* Equivalent admittance Y(s) = 1 / (50 + s*5n) = 200e6 / (s + 1e10)
* Under HSPICE FOSTER 2*Re(r/(s-p)), r_re = 100e6, p_re = -1e10 gives Y_dc = 2*(100e6/1e10) = 0.02 S (50 Ohm)!
V1 in 0 PULSE(0 1.0 0.2n 20p 20p 2n 5n)
* Reference RL branch
R_ref in n_ref 50
R_ser_ref n_ref m_ref 50
L_ref m_ref 0 5n
* Foster VCCS branch implementing Y(s) = 1/(50 + s*5n) directly
R_fos in n_fos 50
G_fos n_fos 0 FOSTER n_fos 0 0.0 0.0 (1.0e8, 0.0) / (-1.0e10, 0.0)
.TRAN 5p 1.5n
.PROBE TRAN V(n_ref) V(n_fos)
.END
