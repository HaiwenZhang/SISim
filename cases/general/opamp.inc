* Single dominant pole amplifier with symmetric output limiting
.subckt opamp plus minus out params: aol=100k gbw=1meg rin=10meg rout=10 vmax=5
Rin plus minus 'rin'
Eopen drive 0 plus minus 'aol'
Rp drive pole 1k
Cp pole 0 'aol/(2*pi*gbw*1k)'
Elim internal 0 value='limit(v(pole),-vmax,vmax)'
Rout internal out 'rout'
.ends opamp
