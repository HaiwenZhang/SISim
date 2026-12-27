* Three temperature points and signed terminal power
.temp 25 50 75
Vdc in 0 1
Rload in 0 1k TC1=0.01 TC2=0.0001
.op
.print op v(*) i(R*) p(Vdc) p(Rload)
.end
