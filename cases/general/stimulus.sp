* Repeating external waveform and bounded pulse train
Vfile a 0 PWL FILE='stimulus.csv' TD=1u R=0
Vp b 0 PULSE(0 1 0 1n 1n 0.5u 1u 3)
Vs c 0 SIN(0 1 1meg 0 1e5 0 3)
.tran 10n 6u simstart=0.5u start=1u
.probe v(*)
.end
