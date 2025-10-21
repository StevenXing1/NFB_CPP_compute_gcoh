# NFB_cpp
EEG NFB system in C++
## Signal processing module
Process online data and compute gamma coherence:\
EEG = onl_peek(lsl.streamName,config.GCOH.WINSIZE,'seconds');\
data = onl_sigproc(EEG.data,EEG.srate,config);\
gcoh = compute_gcoh(data,EEG.srate);

### onl_sigproc
- Channel selection
- Resample
- Mean removal

 Test inputs:\
data: 30 by 2500 double\
srate = 500\
config.GCOH.CH =  1, 2\
config.RESAMPLE_RATE = 250

### compute_gcoh
- Calculate coherence
- Extract gamma coherence
