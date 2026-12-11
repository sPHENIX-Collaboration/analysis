# TriggerLumiCount

One condor job per 20 DST segments, one output file per segment. For each segment it reads only
the GL1 and MBD branches of the CALOFITTING DST, rebuilds the MBD vertex with MbdReco and writes
one row of the TTree `lumi`:
GL1 raw/live/scaled scalers and BCO of the first and last event, recorded events per trigger
bit in 6 |z| windows (30, 60, 200, 10, 1000 cm, no cut), events per bunch number, prescales.

## Build (once)

```
source /opt/sphenix/core/bin/sphenix_setup.sh -n pro.001
mkdir -p build/triggerlumicount && cd build/triggerlumicount
../../src/autogen.sh --prefix=$PWD/install
make -j4 install
```

## Submit

```
run/condor/submit.sh 47494 47495      # run numbers
run/condor/submit.sh runs.list        # or a file with one run number per line
```

Output: `/sphenix/tg/tg01/bulk/lumicount/output/<run>/triggerlumicount_<run>_<segment>.root`,
condor logs and segment lists in `/sphenix/tg/tg01/bulk/lumicount/logs/submit_<date>/`.
Release, CDB tag, DST tag, segments per job and these directories are set at the top of
`run/condor/submit.sh`.

## Merge per run (after all jobs are done)

```
run/merge.sh runs.list                # same run numbers or run list as submit.sh
```

One condor job per run, each runs `hadd` on that run's segment files.
Output: `/sphenix/tg/tg01/bulk/lumicount/merged/triggerlumicount_<run>.root`, one TTree entry per
segment. Logs in `/sphenix/tg/tg01/bulk/lumicount/logs/merge_<date>/`.

## One segment by hand

```
source /opt/sphenix/core/bin/sphenix_setup.sh -n pro.001
source /opt/sphenix/core/bin/setup_local.sh $PWD/build/triggerlumicount/install
root -b -q -l 'run/Fun4All_TriggerLumiCount.C("DST_CALOFITTING_run2pp_pro001_pcdb001_v001-00047494-00000.root","triggerlumicount_47494_0.root",47494,0,100)'
```

## Luminosity

```
source /opt/sphenix/core/bin/sphenix_setup.sh -n pro.001
cd run/analysis
root -b -q 'TriggerLumi.C("runs.list")'                 # -> triggerlumi.root, one entry per run
root -b -q 'PrintLumi.C("triggerlumi.root", 2)' > lumi_z200_allxing.txt
```

`TriggerLumi.C` corrects every segment for pileup with its own MBD N&S rate and prescales, for all
64 trigger bits and 6 |z| windows. The number of bunches comes from `fillnumbers.txt`
(runs 48863-48867, 51506-51508 and 52444 are forced to 111). Fill numbers and crossing angles come
from the spin DB. `PrintLumi.C(file, iz, xing)` prints bits 10, 18, 22, 30:
iz = 0..5 for |z| < 30, 60, 200, 10, 1000 cm and no cut; xing = 0 all runs, 1 for 0 mrad, 2 for 1.5 mrad.
