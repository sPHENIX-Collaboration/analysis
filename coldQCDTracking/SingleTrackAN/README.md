# SingleTrackAN Analysis Module

This module serves as a tutorial for implementing both the necessary corrections to the streaming data, and the luminosity counting in the streaming data. 

## Streaming Data Corrections

Two necessary corections to the streaming data must be considered. See `SingleTrackAN.cc` and `analysis/RawAsymmetryInputs.C` for an example of to implement these corrections in an analysis workflow: 

1. Duplicate tracks due to overlapping streaming windows
    - Streaming productions are performed with a default window length, meaning if two gl1 triggers occur with $\Delta bco$ less than the default window length, there will be overlapping crossings, leading to duplicate tracks. 
2. Trigger bias from including all gl1 bco triggers
    - In the end we want an unbiased sample of collisions. An algorithm to tag unbiased gl1 trigger bcos for analysis has been implemented.

## Luminosity Counting

The luminosity counting must consider all crossings within the streaming windows (truncated to prevent duplicates). The number of crossings as a function of bunch ID is converted to a luminosity by multiplying by a probability for a collision to occur and dividing by the cross section. GL1P scalers are used to obtain the this probability as a function of bunch ID, resulting in both the total luminosity and the luminosity calculated as a function of bunch ID. Calculations are provided separately for MBDNS gl1p scalers / xsec and ZDC Coincidence gl1p scalers / xsec. Together with the spin pattern from the spin DB, the user has all the info needed to calculate relative luminosity. 

See `SingleTrackAN.cc` for an example of accessing the luminosity information and `analysis/RawAsymmetryInputs.C` for an example of using this information along with the spin pattern from the Spin DB to calculate the relative luminosity. 


## Analysis Workflow

The steering macro `macros/Fun4All_SingleTrackAN.C` is set up to process the first segment of track DSTs, along with a (soon to be) centrally produced per run DST (`DST_BCOINFO-<runnum>.root`) containing the relevant information to obtain the quantities discussed above. The information for the streaming data corrections and luminsoity counting are created on the fly in the steering macro, and saved in the `STREAMINGBCOINFO` and `STREAMINGLUMIINFO` nodes respetively. The following lines ensure that the necessary information is available in the node tree.

```C++
#include <Trkr_BcoCounting.C>
```

```C++

  // This function is necessary to obtain:
  // (1) the correctly truncated streaming window lengths based on the occurance of the next gl1 bco
  // (2) a boolean that determines if the current gl1 bco is suitable for streaming analysis based on the occurance of the previous gl1 bco
  StreamingBco();

  // This function is necessary to obtain:
  // luminosity estimates for processed streaming data (total and indexed by bunch number) for "MBD N&S >=1" and "ZDC Coincidence" triggers
  StreamingLumi();
```

Examples of how these nodes are accessed can be found in `SingleTrackAN.cc`. In this case, the information about the truncated streaming windows (low and high bco values) and boolean tags for usable gl1 bco are saved to an output tree in `SingleTrackAN.cc` and applied as cuts in `analysis/RawAsymmetryInputs.C`. The luminosity information is also saved to an output tree for later processing.


### Relative Luminosity

An example of how the relative luminosity is calculated can be found in `analysis/RawAsymmetryInputs.C`, with the relevant snippet pasted below for convenience. See `SingleTrackAN.cc` for an example of how to get the spin pattern arrays and bunchnumber_lumi arrays used in the calculation from the node tree.

```C++
   // Extract relevant information from the run tree (e.g. relative luminosity and polarization)
    for (int i = 0; i<runTree->GetEntries(); ++i)
    {
        runTree->GetEntry(i);
        // Need to revisit this if the run tree is more than 1 run long, at which point these values need to be zeroed out and the rel_lumi_blue and rel_lumi_yellow need to be saved into some kind of data structure
        // Both the spin pattern array (for blue and yellow beams) and the bunchnumber_lumi array are of length 120 (number of bunches)
        // They can be used together to calculate the relative luminosity in the streaming data, as shown below
        for (int bunch = 0; bunch < NBUNCHES; ++bunch)
        {

            // Calculate inputs for relative luminosity for blue beam
            if (spinPatternBlue[bunch] == 1)
            {
                lumi_up_blue += bunchnumber_lumi[bunch];
            }
            else if (spinPatternBlue[bunch] == -1)
            {
                lumi_down_blue += bunchnumber_lumi[bunch];
            }
            // Calculate inputs for relative luminosity for yellow beam
            if (spinPatternYellow[bunch] == 1)
            {
                lumi_up_yellow += bunchnumber_lumi[bunch];
            }
            else if (spinPatternYellow[bunch] == -1)
            {
                lumi_down_yellow += bunchnumber_lumi[bunch];
            }
        }
        // This is currently designed for a run tree with 1 entry so that these values are not overwritten when looping over the single track tree
        rel_lumi_blue = lumi_up_blue / lumi_down_blue;
        rel_lumi_yellow = lumi_up_yellow / lumi_down_yellow;
    }
```