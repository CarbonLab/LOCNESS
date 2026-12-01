# LOCNESS
Code for the LOCNESS LOC-02 field trial (August 2025) and the AUV MRV manuscript.

- `PostProcessingAnalysis/`: current post-processing and analysis (pH pipeline, carbonate chemistry, TA-rhodamine). Data live in Google Drive `LOCNESS/data`, not in this repo.
- `FieldTrial_realtime/`: live data monitoring during the trial (ODSS/KML layers, ship, drifter, glider and LRAUV handlers, waypoint projection). Retired; the `.bat` launchers still point to the old repo-root paths.
- `Animation/`: patch and ship-track animations.
- `nanmean.m`, `nanstd.m`: shared helpers kept at the root because `PostProcessingAnalysis` scripts call them.
