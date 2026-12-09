MATLAB code for an automatic detector of rapid eye movements (REMs) that splits REM sleep into phasic and tonic parts, together with the tools used to validate it against exhaustive manual scoring.

The detector needs no expert labels. It works on the bipolar EOG1 minus EOG2 signal, and its velocity threshold is calibrated separately for each recording so that the event density in clean NREM 2 of the same night reaches a fixed working point (2 events per minute). NREM 2 therefore serves as an internal negative control. Clean REM is tiled into 4 s mini-epochs; a mini-epoch with at least one detected event is phasic, all others are tonic.

## Requirements

MATLAB R2020a or newer (developed on R2024a). The detector uses butter and filtfilt from the Signal Processing Toolbox; the scoring and agreement tools need no toolbox. Recordings are FieldTrip structures (trial, label, fsample, event) with stage markers in the middle of each 30 s epoch.

## Status

Work in progress.
