---
name: brainstorm-preprocessing
description: Preprocessing of MEG, EEG, SEEG and ECoG recordings in Brainstorm - events, filters, power line noise, bad channels, reference, heartbeats and blinks (SSP, ICA), bad segments, epochs and averages. Use it to prepare or review such a pipeline.
---

# Preprocessing of the recordings

## Usual order
Work on the continuous files (link to raw file), import the epochs at the end.

1. **Link** the recordings: `process_import_data_raw`. EEG: add the positions of the electrodes with `process_channel_addloc`, check the types of the channels (ECG, EOG, stimulation).
2. **Check the registration** of the sensors with the MRI in a figure.
3. **Events**: read them, rename them, correct the delays of the stimulation if the user measured them.
4. **Power spectrum**: `process_psd`. It shows the power line noise and the bad channels: look at it before choosing the filters.
5. **Filters**: `process_notch`, `process_bandpass`, only if there is a reason. They create new files: compare the spectrum before and after.
6. **Bad channels**: mark them before the average reference and before SSP or ICA.
7. **EEG reference**: `process_eegref`.
8. **Heartbeats and blinks**: detection, then SSP or ICA.
9. **Bad segments**: `process_evt_detect_badsegment`, then a visual check.
10. **Epochs**: `process_import_data_event`, with the baseline.
11. **Average**: `process_average`.

Main differences from one dataset to another: the order of the steps 6 to 8, and the filters. If the user has a protocol from their lab or from a publication, follow it.

## Questions for the user, not for you
- Frequencies of the filters, and frequency of the power line (50 or 60 Hz, depending on the country)
- Bad channels and bad segments: propose, the user decides
- Components of SSP or ICA to remove
- Baseline and time window of the epochs
- Reference of the EEG

## Filters
- Filter the continuous recordings, not the short epochs: the filters create artifacts at the beginning and the end of each block.
- A high-pass filter with a low frequency needs a long signal, and can change the slow components of the responses.
- A band-pass filter before a connectivity or phase analysis changes the result: see the tutorial of this method.
- Resampling: after the filters. The process applies an anti-aliasing filter. Read the events first: the precision of their time decreases.

```matlab
sFilesNotch = bst_process('CallProcess', 'process_notch', sFilesRaw, [], ...
    'freqlist',    [60, 120, 180], ...   % 50, 100, 150 in many countries
    'sensortypes', 'MEG');
sFilesBand = bst_process('CallProcess', 'process_bandpass', sFilesRaw, [], ...
    'sensortypes', 'EEG', ...
    'highpass',    0.5, ...              % 0 = no high-pass filter
    'lowpass',     80, ...               % 0 = no low-pass filter
    'attenuation', 'strict', ...
    'mirror',      0);
```

## Heartbeats and blinks with SSP
Order: detect both, remove the heartbeats that happen during a blink, correct the heartbeats, then the blinks.
```matlab
bst_process('CallProcess', 'process_evt_detect_ecg', sFilesRaw, [], ...
    'channelname', 'ECG', 'timewindow', [], 'eventname', 'cardiac');
bst_process('CallProcess', 'process_evt_detect_eog', sFilesRaw, [], ...
    'channelname', 'VEOG', 'timewindow', [], 'eventname', 'blink');
bst_process('CallProcess', 'process_evt_remove_simult', sFilesRaw, [], ...
    'remove', 'cardiac', 'target', 'blink', 'dt', 0.25, 'rename', 0);
bst_process('CallProcess', 'process_ssp_ecg', sFilesRaw, [], ...
    'eventname', 'cardiac', 'sensortypes', 'MEG', 'usessp', 0, 'select', 1);
bst_process('CallProcess', 'process_ssp_eog', sFilesRaw, [], ...
    'eventname', 'blink', 'sensortypes', 'MEG', 'usessp', 0, 'select', 1);
```
- `select` = components to remove. The first one is often the right one, not always: **always ask the user to review the topographies and the time series** (Artifacts > Select active projectors) before continuing.
- Check the number of events: about 50 to 100 heartbeats per minute at rest. A very different number means that the detection failed.
- Run the detection on each file. Different types of sensors (gradiometers, magnetometers, EEG) need separate projectors.
- EEG with few channels: each component removes a part of the brain signal. Remove as few as possible.

## ICA
- `process_ica`. It needs a long signal, and works better without slow drifts (high-pass filter around 1 Hz for the computation).
- After an average reference or SSP projectors, the rank of the data is lower than the number of channels: do not ask for more components than this rank.
- The user selects the components, with their topography, their time series and their correlation with the ECG and the EOG.

## Epochs and average
```matlab
sFilesEpochs = bst_process('CallProcess', 'process_import_data_event', sFilesRaw, [], ...
    'subjectname', SubjectName, ...
    'condition',   '', ...
    'eventname',   'standard, deviant', ...
    'timewindow',  [], ...
    'epochtime',   [-0.100, 0.500], ...  % seconds
    'createcond',  0, ...
    'ignoreshort', 1, ...
    'usectfcomp',  1, ...
    'usessp',      1, ...                % 1 = apply the SSP and ICA projectors
    'freq',        [], ...
    'baseline',    [-0.1, -0.0017]);
```
- Average by acquisition run first, for MEG: the position of the head is different in each run. Average the runs at the source level.
- Display the number of epochs of each condition, before and after the rejection of the bad ones. Say it in the result.
- `weighted` = 1 when you average averages with different numbers of epochs (runs of one subject).

## Check at the end
Number of events and epochs, list of the bad channels, spectrum before and after, figure of the average with all the sensors, and topography at the main peak.

Tutorial pages: `Tutorials/EventMarkers`, `Tutorials/ArtifactsFilter`, `Tutorials/BadChannels`, `Tutorials/ArtifactsDetect`, `Tutorials/ArtifactsSsp`, `Tutorials/SSPCookbook`, `Tutorials/BadSegments`, `Tutorials/Epoching`, `Tutorials/Averaging`. Complete examples: `tutorial_introduction.m` (MEG), `tutorial_epilepsy.m` (EEG).
