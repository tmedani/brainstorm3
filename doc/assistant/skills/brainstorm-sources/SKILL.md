---
name: brainstorm-sources
description: Source estimation in Brainstorm - head models (spheres, OpenMEEG BEM, DUNEuro FEM), source grids, conductivities, noise covariance, minimum norm, dSPM, sLORETA, beamformers, dipole scanning, scouts. Use it to compute, compare or check head models and sources.
---

# Head models and sources

## What is needed, in this order
1. Anatomy with fiducials and a cortex surface, or a volume grid
2. Positions of the sensors, registered with the MRI: check it in a figure. An error here moves all the sources
3. Head model: `process_headmodel`
4. Noise covariance: `process_noisecov`
5. Sources: `process_inverse_2018`

Check that each one exists before computing the next one: `sStudy.Channel`, `sStudy.HeadModel`, `sStudy.NoiseCov`.

## Choice of the head model
| Recordings | Usual choice |
|---|---|
| MEG | Overlapping spheres |
| EEG | OpenMEEG BEM, with individual surfaces |
| SEEG, ECoG | OpenMEEG BEM, inner skull only |
| Tissues that the BEM cannot represent (holes in the skull, anisotropy) | DUNEuro FEM, with a tetrahedral mesh |

Combined MEG and EEG: select a method for each one, in the same call.

## Compute the head model
Values of the options in `process_headmodel.m` (check them if the version is different):

| Option | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|
| `sourcespace` | Cortex surface | MRI volume | Custom source model | | |
| `meg` | none | Single sphere | Overlapping spheres | OpenMEEG BEM | DUNEuro FEM |
| `eeg` | none | 3-shell sphere | OpenMEEG BEM | DUNEuro FEM | |
| `ecog`, `seeg` | none | OpenMEEG BEM | DUNEuro FEM | | |

Set to 1 the types of sensors that you do not want: the default values are not "none".

```matlab
% The new head model becomes the default of the folder: remember the current one, by its file name
sStudy = bst_get('StudyWithCondition', [SubjectName '/' FolderName]);
OldFile = '';
if ~isempty(sStudy.iHeadModel)
    OldFile = sStudy.HeadModel(sStudy.iHeadModel).FileName;
end
% Volume grid of 4 mm, MEG with overlapping spheres, EEG with OpenMEEG
bst_process('CallProcess', 'process_headmodel', sFiles(1), [], ...
    'Comment',     'Volume 4mm', ...
    'sourcespace', 2, ...
    'volumegrid',  struct('Method', 'isotropic', 'nLayers', 17, 'Reduction', 3, 'nVerticesInit', 4000, 'Resolution', 0.004, 'FileName', []), ...
    'meg',         3, ...
    'eeg',         3, ...
    'ecog',        1, ...
    'seeg',        1, ...
    'openmeeg',    bst_get('OpenMEEGOptions'));
% Only if the previous head model must stay the default
[sStudy, iStudy] = bst_get('StudyWithCondition', [SubjectName '/' FolderName]);
iOld = find(strcmp({sStudy.HeadModel.FileName}, OldFile));
if ~isempty(iOld)
    sStudy.iHeadModel = iOld;
    bst_set('Study', iStudy, sStudy);
    db_save();
end
```

**The default head model of the folder is used by the next computations**, in particular `process_inverse_2018` and `process_dipole_scanning`. The dipole scanning reads the positions of the grid in the default head model, even if the sources were computed with another one: with two grids in the same folder, the positions can be wrong by centimeters, without an error message. Select the right head model before, or use one folder for each grid.

## OpenMEEG
- Generate the surfaces first: `process_generate_bem`. The layers must be closed and must not intersect.
- The grid points must be inside the inner skull, the EEG electrodes on the scalp, the SEEG contacts inside the inner skull.
- Conductivities: `BemCond`, in the order of `BemNames` (scalp, skull, brain). After the computation, read the history of the head model file: it contains the conductivity of each layer.
- With MEG or SEEG only, the inner skull is enough (`BemSelect` = [0 0 1]). EEG needs the three layers.

## DUNEuro
- It needs a FEM mesh of the subject: `process_fem_mesh`.
- Options: `bst_get('DuneuroOptions')`. The conductivities are in the order of the tissues of the mesh (`TissueLabels`): display both and check.
- The EEG electrodes must be on the scalp: `process_channel_project`, in a copy of the folder to keep the original positions.

## Noise covariance
| Recordings | Usual choice |
|---|---|
| MEG | Empty room recordings, or the baseline before the stimulation |
| EEG | Baseline before the stimulation, from all the epochs |
| Resting state MEG | Empty room. Not the resting state itself: the signal of interest would be treated as noise |
| Spontaneous activity (EEG, SEEG) | A quiet segment, or identity matrix |

- Same filters and same projectors (SSP, ICA) for the noise and for the data.
- Enough samples: with few samples, keep the regularization of the noise covariance.
- `process_noisecov` replaces the existing file by default (`replacefile` = 1).

## Sources
- `InverseMethod` = 'minnorm' with `InverseMeasure` = 'amplitude' (current density), 'dspm2018' or 'sloreta'.
- Current density maps depend on the noise and on the depth: before comparing or averaging subjects, normalize them, for example with a z-score of the baseline (`process_baseline_norm`).
- Do not apply a z-score on dSPM or sLORETA maps: they are already normalized.
- Constrained orientations (`SourceOrient` = 'fixed'): one value for each vertex, needs an accurate cortex surface. Unconstrained ('free'): three values, safer with a template anatomy or a volume. Both are used: explain the choice, refer to the tutorial.
- The fields `nAvg` and `Leff` of the averages (number of epochs) are used to scale the noise covariance: do not modify them.
- Maps thresholded for the display are not statistics.

Copy the structure `inverse` from a tutorial script: `tutorial_introduction.m` (MEG, cortex), `tutorial_epilepsy.m` (EEG, cortex, volume, dipoles), `tutorial_seizure_fingerprinting.m` (SEEG).

## Check the result
- Number of sources and of sensors in the head model: size of `Gain`, 3 columns for each source.
- Position of the main peak compared with a known response (example: N20 in the contralateral somatosensory cortex).
- Comparison of two head models: same grid, then correlation and ratio of the columns of `Gain`, for each sensor too. An average hides a few wrong electrodes.
- With a known position (phantom, simulation): distance between the estimate and the truth. A scan on a grid cannot be more precise than the spacing of the grid.

Tutorial pages: `Tutorials/HeadModel`, `Tutorials/NoiseCovariance`, `Tutorials/SourceEstimation`, `Tutorials/Scouts`, `Tutorials/TutBem`, `Tutorials/TutVolSource`, `Tutorials/Duneuro`, `Tutorials/TutDipScan`.
