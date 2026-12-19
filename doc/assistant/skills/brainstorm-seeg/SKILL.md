---
name: brainstorm-seeg
description: SEEG and ECoG in Brainstorm - MRI and CT coregistration, skull stripping of the CT, implantation, position of the contacts, automatic detection (GARDEL), bipolar montages, sources from SEEG. Use it for intracranial electrodes or a CT after implantation.
---

# SEEG: from the MRI and the CT to the contacts

The recordings come from patients, and a position can be used for a clinical discussion. Check each step in a figure with the user, and say what is imported, detected or marked by hand.

## 1. MRI before the implantation
Import it with `process_import_mri`, `voltype` = 'mri', with the fiducials. This MRI must be the default one, and stay the reference for the other volumes.

## 2. CT after the implantation
```matlab
bst_process('CallProcess', 'process_import_mri', [], [], ...
    'subjectname', SubjectName, ...
    'voltype',     'ct', ...
    'comment',     'post_CT', ...
    'mrifile',     {CtFile, 'ALL'});
sSubject = bst_get('Subject', SubjectName);
DbMriFile = sSubject.Anatomy(sSubject.iAnatomy).FileName;
iCt = find(strcmp({sSubject.Anatomy.Comment}, 'post_CT'), 1);
[CtFileReg, errMsg] = mri_coregister(sSubject.Anatomy(iCt).FileName, DbMriFile, 'spm', 1);   % 1 = reslice on the MRI
[CtFileMask, errMsg] = mri_skullstrip(CtFileReg, DbMriFile, 'SPM');
```
- These two functions use the plugin SPM12, and propose to install it in a window if it is missing: check `bst_plugin('GetInstalled', 'spm12')` before. Test `errMsg` after each call.
- **Always check the registration**: `view_mri(DbMriFile, CtFileReg)`. The skull of the CT must follow the head in the three directions. A wrong registration moves all the contacts.
- `mri_skullstrip` needs two volumes with the same size: use the resliced CT.
- Reslicing on an MRI with thick slices makes the contacts less precise in this direction. In this case, keep also a version without reslicing (last input = 0).

## 3. Surfaces
If the MRI and the CT are already in the subject, `process_import_anatomy` **deletes them**. See the skill `brainstorm-data-safety`.

## 4. Positions of the contacts

**From a file**
```matlab
iStudy = db_add_condition(SubjectName, 'Implantation');
ChannelFile = import_channel(iStudy, PositionsFile, 'BIDS-SCANRAS-MM', 1, 0, 1, 0, 2, CtFileMask);
```
Inputs: `iStudy, file, format, ChannelReplace, ChannelAlign, isSave, isFixUnits, isApplyVox2ras, RefMriFile`. The format depends on the coordinate system of the file: if it is not written in the file or in its documentation, ask the user. Do not guess.

**By hand**: panel iEEG, see the tutorial. The user marks the tip and the entry of each electrode.

**Automatic detection (GARDEL)**: panel iEEG, menu Auto. Tell the user before:
- It **removes the electrodes already placed** in this implantation. Copy the implantation or work in a new folder to keep them.
- It needs the plugin GARDEL and an isosurface of the CT (`tess_isosurface`), with a threshold that shows the metal and not the bone. **Create the isosurface first: without it, the electrodes are removed and nothing replaces them, without a message.**
- It asks for a confirmation in a window. The changes are only in memory until the user saves the modifications: compare with the previous implantation before saving.
- Electrodes that are close and parallel can be merged, and contacts can be missing or added: the result must be corrected by hand.
- The names of the electrodes are generated (A, B, C...): they must be changed to the names used in the recordings.

## 5. Check the contacts
- Number of electrodes and of contacts, compared with the implantation plan
- Names identical to the channels of the recordings
- Contacts on the bright points of the CT, in the MRI viewer
- Side of the brain: left and right are a frequent mistake
- Distance between two contacts of the same electrode: constant, and equal to the value of the manufacturer

## 6. Recordings
- Add the positions to the recordings with `process_channel_addloc`, and check that the type of the channels is SEEG (`process_channel_settype`).
- Bipolar montage: `process_montage_apply`. It reduces the activity of distant sources and of the reference.
- Mark the contacts outside the brain and the bad channels before a common average reference.

## 7. Sources from SEEG
The head model `seeg` = 2 (OpenMEEG) only needs the inner skull. See the skill `brainstorm-sources`. The estimation is only reliable around the contacts: a region without contacts is not a region without activity.

Tutorial pages: `seeg/ct2mri`, `seeg/SeegContactLocalization`, `seeg/SeizureFingerprinting`, `Tutorials/AutoContactLocGardel`, `Tutorials/Epileptogenicity`, `Tutorials/ECoG`. Complete example: `tutorial_seizure_fingerprinting.m`.
