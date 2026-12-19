---
name: brainstorm-data-safety
description: Brainstorm calls that delete or replace data without asking, or that open a dialog window and block the session. Use it before importing an anatomy or a channel file, deleting, replacing, warping, or running a script on an existing protocol.
---

# Protect the data of the user

In a script, many functions do not ask for a confirmation: they delete or replace. Before such a call:
1. Read what exists, with `bst_get`.
2. Tell the user what will be deleted or replaced, with the names.
3. Wait for a clear agreement. "I have no time to check" is not an agreement to lose data.
4. When it is possible, write the result in a new folder or a new subject.

This list is not complete: for a call that is not in it, read the function and search `delete`, `replace` and `java_dialog`.

If there is no safe way to do what the user asks, say it and propose another solution.

## Calls that delete or replace

| Call | What happens | Safer |
|---|---|---|
| `gui_brainstorm('DeleteProtocol', ProtocolName)` | Deletes the protocol and all its files. First line of most tutorial scripts | Never copy this line. Test `bst_get('Protocol', ProtocolName)`: if it exists, ask for another name |
| `process_import_anatomy`, all formats | If the subject already has an anatomy: **deletes all its volumes (MRI, CT, PET, atlases) and surfaces**, without asking | See "Add surfaces to an existing anatomy" |
| `bst_warp_prepare` (warp a template to the head shape) | Deletes the volumes and the surfaces of the subject | Work in a new subject |
| `process_delete` | `target`: 1 = files, 2 = folders, 3 = subjects. The inputs of the process decide what is deleted | Display the list of the files first |
| `import_channel`, `db_set_channel` | Input `ChannelReplace`: 0 = keep the existing channel file, 1 = replace after a confirmation (dialog window), 2 = replace without asking. The positions of the electrodes and the SSP/ICA components are in this file | 0, or a new folder |
| `process_noisecov` | `replacefile`: 1 = replace, 2 = merge, 3 = keep. Default: replace | 3, or ask |
| `process_headmodel` | Keeps the other head models, but the new one becomes the default of the folder | See the skill `brainstorm-sources` |
| Auto > GARDEL in the panel iEEG | Removes the electrodes already placed in the implantation | Copy the implantation first. See the skill `brainstorm-seeg` |

The process `process_import_bids` also imports anatomies: check the subjects that already exist.

## Add surfaces to an existing anatomy
The functions called by `process_import_anatomy` have an input `isKeepMri`, that the process does not use:
- 0 = delete the volumes and the surfaces (default)
- 1 = keep the volumes, delete the surfaces
- 2 = keep the volumes and the surfaces

```matlab
% CAT12: keep the MRI and the CT, replace the surfaces
[sSubject, iSubject] = bst_get('Subject', SubjectName);
errMsg = import_anatomy_cat(iSubject, CatDir, 15000, 0, [], 0, 1, 1);
% FreeSurfer: the order of the inputs is different
errMsg = import_anatomy_fs(iSubject, FsDir, 15000, 0, [], 0, 1, 1);
```
Inputs of CAT12: `iSubject, CatDir, nVertices, isInteractive, sFid, isExtraMaps, isKeepMri, isVolumeAtlas`. Inputs of FreeSurfer: `iSubject, FsDir, nVertices, isInteractive, sFid, isExtraMaps, isVolumeAtlas, isKeepMri`. Read the first line of the function: the order depends on the format and on the version.

With 1 or 2, the segmentation must come from the same MRI as the one of the subject: same image, same position. Check this first, then check the alignment of the surfaces on the MRI in a figure.

## Calls that open a dialog window
In your connection to Brainstorm, a dialog window blocks everything until the user answers. Give all the parameters.

| Call | Opens a window if |
|---|---|
| `tess_isosurface` | No threshold is given |
| `bst_plugin('Install', PlugName)` | The second input is not 0 |
| `import_anatomy_cat`, `import_anatomy_fs` and similar | `isInteractive` = 1, or no number of vertices |
| `import_channel`, `db_set_channel` | `ChannelReplace` = 1 or `ChannelAlign` = 1, and there is something to confirm |
| `import_protocol` | A protocol with the same name exists |
| `panel_ieeg('SeegAutoContactLocalize', 'Gardel')` | Always |

If Brainstorm does not answer anymore: ask the user to look for an open window, do not send the call again.

## Files
- Never copy, rename, edit or delete files directly in the database folder.
- If the interface and the disk are different: `db_reload_studies` or `db_reload_subjects`.
- There is no "undo". If something was deleted by mistake, say it immediately: the user may have a backup.
