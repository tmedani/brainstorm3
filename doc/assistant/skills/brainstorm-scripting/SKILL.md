---
name: brainstorm-scripting
description: How to write and check Matlab scripts for Brainstorm. Use it before writing or running any code that calls Brainstorm, to find the right function, process or tutorial, to query the database, or to understand why a process returned nothing.
---

# Scripting Brainstorm

## Find the function, do not guess it
1. Start from the tutorial script of the same topic: `toolbox/script/tutorial_*.m`. The calls and the parameters are tested. Copy the calls that you need, not the beginning of the file: most of these scripts delete their protocol first.
2. Options of a process: search `sProcess.options` in `toolbox/process/functions/process_<name>.m`. For an option of type `combobox` or `radio`, the value is the index in the list.
3. Other functions: read the header of the file (`USAGE:`) and the list of its inputs. Many files contain sub-functions, called by name: `panel_ieeg('SortContactLocs', ...)` runs the function `SortContactLocs` of `panel_ieeg.m`.
4. The user can also prepare the pipeline in the interface, then use the menu **Generate .m script** of the Pipeline editor.
5. The skills are summaries: if a skill and the code are different, the code is right. Before a call that changes something, read the function, as without the skill.
6. If a function, a process or an option is not in the code, it does not exist: say it, and propose the closest one that exists.

More details, only if you need them:
- `references/functions.md`: common calls, by topic
- `references/tutorials.md`: tutorial page for each topic, publications to cite

## Structure of a script
```matlab
% Names used in the script
SubjectName = 'Subject01';

% Start a new report
bst_report('Start', []);

% Select files already in the database
sFiles = bst_process('CallProcess', 'process_select_files_data', [], [], ...
    'subjectname', SubjectName, ...
    'condition',   'Faces');
if isempty(sFiles)
    error('No recordings found for this subject and folder.');
end

% One process
sFilesAvg = bst_process('CallProcess', 'process_average', sFiles, [], ...
    'avgtype',    5, ...  % By trial group (folder average)
    'avg_func',   1, ...  % Arithmetic average
    'weighted',   0, ...
    'keepevents', 1);
if isempty(sFilesAvg)
    error('The average failed: see the report.');
end

% Save and display the report
ReportFile = bst_report('Save', sFilesAvg);
bst_report('Open', ReportFile);
```

## Check every step
The processes do not stop the script when they fail: they write a message in the report, and return an empty output.
- Test the output of each call with `isempty`, and stop with a clear message.
- Read the errors and the warnings of the report:
```matlab
Reports = bst_report('GetReport', 'current');   % One row for each entry: {type, process, files, message, time}
for i = 1:size(Reports, 1)
    if any(strcmpi(Reports{i,1}, {'error', 'warning'})) && ischar(Reports{i,4})
        disp([Reports{i,1} ': ' Reports{i,4}]);
    end
end
```
- Check the result with a number (number of files, channels or vertices, time window) and with a picture when it makes sense.
- Say what you checked, and what you did not check.

## Work with the database
- Read what exists before creating anything: `bst_get('ProtocolInfo')`, `bst_get('ProtocolSubjects')`, `bst_get('Subject', SubjectName)`, `bst_get('StudyWithCondition', 'Subject01/Faces')`.
- The indices of the subjects, the folders and the files change when something is added. Read them again with `bst_get` just before using them, and find the files by name, not by position.
- Modify the database only with the Brainstorm functions. Before anything that deletes or replaces files: skill `brainstorm-data-safety`.

## Units
| Data | Unit |
|---|---|
| Position of the sensors, surfaces, source grids | meters, in subject coordinates (SCS) |
| Fiducials saved in the MRI, MRI coordinates | millimeters |
| Recordings: EEG, MEG | V, T |
| Time | seconds |

Use `cs_convert` to change the coordinate system.

## For many subjects
Write the script for one subject, check its result with the user, then put it in a loop. In the loop, use `try` / `catch` for each subject, keep the list of the subjects that failed, and display it at the end.
