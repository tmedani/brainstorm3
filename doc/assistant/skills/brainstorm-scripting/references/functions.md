# Common calls

Check the header of the function if the version of Brainstorm is different.

## Database
```matlab
ProtocolInfo = bst_get('ProtocolInfo');                   % Current protocol: Comment, SUBJECTS, STUDIES, UseDefaultAnat, UseDefaultChannel
iProtocol = bst_get('Protocol', ProtocolName);            % Empty if it does not exist
gui_brainstorm('CreateProtocol', ProtocolName, UseDefaultAnat, UseDefaultChannel);
[sSubject, iSubject] = bst_get('Subject', SubjectName);   % Anatomy, iAnatomy, Surface, iCortex, iScalp
[sSubject, iSubject] = db_add_subject(SubjectName, [], UseDefaultAnat, UseDefaultChannel);
[sStudy, iStudy] = bst_get('StudyWithCondition', 'Subject01/Faces');   % Channel, Data, Result, HeadModel, iHeadModel, NoiseCov
iStudy = db_add_condition(SubjectName, FolderName);       % New folder
FullFile = file_fullpath(RelativeFile);                   % The database contains relative file names
```

## Select files
```matlab
sFiles = bst_process('CallProcess', 'process_select_files_data', [], [], 'subjectname', SubjectName, 'condition', FolderName);
sFiles = bst_process('CallProcess', 'process_select_files_results', [], [], 'subjectname', SubjectName, 'condition', FolderName);
```

## Anatomy
```matlab
bst_process('CallProcess', 'process_import_mri', [], [], ...
    'subjectname', SubjectName, ...
    'voltype',     'mri', ...          % 'mri', 'ct' or 'pet'
    'comment',     'T1', ...
    'mrifile',     {MriFile, 'ALL'}, ...
    'nas',         [x y z], ...        % Fiducials: MRI coordinates, in millimeters
    'lpa',         [x y z], ...
    'rpa',         [x y z]);
[MriFileReg, errMsg] = mri_coregister(MriFileSrc, MriFileRef, 'spm', isReslice);
[MriFileMask, errMsg] = mri_skullstrip(MriFileSrc, MriFileRef, 'SPM');
P = cs_convert(sMri, 'scs', 'voxel', P);                  % Coordinate systems: 'voxel', 'mri', 'scs', 'mni', 'world'
```

## Recordings and sensors
```matlab
sFilesRaw = bst_process('CallProcess', 'process_import_data_raw', [], [], ...
    'subjectname', SubjectName, ...
    'datafile',    {DataFile, FileFormat});               % Link to the original file, nothing is copied
ChannelMat = in_bst_channel(ChannelFile);                 % Channel: Name, Type, Group, Loc
DataMat = in_bst_data(DataFile);                          % F (channels x time), Time, ChannelFlag (-1 = bad channel)
```

## Plugins
```matlab
PlugDesc = bst_plugin('GetInstalled', 'spm12');           % Empty if it is not installed
[isOk, errMsg] = bst_plugin('Load', 'spm12');
[isOk, errMsg] = bst_plugin('Install', 'spm12', 0);       % 0 = no dialog window. This downloads files: ask the user first
```

## Figures
```matlab
hFig = view_timeseries(DataFile, 'MEG');
hFig = view_mri(MriFile, OverlayFile);
hFig = view_surface(SurfaceFile);
hFig = view_channels_3d(ChannelFile, 'SEEG', 'anatomy', 1, 0);
figure_3d('SetStandardView', hFig, 'left');
out_figure_image(hFig, ImageFile);                        % Save the figure in an image file
bst_memory('UnloadAll', 'Forced');                        % Close the figures and unload the data: ask the user first
```

## Files created by your code
```matlab
DataMat = db_template('datamat');                         % Empty structure with the right fields
DataMat = bst_history('add', DataMat, 'compute', 'Description of the computation');
OutputFile = db_add(iStudy, DataMat);                     % Saves the file and adds it to the database
```
