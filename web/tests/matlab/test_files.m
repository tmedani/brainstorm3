function test_files(BstDir, OutFile, RefFile)
% TEST_FILES: The functions of web/nojava that read files give the same values as the Java versions of the desktop.
%
% USAGE:  test_files(BstDir, OutFile)            : MATLAB with Java, saves the values of the desktop functions
%         test_files(BstDir, OutFile, RefFile)   : MATLAB started with -nojvm, compares with these values

% @=============================================================================
% This function is part of the Brainstorm software:
% https://neuroimage.usc.edu/brainstorm
% 
% Copyright (c) University of Southern California & McGill University
% This software is distributed under the terms of the GNU General Public License
% as published by the Free Software Foundation. Further details on the GPLv3
% license can be found at http://www.gnu.org/copyleft/gpl.html.
% 
% FOR RESEARCH PURPOSES ONLY. THE SOFTWARE IS PROVIDED "AS IS," AND THE
% UNIVERSITY OF SOUTHERN CALIFORNIA AND ITS COLLABORATORS DO NOT MAKE ANY
% WARRANTY, EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO WARRANTIES OF
% MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE, NOR DO THEY ASSUME ANY
% LIABILITY OR RESPONSIBILITY FOR THE USE OF THIS SOFTWARE.
%
% For more information type "brainstorm license" at command prompt.
% =============================================================================@
%
% Authors: Takfarinas Medani, 2026

addpath(genpath(fullfile(BstDir, 'toolbox')), genpath(fullfile(BstDir, 'external', 'other')));
if usejava('jvm')
    javaaddpath(fullfile(BstDir, 'java', 'brainstorm.jar'));
else
    addpath(fullfile(BstDir, 'web', 'nojava'));
end
tmpDir = tempname();
mkdir(tmpDir);
cleanup = onCleanup(@()rmdir(tmpDir, 's'));

% ===== BASE 64 =====
bytes = uint8(mod((1:1003) * 77, 256));
s.encoded = bst_base64('encode', bytes);
s.decoded = bst_base64('decode', s.encoded);
s.encodedInt8 = strrep(bst_base64('encode', typecast(bytes, 'int8')), char(10), '');
s.encoded = strrep(strrep(s.encoded, char(10), ''), char(13), '');

% ===== ZLIB =====
values = single(sin((1:30000) / 100));
s.unzipped = dunzip(Compress(typecast(values, 'uint8'), tmpDir));

% ===== XML =====
XmlText = ['<?xml version="1.0" encoding="UTF-8"?>' 10 '<!DOCTYPE A SYSTEM "http://localhost:9/none.dtd">' 10 ...
    '<A one="1" two:x="b &amp; c"><!-- comment --><B n="1">text 1</B><B n="2"/><B n="3" m="&#233;"><C><![CDATA[ <data> ]]></C></B><D/><E> x </E><E>y</E></A>'];
XmlFile = fullfile(tmpDir, 'test.xml');
Write(XmlFile, XmlText);
s.xmlFile = in_xml(XmlFile);
s.xmlText = in_xml('<A><B x="1"/><B x="2" y="3"/></A>');

% ===== GIFTI =====
s.gii = cell(1, 3);
types = {'Base64Binary', 'GZipBase64Binary', 'ASCII'};
for i = 1:3
    switch (i)
        case 1,  data = bst_base64('encode', typecast(values, 'uint8'));
        case 2,  data = bst_base64('encode', Compress(typecast(values, 'uint8'), tmpDir));
        case 3,  data = sprintf('%.9g ', values(1:30));
    end
    n = [10000, 10000, 10];
    GiiFile = fullfile(tmpDir, sprintf('test%d.gii', i));
    Write(GiiFile, sprintf(['<?xml version="1.0" encoding="UTF-8"?>\n<!DOCTYPE GIFTI SYSTEM "http://localhost:9/gifti.dtd">\n<GIFTI Version="1.0" NumberOfDataArrays="1">' ...
        '<DataArray Intent="NIFTI_INTENT_POINTSET" DataType="NIFTI_TYPE_FLOAT32" ArrayIndexingOrder="RowMajorOrder" Dimensionality="2" Dim0="%d" Dim1="3" Encoding="%s" Endian="LittleEndian">' ...
        '<MetaData><MD><Name><![CDATA[Name]]></Name></MD></MetaData><Data>%s</Data></DataArray></GIFTI>'], n(i), types{i}, data));
    [sXml, s.gii{i}] = in_gii(GiiFile);
end

% ===== LABELS OF BRAINSUITE =====
DfsFile = fullfile(tmpDir, 'subject.svreg.test.dfs');
fid = fopen(DfsFile, 'w');
fwrite(fid, zeros(1, 7), 'int32');
fwrite(fid, 5, 'int32');
fwrite(fid, zeros(1, 5), 'int32');
fwrite(fid, 56, 'int32');
fwrite(fid, [3 3 120 0 7], 'uint16');
fclose(fid);
Write(fullfile(tmpDir, 'brainsuite_labeldescription_test.xml'), ['<labelset><label id="3" color="0xff8000" fullname="L. gyrus"/>' ...
    '<label id="120" color="0x00ff" fullname="background"/></labelset>']);
[s.labels, LabelMap, s.atlas] = in_label_bs(DfsFile);
s.isLabel = [LabelMap.containsKey('3'), LabelMap.containsKey('7')];
s.names  = cell(1, 2);
s.colors = cell(1, 2);
ids = {'3', '120'};
for i = 1:2
    entry = LabelMap.get(ids{i});
    s.names{i}  = entry(1);
    s.colors{i} = entry(2);
    s.colors{i} = s.colors{i}(:)';
end

% ===== GZIP, ZIP =====
GzFile = fullfile(tmpDir, 'volume.mgz');
Write(fullfile(tmpDir, 'volume'), 'content');
gzip(fullfile(tmpDir, 'volume'));
movefile(fullfile(tmpDir, 'volume.gz'), GzFile);
s.isGunzip = [org.brainstorm.file.Unpack.gunzip(GzFile, fullfile(tmpDir, 'volume.mgh')), org.brainstorm.file.Unpack.gunzip(XmlFile, fullfile(tmpDir, 'bad'))];
s.gunzip   = fileread(fullfile(tmpDir, 'volume.mgh'));
ZipFile = fullfile(tmpDir, 'a.zip');
mkdir(fullfile(tmpDir, 'in', 'sub'));
Write(fullfile(tmpDir, 'in', 'sub', 'b.txt'), 'b');
zip(ZipFile, 'sub', fullfile(tmpDir, 'in'));
mkdir(fullfile(tmpDir, 'out'));
s.isUnzip = logical(org.brainstorm.file.Unpack.unzip(ZipFile, fullfile(tmpDir, 'out')));
s.unzip   = fileread(fullfile(tmpDir, 'out', 'sub', 'b.txt'));

% ===== FILTERS OF THE FILES =====
filterDir = fullfile(tmpDir, 'filters');
mkdir(filterDir);
mkdir(fullfile(filterDir, 'sub.ds'));
names = {'a.mat', 'A1.MAT', 'a.nii.gz', 'a.nii', 'data_x.mat', 'b_channel.mat', 'noext', '.hidden', '_data', 'x_data', 'X_DATA', 'x_data.mat', 'xdata', 'data', 'dAtA', 'config'};
for i = 1:length(names)
    Write(fullfile(filterDir, names{i}), 'x');
end
names{end+1} = 'sub.ds';
suffixes = {{'.mat'}, {'.nii', '.gz'}, {'_data'}, {'*'}, {'.folder'}, {'data'}, {'.nii.gz'}, {'.ds'}, {'nii'}, {'.*'}, {'.mat', 'config'}};
s.filters = false(length(names), length(suffixes));
s.expand  = cell(1, length(suffixes));
for j = 1:length(suffixes)
    if usejava('jvm')
        filter = java_create('org.brainstorm.file.BstFileFilter', '[Ljava.lang.String;Ljava.lang.String;Ljava.lang.String;', suffixes{j}, 'Text', 'FORMAT');
    else
        filter = org.brainstorm.file.BstFileFilter(suffixes{j}, 'Text', 'FORMAT');
    end
    for i = 1:length(names)
        s.filters(i,j) = filter.accept(java.io.File(fullfile(filterDir, names{i})));
    end
    s.expand{j} = strrep(file_expand_selection(filter, {filterDir, XmlFile}), tmpDir, '');
end

save(OutFile, '-struct', 's');
if (nargin >= 3)
    ref = load(RefFile);
    fields = fieldnames(ref);
    isOk = cellfun(@(c)isequal(class(s.(c)), class(ref.(c))) && isequal(s.(c), ref.(c)), fields);
    for i = 1:length(fields)
        fprintf('%-12s %s\n', fields{i}, char(string(isOk(i))));
    end
    assert(all(isOk), 'Different from the Java version: %s', strjoin(fields(~isOk), ', '));
    % Damaged data: error, as in the Java version
    Z = Compress(uint8(1:200), tmpDir);
    Z(end) = bitxor(Z(end), 1);
    isError = false;
    try
        dunzip(Z);
    catch
        isError = true;
    end
    assert(isError);
    % Compression for the plugins JSONLab and JNIfTI
    for method = {'zlib', 'gzip', 'base64'}
        [Z, info] = zmat(values, 1, method{1});
        assert(isequal(zmat(Z, info), values), method{1});
    end
    assert(isequal(dunzip(zmat(values, 1, 'zlib')), s.unzipped));
    % List created with an array of objects, as in panel_ssp_selection.m
    jList = javax.swing.JList([org.brainstorm.list.BstListItem('type', '', 'one', 'file.mat'), org.brainstorm.list.BstListItem('', '', 'two', 0)]);
    assert(jList.getModel().getSize() == 2);
    jItem = jList.getModel().getElementAt(0);
    jItem.setName('new');
    assert(strcmp(char(jList.getModel().getElementAt(0).toString()), 'new'));
    % Compared with a new list in panel_stat.m
    jModel = javax.swing.DefaultListModel();
    jModel.addElement(jItem);
    jModel.addElement('text');
    assert(strcmp(char(jModel.toString()), '[new, text]') && strcmp(char(jModel), '[new, text]'));
    disp('All the values are the same.');
end
end


%% ===== WRITE FILE =====
function Write(FileName, text)
    fid = fopen(FileName, 'w', 'n', 'UTF-8');
    fwrite(fid, text, 'char');
    fclose(fid);
end


%% ===== COMPRESS =====
% ZLIB stream, from the file written by gzip.m
function Z = Compress(bytes, tmpDir)
    file = fullfile(tmpDir, 'z');
    fid = fopen(file, 'w');
    fwrite(fid, bytes, 'uint8');
    fclose(fid);
    gzip(file);
    fid = fopen([file '.gz']);
    G = fread(fid, [1 Inf], '*uint8');
    fclose(fid);
    delete(file, [file '.gz']);
    % Header of 10 bytes, followed by the name of the file if the bit 4 is set
    iStart = 11;
    if bitand(G(4), 8)
        iStart = iStart + find(G(iStart:end) == 0, 1);
    end
    a = 1;
    b = 0;
    for x = double(bytes(:)')
        a = mod(a + x, 65521);
        b = mod(b + a, 65521);
    end
    Z = [uint8([120 156]), G(iStart:end-8), typecast(swapbytes(uint32(b * 65536 + a)), 'uint8')];
end
