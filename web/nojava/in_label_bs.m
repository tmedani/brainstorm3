function [VertexLabelIds, LabelMap, AtlasName] = in_label_bs(FileName)
% IN_LABEL_BS: Same as toolbox/io/in_label_bs.m, without Java (web interface).
%
% USAGE:  [VertexLabelIds, LabelMap, AtlasName] = in_label_bs(FileName)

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

% Name of the atlas
AtlasName = FileName(strfind(FileName, '.svreg.') + 7 : strfind(FileName, '.dfs') - 1);
% Names and colors of the labels
XmlFile = file_find(bst_fileparts(FileName), ['brainsuite_labeldescription*', AtlasName, '.xml']);
if isempty(XmlFile)
    fprintf(1, 'BST> For Atlas %s could not find XML label description file brainsuite_labeldescription.xml\n', AtlasName);
    fprintf(1, 'BST> Only label Ids will be used for this atlas without label names\n');
    LabelMap = [];
else
    LabelMap = GetLabelMap(XmlFile);
end
VertexLabelIds = get_vertex_label_ids(FileName);
end


%% ===== GET NAMES AND COLORS =====
% LabelMap.get(id): entry(1) is the name, entry(2) is the color
function LabelMap = GetLabelMap(XmlFile)
    LabelMap = java.util.Hashtable();
    labels = matlab.io.xml.dom.Parser().parseFile(XmlFile).getElementsByTagName('label');
    for i = 0:(labels.getLength() - 1)
        node = labels.item(i);
        % Color: 0xRRGGBB
        colorHex = pad(char(node.getAttribute('color')), 8, 'right', '0');
        color = [hex2dec(colorHex(3:4)), hex2dec(colorHex(5:6)), hex2dec(colorHex(7:8))] ./ 255;
        labelName = char(node.getAttribute('fullname'));
        if strncmp(labelName, 'L.', 2) || strncmp(labelName, 'R.', 2)
            labelName = labelName(4:end);
        end
        LabelMap.put(char(node.getAttribute('id')), containers.Map({1, 2}, {labelName, color}));
    end
end


%% ===== READ LABELS =====
function Labels = get_vertex_label_ids(s)
    fid=fopen(s,'r');
    if (fid<0) 
        error('Unable to read surface: %s',s);
    end

    %% ===== Read number of vertices in surface and labels =====
    fseek(fid, 28, -1); % Skip to nVertices
    nVertices = fread(fid,1,'int32');
    fseek(fid, 20, 0); % Skip to labelOffset
    LabelOffset = fread(fid,1,'int32');

    if (LabelOffset > 0)
        fseek(fid, LabelOffset, -1);
        Labels = fread(fid, nVertices,'uint16');
    else
        error('Surface does not have label attributes');
    end
    fclose(fid);
end
