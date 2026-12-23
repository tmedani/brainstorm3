function [fileName, filePath, iFilter] = uiputfile(filters, wndTitle, defaultFile)
% UIPUTFILE: Selection of a file to save.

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

if (nargin < 1) || isempty(filters)
    filters = {'*.*', 'All files (*.*)'};
elseif ischar(filters)
    filters = {filters, filters};
end
if (size(filters, 2) == 1)
    filters = [filters, filters];
end
% Brainstorm uses only the end of the file names
for i = 1:size(filters, 1)
    filters{i,1} = regexprep(strsplit(filters{i,1}, ';'), '^\s*\*(\.\*$)?', '');
    if any(cellfun(@isempty, filters{i,1}))
        filters{i,1} = {'*'};
    end
    filters{i,3} = 'ALL';
end
if (nargin < 2)
    wndTitle = 'Select file to write';
end
if (nargin < 3)
    defaultFile = '';
end
[fileName, filePath, iFilter] = deal(0);
file = java_getfile('save', wndTitle, defaultFile, 'single', 'files', filters, 1);
if isempty(file)
    return;
end
iFilter = 1;
[filePath, fBase, fExt] = bst_fileparts(file);
fileName = [fBase, fExt];
end
