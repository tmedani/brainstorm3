function [fileName, filePath, iFilter] = uigetfile(filters, wndTitle, defaultFile, varargin)
% UIGETFILE: Selection of a file to open.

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
    wndTitle = 'Select file to open';
end
if (nargin < 3)
    defaultFile = '';
end
mode = 'single';
if (length(varargin) >= 2) && strcmpi(varargin{1}, 'MultiSelect') && isequal(varargin{2}, 'on')
    mode = 'multiple';
end
[fileName, filePath, iFilter] = deal(0);
files = java_getfile('open', wndTitle, defaultFile, mode, 'files', filters, 1);
if isempty(files)
    return;
end
iFilter = 1;
files   = cellstr(files);
[filePath, fBase, fExt] = cellfun(@bst_fileparts, files, 'UniformOutput', 0);
fileName = cellfun(@(a,b)[a,b], fBase, fExt, 'UniformOutput', 0);
filePath = filePath{1};
if (length(fileName) == 1)
    fileName = fileName{1};
end
end
