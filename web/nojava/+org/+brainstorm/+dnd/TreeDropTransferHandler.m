classdef TreeDropTransferHandler < handle
% TREEDROPTRANSFERHANDLER: Files dropped in a list of files to process (web interface).
%
% USAGE:  isOk = importData(jTree, bstNodes)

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

methods
    % Same as TreeDropTransferHandler.java
    function isOk = importData(~, jTree, bstNodes)
        ACCEPTED = {'studydbsubj', 'studydbcond', 'study', 'studysubject', 'data', 'datalist', 'results', 'resultslist', 'link', ...
            'timefreq', 'spectrum', 'matrix', 'matrixlist', 'pdata', 'presults', 'ptimefreq', 'pspectrum', 'pmatrix', 'rawdata', 'rawcondition'};
        isOk = false;
        newNodes = cell(1, length(bstNodes));
        for i = 1:length(bstNodes)
            newNodes{i} = bstNodes(i).clone();
            nodeType = lower(newNodes{i}.Type);
            if ismember(nodeType, ACCEPTED)
                newNodes{i}.Comment = str_remove_parenth(newNodes{i}.Comment, '[');
            % Folder: name of the subject and of the folder
            elseif ismember(nodeType, {'condition', 'folder'})
                newNodes{i}.Comment = newNodes{i}.FileName;
            else
                return;
            end
            newNodes{i}.Marked  = false;
            newNodes{i}.Comment = [newNodes{i}.Comment, '      '];
        end
        for i = 1:length(newNodes)
            jTree.Root.add(newNodes{i});
        end
        jTree.refresh();
        isOk = true;
    end
end
end
