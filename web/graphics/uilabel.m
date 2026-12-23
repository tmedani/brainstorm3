function h = uilabel(hParent, varargin)
% UILABEL: Virtual label: a text control.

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

args = varargin;
isRemoved = false(1, length(args));
for i = 1:2:length(args)
    switch lower(args{i})
        case 'text'
            args{i}   = 'String';
            args{i+1} = str_striptag(regexprep(args{i+1}, '<(BR|br)/?>', char(10)));
        case {'interpreter', 'wordwrap'}
            isRemoved(i + (0:1)) = true;
    end
end
h = uicontrol(hParent, 'Style', 'text', 'HorizontalAlignment', 'left', 'BackgroundColor', get(ancestor(hParent, 'figure'), 'Color'), args{~isRemoved});
end
