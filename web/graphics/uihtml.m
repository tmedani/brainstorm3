function h = uihtml(varargin)
% UIHTML: Formatted text in a figure of the web interface
%
% USAGE:  h = uihtml(hFig, 'HTMLSource', text, Property, Value, ...)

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
hParent = [];
if ~isempty(args) && ~ischar(args{1})
    hParent = args{1};
    args(1) = [];
end
if isempty(hParent)
    hParent = gcf();
end
% Text: same as a label of Brainstorm
source = '';
iSource = find(strcmpi(args(1:2:end), 'HTMLSource'), 1) * 2 - 1;
if ~isempty(iSource)
    source = args{iSource + 1};
    args(iSource + (0:1)) = [];
end
jLabel = javax.swing.JLabel(['<HTML>', source]);
jLabel.setVerticalAlignment(javax.swing.JLabel.TOP);
[jLabel, h] = javacomponent(jLabel, [0 0 100 100], hParent); %#ok<ASGLU>
set(h, 'BackgroundColor', get(ancestor(hParent, 'figure'), 'Color'), args{:});
end
