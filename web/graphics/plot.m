function h = plot(varargin)
% PLOT: Same as the function of MATLAB, for the graphics objects of the interface in a web browser (see bst_web_object.m)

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
is3D = ~isempty(args) && ischar(args{end}) && strcmp(args{end}, '-plot3');
if is3D
    args(end) = [];
end
hAxes = [];
if ~isempty(args) && isnumeric(args{1}) && isscalar(args{1}) && (args{1} > 1e5) && ishandle(args{1})
    hAxes = args{1};
    args(1) = [];
end
iParent = find(cellfun(@(c)ischar(c) && strcmpi(c, 'parent'), args), 1);
if ~isempty(iParent)
    hAxes = args{iParent + 1};
    args(iParent + (0:1)) = [];
end
if isempty(hAxes)
    hAxes = gca();
end
if is3D
    bst_web_newplot(hAxes, '3D');
else
    bst_web_newplot(hAxes, '2D');
end
h = zeros(0, 1);
nDim = 2 + is3D;
while ~isempty(args) && isnumeric(args{1})
    % Coordinates
    nData = find(~cellfun(@isnumeric, [args, {''}]), 1) - 1;
    nData = min(nData, nDim);
    data = cellfun(@double, args(1:nData), 'UniformOutput', 0);
    args(1:nData) = [];
    if (nData == 1)
        if isvector(data{1})
            data = {1:numel(data{1}), data{1}};
        else
            data = {1:size(data{1}, 1), data{1}};
        end
    end
    % Style
    props = {};
    if ~isempty(args) && ischar(args{1})
        style = GetStyle(args{1});
        if ~isempty(style)
            props = style;
            args(1) = [];
        end
    end
    % Properties: for all the lines
    if ~isempty(args) && ischar(args{1})
        props = [props, args]; %#ok<AGROW>
        args  = {};
    end
    % One line for each column
    nLines = 1;
    if ~isvector(data{2})
        if isvector(data{1}) && (numel(data{1}) ~= size(data{2}, 1))
            data{2} = data{2}';
        end
        nLines = size(data{2}, 2);
    end
    for i = 1:nLines
        xyz = cell(1, length(data));
        for k = 1:length(data)
            if isvector(data{k})
                xyz{k} = data{k}(:)';
            else
                xyz{k} = data{k}(:,i)';
            end
        end
        h(end+1,1) = line(xyz{:}, props{:}, 'Parent', hAxes); %#ok<AGROW>
    end
end
end

% Example: 'r--o'
function props = GetStyle(str)
    props = {};
    rest  = str;
    [lineStyle, marker, color] = deal('');
    for style = {'--', '-.', '-', ':'}
        i = strfind(rest, style{1});
        if ~isempty(i)
            lineStyle = style{1};
            rest(i(1) + (0:length(lineStyle)-1)) = [];
            break;
        end
    end
    for c = rest
        if any(c == '+o*.xsd^v><ph')
            marker = c;
        elseif any(c == 'rgbcmykw')
            color = c;
        else
            return;
        end
    end
    if ~isempty(marker) && isempty(lineStyle)
        lineStyle = 'none';
    end
    if ~isempty(lineStyle), props = [props, {'LineStyle', lineStyle}]; end
    if ~isempty(marker),    props = [props, {'Marker', marker}];       end
    if ~isempty(color),     props = [props, {'Color', color}];         end
end
