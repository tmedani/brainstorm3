function h = scatter3(varargin)
% SCATTER3: Same as the function of MATLAB, for the graphics objects of the interface in a web browser (see bst_web_object.m)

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

h = Scatter(varargin, 3);
end

function h = Scatter(args, nDim)
    hAxes = [];
    if (args{1}(1) > 1e5) && isscalar(args{1}) && ishandle(args{1})
        hAxes = args{1};
        args(1) = [];
    end
    if isempty(hAxes)
        hAxes = gca();
    end
    newplot(hAxes);
    data = args(1:nDim);
    args(1:nDim) = [];
    props = {'LineStyle', 'none', 'Marker', 'o'};
    if ~isempty(args) && isnumeric(args{1})
        if ~isempty(args{1})
            props = [props, {'MarkerSize', sqrt(args{1}(1))}];
        end
        args(1) = [];
        if ~isempty(args) && isnumeric(args{1})
            props = [props, {'Color', args{1}(1,:)}];
            args(1) = [];
        end
    end
    while ~isempty(args) && ischar(args{1})
        if ismember(lower(args{1}), {'filled', 'fill'})
            props = [props, {'MarkerFaceColor', 'auto'}]; %#ok<AGROW>
            args(1) = [];
        elseif (length(args{1}) <= 2)
            for c = args{1}
                if any(c == 'rgbcmykw')
                    props = [props, {'Color', c}]; %#ok<AGROW>
                else
                    props = [props, {'Marker', c}]; %#ok<AGROW>
                end
            end
            args(1) = [];
        else
            break;
        end
    end
    h = line(data{:}, 'Parent', hAxes, props{:}, args{:});
end
