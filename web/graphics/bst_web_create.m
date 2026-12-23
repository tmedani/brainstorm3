function h = bst_web_create(objType, args, hParent)
% BST_WEB_CREATE: Create a graphics object, see bst_web_object.m
%
% USAGE:  h = bst_web_create(objType, args)          : Parent defined in the properties, or current axes / current figure
%         h = bst_web_create(objType, args, hParent)
%
% INPUT:
%    - args : Cell array {name1, value1, name2, value2...}, structures of properties are accepted too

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

% Structures of properties
i = 1;
while (i <= length(args))
    if isstruct(args{i})
        names = fieldnames(args{i});
        list  = [names, struct2cell(args{i})]';
        args  = [args(1:i-1), list(:)', args(i+1:end)];
        i = i + 2 * length(names);
    else
        i = i + 2;
    end
end
if mod(length(args), 2)
    error('BstWeb:InvalidArguments', 'Invalid parameter/value pair arguments.');
end
P = bst_web_defaults(objType);
names = cell(1, length(args) / 2);
for i = 1:length(names)
    names{i} = lower(char(args{2*i-1}));
    if ~isfield(P, names{i}) && ~strcmp(names{i}, 'parent')
        if (length(names{i}) >= 3) && strncmp(names{i}, 'parent', length(names{i}))
            names{i} = 'parent';
        else
            names{i} = bst_web_name(P, names{i});
        end
    end
end
% Parent
iParent = find(strcmp(names, 'parent'), 1, 'last');
if ~isempty(iParent)
    hParent = args{2*iParent};
elseif (nargin < 3) || isempty(hParent)
    switch (objType)
        case 'figure'
            hParent = 0;
        case {'axes', 'uicontrol', 'uipanel', 'uimenu', 'uitoolbar', 'hgjavacomponent', 'legend'}
            hParent = gcf();
        otherwise
            hParent = gca();
    end
end
if isempty(bst_web_handles(hParent))
    error('BstWeb:InvalidHandle', 'Invalid parent.');
end
% Create object
obj = bst_web_handles('New', objType, double(hParent));
obj.P = P;
h = obj.H;
% The units first: they define the meaning of the position
[tmp, order] = sort(~ismember(names, {'units', 'fontunits'})); %#ok<ASGLU>
for i = order
    if ~strcmp(names{i}, 'parent')
        bst_web_setprop(obj, names{i}, args{2*i});
    end
end
% Lines without color: next color of the axes
if strcmp(objType, 'line')
    objAxes = bst_web_handles(ancestor(h, 'axes'));
    if ~isempty(objAxes)
        obj.P.seriesindex = objAxes.P.nextseriesindex;
        objAxes.P.nextseriesindex = objAxes.P.nextseriesindex + 1;
        bst_web_setprop(obj, 'colormode', obj.P.colormode);
    end
end
% Current objects
switch (objType)
    case 'figure'
        bst_web_handles('Current', 'figure', h);
    case 'axes'
        objFig = bst_web_handles(ancestor(h, 'figure'));
        objFig.P.currentaxes = h;
end
if ~isempty(obj.P.createfcn)
    bst_web_callback(h, 'createfcn');
end
