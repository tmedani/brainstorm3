function res = bst_web_find(isVisible, varargin)
% BST_WEB_FIND: Search graphics objects, see findobj.m and findall.m
%
% USAGE:  res = bst_web_find(isVisible, hList=0, '-depth', d, name1, value1, ...)
%
% INPUT:
%    - isVisible : If 1, ignore the objects with the property HandleVisibility = 'off'
%    - Between the conditions: '-and', '-or', '-not'. Other conditions: '-regexp', '-property', 'flat'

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
hList = 0;
% Same as MATLAB: findobj does not return the hidden objects, except if it is asked with the properties of the root
root = bst_web_handles(0);
isVisible = isVisible && ~strcmpi(root.P.showhiddenhandles, 'on');
if ~isempty(args) && isnumeric(args{1})
    hList = args{1}(:)';
    args(1) = [];
end
% Read conditions: list of {operator, name, value, isRegexp}
maxDepth = Inf;
tests    = cell(0, 5);
nextOp   = 'and';
isNot    = false;
isRegexp = false;
i = 1;
while (i <= length(args))
    name = args{i};
    % Structure of properties
    if isstruct(name)
        names = fieldnames(name);
        for k = 1:length(names)
            tests(end+1,:) = {'and', false, lower(names{k}), name.(names{k}), false}; %#ok<AGROW>
        end
        i = i + 1;
        continue;
    end
    switch lower(name)
        case '-depth',   maxDepth = args{i+1};  i = i + 2;  continue;
        case 'flat',     maxDepth = 0;          i = i + 1;  continue;
        case '-and',     nextOp = 'and';        i = i + 1;  continue;
        case '-or',      nextOp = 'or';         i = i + 1;  continue;
        case '-not',     isNot = ~isNot;        i = i + 1;  continue;
        case '-regexp',  isRegexp = true;       i = i + 1;  continue;
        case '-property'
            tests(end+1,:) = {nextOp, isNot, lower(args{i+1}), [], NaN}; %#ok<AGROW>
        otherwise
            if (i == length(args))
                error('BstWeb:InvalidArguments', 'Invalid parameter/value pair arguments.');
            end
            tests(end+1,:) = {nextOp, isNot, lower(name), args{i+1}, isRegexp}; %#ok<AGROW>
    end
    nextOp = 'and';
    isNot  = false;
    i = i + 2;
end
nTests = size(tests, 1);
res  = zeros(1, 100);
nRes = 0;
% Depth first, without recursion: each object before its children, the children in the order of the list.
% The objects of a list of handles are read in one call: findobj is called very often (event bar of the recordings)
stackObj = fliplr(bst_web_handles('Many', hList));
stackDep = zeros(1, length(stackObj));
n = length(stackObj);
while (n > 0)
    obj   = stackObj{n};
    depth = stackDep(n);
    n = n - 1;
    if isempty(obj) || (isVisible && (depth > 0) && strcmp(obj.P.handlevisibility, 'off'))
        continue;
    end
    if IsMatch(obj)
        nRes = nRes + 1;
        res(nRes) = obj.H;
    end
    if (depth < maxDepth) && ~isempty(obj.Children)
        objChildren = bst_web_handles('Many', obj.Children);
        k = length(objChildren);
        stackObj(n+1:n+k) = objChildren(end:-1:1);
        stackDep(n+1:n+k) = depth + 1;
        n = n + k;
    end
end
% Column vector, as in MATLAB. Empty: [] (0x0) can be used with isempty() and concatenated
if (nRes == 0)
    res = [];
else
    res = unique(res(1:nRes), 'stable')';
end

    function isOk = IsMatch(obj)
        % "or" has a lower priority than "and"
        isOk = true;
        for k = 1:nTests
            if strcmp(tests{k,1}, 'or')
                if isOk && (k > 1)
                    return;
                end
                isOk = true;
            end
            if isOk
                isOk = xor(tests{k,2}, IsEqual(obj, tests{k,3}, tests{k,4}, tests{k,5}));
            end
        end
    end
end

function isOk = IsEqual(obj, name, value, isRegexp)
    isOk = false;
    P = obj.P;
    if strcmp(name, 'type')
        % MATLAB accepts also the short name "surf"
        isOk = strcmpi(obj.Type, value) || (strcmp(obj.Type, 'surface') && strcmpi(value, 'surf'));
        return;
    elseif strcmp(name, 'parent')
        isOk = isequal(obj.Parent, value);
        return;
    end
    if ~isfield(P, name)
        name = bst_web_name(P, name);
        if ~isfield(P, name)
            return;
        end
    end
    if isnan(isRegexp)
        isOk = true;
        return;
    end
    current = P.(name);
    if isRegexp
        isOk = ischar(current) && ~isempty(regexp(current, value, 'once'));
    elseif ischar(current) && ischar(value)
        isOk = strcmp(current, value);
    elseif strcmp(name, 'tag') || (ischar(current) ~= ischar(value) && isempty(strfind(name, 'color')))
        isOk = false;
    else
        isOk = isequal(bst_web_getprop(obj, name), value);
    end
end
