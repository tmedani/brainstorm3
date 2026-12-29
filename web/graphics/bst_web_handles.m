function out = bst_web_handles(h, varargin)
% BST_WEB_HANDLES: List of the graphics objects of the interface in a web browser.
%
% USAGE:  obj     = bst_web_handles(h)                     : Object of a handle, [] if it does not exist
%         objs    = bst_web_handles('Many', hList)          : Cell array with the object of each handle ([] if it does not exist)
%         obj     = bst_web_handles('New', Type, hParent)  : New object, without any property
%                   bst_web_handles('Delete', obj)         : Delete the object and its children
%                   bst_web_handles('Dirty', obj)          : The browser does not have the last version of this object
%         objs    = bst_web_handles('TakeDirty')           : Objects that changed, and empty this list
%         handles = bst_web_handles('TakeDeleted')         : Handles deleted, and empty this list
%         sCur    = bst_web_handles('Current')             : Structure with the current figure and the current callback
%                   bst_web_handles('Current', name, h)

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

persistent Objects Root Dirty Deleted Current;
FIRST_HANDLE = 100000;

if isempty(Root)
    Root = bst_web_object();
    Root.Type = 'root';
    Root.P    = bst_web_defaults('root');
    Objects = {};
    Dirty   = {};
    Deleted = [];
    Current = struct('figure', [], 'callbackobject', [], 'callbackfigure', []);
end

% ===== GET OBJECT =====
if isnumeric(h)
    out = [];
    if isscalar(h)
        if (h > FIRST_HANDLE)
            i = double(h) - FIRST_HANDLE;
            if (i <= length(Objects)) && (i == fix(i))
                out = Objects{i};
            end
        elseif (h == 0)
            out = Root;
        end
    end
    return;
end

switch (h)
    case 'Many'
        % One call for a list of handles: much faster than one call for each handle (see bst_web_find.m)
        hList = varargin{1};
        out = cell(1, numel(hList));
        for k = 1:numel(hList)
            i = double(hList(k)) - FIRST_HANDLE;
            if (i >= 1) && (i <= length(Objects)) && (i == fix(i))
                out{k} = Objects{i};
            elseif (hList(k) == 0)
                out{k} = Root;
            end
        end
    case 'New'
        out = bst_web_object();
        out.H      = FIRST_HANDLE + length(Objects) + 1;
        out.Type   = varargin{1};
        out.Parent = varargin{2};
        Objects{end+1} = out;
        objParent = bst_web_handles(out.Parent);
        objParent.Children = [out.H, objParent.Children];
        out.IsDirty  = true;
        Dirty{end+1} = out;
    case 'Delete'
        obj = varargin{1};
        % The callbacks may delete the same object again (figures that are linked)
        obj.IsDeleting = true;
        try
            bst_web_callback(obj.H, 'deletefcn');
        catch ME
            % Same as MATLAB: the object is deleted anyway
            warning('BstWeb:DeleteFcn', 'Error while evaluating DeleteFcn: %s', ME.message);
        end
        hChildren = obj.Children;
        for i = 1:length(hChildren)
            objChild = Objects{hChildren(i) - FIRST_HANDLE};
            if ~isempty(objChild) && ~objChild.IsDeleting
                bst_web_handles('Delete', objChild);
            end
        end
        objParent = bst_web_handles(obj.Parent);
        if ~isempty(objParent) && ~objParent.IsDeleting
            objParent.Children(objParent.Children == obj.H) = [];
            % The limits of the axes may change
            if strcmp(objParent.Type, 'axes') || strcmp(objParent.Type, 'hggroup') || strcmp(objParent.Type, 'hgtransform')
                bst_web_handles('Dirty', objParent);
            end
        end
        Objects{obj.H - FIRST_HANDLE} = [];
        % If the parent is deleted, the browser deletes its children
        if obj.IsSent && (isempty(objParent) || ~objParent.IsDeleting)
            Deleted(end+1) = obj.H;
        end
        if isequal(Current.figure, obj.H)
            Current.figure = [];
        end
    case 'Dirty'
        if ~varargin{1}.IsDirty
            varargin{1}.IsDirty = true;
            Dirty{end+1} = varargin{1};
        end
    case 'TakeDirty'
        out   = Dirty;
        Dirty = {};
    case 'TakeDeleted'
        out     = Deleted;
        Deleted = [];
    case 'Current'
        if ~isempty(varargin)
            Current.(varargin{1}) = varargin{2};
        end
        out = Current;
end
