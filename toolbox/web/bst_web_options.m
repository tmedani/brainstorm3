function bst_web_options()
% BST_WEB_OPTIONS: Preferences of Brainstorm in the web interface: same panel as in the desktop interface (panel_options.m).
%
% USAGE:  bst_web_options()
%
% DESCRIPTION:
%     Only the options that have no effect in a web browser are not displayed.
%     They keep their value: the desktop interface uses the same preferences.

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

if ~isempty(bst_get('Panel', 'Preferences'))
    return;
end
bstPanel = panel_options('CreatePanel');
jPanel = get(bstPanel, 'jHandle');
Hide(jPanel, {'Use smooth Matlab graphics', 'Use cross platform Java Look and Feel', 'OpenGL rendering', 'Interface scaling (%)'});
% Same question as in panel_options.m. MATLAB must start again without its windows: done by the page.
jButton = Find(jPanel, 'Reset');
if ~isempty(jButton)
    java_setcb(jButton, 'ActionPerformedCallback', @(h,ev)bst_call(@ResetBrainstorm));
end
% Returns when this window is closed
gui_show(bstPanel, 'JavaWindow', 'Brainstorm preferences', [], 1, 0, 0);
end


function Hide(jParent, titles)
    for i = 1:length(jParent.Items)
        jComp = jParent.Items{i};
        if ismember(GetTitle(jComp), titles)
            jComp.setVisible(0);
        else
            Hide(jComp, titles);
        end
    end
end

function jFound = Find(jParent, title)
    jFound = [];
    for i = 1:length(jParent.Items)
        jComp = jParent.Items{i};
        if isa(jComp, 'javax.swing.JButton') && strcmp(GetTitle(jComp), title)
            jFound = jComp;
        else
            jFound = Find(jComp, title);
        end
        if ~isempty(jFound)
            return;
        end
    end
end

% Text of the control, or title of the border
function title = GetTitle(jComp)
    title = char(jComp.Text);
    if isempty(title) && ~isempty(jComp.Border) && strcmp(jComp.Border.Type, 'titled')
        title = strtrim(char(jComp.Border.Title));
    end
end

function ResetBrainstorm()
    isConfirm = java_dialog('confirm', ...
        ['You are about to reinitialize your Brainstorm installation, this will:' 10 10 ...
         ' - Detach all the protocols from the database (without deleting any file)' 10 ...
         ' - Reset all the Brainstorm and processes preferences' 10 ...
         ' - Close Brainstorm: click on "Start again" in the page' 10 10 ...
         'Reset Brainstorm now?' 10 10], ...
        'Reset Brainstorm');
    if isConfirm
        gui_hide('Preferences');
        bst_web('Reset');
    end
end
