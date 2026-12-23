classdef KeyEvent
% KEYEVENT: Stand-in for java.awt.event.KeyEvent when MATLAB runs without Java (web interface).
% Same values as in Java. Only the keys used in the Brainstorm menus.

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

properties (Constant)
    SHIFT_MASK = 1;
    CTRL_MASK  = 2;
    ALT_MASK   = 8;
    VK_A = 65;
    VK_B = 66;
    VK_C = 67;
    VK_D = 68;
    VK_E = 69;
    VK_F = 70;
    VK_G = 71;
    VK_H = 72;
    VK_I = 73;
    VK_J = 74;
    VK_K = 75;
    VK_L = 76;
    VK_M = 77;
    VK_N = 78;
    VK_O = 79;
    VK_P = 80;
    VK_Q = 81;
    VK_R = 82;
    VK_S = 83;
    VK_T = 84;
    VK_U = 85;
    VK_V = 86;
    VK_W = 87;
    VK_X = 88;
    VK_Y = 89;
    VK_Z = 90;
    VK_F1     = 112;
    VK_F2     = 113;
    VK_F3     = 114;
    VK_F4     = 115;
    VK_F5     = 116;
    VK_ENTER  = 10;
    VK_ESCAPE = 27;
    VK_SPACE  = 32;
    VK_DELETE = 127;
    VK_0 = 48;
    VK_1 = 49;
    VK_2 = 50;
    VK_3 = 51;
    VK_4 = 52;
    VK_5 = 53;
    VK_6 = 54;
    VK_7 = 55;
    VK_8 = 56;
    VK_9 = 57;
    VK_NUMPAD0 = 96;
    VK_NUMPAD1 = 97;
    VK_NUMPAD2 = 98;
    VK_NUMPAD3 = 99;
    VK_NUMPAD4 = 100;
    VK_NUMPAD5 = 101;
    VK_NUMPAD6 = 102;
    VK_NUMPAD7 = 103;
    VK_NUMPAD8 = 104;
    VK_NUMPAD9 = 105;
    VK_F6 = 117;
    VK_F7 = 118;
    VK_F8 = 119;
    VK_F9 = 120;
    VK_F10 = 121;
    VK_F11 = 122;
    VK_F12 = 123;
    VK_BACK_SPACE = 8;
    VK_TAB = 9;
    VK_SHIFT = 16;
    VK_CONTROL = 17;
    VK_ALT = 18;
    VK_PAGE_UP = 33;
    VK_PAGE_DOWN = 34;
    VK_END = 35;
    VK_HOME = 36;
    VK_LEFT = 37;
    VK_UP = 38;
    VK_RIGHT = 39;
    VK_DOWN = 40;
    VK_MINUS = 45;
    VK_EQUALS = 61;
    VK_ADD = 107;
    VK_SUBTRACT = 109;
    VK_PLUS = 521;
end
end
