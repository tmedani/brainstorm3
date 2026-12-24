function test_connection(BstDir, Port)
% TEST_CONNECTION: Messages of bst_web.m to the gateway, and connection that breaks in the middle of a message.
%
% USAGE:  test_connection(BstDir, Port)
%
% INPUT:
%    - BstDir : Folder of brainstorm.m
%    - Port   : Port of tests/api/connection.test.js, that reads the first message and then closes the connection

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

cd(BstDir);
brainstorm('setpath');
t = tcpclient('127.0.0.1', Port, 'Timeout', 10);
configureTerminator(t, 'LF');
bst_web('Connection', t);

% ===== HEADER, THEN EACH ARRAY =====
[desc1, bin] = bst_web_draw('AddArray', {}, single([1.5 -2; 0 4]));
[desc2, bin] = bst_web_draw('AddArray', bin, uint8(1:8));
bst_web('Write', struct('id', 1, 'values', desc1, 'list', desc2, 'bytes', sum(cellfun(@length, bin))), bin);
Check(~isempty(bst_web('Connection')), 'The connection stays open');

% ===== CONNECTION THAT BREAKS =====
isError = false;
try
    % The first messages can still be in the memory of the system
    for i = 1:20
        bst_web('Write', struct('id', 2, 'bytes', 1e7), {zeros(1, 1e7, 'uint8')});
        pause(0.05);
    end
catch
    isError = true;
end
Check(isError, 'Error of the message');
Check(isempty(bst_web('Connection')), 'The connection is closed: nothing can be written after an incomplete message');
bst_web('Send', 'progress', struct('text', 'Next message: ignored'));
identifier = '';
try
    bst_web('Read');
catch ME
    identifier = ME.identifier;
end
Check(strcmp(identifier, 'BstWeb:NoGateway'), 'No more commands');
disp('test_connection: OK');
end


%% ===== CHECK =====
function Check(isOk, message)
    if ~isOk
        error(['Test failed: ' message]);
    end
end
