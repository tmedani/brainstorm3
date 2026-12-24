function test_open(part)
% TEST_OPEN: Brainstorm is already open: messages of the desktop version and of the web version, see bst_web_open.m
%
% USAGE:  test_open('file')    : Content of is_started.txt. MATLAB without Java, after bst_web('Init')
%         test_open('messages'): MATLAB with Java: "brainstorm web" displays its messages in this Command Window
%         test_open('desktop') : MATLAB with Java and a display, while the web version is open with the same BST_WEB_HOME
%
% For the second part, the program that opens the web browser must write its address in the file $BST_TEST_LINKS.

% Authors: Takfarinas Medani, 2026

    switch (part)
        case 'file',    TestFile();
        case 'desktop', TestDesktop();
        case 'messages', TestMessages();
    end
    fprintf('OK     test_open %s\n', part);
end


function TestFile()
    startFile = fullfile(bst_get('BrainstormUserDir'), 'is_started.txt');
    % This MATLAB
    str = fileread(startFile);
    assert(~isempty(strfind(str, sprintf('Process: %d (web browser)', feature('getpid')))), str);
    old = str;
    cleanup = onCleanup(@()WriteFile(startFile, old));
    host = bst_web_open('GetHostName');
    % A MATLAB that is open: the parent of this one, or this one with another number
    [status, pid] = system('sleep 0.1 & echo $!'); %#ok<ASGLU>
    pause(0.5);
    Check(startFile, sprintf('Brainstorm started: 01-Jan-2026\nHost: %s / 1.2.3.4 (Linux)\nProcess: %d (desktop version)\n', host, str2double(pid)), 'closed', 'desktop version');
    other = str2double(getenv('BST_TEST_PID'));
    if ~isnan(other)
        today = datestr(now);
        WriteFile(startFile, sprintf('Brainstorm started: %s\nHost: %s (Linux)\nProcess: %d (desktop version)\n', today, upper(host), other));
        s = bst_web_open('ReadStart');
        assert(isequal({s.state, s.name, s.date, s.pid}, {'open', 'desktop version', today, other}), jsonencode(s));
        % Another MATLAB has now the number of the one that stopped: it started after this date
        Check(startFile, sprintf('Brainstorm started: 01-Jan-2026\nHost: %s (Linux)\nProcess: %d (desktop version)\n', host, other), 'closed', 'desktop version');
        % Two windows: the file still shows the other one when this one is closed
        WriteFile(startFile, sprintf('Brainstorm started: %s\nHost: %s (Linux)\nProcess: %d (desktop version)\n', today, host, other));
        bst_web_open('ReadStart');
        WriteFile(startFile, [sprintf('Brainstorm started: %s\nHost: %s (Linux)\n', datestr(now), host), bst_web_open('StartText')]);
        s = bst_web_open('ReadStart');
        assert(isequal({s.state, s.pid}, {'open', other}), jsonencode(s));
        assert(bst_web_open('RemoveStart', startFile));
        assert(isempty(strfind(fileread(startFile), sprintf(' %d ', feature('getpid')))), fileread(startFile));
        s = bst_web_open('ReadStart');
        assert(isequal({s.state, s.name, s.date, s.pid}, {'open', 'desktop version', today, other}), jsonencode(s));
        % Only this one: the file can be deleted
        WriteFile(startFile, sprintf('Brainstorm started: %s\nHost: %s (Linux)\nProcess: %d (web browser)\n', today, host, feature('getpid')));
        assert(~bst_web_open('RemoveStart', startFile));
        Check(startFile, sprintf('Brainstorm started: 01-Jan-2026\nHost: other.edu / 1.2.3.4 (Linux)\nProcess: %d (desktop version)\n', other), 'unknown', 'desktop version');
        % Too old: the file can be deleted
        assert(~bst_web_open('RemoveStart', startFile));
        % Same home folder on another computer: it stays in the file when Brainstorm starts here, and when it is closed
        WriteFile(startFile, sprintf('Brainstorm started: %s\nHost: other.edu / 1.2.3.4 (Linux)\nProcess: 77 (desktop version)\nAlso open: 78 (web browser) %s\n', today, today));
        s = bst_web_open('ReadStart');
        assert(isequal({s.state, s.host, s.pid}, {'unknown', 'other.edu', 77}), jsonencode(s));
        WriteFile(startFile, [sprintf('Brainstorm started: %s\nHost: %s (Linux)\n', today, host), bst_web_open('StartText')]);
        assert(length(strfind(fileread(startFile), ' on other')) == 2, fileread(startFile));
        assert(bst_web_open('RemoveStart', startFile));
        s = bst_web_open('ReadStart');
        assert(isequal({s.state, s.host, s.pid, s.date}, {'unknown', 'other', 77, today}), [jsonencode(s) 10 fileread(startFile)]);
        assert(isempty(strfind(fileread(startFile), sprintf(' %d ', feature('getpid')))), fileread(startFile));
        % Disk full or folder that cannot be written: the other ones are still in the file
        if ~ispc
            text = fileread(startFile);
            userDir = fileparts(startFile);
            fileattrib(userDir, '-w', 'u');
            isKept = bst_web_open('RemoveStart', startFile);
            fileattrib(userDir, '+w', 'u');
            assert(isKept && strcmp(fileread(startFile), text));
        end
    end
    % Written by a version without the process
    Check(startFile, sprintf('Brainstorm started: 01-Jan-2026\nUser: me\nHost: Unknown (GLNXA64)\n'), 'unknown', '');
    assert(~bst_web_open('RemoveStart', startFile));
    delete(startFile);
    s = bst_web_open('ReadStart');
    assert(strcmp(s.state, 'none'));
    assert(~bst_web_open('RemoveStart', startFile));
    % Names of folders with special characters
    if ~ispc
        for name = {'a b', 'a$HOME', 'a`id`', 'a$(id)', 'it''s', 'a"b'}
            [status, str] = system(['printf %s ' bst_web('Quote', name{1})]); %#ok<ASGLU>
            assert(strcmp(str, name{1}), str);
        end
    end
end

function Check(startFile, str, state, name)
    WriteFile(startFile, str);
    s = bst_web_open('ReadStart');
    assert(isequal({s.state, s.name, s.date}, {state, name, '01-Jan-2026'}), jsonencode(s));
end

function WriteFile(fileName, str)
    fid = fopen(fileName, 'w');
    fwrite(fid, str);
    fclose(fid);
end


function TestDesktop()
    linkFile = getenv('BST_TEST_LINKS');
    BstDir = fileparts(which('brainstorm'));
    % "Cancel", then "Open the page": the desktop version does not start
    for button = {'Cancel', 'Open the page'}
        if exist(linkFile, 'file'), delete(linkFile); end
        t = timer('StartDelay', 2, 'Period', 1, 'ExecutionMode', 'fixedSpacing', 'TimerFcn', @(h,ev)ClickButton(h, button{1}));
        start(t);
        brainstorm start local;
        text = t.UserData;
        delete(t);
        assert(~isempty(strfind(text, 'already open in your web browser')) && ~isempty(regexp(text, 'http://127\.0\.0\.1:\d+', 'once')), text);
        assert(~isappdata(0, 'BrainstormRunning'), 'Started');
        pause(1);
        if strcmp(button{1}, 'Cancel')
            assert(~exist(linkFile, 'file'), 'Page opened');
        else
            assert(~isempty(regexp(fileread(linkFile), 'http://127\.0\.0\.1:\d+/#open(=|%3D)[0-9a-f]+', 'once')), 'No page');
        end
    end
    % A second "brainstorm web" opens the same page
    delete(linkFile);
    str = evalc('brainstorm web local');
    assert(~isempty(strfind(str, 'is open in the web browser')) && isempty(strfind(str, 'Starting')), str);
    pause(1);
    assert(exist(linkFile, 'file') == 2);
    % Without window: only a message
    cd(BstDir);
    str = evalc('brainstorm server local');
    assert(~isempty(strfind(str, 'already open in your web browser')), str);
    assert(isappdata(0, 'BrainstormRunning'));
    brainstorm stop;
end

function TestMessages()
    userDir = bst_get('BrainstormUserDir');
    diaryFile = [tempname '.txt'];
    diary(diaryFile);
    brainstorm web local;
    % This MATLAB is free during the start
    WaitText(diaryFile, 'Brainstorm: http://127\.0\.0\.1:\d+/#key=', 40);
    WaitText(diaryFile, 'BST> Loading current protocol', 60);
    if ~ispc
        [status, res] = system(['ls -l "' fullfile(userDir, 'web_messages.log') '"']); %#ok<ASGLU>
        assert(strncmp(res, '-rw-------', 10), res);
    end
    % The end is also displayed, and then the file is not read anymore
    pid = regexp(fileread(fullfile(userDir, 'web_is_open.json')), '"pid":(\d+)', 'tokens', 'once');
    system(['kill -INT ' pid{1}]);
    pause(2);
    assert(exist(fullfile(userDir, 'web_is_open.json'), 'file') == 2, 'Ctrl+C must not stop the web version');
    system(['kill ' pid{1}]);
    WaitText(diaryFile, 'Brainstorm is closed\.', 60);
    pause(2);
    t = timerfindall('Name', 'BrainstormWebMessages');
    assert(isempty(t) || strcmp(t.Running, 'off'), 'Still reading');
    diary off;
end

function WaitText(fileName, pattern, delay)
    for i = 1:2*delay
        pause(0.5);
        diary off;
        str = fileread(fileName);
        diary(fileName);
        if ~isempty(regexp(str, pattern, 'once'))
            return;
        end
    end
    error('Not displayed: %s', pattern);
end


function ClickButton(t, name)
    windows = java.awt.Window.getWindows();
    for i = 1:length(windows)
        if windows(i).isVisible() && isa(windows(i), 'javax.swing.JDialog')
            [jButton, text] = Find(windows(i).getContentPane(), name, '');
            if ~isempty(jButton)
                t.UserData = text;
                stop(t);
                jButton.doClick();
                return;
            end
        end
    end
end

function [jButton, text] = Find(jParent, name, text)
    jButton = [];
    comps = jParent.getComponents();
    for i = 1:length(comps)
        if isa(comps(i), 'javax.swing.JLabel')
            text = [text 10 char(comps(i).getText())]; %#ok<AGROW>
        elseif isa(comps(i), 'javax.swing.JButton') && strcmp(char(comps(i).getText()), name)
            jButton = comps(i);
        elseif isa(comps(i), 'java.awt.Container')
            [jFound, text] = Find(comps(i), name, text);
            if ~isempty(jFound)
                jButton = jFound;
            end
        end
    end
end
