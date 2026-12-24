function test_lists(action)
% TEST_LISTS: Data and windows for tests/e2e/lists.test.js. Called in the panel "Command" of the page.
%
% USAGE:  test_lists('events')    : Displays recordings with one type of events, four times
%         test_lists('time')      : Displays "TIME" and the current time
%         test_lists('surface')   : Displays a surface
%         test_lists('rgb')       : Red surface, one RGB color for each vertex
%         test_lists('values')    : One value for each vertex, displayed with the colormap
%         test_lists('condition') : Asks for the name of a folder, displays "CONDITION" and the answer

% Authors: Takfarinas Medani, 2026

global GlobalData;
switch (action)
    case 'events'
        sStudy   = bst_get('StudyWithCondition', 'Subject01/Sim');
        DataFile = sStudy.Data(1).FileName;
        DataMat  = load(file_fullpath(DataFile));
        n = length(DataMat.Time);
        sEvent = db_template('event');
        sEvent.label  = 'Test event';
        sEvent.color  = [0 .6 0];
        sEvent.times  = DataMat.Time(round(n * [.2 .4 .6 .8]));
        sEvent.epochs = ones(1, 4);
        DataMat.Events = sEvent;
        bst_save(file_fullpath(DataFile), DataMat, 'v7');
        view_timeseries(DataFile, 'EEG');
        fprintf('EVENTS %s\n', sprintf('%1.4f ', sEvent.times));
    case 'time'
        fprintf('TIME %1.4f\n', GlobalData.UserTimeWindow.CurrentTime);
    case 'surface'
        sSubject = bst_get('Subject', 0);
        view_surface(sSubject.Surface(sSubject.iCortex).FileName);
    case {'rgb', 'values'}
        hSurf = findobj(0, 'Tag', 'AnatSurface');
        n = size(get(hSurf(1), 'Vertices'), 1);
        if strcmp(action, 'rgb')
            colors = repmat([1 0 0], n, 1);
        else
            colors = (1:n)' / n;
        end
        set(hSurf(1), 'FaceColor', 'interp', 'FaceVertexCData', colors);
    case 'condition'
        [tmp, iSubject] = bst_get('Subject', 'Subject01');
        fprintf('CONDITION %s\n', gui_select_condition(iSubject));
end
end
