function rem_fullscore_gui(set_file, rater)
% REM_FULLSCORE_GUI  Úplné skórování rychlých očních pohybů v celém REM jednoho záznamu.
%
%   rem_fullscore_gui                     zeptá se na soubor a ID hodnotitele
%   rem_fullscore_gui(soubor, 'R1')       přímé spuštění
%
%   Soubor připraví export_full_rem. Záznam se prochází po 30 s oknech
%   (jedna REM epocha) v časovém pořadí. Šedé okraje jsou přesah do sousední
%   epochy, slouží jen jako kontext. Značky ze sousedních oken jsou vidět,
%   takže pohyb na hranici se neoznačí dvakrát.
%
%   OVLÁDÁNÍ
%     levé tlačítko, táhnout     označit pohyb od začátku do konce
%     pravé tlačítko na značce   smazat značku
%     Backspace                  vrátit poslední přidanou značku
%     Esc                        zrušit rozpracované označení
%     Enter                      okno je hotové, přejít na další
%     X                          okno je nehodnotitelné (artefakt), přejít dál
%     šipka vpravo / vlevo       další / předchozí okno bez potvrzení
%     šipka nahoru / dolů        zvětšit / zmenšit amplitudu
%
%   Výsledky se ukládají po každé změně do souborů
%   <soubor>_results_<hodnotitel>.mat a dvou CSV (značky, okna).
%   Po znovuotevření se pokračuje prvním nedokončeným oknem.
%
%   Vyžaduje MATLAB R2020a nebo novější (kódování UTF 8 v textech).

%% Vstup
if nargin < 1 || isempty(set_file)
    [f, p] = uigetfile('*.mat', 'Vyberte záznam ke skórování');
    if isequal(f, 0), return; end
    set_file = fullfile(p, f);
end
if nargin < 2 || isempty(rater)
    a = inputdlg('Zadejte ID hodnotitele (např. R1):', 'Hodnotitel', 1, {''});
    if isempty(a) || isempty(strtrim(a{1})), return; end
    rater = strtrim(a{1});
end
rater = regexprep(char(rater), '[^A-Za-z0-9_]', '_');

S = load(set_file);
if ~isfield(S, 'mode') || ~strcmp(char(S.mode), 'fullrem')
    error('Soubor není připravený pro úplné skórování REM (chybí mode = ''fullrem'').');
end
S.chan_names = cellstr(S.chan_names);
fs = double(S.fs);
K = numel(S.windows);
margin = 2;
if isfield(S, 'margin_s'), margin = double(S.margin_s); end
spacing = 150;
if isfield(S, 'spacing_uV') && ~isempty(S.spacing_uV), spacing = double(S.spacing_uV); end
minDur = 0.02;   % kratší tah se nepovažuje za značku

[p, n] = fileparts(set_file);
res_file = fullfile(p, [n '_results_' rater '.mat']);
csv_ev   = fullfile(p, [n '_results_' rater '_events.csv']);
csv_win  = fullfile(p, [n '_results_' rater '_windows.csv']);

%% Výsledky, případně navázání
R = struct();
R.record_id      = char(S.record_id);
R.events         = zeros(0, 2);        % [začátek konec] v s, čas záznamu
R.win_done       = false(K, 1);
R.win_unscorable = false(K, 1);
R.win_time_s     = zeros(K, 1);
R.win_timestamp  = repmat({''}, K, 1);
if exist(res_file, 'file')
    L = load(res_file, 'R');
    if isfield(L, 'R') && strcmp(L.R.record_id, R.record_id) && numel(L.R.win_done) == K
        R = L.R;
    else
        error('Soubor výsledků %s nepatří k tomuto záznamu.', res_file);
    end
end

cur = find(~R.win_done, 1);
if isempty(cur), cur = K; end
gain = 1;
tWin = tic;
dragging = false;
t1 = NaN;
band = [];
lastAdded = zeros(0, 2);

%% Okno
fig = figure('Name', sprintf('Skórování REM: %s   |   hodnotitel %s', R.record_id, rater), ...
    'NumberTitle', 'off', 'MenuBar', 'none', 'ToolBar', 'none', 'Color', 'w', ...
    'Units', 'normalized', 'Position', [0.03 0.06 0.94 0.86], ...
    'WindowKeyPressFcn', @onKey, 'CloseRequestFcn', @onClose);
ax = axes('Parent', fig, 'Units', 'normalized', 'Position', [0.09 0.2 0.89 0.72], ...
    'NextPlot', 'add', 'Box', 'on', 'ButtonDownFcn', @onAxDown);
xlabel(ax, 'čas od začátku okna [s]');

bw = 0.1; bh = 0.06; y0 = 0.05;
mkbtn('Hotovo  (Enter)',     0.07, @() finishWindow());
mkbtn('Nehodnotitelné  (X)', 0.18, @() toggleUnscorable());
mkbtn('Zpět značku  (⌫)',    0.29, @() undoLast());
mkbtn('< Předchozí',         0.47, @() go(-1));
mkbtn('Další >',             0.58, @() go(+1));
mkbtn('Zvětšit  (↑)',        0.76, @() setGain(1.5));
mkbtn('Zmenšit  (↓)',        0.87, @() setGain(1/1.5));
uicontrol(fig, 'Style', 'text', 'Units', 'normalized', 'Position', [0.07 0.005 0.91 0.035], ...
    'String', ['táhnout levým tlačítkem: označit pohyb   |   pravé tlačítko na značce: smazat   |   ' ...
               'Enter: okno hotové   |   šipky: navigace a amplituda'], ...
    'BackgroundColor', 'w', 'ForegroundColor', [0.35 0.35 0.35], 'FontSize', 10);

draw();
tWin = tic;

%% Vnořené funkce

    function h = mkbtn(label, x, fn)
        h = uicontrol(fig, 'Style', 'pushbutton', 'String', label, 'Units', 'normalized', ...
            'Position', [x y0 bw bh], 'FontSize', 11, 'Callback', @(src, evt) btnCb(src, fn));
    end

    function btnCb(src, fn)
        fn();
        if ishghandle(src)
            set(src, 'Enable', 'off'); drawnow; set(src, 'Enable', 'on');
        end
    end

    function draw()
        cla(ax);
        w = S.windows(cur);
        sg = S.segments(w.seg);
        X = sg.data;
        ns = size(X, 2);
        t = double(sg.t0) + (0:ns - 1) / fs;
        k = t >= w.core_on - margin & t <= w.core_off + margin;
        tt = t(k) - w.core_on;
        Xk = double(X(:, k));
        nch = size(Xk, 1);
        L = w.core_off - w.core_on;
        yl = [-(nch - 1) * spacing - spacing, spacing];
        xl = [tt(1) tt(end)];

        % okraje mimo hodnocené okno
        if xl(1) < 0
            patch(ax, [xl(1) 0 0 xl(1)], yl([1 1 2 2]), [0.9 0.9 0.9], 'EdgeColor', 'none', 'HitTest', 'off');
        end
        if xl(2) > L
            patch(ax, [L xl(2) xl(2) L], yl([1 1 2 2]), [0.9 0.9 0.9], 'EdgeColor', 'none', 'HitTest', 'off');
        end
        % značky (i ze sousedních oken)
        ev = R.events;
        if ~isempty(ev)
            vis = find(ev(:, 2) >= w.core_on + xl(1) & ev(:, 1) <= w.core_on + xl(2));
            for j = vis(:)'
                a = ev(j, 1) - w.core_on; b = ev(j, 2) - w.core_on;
                patch(ax, [a b b a], yl([1 1 2 2]), [1 0.78 0.78], ...
                    'EdgeColor', [0.85 0.2 0.2], 'HitTest', 'off');
            end
        end
        % mřížka po 1 s
        for g = ceil(xl(1)):floor(xl(2))
            plot(ax, [g g], yl, ':', 'Color', [0.8 0.8 0.8], 'HitTest', 'off');
        end
        for c = 1:nch
            plot(ax, tt, gain * Xk(c, :) - (c - 1) * spacing, 'k', 'LineWidth', 0.8, 'HitTest', 'off');
        end
        % měřítko 50 uV
        xs = xl(2) - 0.01 * diff(xl);
        ys = yl(1) + 0.15 * spacing;
        plot(ax, [xs xs], [ys ys + 50 * gain], 'b', 'LineWidth', 2, 'HitTest', 'off');
        text(ax, xs, ys + 50 * gain, ' 50 µV', 'Color', 'b', 'HorizontalAlignment', 'right', ...
            'VerticalAlignment', 'bottom', 'HitTest', 'off');
        % pás pro rozpracované označení
        band = patch(ax, [0 0 0 0], yl([1 1 2 2]), [0.6 0.8 1], 'EdgeColor', [0.2 0.4 0.9], ...
            'Visible', 'off', 'HitTest', 'off');

        set(ax, 'XLim', xl, 'YLim', yl, 'YTick', -(nch - 1:-1:0) * spacing, ...
            'YTickLabel', S.chan_names(end:-1:1));

        nIn = 0;
        if ~isempty(ev)
            nIn = sum(ev(:, 1) >= w.core_on & ev(:, 1) < w.core_off);
        end
        st = '';
        if R.win_unscorable(cur), st = '   |   NEHODNOTITELNÉ';
        elseif R.win_done(cur), st = '   |   hotovo';
        end
        title(ax, sprintf('%s   |   okno %d z %d   |   pohybů v okně %d%s   |   dokončeno %d z %d (%.0f %%)', ...
            R.record_id, cur, K, nIn, st, sum(R.win_done), K, 100 * mean(R.win_done)), ...
            'FontSize', 12, 'Interpreter', 'none');
    end

    function x = curX()
        cp = get(ax, 'CurrentPoint');
        x = cp(1, 1);
        xl = get(ax, 'XLim');
        x = min(max(x, xl(1)), xl(2));
    end

    function onAxDown(~, ~)
        switch get(fig, 'SelectionType')
            case 'normal'
                dragging = true;
                t1 = curX();
                set(band, 'XData', [t1 t1 t1 t1], 'Visible', 'on');
                set(fig, 'WindowButtonMotionFcn', @onMove, 'WindowButtonUpFcn', @onUp);
            case 'alt'
                deleteAt(curX());
        end
    end

    function onMove(~, ~)
        if ~dragging, return; end
        x = curX();
        set(band, 'XData', [t1 x x t1]);
    end

    function onUp(~, ~)
        if ~dragging, return; end
        dragging = false;
        set(fig, 'WindowButtonMotionFcn', '', 'WindowButtonUpFcn', '');
        x = curX();
        set(band, 'Visible', 'off');
        a = min(t1, x); b = max(t1, x);
        if b - a < minDur, return; end
        w = S.windows(cur);
        e = [a b] + w.core_on;
        R.events = sortrows([R.events; e], 1);
        lastAdded(end + 1, :) = e;
        saveResults();
        draw();
    end

    function cancelDrag()
        if ~dragging, return; end
        dragging = false;
        set(fig, 'WindowButtonMotionFcn', '', 'WindowButtonUpFcn', '');
        if ishghandle(band), set(band, 'Visible', 'off'); end
    end

    function deleteAt(xr)
        if isempty(R.events), return; end
        w = S.windows(cur);
        x = xr + w.core_on;
        hit = find(R.events(:, 1) - 0.1 <= x & R.events(:, 2) + 0.1 >= x);
        if isempty(hit), return; end
        [~, j] = min(abs(mean(R.events(hit, :), 2) - x));
        R.events(hit(j), :) = [];
        saveResults();
        draw();
    end

    function undoLast()
        cancelDrag();
        while ~isempty(lastAdded)
            e = lastAdded(end, :);
            lastAdded(end, :) = [];
            j = find(abs(R.events(:, 1) - e(1)) < 1e-9 & abs(R.events(:, 2) - e(2)) < 1e-9, 1);
            if ~isempty(j)
                R.events(j, :) = [];
                saveResults();
                draw();
                return;
            end
        end
    end

    function leaveWindow()
        R.win_time_s(cur) = R.win_time_s(cur) + toc(tWin);
        tWin = tic;
    end

    function go(d)
        cancelDrag();
        leaveWindow();
        cur = min(max(cur + d, 1), K);
        saveResults();
        draw();
    end

    function advance()
        if cur < K
            go(+1);
            return;
        end
        draw();
        left = find(~R.win_done);
        if isempty(left)
            msgbox('Celý záznam je oskórovaný. Děkujeme, výsledky jsou uložené.', 'Hotovo');
        else
            msgbox(sprintf('Zbývá %d nedokončených oken. Přejdu na první z nich.', numel(left)), ...
                'Nedokončeno');
            leaveWindow();
            cur = left(1);
            draw();
        end
    end

    function finishWindow()
        cancelDrag();
        R.win_done(cur) = true;
        R.win_timestamp{cur} = datestr(now, 'yyyy-mm-dd HH:MM:SS');
        saveResults();
        advance();
    end

    function toggleUnscorable()
        cancelDrag();
        if R.win_unscorable(cur)
            R.win_unscorable(cur) = false;
            saveResults();
            draw();
        else
            R.win_unscorable(cur) = true;
            R.win_done(cur) = true;
            R.win_timestamp{cur} = datestr(now, 'yyyy-mm-dd HH:MM:SS');
            saveResults();
            advance();
        end
    end

    function setGain(f)
        gain = gain * f;
        draw();
    end

    function onKey(~, evt)
        switch evt.Key
            case 'rightarrow', go(+1);
            case 'leftarrow',  go(-1);
            case 'uparrow',    setGain(1.5);
            case 'downarrow',  setGain(1/1.5);
            case 'return',     finishWindow();
            case 'x',          toggleUnscorable();
            case 'backspace',  undoLast();
            case 'escape',     cancelDrag();
        end
    end

    function saveResults()
        meta = struct('set_file', set_file, 'rater', rater, ...
            'saved', datestr(now, 'yyyy-mm-dd HH:MM:SS')); %#ok<NASGU>
        try
            save(res_file, 'R', 'meta');
            writeCsv();
        catch err
            warning('Ukládání výsledků selhalo: %s', err.message);
        end
    end

    function writeCsv()
        fid = fopen(csv_ev, 'w');
        fprintf(fid, 'record_id,onset_s,offset_s,dur_s\n');
        for i = 1:size(R.events, 1)
            fprintf(fid, '%s,%.4f,%.4f,%.4f\n', R.record_id, R.events(i, 1), R.events(i, 2), ...
                diff(R.events(i, :)));
        end
        fclose(fid);
        fid = fopen(csv_win, 'w');
        fprintf(fid, 'window,core_on_s,core_off_s,done,unscorable,time_s,timestamp\n');
        for i = 1:K
            fprintf(fid, '%d,%.3f,%.3f,%d,%d,%.1f,%s\n', i, S.windows(i).core_on, ...
                S.windows(i).core_off, R.win_done(i), R.win_unscorable(i), R.win_time_s(i), ...
                R.win_timestamp{i});
        end
        fclose(fid);
    end

    function onClose(~, ~)
        cancelDrag();
        leaveWindow();
        saveResults();
        delete(fig);
    end

end
