function T = check_scoring_status(set_dir, rater, out_csv, min_visit_s)
% CHECK_SCORING_STATUS Jak hodnotitel prošel okna: Enter, X, šipky, neviděno.
%
% T = check_scoring_status(set_dir, rater)
% T = check_scoring_status(set_dir, rater, out_csv, min_visit_s)
%
% rem_fullscore_gui označí okno jako hotové jen po Enteru nebo X. Kdo se
% posouval šipkami, má okna nehotová, ale GUI mu do win_time_s ukládá čas
% strávený v okně. Podle něj se pozná, která okna hodnotitel opravdu viděl.
%
% Kategorie oken (každé okno patří do právě jedné):
%   enter        hotové a ne X
%   x            označené X (nehodnotitelné)
%   arrows       nehotové, v okně strávil alespoň min_visit_s (výchozí 1 s)
%   brief        nehotové, v okně byl kratší dobu (rychlé přeskočení)
%   unseen       nehotové a bez času, okno nikdy neviděl
% Pohyby se rozdělí podle okna, ve kterém leží jejich začátek.
%
% Výstup: tabulka po záznamech do konzole a do out_csv (je-li zadané),
% T je struktura se stejnými údaji.

if nargin < 4 || isempty(min_visit_s), min_visit_s = 1; end
d = dir(fullfile(set_dir, ['*_results_' rater '.mat']));
ids = sort(regexprep({d.name}, ['_results_' rater '\.mat$'], ''));
T = struct('id', {}, 'n_win', {}, 'enter', {}, 'x', {}, 'arrows', {}, 'brief', {}, 'unseen', {}, ...
    'n_ev', {}, 'ev_x', {}, 'ev_unseen', {}, 'med_time_s', {});
for i = 1:numel(ids)
    L = load(fullfile(set_dir, [ids{i} '_results_' rater '.mat']), 'R');
    R = L.R;
    win = window_times(set_dir, ids{i}, rater);
    done = logical(R.win_done(:)); x = logical(R.win_unscorable(:));
    tm = zeros(size(done));
    if isfield(R, 'win_time_s'), tm = double(R.win_time_s(:)); end
    cat = repmat({'unseen'}, size(done));
    cat(~done & tm > 0 & tm < min_visit_s) = {'brief'};
    cat(~done & tm >= min_visit_s) = {'arrows'};
    cat(done & ~x) = {'enter'};
    cat(x) = {'x'};
    ev = R.events; if isempty(ev), ev = zeros(0, 2); end
    w_of = zeros(size(ev, 1), 1);
    for e = 1:size(ev, 1)
        j = find(ev(e, 1) >= win(:, 1) & ev(e, 1) < win(:, 2), 1);
        if ~isempty(j), w_of(e) = j; end
    end
    inCat = @(c) sum(w_of > 0 & ismember(w_of, find(strcmp(cat, c))));
    t = struct('id', ids{i}, 'n_win', numel(done), 'enter', sum(strcmp(cat, 'enter')), ...
        'x', sum(strcmp(cat, 'x')), 'arrows', sum(strcmp(cat, 'arrows')), ...
        'brief', sum(strcmp(cat, 'brief')), 'unseen', sum(strcmp(cat, 'unseen')), ...
        'n_ev', size(ev, 1), 'ev_x', inCat('x'), 'ev_unseen', inCat('unseen'), ...
        'med_time_s', median(tm(tm > 0)));
    if isempty(t.med_time_s), t.med_time_s = NaN; end
    T(end + 1) = t; %#ok<AGROW>
end

fprintf('\n%s, hodnotitel %s (min_visit_s = %g)\n', set_dir, rater, min_visit_s);
fprintf('%-8s %5s %6s %4s %7s %6s %7s %6s %5s %9s %8s\n', 'záznam', 'oken', 'Enter', 'X', ...
    'šipky', 'krátce', 'neviděl', 'pohybů', 'v X', 'v neviděl', 'medián s');
for i = 1:numel(T)
    t = T(i);
    fprintf('%-8s %5d %6d %4d %7d %6d %7d %6d %5d %9d %8.1f\n', t.id, t.n_win, t.enter, t.x, ...
        t.arrows, t.brief, t.unseen, t.n_ev, t.ev_x, t.ev_unseen, t.med_time_s);
end
if ~isempty(T)
    fprintf('%-8s %5d %6d %4d %7d %6d %7d %6d %5d %9d\n', 'celkem', sum([T.n_win]), sum([T.enter]), ...
        sum([T.x]), sum([T.arrows]), sum([T.brief]), sum([T.unseen]), sum([T.n_ev]), sum([T.ev_x]), ...
        sum([T.ev_unseen]));
    if sum([T.arrows]) > sum([T.enter])
        fprintf('-> většina oken prošla šipkami: v compare_scorings nastavte done_rule = ''visited''.\n');
    end
    if sum([T.ev_x]) > 0
        fprintf('-> %d pohybů leží v oknech X: zvažte x_rule = ''include'' jako citlivostní analýzu.\n', ...
            sum([T.ev_x]));
    end
end
if nargin >= 3 && ~isempty(out_csv)
    fid = fopen(out_csv, 'w');
    fprintf(fid, 'record,n_win,enter,x,arrows,brief,unseen,n_events,events_in_x,events_in_unseen,median_time_s\n');
    for i = 1:numel(T)
        t = T(i);
        fprintf(fid, '%s,%d,%d,%d,%d,%d,%d,%d,%d,%d,%.2f\n', t.id, t.n_win, t.enter, t.x, t.arrows, ...
            t.brief, t.unseen, t.n_ev, t.ev_x, t.ev_unseen, t.med_time_s);
    end
    fclose(fid);
end
end

function win = window_times(set_dir, id, rater)
sf = fullfile(set_dir, [id '.mat']);
cf = fullfile(set_dir, [id '_results_' rater '_windows.csv']);
if exist(sf, 'file')
    S = load(sf, 'windows');
    win = [[S.windows.core_on]', [S.windows.core_off]'];
else
    fid = fopen(cf, 'r');
    C = textscan(fid, '%f %f %f %f %f %f %s', 'Delimiter', ',', 'HeaderLines', 1);
    fclose(fid);
    win = [C{2}, C{3}];
end
end
