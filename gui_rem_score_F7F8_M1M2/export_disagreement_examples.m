function sel = export_disagreement_examples(cfg)
% EXPORT_DISAGREEMENT_EXAMPLES Ukazky shodnych a spornych pohybu do prezentace.
%
% sel = export_disagreement_examples(cfg)
%
% Z vystupu analyze_disagreements (<prefix>_events.csv) vybere podle
% PEVNEHO PRAVIDLA, ne rucne, typicke priklady skupin a nakresli k nim
% signal tak, jak ho videli hodnotitele (soubor <ID>.mat, 0,3 az 15 Hz):
%   oba         pohyb, ktery oznacili oba (skupina 1:1)
%   jen_B       pohyb, ktery oznacil jen hodnotitel B
%   jen_A       pohyb, ktery oznacil jen hodnotitel A
%   deleni      jeden pohyb A, ktery B rozdelil na dva (komponenta 1:2)
%   netypicky   pohyb jen B bez protismerneho prubehu (corr12 > 0)
% Typicky = skok (jump_uV) nejblize medianu sve skupiny. Ukazka se
% preskoci, pokud se okno nevejde do jednoho exportovaneho useku signalu
% nebo nelezi cele v case, ktery oba hodnotitele oskorovali (jinak by
% chybely znacky jednoho z nich); pak se vezme dalsi nejblizsi k medianu. Pravidlo i vybrane pohyby se zapisou do CSV,
% takze vyber jde zopakovat a overit v GUI.
%
% cfg (povinne)
%   .events_csv   <prefix>_events.csv z analyze_disagreements
%   .set_dir      slozka se soubory <ID>.mat (data jsou mimo codes)
%   .out_dir      kam ulozit obrazky a seznam ukazek
% cfg (volitelne)
%   .rater_a, .rater_b   ID v CSV, vychozi 'Matous', 'DD'
%   .name_a, .name_b     jmena do obrazku, vychozi 'Matouš', 'DD'
%   .verb_a, .verb_b     sloveso do nadpisu, vychozi 'Označil', 'Označila'
%   .done_rule_a, .done_rule_b, .min_visit_s   ktera okna jsou oskorovana,
%                  vychozi 'enter', 'visited', 1 (jako v hlavni analyze)
%   .groups        ktere ukazky, vychozi {'oba','jen_B','jen_A','deleni','netypicky'}
%   .n_per_group   kolik kandidatu na skupinu (1 = jen nejtypictejsi), vychozi 1
%   .half_win_s    pul sirky okna kolem stredu pohybu, vychozi 3
%   .channels      kanaly odshora, vychozi {'EOG1-EOG2','EOG1','EOG2'}
%   .spacing_uV    rozestup kanalu, vychozi 200 (jako v GUI)
%   .tag           predpona souboru, vychozi 'FASTON'
%   .formats       vychozi {'png'}; pridejte 'svg' pro vektorovy obrazek
%
% VYSTUPY v out_dir
%   <tag>_ukazka_<skupina>_<n>.png   jeden panel na ukazku
%   <tag>_ukazky.csv                 zaznam, okno, cas v okne, skupina, skok,
%                                    korelace, poradi od medianu
%
% PRIKLAD (cesty k datum upravte, data jsou mimo codes)
%   base = '\\srv-fs.ad.nudz.cz\bv_data\PRIOR\Projects\PHANTOM';
%   for s = {'FASTON', 'OSTROVY'}
%       clear cfg
%       cfg.events_csv = fullfile(base, 'results', 'shoda', [s{1} '_neshody_events.csv']);
%       cfg.set_dir = fullfile('<slozka s daty>', 'data2score_M1M2', s{1});
%       cfg.out_dir = fullfile(base, 'results', 'shoda', 'ukazky');
%       cfg.tag = s{1};
%       export_disagreement_examples(cfg);
%   end
%
% Signal i znacky se ctou jen z exportovanych souboru, data se nemeni.
% Bez toolboxu. Verze 1.0.0 (2026-12-09).

need = {'events_csv', 'set_dir', 'out_dir'};
for i = 1:numel(need)
    if ~isfield(cfg, need{i}), error('Chybi cfg.%s.', need{i}); end
end
cfg = setdef(cfg, 'rater_a', 'Matous');
cfg = setdef(cfg, 'rater_b', 'DD');
cfg = setdef(cfg, 'done_rule_a', 'enter');
cfg = setdef(cfg, 'done_rule_b', 'visited');
cfg = setdef(cfg, 'min_visit_s', 1);
cfg = setdef(cfg, 'name_a', 'Matouš');
cfg = setdef(cfg, 'name_b', 'DD');
cfg = setdef(cfg, 'verb_a', 'Označil');
cfg = setdef(cfg, 'verb_b', 'Označila');
cfg = setdef(cfg, 'groups', {'oba', 'jen_B', 'jen_A', 'deleni', 'netypicky'});
cfg = setdef(cfg, 'n_per_group', 1);
cfg = setdef(cfg, 'half_win_s', 3);
cfg = setdef(cfg, 'channels', {'EOG1-EOG2', 'EOG1', 'EOG2'});
cfg = setdef(cfg, 'spacing_uV', 200);
cfg = setdef(cfg, 'tag', 'FASTON');
cfg = setdef(cfg, 'formats', {'png'});
if ~exist(cfg.out_dir, 'dir'), mkdir(cfg.out_dir); end

E = read_events(cfg.events_csv);
isA = strcmp(E.rater, cfg.rater_a); isB = strcmp(E.rater, cfg.rater_b);
if ~any(isA) || ~any(isB)
    error('V CSV nejsou hodnotitele %s a %s (jsou: %s).', cfg.rater_a, cfg.rater_b, ...
        strjoin(unique(E.rater)', ', '));
end

% ---------- kandidati podle pravidla ----------
titles = struct('oba', 'Označili oba', ...
    'jen_B', sprintf('%s jen %s', cfg.verb_b, cfg.name_b), ...
    'jen_A', sprintf('%s jen %s', cfg.verb_a, cfg.name_a), ...
    'deleni', sprintf('Jeden pohyb (%s), dva pohyby (%s)', cfg.name_a, cfg.name_b), ...
    'netypicky', sprintf('Jen %s, bez protisměrného průběhu', cfg.name_b));
pool = struct();
pool.oba = find(isA & strcmp(E.cls, '1:1'));
pool.jen_B = find(isB & strcmp(E.cls, 'jen_B'));
pool.jen_A = find(isA & strcmp(E.cls, 'jen_A'));
pool.netypicky = find(isB & strcmp(E.cls, 'jen_B') & E.corr12 > 0);
% deleni: pohyb A v komponente B_deli, ktera ma presne dva pohyby B
d = find(isA & strcmp(E.cls, 'B_deli'));
keep = false(size(d));
for i = 1:numel(d)
    k = strcmp(E.record, E.record{d(i)}) & E.comp == E.comp(d(i)) & isB;
    keep(i) = sum(k) == 2;
end
pool.deleni = d(keep);

S_cache = struct('id', {}, 'S', {});
sel = struct('group', {}, 'rank', {}, 'idx', {}, 'record', {}, 'window', {}, ...
    't_in_window', {}, 'onset_s', {}, 'jump_uV', {}, 'corr12', {}, 'file', {});
for g = 1:numel(cfg.groups)
    gr = cfg.groups{g};
    if ~isfield(pool, gr), error('Neznama skupina %s.', gr); end
    c = pool.(gr);
    c = c(isfinite(E.jump_uV(c)));
    if isempty(c), warning('Skupina %s je prazdna, preskakuji.', gr); continue; end
    med = median(E.jump_uV(c));
    [~, o] = sort(abs(E.jump_uV(c) - med));
    c = c(o);
    got = 0;
    for j = 1:numel(c)
        i = c(j);
        [S, S_cache] = get_set(cfg.set_dir, E.record{i}, S_cache);
        tc = (E.on(i) + E.off(i)) / 2;
        if gr(1) == 'd'   % deleni: stred cele komponenty
            k = strcmp(E.record, E.record{i}) & E.comp == E.comp(i);
            tc = (min(E.on(k)) + max(E.off(k))) / 2;
        end
        win = [tc - cfg.half_win_s, tc + cfg.half_win_s];
        seg = find_seg(S, win);
        if isempty(seg), continue; end
        if ~window_scored(cfg, S, E.record{i}, win), continue; end
        got = got + 1;
        f = sprintf('%s_ukazka_%s_%d', cfg.tag, gr, got);
        draw_panel(S, seg, win, E, E.record{i}, i, isA, isB, titles.(gr), med, cfg, fullfile(cfg.out_dir, f));
        w = E.win(i); tw = NaN;
        if isfinite(w), tw = E.on(i) - S.windows(w).core_on; end
        sel(end + 1) = struct('group', gr, 'rank', j, 'idx', i, 'record', E.record{i}, ...
            'window', w, 't_in_window', tw, 'onset_s', E.on(i), 'jump_uV', E.jump_uV(i), ...
            'corr12', E.corr12(i), 'file', f); %#ok<AGROW>
        fprintf('%-10s %s okno %g, %.2f s v okne, skok %.1f uV (median skupiny %.1f), corr12 %.2f\n', ...
            gr, E.record{i}, w, tw, E.jump_uV(i), med, E.corr12(i));
        if got >= cfg.n_per_group, break; end
    end
    if got == 0, warning('Skupina %s: zadna ukazka se nevesla do jednoho useku signalu.', gr); end
end

fid = fopen(fullfile(cfg.out_dir, [cfg.tag '_ukazky.csv']), 'w');
fprintf(fid, 'group,file,record,window,t_in_window_s,onset_s,jump_uV,corr12,rank_from_median\n');
for k = 1:numel(sel)
    fprintf(fid, '%s,%s,%s,%g,%.2f,%.3f,%.1f,%.3f,%d\n', sel(k).group, sel(k).file, sel(k).record, ...
        sel(k).window, sel(k).t_in_window, sel(k).onset_s, sel(k).jump_uV, sel(k).corr12, sel(k).rank);
end
fclose(fid);
fprintf('Ulozeno %d ukazek do %s\n', numel(sel), cfg.out_dir);
end

% =========================================================================
function draw_panel(S, g, win, E, rec, i0, isA, isB, ttl, med, cfg, base)
fs = double(S.fs);
sg = S.segments(g);
names = cellstr(S.chan_names);
a = max(1, round((win(1) - double(sg.t0)) * fs) + 1);
b = min(size(sg.data, 2), round((win(2) - double(sg.t0)) * fs) + 1);
t = double(sg.t0) + ((a:b) - 1) / fs - win(1);
colA = [0.18 0.43 0.71]; colB = [0.79 0.44 0.12]; ink = [0.08 0.13 0.24];
nch = numel(cfg.channels); sp = cfg.spacing_uV;
f = figure('Visible', 'off', 'Color', [0.97 0.965 0.95], 'Position', [100 100 1400 720]);
ax = axes('Parent', f, 'Position', [0.15 0.12 0.82 0.74]); hold(ax, 'on');
yTop = sp * 0.9; yBot = -(nch - 1) * sp - sp * 0.7;
% zvyrazneni ukazky
k0 = strcmp(E.record, rec) & E.comp == E.comp(i0);
patch(ax, [min(E.on(k0)) max(E.off(k0)) max(E.off(k0)) min(E.on(k0))] - win(1), ...
    [yBot yBot yTop yTop], [0.85 0.88 0.93], 'EdgeColor', 'none');
% znacky obou hodnotitelu v okne, dva pruhy nad signalem
inWin = strcmp(E.record, rec) & E.off >= win(1) & E.on <= win(2);
laneA = yTop + 0.22 * sp; laneB = yTop + 0.42 * sp; h = 0.13 * sp;
for k = find(inWin & isA)'
    patch(ax, [E.on(k) E.off(k) E.off(k) E.on(k)] - win(1), laneA + [0 0 h h], colA, 'EdgeColor', 'none');
end
for k = find(inWin & isB)'
    patch(ax, [E.on(k) E.off(k) E.off(k) E.on(k)] - win(1), laneB + [0 0 h h], colB, 'EdgeColor', 'none');
end
text(ax, -0.03 * diff(win), laneA + h / 2, cfg.name_a, 'Color', colA, 'FontWeight', 'bold', ...
    'HorizontalAlignment', 'right', 'FontSize', 13, 'Interpreter', 'none');
text(ax, -0.03 * diff(win), laneB + h / 2, cfg.name_b, 'Color', colB, 'FontWeight', 'bold', ...
    'HorizontalAlignment', 'right', 'FontSize', 13, 'Interpreter', 'none');
% signal
for c = 1:nch
    ic = find(strcmpi(names, cfg.channels{c}), 1);
    if isempty(ic), error('Kanal %s v souboru neni (je: %s).', cfg.channels{c}, strjoin(names, ', ')); end
    x = double(sg.data(ic, a:b));
    plot(ax, t, x - (c - 1) * sp, 'Color', ink, 'LineWidth', 1.1);
    text(ax, -0.03 * diff(win), -(c - 1) * sp, cfg.channels{c}, 'Color', ink, ...
        'HorizontalAlignment', 'right', 'FontSize', 13, 'Interpreter', 'none');
end
% meritko 50 uV a 1 s
xs = diff(win) - 0.3; ys = yBot + 0.1 * sp;
plot(ax, [xs xs], [ys ys + 50], 'Color', ink, 'LineWidth', 2.5);
plot(ax, [xs - 1 xs], [ys ys], 'Color', ink, 'LineWidth', 2.5);
text(ax, xs + 0.08, ys + 25, '50 µV', 'Color', ink, 'FontSize', 12);
text(ax, xs - 0.5, ys - 0.1 * sp, '1 s', 'Color', ink, 'FontSize', 12, 'HorizontalAlignment', 'center');
set(ax, 'XLim', [0 diff(win)], 'YLim', [yBot laneB + h + 0.1 * sp], 'YTick', [], 'XTick', [], ...
    'Color', 'none', 'XColor', 'none', 'YColor', 'none');
title(ax, ttl, 'FontSize', 18, 'Color', ink, 'FontWeight', 'bold', 'Interpreter', 'none');
annotation(f, 'textbox', [0.15 0.02 0.82 0.06], 'Interpreter', 'none', 'String', ...
    sprintf('skok %.0f µV (medián skupiny %.0f µV) · korelace EOG1 a EOG2 %.2f · %s', ...
    E.jump_uV(i0), med, E.corr12(i0), rec), 'EdgeColor', 'none', 'FontSize', 12, 'Color', [0.35 0.38 0.45]);
for k = 1:numel(cfg.formats)
    switch lower(cfg.formats{k})
        case 'png', print(f, [base '.png'], '-dpng', '-r150');
        case 'svg', print(f, [base '.svg'], '-dsvg');
        otherwise, warning('Neznamy format %s.', cfg.formats{k});
    end
end
close(f);
end

function ok = window_scored(cfg, S, rec, win)
% cele okno ukazky musi lezet v 30 s oknech, ktera oba hodnotitele
% oskorovali a neoznacili jako nehodnotitelna (stejna pravidla jako
% v compare_scorings: A potvrzena, B navstivena aspon min_visit_s)
W = [[S.windows.core_on]', [S.windows.core_off]'];
okA = rater_ok(cfg.set_dir, rec, cfg.rater_a, cfg.done_rule_a, cfg.min_visit_s, numel(S.windows));
okB = rater_ok(cfg.set_dir, rec, cfg.rater_b, cfg.done_rule_b, cfg.min_visit_s, numel(S.windows));
good = W(okA & okB, :);
ok = false;
if isempty(good), return; end
% souvisle pokryti okna ukazky dobrymi okny
good = sortrows(good, 1);
t = win(1);
for k = 1:size(good, 1)
    if good(k, 1) <= t + 1e-6 && good(k, 2) > t, t = good(k, 2); end
    if t >= win(2), ok = true; return; end
end
end

function ok = rater_ok(d, rec, rater, rule, minVisit, nWin)
L = load(fullfile(d, [rec '_results_' rater '.mat']), 'R');
R = L.R;
done = logical(R.win_done(:));
if strcmp(rule, 'visited') && isfield(R, 'win_time_s')
    done = done | double(R.win_time_s(:)) >= minVisit;
end
ok = done & ~logical(R.win_unscorable(:));
if numel(ok) ~= nWin, error('%s: pocet oken hodnotitele %s nesouhlasi.', rec, rater); end
end

function g = find_seg(S, win)
g = [];
for q = 1:numel(S.segments)
    s0 = double(S.segments(q).t0);
    s1 = s0 + (size(S.segments(q).data, 2) - 1) / double(S.fs);
    if win(1) >= s0 && win(2) <= s1, g = q; return; end
end
end

function [S, cache] = get_set(d, id, cache)
k = find(strcmp({cache.id}, id), 1);
if ~isempty(k), S = cache(k).S; return; end
S = load(fullfile(d, [id '.mat']));
cache(end + 1) = struct('id', id, 'S', S);
if numel(cache) > 3, cache(1) = []; end
end

function E = read_events(fn)
fid = fopen(fn, 'r');
if fid < 0, error('Nelze otevrit %s.', fn); end
hdr = fgetl(fid);
need = 'record,rater,onset_s,offset_s,dur_s,class,component,matched,gap_other_s,n_partner,jump_uV';
if ~strncmp(hdr, need, numel(need))
    fclose(fid); error('%s nema hlavicku z analyze_disagreements.', fn);
end
C = textscan(fid, '%s %s %f %f %f %s %f %f %f %f %f %f %f %f %f %f %f', 'Delimiter', ',');
fclose(fid);
E = struct('record', {C{1}}, 'rater', {C{2}}, 'on', C{3}, 'off', C{4}, 'cls', {C{6}}, ...
    'comp', C{7}, 'jump_uV', C{11}, 'corr12', C{16}, 'win', C{17});
end

function cfg = setdef(cfg, f, v)
if ~isfield(cfg, f) || isempty(cfg.(f)), cfg.(f) = v; end
end
