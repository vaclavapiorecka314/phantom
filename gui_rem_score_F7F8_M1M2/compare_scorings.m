function out = compare_scorings(cfg)
% COMPARE_SCORINGS Shoda dvou úplných skórování REM z rem_fullscore_gui.
%
% out = compare_scorings(cfg)
%
% Porovná dvě skórování A a B: dva hodnotitele v téže sadě, nebo téhož
% hodnotitele ve dvou montážích (sady data2score a data2score_M1M2).
% Detektor ani původní záznamy nepotřebuje, čte jen výsledky hodnotitelů.
%
% cfg.a, cfg.b (povinné)
%   .set_dir    složka se soubory <ID>.mat a <ID>_results_<R>.mat
%   .rater      ID hodnotitele, např. 'R1'
%   .label      popis do výpisu, např. 'R1 M1M2' (volitelné)
%   .key_file   klíč <tag>_KEY.mat (volitelné). Jsou-li zadané oba klíče,
%               záznamy se párují podle původního souboru, ne podle ID.
%   .done_rule  které okno je skórované (volitelné):
%               'enter'   (výchozí) potvrzené Enterem nebo X, podle návodu
%               'visited' navíc každé okno, ve kterém hodnotitel strávil
%                         alespoň min_visit_s (pro posun šipkami bez Enteru;
%                         čas ukládá GUI do win_time_s)
%   .x_rule     co s okny označenými X (volitelné):
%               'exclude' (výchozí) okno se neporovnává
%               'include' okno se porovnává jako skórované (X = artefakt
%                         jen na EOG, pohyby čtené z frontálních kanálů)
%   .min_visit_s  pro done_rule 'visited', výchozí 1 s
%   Stav oken u každého hodnotitele ukáže check_scoring_status.
% cfg (volitelné)
%   .tol_s        tolerance párování v s, výchozí [0 0.1 0.25 0.5]
%   .primary_tol  tolerance pro hlavní výpis, výchozí 0.5
%   .mini_s       délka mini-epochy v s, výchozí 4
%   .n_boot       počet bootstrap vzorků přes záznamy, výchozí 2000
%   .seed         výchozí 1
%   .out_prefix   předpona výstupů, výchozí fullfile(cfg.b.set_dir, 'agree')
%   .plot         uložit obrázek, výchozí true
%
% CO SE POROVNÁVÁ
% Jen čas, který obě skórování dokončila a ani jedno neoznačilo jako
% nehodnotitelný, podle done_rule a x_rule (průnik oken v čase, takže funguje i pro nedokončenou sadu
% a pro sady s odlišně exportovanými okny). Událost patří do oblasti podle
% svého začátku. Párování je rem_match: překryv intervalů rozšířených o
% toleranci, ne jedna na jednu. Mini-epochy se dlaždicují od začátku každého
% souvislého úseku porovnávané oblasti, fázická = alespoň jeden začátek.
%
% Na rozdíl od evaluate_full_rem se oblast neomezuje očištěnou REM
% detektoru, porovnává se vše, co hodnotitelé viděli.
%
% METRIKY
% A_found_by_B   podíl událostí A, které má i B (a obráceně)
% symmetric      (spárované A + spárované B) / (počet A + počet B)
% Mini-epochy: shoda, Cohenovo kappa, PABAK, podíl fázických u A a B.
% Záznam: hustota pohybů a podíl fázické REM, ICC(2,1) absolutní shoda,
% Spearman, Bland-Altman. Pooled hodnoty mají 95% interval z bootstrapu
% přes záznamy.
%
% VÝSTUPY
% <out_prefix>_per_record.csv, _summary_events.csv, _pairs.csv,
% _summary.txt a _plot.png.
%
% Vyžaduje rem_match.m na cestě. Nepotřebuje žádný toolbox.

need = {'a', 'b'};
for i = 1:2
    if ~isfield(cfg, need{i}) || ~isfield(cfg.(need{i}), 'set_dir') || ~isfield(cfg.(need{i}), 'rater')
        error('Chybí cfg.%s.set_dir nebo cfg.%s.rater.', need{i}, need{i});
    end
    if ~isfield(cfg.(need{i}), 'label') || isempty(cfg.(need{i}).label)
        cfg.(need{i}).label = cfg.(need{i}).rater;
    end
    cfg.(need{i}) = setdef(cfg.(need{i}), 'done_rule', 'enter');
    cfg.(need{i}) = setdef(cfg.(need{i}), 'x_rule', 'exclude');
    cfg.(need{i}) = setdef(cfg.(need{i}), 'min_visit_s', 1);
    if ~any(strcmp(cfg.(need{i}).done_rule, {'enter', 'visited'}))
        error('cfg.%s.done_rule musí být ''enter'' nebo ''visited''.', need{i});
    end
    if ~any(strcmp(cfg.(need{i}).x_rule, {'exclude', 'include'}))
        error('cfg.%s.x_rule musí být ''exclude'' nebo ''include''.', need{i});
    end
end
cfg = setdef(cfg, 'tol_s', [0 0.1 0.25 0.5]);
cfg = setdef(cfg, 'primary_tol', 0.5);
cfg = setdef(cfg, 'mini_s', 4);
cfg = setdef(cfg, 'n_boot', 2000);
cfg = setdef(cfg, 'seed', 1);
cfg = setdef(cfg, 'out_prefix', fullfile(cfg.b.set_dir, 'agree'));
cfg = setdef(cfg, 'plot', true);
tols = unique([cfg.tol_s(:)', cfg.primary_tol]);
nT = numel(tols);
ip = find(abs(tols - cfg.primary_tol) < 1e-9, 1);

A = list_results(cfg.a);
B = list_results(cfg.b);
[pairs, onlyA, onlyB] = pair_records(A, B, cfg);

fid_txt = fopen([cfg.out_prefix '_summary.txt'], 'w');
P = @(varargin) say(fid_txt, varargin{:});
P('=== A: %s (%s)\n    B: %s (%s) ===\n', cfg.a.label, cfg.a.set_dir, cfg.b.label, cfg.b.set_dir);
P('Pravidla: A done_rule %s, x_rule %s; B done_rule %s, x_rule %s\n', cfg.a.done_rule, ...
    cfg.a.x_rule, cfg.b.done_rule, cfg.b.x_rule);
P('Výsledky: A %d záznamů, B %d, spárováno %d.\n', numel(A.id), numel(B.id), size(pairs, 1));
if ~isempty(onlyA), P('  jen A: %s\n', strjoin(onlyA, ', ')); end
if ~isempty(onlyB), P('  jen B: %s\n', strjoin(onlyB, ', ')); end

nRec = size(pairs, 1);
rec = struct('id', {}, 'idB', {}, 'win_A', {}, 'done_A', {}, 'done_B', {}, ...
    'min_A', {}, 'min_B', {}, 'min_cmp', {}, 'nA', {}, 'nB', {}, 'mA', {}, 'mB', {}, ...
    'mini', {}, 'win_counts', {}, 'unsc', {}, 'on_diff', {}, 'dur_diff', {}, 'durA', {}, 'durB', {});
for r = 1:nRec
    a = load_one(cfg.a, A, pairs(r, 1));
    b = load_one(cfg.b, B, pairs(r, 2));
    uA = merge_iv(a.win(a.ok, :));
    uB = merge_iv(b.win(b.ok, :));
    reg = intersect_iv(uA, uB);
    x = struct();
    x.id = A.id{pairs(r, 1)}; x.idB = B.id{pairs(r, 2)};
    x.win_A = size(a.win, 1);
    x.done_A = mean(a.done); x.done_B = mean(b.done);
    x.min_A = sum(diff(uA, 1, 2)) / 60; x.min_B = sum(diff(uB, 1, 2)) / 60;
    x.min_cmp = sum(diff(reg, 1, 2)) / 60;
    Ea = in_region(a.ev, reg); Eb = in_region(b.ev, reg);
    x.nA = size(Ea, 1); x.nB = size(Eb, 1);
    x.durA = diff(Ea, 1, 2); x.durB = diff(Eb, 1, 2);
    x.mA = zeros(1, nT); x.mB = zeros(1, nT);
    for t = 1:nT
        [ma, mb] = rem_match(Ea(:, 1), Ea(:, 2), Eb(:, 1), Eb(:, 2), tols(t));
        x.mA(t) = sum(ma); x.mB(t) = sum(mb);
    end
    % spárované páry při primární toleranci: nejbližší začátek
    [ma, ~] = rem_match(Ea(:, 1), Ea(:, 2), Eb(:, 1), Eb(:, 2), cfg.primary_tol);
    x.on_diff = zeros(0, 1); x.dur_diff = zeros(0, 1);
    for i = find(ma(:))'
        [~, j] = min(abs(Eb(:, 1) - Ea(i, 1)));
        x.on_diff(end + 1, 1) = Eb(j, 1) - Ea(i, 1);
        x.dur_diff(end + 1, 1) = diff(Eb(j, :)) - diff(Ea(i, :));
    end
    % mini-epochy
    st = mini_starts(reg, cfg.mini_s);
    x.mini = [lab(st, Ea, cfg.mini_s), lab(st, Eb, cfg.mini_s)];
    % okna: jen pokud mají obě sady stejná okna
    x.win_counts = zeros(0, 2); x.unsc = [NaN NaN NaN];
    if size(a.win, 1) == size(b.win, 1) && max(abs(a.win(:) - b.win(:))) < 1e-3
        both = a.done & b.done;
        x.unsc = [sum(a.unsc & both), sum(b.unsc & both), sum(a.unsc & b.unsc)];
        w = a.win(a.ok & b.ok, :);
        for q = 1:size(w, 1)
            x.win_counts(q, :) = [sum(Ea(:, 1) >= w(q, 1) & Ea(:, 1) < w(q, 2)), ...
                sum(Eb(:, 1) >= w(q, 1) & Eb(:, 1) < w(q, 2))];
        end
    end
    rec(r) = x;
end
keep = [rec.min_cmp] > 0;
if any(~keep)
    P('Bez společně dokončeného času (vynechány): %s\n', strjoin({rec(~keep).id}, ', '));
end
rec = rec(keep);
nRec = numel(rec);
if nRec == 0
    P('Nic k porovnání.\n'); fclose(fid_txt); out = struct(); return;
end

%% Pokrytí
P('\nPokrytí (podíl dokončených oken, medián [min, max] po záznamech):\n');
P('  A %.2f [%.2f, %.2f], B %.2f [%.2f, %.2f]\n', median([rec.done_A]), min([rec.done_A]), ...
    max([rec.done_A]), median([rec.done_B]), min([rec.done_B]), max([rec.done_B]));
P('  porovnaný čas %.1f min v %d záznamech (A má hodnotitelných %.1f min, B %.1f min)\n', ...
    sum([rec.min_cmp]), nRec, sum([rec.min_A]), sum([rec.min_B]));
P('  událostí v porovnávaném čase: A %d, B %d\n', sum([rec.nA]), sum([rec.nB]));

%% Události
s0 = rng; rng(cfg.seed);
nA = [rec.nA]'; nB = [rec.nB]';
MA = reshape([rec.mA], nT, [])'; MB = reshape([rec.mB], nT, [])';
fid = fopen([cfg.out_prefix '_summary_events.csv'], 'w');
fprintf(fid, 'tol_s,metric,n_records,pooled,boot_lo,boot_hi,median_per_record\n');
P('\nShoda událostí: pooled [95%% CI bootstrap], medián po záznamech\n');
out.events = struct('tol', {}, 'metric', {}, 'pooled', {}, 'ci', {}, 'median', {});
for t = 1:nT
    defs = {sprintf('%s_found_by_%s', cfg.a.label, cfg.b.label), MA(:, t), nA; ...
        sprintf('%s_found_by_%s', cfg.b.label, cfg.a.label), MB(:, t), nB; ...
        'symmetric', MA(:, t) + MB(:, t), nA + nB};
    for d = 1:3
        num = defs{d, 2}; den = defs{d, 3};
        pooled = sdiv(sum(num), sum(den));
        ci = boot_ratio(num, den, cfg.n_boot);
        v = num(den > 0) ./ den(den > 0);
        med = NaN; if ~isempty(v), med = median(v); end
        nm = regexprep(defs{d, 1}, '[ ,]', '_');
        fprintf(fid, '%.3f,%s,%d,%.4f,%.4f,%.4f,%.4f\n', tols(t), nm, sum(den > 0), pooled, ci(1), ci(2), med);
        out.events(end + 1) = struct('tol', tols(t), 'metric', defs{d, 1}, 'pooled', pooled, ...
            'ci', ci, 'median', med);
        P('  tol %.2f s  %-30s %.3f [%.3f, %.3f]  medián %.3f\n', tols(t), defs{d, 1}, pooled, ci(1), ci(2), med);
    end
end
fclose(fid);
on_d = vertcat(rec.on_diff); du_d = vertcat(rec.dur_diff);
if ~isempty(on_d)
    P('\nSpárované páry (tol %.2f s): %d, začátek B minus A: medián %+.3f s, IQR %.3f s\n', ...
        cfg.primary_tol, numel(on_d), median(on_d), iqr_(on_d));
    P('  trvání A medián %.3f s, B medián %.3f s, rozdíl v páru B minus A medián %+.3f s\n', ...
        median(vertcat(rec.durA)), median(vertcat(rec.durB)), median(du_d));
end

%% Mini-epochy
Mi = vertcat(rec.mini);
[ka, po, pabak] = kappa2(Mi(:, 1), Mi(:, 2));
nr = cellfun(@(m) size(m, 1), {rec.mini});
idx = [0, cumsum(nr)];
kb = nan(cfg.n_boot, 1);
for bI = 1:cfg.n_boot
    ix = randi(nRec, nRec, 1);
    rows = cell2mat(arrayfun(@(i) (idx(i) + 1:idx(i + 1))', ix, 'UniformOutput', false));
    kb(bI) = kappa2(Mi(rows, 1), Mi(rows, 2));
end
kci = pct(kb);
k_rec = cellfun(@(m) kappa2(m(:, 1), m(:, 2)), {rec.mini});
P('\nMini-epochy %g s: n = %d, fázických A %.3f, B %.3f\n', cfg.mini_s, size(Mi, 1), mean(Mi(:, 1)), mean(Mi(:, 2)));
P('  shoda %.3f, kappa %.3f [%.3f, %.3f], PABAK %.3f\n', po, ka, kci(1), kci(2), pabak);
P('  kappa po záznamech: medián %.3f, rozsah %.3f až %.3f\n', nanmed(k_rec), min(k_rec), max(k_rec));
out.mini = struct('n', size(Mi, 1), 'agree', po, 'kappa', ka, 'kappa_ci', kci, 'pabak', pabak);

%% Úroveň záznamů
minutes = [rec.min_cmp]';
densA = nA ./ minutes; densB = nB ./ minutes;
phA = cellfun(@(m) mean(m(:, 1)), {rec.mini})'; phB = cellfun(@(m) mean(m(:, 2)), {rec.mini})';
P('\nÚroveň záznamů (vstupuje do hlavní analýzy):\n');
lvl = {'hustota [/min]', densA, densB; 'podíl fázické REM', phA, phB};
out.record_level = struct('icc_density', icc21(densA, densB), 'icc_phasic', icc21(phA, phB), ...
    'rho_density', spearman(densA, densB), 'rho_phasic', spearman(phA, phB));
for l = 1:2
    x = lvl{l, 2}; y = lvl{l, 3}; d = y - x;
    P('  %-18s A medián %.3f, B medián %.3f, ICC(2,1) %.3f, Spearman %.3f\n', lvl{l, 1}, ...
        nanmed(x), nanmed(y), icc21(x, y), spearman(x, y));
    P('  %-18s Bland-Altman: bias B minus A %+.3f, meze shody %+.3f až %+.3f\n', '', ...
        mean(d), mean(d) - 1.96 * std(d), mean(d) + 1.96 * std(d));
end
wi = nan(nRec, 1);
for r = 1:nRec
    if size(rec(r).win_counts, 1) >= 3, wi(r) = icc21(rec(r).win_counts(:, 1), rec(r).win_counts(:, 2)); end
end
if any(isfinite(wi))
    P('  ICC počtu pohybů na 30 s okno, medián po záznamech %.3f\n', nanmed(wi));
end
U = reshape([rec.unsc], 3, [])';
if any(isfinite(U(:)))
    P('  nehodnotitelná okna (z oken dokončených oběma): A %d, B %d, oba %d\n', ...
        nansum_(U(:, 1)), nansum_(U(:, 2)), nansum_(U(:, 3)));
else
    P('  okna sad se liší, shoda nehodnotitelných oken se nepočítá\n');
end
rng(s0);

%% Uložení po záznamech
fid = fopen([cfg.out_prefix '_per_record.csv'], 'w');
fprintf(fid, 'record_A,record_B,done_A,done_B,min_compared,n_A,n_B,dens_A,dens_B,phasic_A,phasic_B,kappa_mini');
fprintf(fid, ',A_found_by_B,B_found_by_A,symmetric,icc_window_counts,unscorable_A,unscorable_B,unscorable_both\n');
for r = 1:nRec
    fprintf(fid, '%s,%s,%.3f,%.3f,%.2f,%d,%d,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%g,%g,%g\n', ...
        rec(r).id, rec(r).idB, rec(r).done_A, rec(r).done_B, minutes(r), nA(r), nB(r), densA(r), densB(r), ...
        phA(r), phB(r), k_rec(r), sdiv(MA(r, ip), nA(r)), sdiv(MB(r, ip), nB(r)), ...
        sdiv(MA(r, ip) + MB(r, ip), nA(r) + nB(r)), wi(r), U(r, 1), U(r, 2), U(r, 3));
end
fclose(fid);
fid = fopen([cfg.out_prefix '_pairs.csv'], 'w');
fprintf(fid, 'record,onset_diff_s,dur_diff_s\n');
for r = 1:nRec
    for i = 1:numel(rec(r).on_diff)
        fprintf(fid, '%s,%.4f,%.4f\n', rec(r).id, rec(r).on_diff(i), rec(r).dur_diff(i));
    end
end
fclose(fid);

out.per_record = struct('id', {rec.id}, 'minutes', num2cell(minutes'), 'densA', num2cell(densA'), ...
    'densB', num2cell(densB'), 'phasicA', num2cell(phA'), 'phasicB', num2cell(phB'), 'kappa', num2cell(k_rec));
out.cfg = cfg;

%% Obrázek
if cfg.plot
    f = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 1200 380]);
    ba_plot(subplot(1, 3, 1), densA, densB, 'hustota pohybů [/min]', cfg);
    ba_plot(subplot(1, 3, 2), phA, phB, 'podíl fázické REM', cfg);
    subplot(1, 3, 3);
    if ~isempty(on_d)
        hist(on_d, -0.5:0.05:0.5); %#ok<HIST>
    end
    xlabel(sprintf('začátek %s minus %s [s]', cfg.b.label, cfg.a.label));
    ylabel('počet párů'); title('posun začátku spárovaných pohybů');
    print(f, [cfg.out_prefix '_plot.png'], '-dpng', '-r130');
    close(f);
end
P('\nUloženo: %s_per_record.csv, _summary_events.csv, _pairs.csv, _summary.txt', cfg.out_prefix);
if cfg.plot, P(', _plot.png'); end
P('\n');
fclose(fid_txt);
end

%% ===================================================================
function L = list_results(c)
d = dir(fullfile(c.set_dir, ['*_results_' c.rater '.mat']));
L.id = regexprep({d.name}, ['_results_' c.rater '\.mat$'], '');
L.id = sort(L.id);
L.file = cell(size(L.id));
if isfield(c, 'key_file') && ~isempty(c.key_file)
    K = load(c.key_file);
    for i = 1:numel(L.id)
        j = find(strcmp({K.key.anon_id}, L.id{i}), 1);
        if ~isempty(j), [~, L.file{i}] = fileparts(char(K.key(j).file)); end
    end
end
end

function [pairs, onlyA, onlyB] = pair_records(A, B, cfg)
useKey = isfield(cfg.a, 'key_file') && isfield(cfg.b, 'key_file') && ...
    ~isempty(cfg.a.key_file) && ~isempty(cfg.b.key_file);
if useKey
    ka = A.file; kb = B.file;
else
    ka = A.id; kb = B.id;
end
pairs = zeros(0, 2);
for i = 1:numel(ka)
    if isempty(ka{i}), continue; end
    j = find(strcmp(kb, ka{i}), 1);
    if ~isempty(j), pairs(end + 1, :) = [i j]; end %#ok<AGROW>
end
onlyA = A.id(setdiff(1:numel(A.id), pairs(:, 1)));
onlyB = B.id(setdiff(1:numel(B.id), pairs(:, 2)));
if useKey
    for r = 1:size(pairs, 1)
        if ~strcmp(A.id{pairs(r, 1)}, B.id{pairs(r, 2)})
            warning('Záznam %s má v sadě B jiné ID (%s).', A.id{pairs(r, 1)}, B.id{pairs(r, 2)});
        end
    end
end
end

function x = load_one(c, L, i)
id = L.id{i};
Rr = load(fullfile(c.set_dir, [id '_results_' c.rater '.mat']), 'R');
R = Rr.R;
x.ev = R.events;
if isempty(x.ev), x.ev = zeros(0, 2); end
x.done = logical(R.win_done(:));
x.unsc = logical(R.win_unscorable(:));
if strcmp(c.done_rule, 'visited')
    tm = zeros(size(x.done));
    if isfield(R, 'win_time_s'), tm = double(R.win_time_s(:)); end
    x.done = x.done | tm >= c.min_visit_s;
end
if strcmp(c.x_rule, 'include')
    x.ok = x.done;
else
    x.ok = x.done & ~x.unsc;
end
sf = fullfile(c.set_dir, [id '.mat']);
cf = fullfile(c.set_dir, [id '_results_' c.rater '_windows.csv']);
if exist(sf, 'file')
    S = load(sf, 'windows');
    x.win = [[S.windows.core_on]', [S.windows.core_off]'];
elseif exist(cf, 'file')
    fid = fopen(cf, 'r');
    C = textscan(fid, '%f %f %f %f %f %f %s', 'Delimiter', ',', 'HeaderLines', 1);
    fclose(fid);
    x.win = [C{2}, C{3}];
else
    error('Chybí %s i %s (časy oken).', sf, cf);
end
if size(x.win, 1) ~= numel(x.done)
    error('%s: počet oken nesouhlasí s výsledky hodnotitele.', id);
end
end

function M = merge_iv(I)
M = zeros(0, 2);
if isempty(I), return; end
I = sortrows(I, 1);
M = I(1, :);
for k = 2:size(I, 1)
    if I(k, 1) <= M(end, 2) + 1e-3
        M(end, 2) = max(M(end, 2), I(k, 2));
    else
        M(end + 1, :) = I(k, :); %#ok<AGROW>
    end
end
end

function C = intersect_iv(A, B)
C = zeros(0, 2); i = 1; j = 1;
while i <= size(A, 1) && j <= size(B, 1)
    lo = max(A(i, 1), B(j, 1)); hi = min(A(i, 2), B(j, 2));
    if hi - lo > 1e-6, C(end + 1, :) = [lo hi]; end %#ok<AGROW>
    if A(i, 2) < B(j, 2), i = i + 1; else, j = j + 1; end
end
end

function E = in_region(E, reg)
if isempty(E), E = zeros(0, 2); return; end
k = false(size(E, 1), 1);
for q = 1:size(reg, 1)
    k = k | (E(:, 1) >= reg(q, 1) & E(:, 1) < reg(q, 2));
end
E = E(k, :);
if isempty(E), E = zeros(0, 2); end
end

function st = mini_starts(reg, L)
st = zeros(0, 1);
for q = 1:size(reg, 1)
    k = floor((reg(q, 2) - reg(q, 1)) / L + 1e-9);
    st = [st; reg(q, 1) + (0:k - 1)' * L]; %#ok<AGROW>
end
end

function y = lab(st, E, L)
y = false(numel(st), 1);
for j = 1:numel(st)
    y(j) = any(E(:, 1) >= st(j) & E(:, 1) < st(j) + L);
end
end

function [ka, po, pabak] = kappa2(x, y)
x = logical(x); y = logical(y); n = numel(x);
if n == 0, ka = NaN; po = NaN; pabak = NaN; return; end
po = mean(x == y);
pe = mean(x) * mean(y) + (1 - mean(x)) * (1 - mean(y));
ka = sdiv(po - pe, 1 - pe);
pabak = 2 * po - 1;
end

function r = icc21(a, b)
% ICC(2,1), dvoucestný náhodný model, absolutní shoda, jedno měření
Y = [a(:) b(:)]; Y = Y(all(isfinite(Y), 2), :);
[n, k] = size(Y);
if n < 3, r = NaN; return; end
gm = mean(Y(:));
msr = k * sum((mean(Y, 2) - gm) .^ 2) / (n - 1);
msc = n * sum((mean(Y, 1) - gm) .^ 2) / (k - 1);
res = Y - mean(Y, 2) - mean(Y, 1) + gm;
mse = sum(res(:) .^ 2) / ((n - 1) * (k - 1));
r = sdiv(msr - mse, msr + (k - 1) * mse + k * (msc - mse) / n);
end

function r = spearman(a, b)
k = isfinite(a) & isfinite(b);
if sum(k) < 3, r = NaN; return; end
ra = rank_ties(a(k)); rb = rank_ties(b(k));
C = corrcoef(ra, rb); r = C(1, 2);
end

function rk = rank_ties(x)
x = x(:); [s, o] = sort(x); rk = zeros(size(x)); i = 1; n = numel(x);
while i <= n
    j = i;
    while j < n && s(j + 1) == s(i), j = j + 1; end
    rk(o(i:j)) = (i + j) / 2;
    i = j + 1;
end
end

function ci = boot_ratio(num, den, nBoot)
ci = [NaN NaN]; n = numel(num);
if n < 2 || nBoot < 1, return; end
v = nan(nBoot, 1);
for b = 1:nBoot
    ix = randi(n, n, 1);
    v(b) = sdiv(sum(num(ix)), sum(den(ix)));
end
ci = pct(v);
end

function ci = pct(v)
v = sort(v(isfinite(v)));
if isempty(v), ci = [NaN NaN]; return; end
ci = [v(max(1, round(0.025 * numel(v)))), v(max(1, round(0.975 * numel(v))))];
end

function ba_plot(ax, x, y, nm, cfg)
axes(ax); %#ok<MAXES>
m = (x + y) / 2; d = y - x; mu = mean(d); sd = std(d);
plot(m, d, 'ko', 'MarkerFaceColor', [0.4 0.4 0.4]); hold on;
xl = [min(m) max(m)]; if diff(xl) == 0, xl = xl + [-1 1]; end
xl = xl + [-0.05 0.05] * diff(xl);
plot(xl, [mu mu], 'b-');
plot(xl, mu + 1.96 * sd * [1 1], 'r--');
plot(xl, mu - 1.96 * sd * [1 1], 'r--');
plot(xl, [0 0], ':', 'Color', [0.6 0.6 0.6]);
xlim(xl); box on;
xlabel(sprintf('průměr %s a %s', cfg.a.label, cfg.b.label));
ylabel(sprintf('%s minus %s', cfg.b.label, cfg.a.label));
title(sprintf('%s, ICC %.2f', nm, icc21(x, y)));
end

function q = iqr_(x)
x = sort(x(:)); n = numel(x);
q = x(max(1, round(0.75 * n))) - x(max(1, round(0.25 * n)));
end

function m = nanmed(x)
x = x(isfinite(x)); m = NaN; if ~isempty(x), m = median(x); end
end

function s = nansum_(x)
s = sum(x(isfinite(x)));
end

function r = sdiv(a, b)
if b == 0, r = NaN; else, r = a / b; end
end

function say(fid, varargin)
fprintf(varargin{:});
fprintf(fid, varargin{:});
end

function cfg = setdef(cfg, f, v)
if ~isfield(cfg, f) || isempty(cfg.(f)), cfg.(f) = v; end
end
