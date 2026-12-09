function out = analyze_disagreements(cfg)
% ANALYZE_DISAGREEMENTS Rozbor neshod dvou hodnotitelů a amplituda pohybů.
%
% out = analyze_disagreements(cfg)
%
% Navazuje na compare_scorings: porovnává stejnou oblast (čas, který oba
% hodnotitelé dokončili, podle done_rule a x_rule) se stejným pravidlem
% párování (rem_match, překryv intervalů rozšířených o toleranci).
% Navíc:
%  1) rozdělí pohyby do skupin podle párování (komponenty grafu překryvů):
%     1:1, B dělí (jeden pohyb A, víc pohybů B), A dělí, víc na víc,
%     jen A, jen B; u nespárovaných změří mezeru k nejbližšímu pohybu
%     druhého hodnotitele,
%  2) z exportovaného signálu (soubor <ID>.mat, stejný jaký viděli
%     hodnotitelé, filtr 0.3 až 15 Hz) spočítá u každého pohybu:
%       jump_uV   největší změnu napětí během nejvýš jump_max_s (výchozí
%                 0.5 s), tedy "amplitudový skok kratší než 0.5 s",
%       jump1_uV  totéž na jednotlivých kanálech pair_channels (větší z
%                 EOG1 a EOG2), pro porovnání s prahem čteným na jednom kanálu,
%       jump_s    za jak dlouho se skok odehrál,
%       ptp_uV    rozkmit (max minus min) v označeném úseku,
%       slope_uVs nejvyšší strmost (vyhlazeno 20 ms),
%       corr12    korelaci EOG1 a EOG2 v úseku (záporná = protisměrná
%                 výchylka, typická pro sdružený pohyb očí),
%     a totéž pro náhodné kontrolní úseky bez pohybu u obou hodnotitelů,
%  3) projde prahy amplitudy: kolik pohybů z každé skupiny práh splní
%     a jaká by byla shoda, kdyby oba hodnotitelé počítali jen pohyby se
%     skokem nad prahem,
%  4) vybere vzorek neshod pro společnou konzultaci hodnotitelů.
%
% cfg.a, cfg.b (povinné, stejně jako v compare_scorings)
%   .set_dir      složka se soubory <ID>.mat a <ID>_results_<R>.mat
%   .rater        ID hodnotitele, např. 'Matous'
%   .label        popis do výpisu (volitelné)
%   .done_rule    'enter' (výchozí) nebo 'visited'
%   .x_rule       'exclude' (výchozí) nebo 'include'
%   .min_visit_s  pro done_rule 'visited', výchozí 1 s
%   Oba hodnotitelé musí skórovat tutéž sadu (signál se čte z cfg.a.set_dir).
% cfg (volitelné)
%   .tol_s          tolerance párování, výchozí 0.5 (jako primární v compare_scorings)
%   .channel        kanál pro hlavní příznaky, výchozí 'EOG1-EOG2'
%   .pair_channels  kanály pro corr12, výchozí {'EOG1','EOG2'}
%   .jump_max_s     nejdelší trvání skoku, výchozí 0.5
%   .pad_s          okraj kolem označeného úseku pro výpočet, výchozí 0.1
%   .smooth_s       vyhlazení pro strmost, výchozí 0.02
%   .thr_uV         prahy skoku, výchozí 10:5:100
%   .n_ctrl         kontrolních úseků na záznam, výchozí 200
%   .ctrl_dur_s     délka kontrolního úseku, výchozí 0.6
%   .ctrl_clear_s   odstup kontrolního úseku od všech pohybů, výchozí 1
%   .n_adjud        neshod do vzorku pro konzultaci, výchozí 80
%   .records        cell s ID záznamů, která se mají vzít (výchozí všechna)
%   .seed           výchozí 1
%   .out_prefix     předpona výstupů, výchozí fullfile(cfg.a.set_dir, 'neshody')
%   .plot           uložit obrázek, výchozí true
%
% VÝSTUPY
%   <out_prefix>_events.csv      jeden řádek na pohyb (oba hodnotitelé)
%   <out_prefix>_control.csv     kontrolní úseky
%   <out_prefix>_per_record.csv  počty skupin po záznamech
%   <out_prefix>_thresholds.csv  prahy: podíl splňujících a shoda po filtru
%   <out_prefix>_adjudication.csv vzorek neshod (záznam, okno, čas v okně)
%   <out_prefix>_summary.txt     souhrn
%   <out_prefix>_plot.png        obrázek
%
% Předpokládá, že signál v <ID>.mat je v µV (měřítko 50 µV v GUI).
% Vyžaduje rem_match.m na cestě. Nepotřebuje žádný toolbox.

%% Nastavení
for s = {'a', 'b'}
    c = s{1};
    if ~isfield(cfg, c) || ~isfield(cfg.(c), 'set_dir') || ~isfield(cfg.(c), 'rater')
        error('Chybí cfg.%s.set_dir nebo cfg.%s.rater.', c, c);
    end
    cfg.(c) = setdef(cfg.(c), 'label', cfg.(c).rater);
    cfg.(c) = setdef(cfg.(c), 'done_rule', 'enter');
    cfg.(c) = setdef(cfg.(c), 'x_rule', 'exclude');
    cfg.(c) = setdef(cfg.(c), 'min_visit_s', 1);
end
cfg = setdef(cfg, 'tol_s', 0.5);
cfg = setdef(cfg, 'channel', 'EOG1-EOG2');
cfg = setdef(cfg, 'pair_channels', {'EOG1', 'EOG2'});
cfg = setdef(cfg, 'jump_max_s', 0.5);
cfg = setdef(cfg, 'pad_s', 0.1);
cfg = setdef(cfg, 'smooth_s', 0.02);
cfg = setdef(cfg, 'thr_uV', 10:5:100);
cfg = setdef(cfg, 'n_ctrl', 200);
cfg = setdef(cfg, 'ctrl_dur_s', 0.6);
cfg = setdef(cfg, 'ctrl_clear_s', 1);
cfg = setdef(cfg, 'n_adjud', 80);
cfg = setdef(cfg, 'records', {});
cfg = setdef(cfg, 'seed', 1);
cfg = setdef(cfg, 'out_prefix', fullfile(cfg.a.set_dir, 'neshody'));
cfg = setdef(cfg, 'plot', true);
la = cfg.a.label; lb = cfg.b.label;

ids = common_ids(cfg);
if isempty(ids), error('Žádný záznam nemá výsledky obou hodnotitelů.'); end
s0 = rng; rng(cfg.seed);

EV = empty_ev();       % pohyby obou hodnotitelů
CT = empty_ev();       % kontrolní úseky
PR = struct('id', {}, 'min_cmp', {}, 'nA', {}, 'nB', {}, 'mA', {}, 'mB', {}, 'cnt', {});
classes = {'1:1', 'B_deli', 'A_deli', 'mnoho', 'jen_A', 'jen_B'};
regions = struct('id', {}, 'reg', {}, 'win', {});

for r = 1:numel(ids)
    id = ids{r};
    fprintf('[%d/%d] %s\n', r, numel(ids), id);
    S = load(fullfile(cfg.a.set_dir, [id '.mat']));
    a = load_rater(cfg.a, id, S);
    b = load_rater(cfg.b, id, S);
    reg = intersect_iv(merge_iv(a.win(a.ok, :)), merge_iv(b.win(b.ok, :)));
    Ea = in_region(a.ev, reg); Eb = in_region(b.ev, reg);
    regions(end + 1) = struct('id', id, 'reg', reg, 'win', a.win); %#ok<AGROW>

    % párování a komponenty
    [M, comp, cls] = components(Ea, Eb, cfg.tol_s, classes);
    mA = any(M, 2); mB = any(M, 1)';
    gapA = gap_to(Ea, Eb); gapB = gap_to(Eb, Ea);

    % příznaky ze signálu
    FA = features(S, Ea, cfg); FB = features(S, Eb, cfg);
    na = size(Ea, 1); nb = size(Eb, 1);
    EV = add_ev(EV, id, repmat({la}, na, 1), Ea, cls.A, comp.A + 0, mA, gapA, ...
        sum(M, 2), FA, win_index(Ea(:, 1), a.win));
    EV = add_ev(EV, id, repmat({lb}, nb, 1), Eb, cls.B, comp.B + 0, mB, gapB, ...
        sum(M, 1)', FB, win_index(Eb(:, 1), a.win));

    % kontrolní úseky
    C = control_segments(reg, [Ea; Eb], cfg);
    FC = features(S, C, cfg);
    nc = size(C, 1);
    CT = add_ev(CT, id, repmat({'kontrola'}, nc, 1), C, repmat({'kontrola'}, nc, 1), ...
        zeros(nc, 1), false(nc, 1), nan(nc, 1), zeros(nc, 1), FC, win_index(C(:, 1), a.win));

    cnt = zeros(1, numel(classes));
    for k = 1:numel(classes)
        cnt(k) = sum(strcmp(cls.comp, classes{k}));
    end
    PR(end + 1) = struct('id', id, 'min_cmp', sum(diff(reg, 1, 2)) / 60, 'nA', na, 'nB', nb, ...
        'mA', sum(mA), 'mB', sum(mB), 'cnt', cnt); %#ok<AGROW>
end

%% Souhrn
fid_txt = fopen([cfg.out_prefix '_summary.txt'], 'w');
P = @(varargin) say(fid_txt, varargin{:});
P('=== Rozbor neshod: A %s, B %s (%s) ===\n', la, lb, cfg.a.set_dir);
P('Pravidla: A done_rule %s, x_rule %s; B done_rule %s, x_rule %s; tolerance %.2f s\n', ...
    cfg.a.done_rule, cfg.a.x_rule, cfg.b.done_rule, cfg.b.x_rule, cfg.tol_s);
P('Záznamů %d, porovnaný čas %.1f min. Signál %s, skok do %.2f s.\n', numel(PR), ...
    sum([PR.min_cmp]), cfg.channel, cfg.jump_max_s);
nA = sum([PR.nA]); nB = sum([PR.nB]); mA = sum([PR.mA]); mB = sum([PR.mB]);
P('\nKontrola proti compare_scorings (mají souhlasit s jeho výpisem):\n');
P('  pohybů A %d, B %d; %s_found_by_%s %.3f, %s_found_by_%s %.3f, symetrická %.3f\n', ...
    nA, nB, la, lb, mA / nA, lb, la, mB / nB, (mA + mB) / (nA + nB));

isA = strcmp(EV.rater, la); isB = strcmp(EV.rater, lb);
P('\nSkupiny podle párování (komponenty překryvů):\n');
P('  %-8s %8s %8s %8s\n', 'skupina', 'komp.', ['poh. ' la], ['poh. ' lb]);
cntAll = sum(vertcat(PR.cnt), 1);
for k = 1:numel(classes)
    P('  %-8s %8d %8d %8d\n', classes{k}, cntAll(k), sum(isA & strcmp(EV.cls, classes{k})), ...
        sum(isB & strcmp(EV.cls, classes{k})));
end
extra = nB - nA;
nBsplit = sum(isB & ismember(EV.cls, {'B_deli', 'mnoho'})) - sum(isA & ismember(EV.cls, {'B_deli', 'mnoho'}));
P('  %s má o %d pohybů víc než %s: dělením (B_deli, mnoho) netto %d, ', lb, extra, la, nBsplit);
P('samostatných (jen_B minus jen_A) %d\n', sum(isB & strcmp(EV.cls, 'jen_B')) - sum(isA & strcmp(EV.cls, 'jen_A')));

P('\nMezera nespárovaného pohybu k nejbližšímu pohybu druhého hodnotitele [s]:\n');
for q = {{'jen_A', isA}, {'jen_B', isB}}
    g = EV.gap(q{1}{2} & strcmp(EV.cls, q{1}{1}));
    if isempty(g), continue; end
    P('  %-6s n %4d, medián %.2f, do 1 s %.0f %%, do 2 s %.0f %%, nad 5 s %.0f %%\n', q{1}{1}, ...
        numel(g), median(g), 100 * mean(g <= 1), 100 * mean(g <= 2), 100 * mean(g > 5));
end

% skupiny pro popis příznaků
G = {sprintf('%s 1:1', la), isA & strcmp(EV.cls, '1:1');
     sprintf('%s 1:1', lb), isB & strcmp(EV.cls, '1:1');
     sprintf('%s v B_deli', lb), isB & strcmp(EV.cls, 'B_deli');
     'jen_A', isA & strcmp(EV.cls, 'jen_A');
     'jen_B', isB & strcmp(EV.cls, 'jen_B')};
fn = {'jump_uV', 'jump1_uV', 'jump_s', 'ptp_uV', 'slope_uVs', 'corr12', 'dur_s'};
P('\nPříznaky: medián [IQR]\n  %-16s %5s', 'skupina', 'n');
for f = 1:numel(fn), P(' %20s', fn{f}); end
P('\n');
for g = 1:size(G, 1) + 1
    if g <= size(G, 1), nm = G{g, 1}; X = sub(EV, G{g, 2}); else, nm = 'kontrola'; X = CT; end
    P('  %-16s %5d', nm, numel(X.dur_s));
    for f = 1:numel(fn)
        v = X.(fn{f}); v = v(isfinite(v));
        if isempty(v), P(' %20s', '-'); continue; end
        qq = quant(v, [0.25 0.5 0.75]);
        P(' %7.2f [%5.2f %5.2f]', qq(2), qq(1), qq(3));
    end
    P('\n');
end

P('\nAUC skoku: pravděpodobnost, že pohyb z první skupiny má větší skok než z druhé\n');
P('(0.5 = skok skupiny nerozliší, 1 = dokonale):\n');
auc_line(P, 'pohyby obou (1:1) vs jen_B', EV.jump_uV(strcmp(EV.cls, '1:1')), ...
    EV.jump_uV(isB & strcmp(EV.cls, 'jen_B')));
auc_line(P, 'pohyby obou (1:1) vs jen_A', EV.jump_uV(strcmp(EV.cls, '1:1')), ...
    EV.jump_uV(isA & strcmp(EV.cls, 'jen_A')));
auc_line(P, sprintf('pohyby %s vs kontrola', la), EV.jump_uV(isA), CT.jump_uV);
auc_line(P, sprintf('pohyby %s vs kontrola', lb), EV.jump_uV(isB), CT.jump_uV);
auc_line(P, 'jen_B vs kontrola', EV.jump_uV(isB & strcmp(EV.cls, 'jen_B')), CT.jump_uV);

P('\nImplicitní práh (percentily skoku označených pohybů) [µV]:\n');
for q = {{la, isA}, {lb, isB}, {'kontrola', []}}
    if isempty(q{1}{2}), v = CT.jump_uV; else, v = EV.jump_uV(q{1}{2}); end
    v = v(isfinite(v));
    if isempty(v), continue; end
    qq = quant(v, [0.05 0.10 0.25 0.5 0.9]);
    P('  %-10s P5 %6.1f  P10 %6.1f  P25 %6.1f  medián %6.1f  P90 %6.1f\n', q{1}{1}, qq);
end

%% Prahy
thr = cfg.thr_uV(:)';
T = zeros(numel(thr), 11);
for t = 1:numel(thr)
    pass = EV.jump_uV >= thr(t) & EV.jump_s <= cfg.jump_max_s;
    passC = CT.jump_uV >= thr(t) & CT.jump_s <= cfg.jump_max_s;
    [nA2, nB2, mA2, mB2] = refilter(EV, pass, la, lb, cfg.tol_s);
    T(t, :) = [thr(t), mean(pass(strcmp(EV.cls, '1:1'))), mean(pass(isA & strcmp(EV.cls, 'jen_A'))), ...
        mean(pass(isB & strcmp(EV.cls, 'jen_B'))), mean(passC), nA2, nB2, ...
        sdiv(mA2, nA2), sdiv(mB2, nB2), sdiv(mA2 + mB2, nA2 + nB2), ...
        sdiv(sum(passC), sum([PR.min_cmp]) * 60 / cfg.ctrl_dur_s)];
end
fid = fopen([cfg.out_prefix '_thresholds.csv'], 'w');
fprintf(fid, ['thr_uV,pass_1to1,pass_only_A,pass_only_B,pass_control,n_A,n_B,' ...
    'A_found_by_B,B_found_by_A,symmetric,control_pass_rate\n']);
fprintf(fid, '%g,%.4f,%.4f,%.4f,%.4f,%d,%d,%.4f,%.4f,%.4f,%.4f\n', T');
fclose(fid);
P('\nPráh skoku (skok >= práh během <= %.2f s): podíl pohybů, které ho splní,\n', cfg.jump_max_s);
P('a shoda, kdyby oba počítali jen pohyby nad prahem (bez nového skórování)\n');
P('  %6s %6s %6s %6s %6s | %6s %6s %6s %6s %6s\n', 'práh', '1:1', 'jen_A', 'jen_B', 'kontr', ...
    ['n_' la(1:min(4, end))], ['n_' lb(1:min(4, end))], 'A_v_B', 'B_v_A', 'sym');
for t = 1:size(T, 1)
    P('  %6g %6.2f %6.2f %6.2f %6.2f | %6d %6d %6.3f %6.3f %6.3f\n', T(t, 1:10));
end
[~, ib] = max(T(:, 10));
P('  nejvyšší symetrická shoda %.3f při prahu %g µV (bez prahu %.3f)\n', T(ib, 10), T(ib, 1), ...
    (mA + mB) / (nA + nB));

%% Vzorek pro konzultaci
dis = find(ismember(EV.cls, {'jen_A', 'jen_B', 'B_deli', 'A_deli', 'mnoho'}));
dis = dis(randperm(numel(dis), min(cfg.n_adjud, numel(dis))));
[~, ~, ri] = unique(EV.record(dis));
[~, o] = sortrows([ri(:), EV.on(dis)]);
dis = dis(o);
fid = fopen([cfg.out_prefix '_adjudication.csv'], 'w');
fprintf(fid, 'record,window,t_in_window_s,onset_s,offset_s,rater,class,jump_uV,verdict\n');
for i = dis(:)'
    w = EV.win(i); tw = NaN;
    if isfinite(w), wr = regions(strcmp({regions.id}, EV.record{i})).win; tw = EV.on(i) - wr(w, 1); end
    fprintf(fid, '%s,%d,%.2f,%.3f,%.3f,%s,%s,%.1f,\n', EV.record{i}, w, tw, EV.on(i), EV.off(i), ...
        EV.rater{i}, EV.cls{i}, EV.jump_uV(i));
end
fclose(fid);
P('\nVzorek %d neshod pro konzultaci: %s_adjudication.csv (sloupec verdict vyplnit).\n', ...
    numel(dis), cfg.out_prefix);

%% Zápis tabulek
write_ev([cfg.out_prefix '_events.csv'], EV);
write_ev([cfg.out_prefix '_control.csv'], CT);
fid = fopen([cfg.out_prefix '_per_record.csv'], 'w');
fprintf(fid, 'record,min_compared,n_A,n_B,matched_A,matched_B,%s,median_jump_only_B,median_jump_1to1\n', ...
    strjoin(regexprep(classes, ':', 'to'), ','));
for r = 1:numel(PR)
    kB = strcmp(EV.record, PR(r).id) & isB & strcmp(EV.cls, 'jen_B');
    k1 = strcmp(EV.record, PR(r).id) & strcmp(EV.cls, '1:1');
    fprintf(fid, '%s,%.2f,%d,%d,%d,%d,%s,%.2f,%.2f\n', PR(r).id, PR(r).min_cmp, PR(r).nA, PR(r).nB, ...
        PR(r).mA, PR(r).mB, strjoin(arrayfun(@num2str, PR(r).cnt, 'UniformOutput', false), ','), ...
        nanmed(EV.jump_uV(kB)), nanmed(EV.jump_uV(k1)));
end
fclose(fid);

%% Obrázek
if cfg.plot
    try
        f = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 1300 400]);
        subplot(1, 3, 1); hold on;
        ed = logspace(0, 3, 50);
        nm = {'obou (1:1)', 'jen_A', 'jen_B', 'kontrola'};
        vv = {EV.jump_uV(strcmp(EV.cls, '1:1')), EV.jump_uV(isA & strcmp(EV.cls, 'jen_A')), ...
            EV.jump_uV(isB & strcmp(EV.cls, 'jen_B')), CT.jump_uV};
        for g = 1:4
            v = sort(vv{g}(isfinite(vv{g})));
            if ~isempty(v), plot(v, (1:numel(v)) / numel(v), 'LineWidth', 1.5); end
        end
        set(gca, 'XScale', 'log'); xlim(ed([1 end])); grid on; box on;
        legend(nm, 'Location', 'southeast', 'Interpreter', 'none');
        xlabel(sprintf('skok do %.1f s [µV], %s', cfg.jump_max_s, cfg.channel), 'Interpreter', 'none');
        ylabel('kumulativní podíl'); title('amplituda podle skupin');
        subplot(1, 3, 2);
        plot(T(:, 1), T(:, 10), 'k-o', T(:, 1), T(:, 8), 'b-', T(:, 1), T(:, 9), 'r-');
        grid on; box on; xlabel('práh skoku [µV]'); ylabel('shoda');
        legend({'symetrická', [la ' nalezen ' lb], [lb ' nalezen ' la]}, 'Location', 'southeast', ...
            'Interpreter', 'none');
        title('shoda po společném prahu');
        subplot(1, 3, 3); hold on;
        k1 = strcmp(EV.cls, '1:1'); kb = isB & strcmp(EV.cls, 'jen_B');
        plot(EV.dur_s(k1), EV.jump_uV(k1), '.', 'Color', [0.6 0.6 0.6]);
        plot(EV.dur_s(kb), EV.jump_uV(kb), 'r.');
        set(gca, 'YScale', 'log'); grid on; box on;
        xlabel('trvání značky [s]'); ylabel('skok [µV]');
        legend({'obou (1:1)', 'jen_B'}, 'Interpreter', 'none'); title('trvání a amplituda');
        print(f, [cfg.out_prefix '_plot.png'], '-dpng', '-r130');
        close(f);
    catch err
        warning('Obrázek se nepodařilo uložit: %s', err.message);
    end
end
P('\nUloženo: %s_events.csv, _control.csv, _per_record.csv, _thresholds.csv, _adjudication.csv, _summary.txt\n', ...
    cfg.out_prefix);
fclose(fid_txt);
rng(s0);
out = struct('events', EV, 'control', CT, 'per_record', PR, 'thresholds', T, 'cfg', cfg);
end

%% =================================================================== načtení
function ids = common_ids(cfg)
da = dir(fullfile(cfg.a.set_dir, ['*_results_' cfg.a.rater '.mat']));
db = dir(fullfile(cfg.b.set_dir, ['*_results_' cfg.b.rater '.mat']));
ia = regexprep({da.name}, ['_results_' cfg.a.rater '\.mat$'], '');
ib = regexprep({db.name}, ['_results_' cfg.b.rater '\.mat$'], '');
ids = sort(intersect(ia, ib));
if ~isempty(cfg.records), ids = intersect(ids, cellstr(cfg.records)); end
end

function x = load_rater(c, id, S)
L = load(fullfile(c.set_dir, [id '_results_' c.rater '.mat']), 'R');
R = L.R;
x.ev = double(R.events);
if isempty(x.ev), x.ev = zeros(0, 2); end
x.done = logical(R.win_done(:));
x.unsc = logical(R.win_unscorable(:));
if strcmp(c.done_rule, 'visited')
    tm = zeros(size(x.done));
    if isfield(R, 'win_time_s'), tm = double(R.win_time_s(:)); end
    x.done = x.done | tm >= c.min_visit_s;
end
if strcmp(c.x_rule, 'include'), x.ok = x.done; else, x.ok = x.done & ~x.unsc; end
x.win = [[S.windows.core_on]', [S.windows.core_off]'];
if size(x.win, 1) ~= numel(x.done)
    error('%s: počet oken nesouhlasí s výsledky hodnotitele %s.', id, c.rater);
end
end

%% =================================================================== párování
function [M, comp, cls] = components(Ea, Eb, tol, classes) %#ok<INUSD>
na = size(Ea, 1); nb = size(Eb, 1);
M = false(na, nb);
for i = 1:na
    M(i, :) = (Eb(:, 1) <= Ea(i, 2) + tol & Eb(:, 2) >= Ea(i, 1) - tol)';
end
% komponenty bipartitního grafu, uzly 1..na (A) a na+1..na+nb (B)
lab = zeros(na + nb, 1); c = 0;
for s = 1:na + nb
    if lab(s), continue; end
    c = c + 1; stack = s; lab(s) = c;
    while ~isempty(stack)
        u = stack(end); stack(end) = [];
        if u <= na, nb_ = na + find(M(u, :)); else, nb_ = find(M(:, u - na))'; end
        nb_ = nb_(lab(nb_) == 0);
        lab(nb_) = c; stack = [stack, nb_]; %#ok<AGROW>
    end
end
comp.A = lab(1:na); comp.B = lab(na + 1:end);
cls.comp = cell(c, 1);
for k = 1:c
    p = sum(comp.A == k); q = sum(comp.B == k);
    if p == 1 && q == 1, cls.comp{k} = '1:1';
    elseif p == 1 && q > 1, cls.comp{k} = 'B_deli';
    elseif p > 1 && q == 1, cls.comp{k} = 'A_deli';
    elseif p > 1 && q > 1, cls.comp{k} = 'mnoho';
    elseif p >= 1, cls.comp{k} = 'jen_A';
    else, cls.comp{k} = 'jen_B';
    end
end
cls.A = cls.comp(comp.A); cls.B = cls.comp(comp.B);
if isempty(cls.A), cls.A = cell(0, 1); end
if isempty(cls.B), cls.B = cell(0, 1); end
cls.A = cls.A(:); cls.B = cls.B(:);
end

function g = gap_to(E, O)
% mezera od hrany k hraně k nejbližší události z O (0 = překryv)
g = inf(size(E, 1), 1);
if isempty(O), return; end
for i = 1:size(E, 1)
    d = max(0, max(O(:, 1) - E(i, 2), E(i, 1) - O(:, 2)));
    g(i) = min(d);
end
end

function [nA, nB, mA, mB] = refilter(EV, pass, la, lb, tol)
nA = 0; nB = 0; mA = 0; mB = 0;
recs = unique(EV.record);
for r = 1:numel(recs)
    k = strcmp(EV.record, recs{r}) & pass;
    a = k & strcmp(EV.rater, la); b = k & strcmp(EV.rater, lb);
    [ma, mb] = rem_match(EV.on(a), EV.off(a), EV.on(b), EV.off(b), tol);
    nA = nA + sum(a); nB = nB + sum(b); mA = mA + sum(ma); mB = mB + sum(mb);
end
end

%% =================================================================== signál
function F = features(S, E, cfg)
n = size(E, 1);
F = struct('jump_uV', nan(n, 1), 'jump1_uV', nan(n, 1), 'jump_s', nan(n, 1), 'ptp_uV', nan(n, 1), ...
    'slope_uVs', nan(n, 1), 'corr12', nan(n, 1));
if n == 0, return; end
names = cellstr(S.chan_names);
ic = find(strcmpi(names, cfg.channel), 1);
if isempty(ic), error('Kanál %s v souboru není (je: %s).', cfg.channel, strjoin(names, ', ')); end
i1 = find(strcmpi(names, cfg.pair_channels{1}), 1);
i2 = find(strcmpi(names, cfg.pair_channels{2}), 1);
fs = double(S.fs);
L = max(1, round(cfg.jump_max_s * fs));
sm = max(1, round(cfg.smooth_s * fs));
for i = 1:n
    t0 = E(i, 1) - cfg.pad_s; t1 = E(i, 2) + cfg.pad_s;
    g = find_seg(S, t0, t1);
    if isempty(g), continue; end
    sg = S.segments(g);
    ns = size(sg.data, 2);
    a = max(1, round((t0 - double(sg.t0)) * fs) + 1);
    b = min(ns, round((t1 - double(sg.t0)) * fs) + 1);
    if b - a < 2, continue; end
    x = double(sg.data(ic, a:b)); x = x(:);
    [F.jump_uV(i), F.jump_s(i)] = jump(x, L, fs);
    F.ptp_uV(i) = max(x) - min(x);
    xs = movmean(x, sm);
    F.slope_uVs(i) = max(abs(diff(xs))) * fs;
    if ~isempty(i1) && ~isempty(i2)
        y1 = double(sg.data(i1, a:b)); y2 = double(sg.data(i2, a:b));
        F.jump1_uV(i) = max(jump(y1, L, fs), jump(y2, L, fs));
        if std(y1) > 0 && std(y2) > 0
            C = corrcoef(y1, y2); F.corr12(i) = C(1, 2);
        end
    end
end
end

function [J, Js] = jump(x, L, fs)
% největší |x(j) - x(i)| pro 0 < j - i <= L; Js = (j - i) / fs
x = x(:);
L = min(L, numel(x) - 1);       % okno nesmí být delší než úsek
up = movmax(x, [0 L]) - x;      % nejvyšší vzestup z bodu i během L vzorků
dn = x - movmin(x, [0 L]);      % nejhlubší pokles
[du, iu] = max(up); [dd, id] = max(dn);
if du >= dd
    J = du; i = iu; [~, j] = max(x(i:min(end, i + L)));
else
    J = dd; i = id; [~, j] = min(x(i:min(end, i + L)));
end
Js = (j - 1) / fs;
if J == 0, Js = NaN; end
end

function g = find_seg(S, t0, t1)
g = [];
for q = 1:numel(S.segments)
    s0 = double(S.segments(q).t0);
    s1 = s0 + (size(S.segments(q).data, 2) - 1) / double(S.fs);
    if t0 < s1 && t1 > s0, g = q; return; end
end
end

function C = control_segments(reg, E, cfg)
C = zeros(0, 2);
len = diff(reg, 1, 2);
ok = len > cfg.ctrl_dur_s;
if ~any(ok), return; end
reg = reg(ok, :); len = len(ok) - cfg.ctrl_dur_s;
cw = cumsum(len) / sum(len);
tries = 0;
while size(C, 1) < cfg.n_ctrl && tries < 50 * cfg.n_ctrl
    tries = tries + 1;
    q = find(rand <= cw, 1);
    t = reg(q, 1) + rand * len(q);
    c = [t, t + cfg.ctrl_dur_s];
    if ~isempty(E) && any(E(:, 1) <= c(2) + cfg.ctrl_clear_s & E(:, 2) >= c(1) - cfg.ctrl_clear_s)
        continue;
    end
    C(end + 1, :) = c; %#ok<AGROW>
end
C = sortrows(C, 1);
end

%% =================================================================== intervaly
function M = merge_iv(I)
M = zeros(0, 2);
if isempty(I), return; end
I = sortrows(I, 1); M = I(1, :);
for k = 2:size(I, 1)
    if I(k, 1) <= M(end, 2) + 1e-3, M(end, 2) = max(M(end, 2), I(k, 2));
    else, M(end + 1, :) = I(k, :); %#ok<AGROW>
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

function w = win_index(t, win)
w = nan(numel(t), 1);
for i = 1:numel(t)
    k = find(t(i) >= win(:, 1) & t(i) < win(:, 2), 1);
    if ~isempty(k), w(i) = k; end
end
end

%% =================================================================== tabulky
function E = empty_ev()
E = struct('record', {cell(0, 1)}, 'rater', {cell(0, 1)}, 'on', zeros(0, 1), 'off', zeros(0, 1), ...
    'dur_s', zeros(0, 1), 'cls', {cell(0, 1)}, 'comp', zeros(0, 1), 'matched', false(0, 1), ...
    'gap', zeros(0, 1), 'n_partner', zeros(0, 1), 'jump_uV', zeros(0, 1), 'jump_s', zeros(0, 1), ...
    'jump1_uV', zeros(0, 1), 'ptp_uV', zeros(0, 1), 'slope_uVs', zeros(0, 1), 'corr12', zeros(0, 1), 'win', zeros(0, 1));
end

function E = add_ev(E, id, rater, X, cls, comp, matched, gap, npart, F, win)
n = size(X, 1);
if n == 0, return; end
E.record = [E.record; repmat({id}, n, 1)];
E.rater = [E.rater; rater(:)];
E.on = [E.on; X(:, 1)]; E.off = [E.off; X(:, 2)]; E.dur_s = [E.dur_s; X(:, 2) - X(:, 1)];
E.cls = [E.cls; cls(:)]; E.comp = [E.comp; comp(:)]; E.matched = [E.matched; matched(:)];
E.gap = [E.gap; gap(:)]; E.n_partner = [E.n_partner; npart(:)];
for f = {'jump_uV', 'jump1_uV', 'jump_s', 'ptp_uV', 'slope_uVs', 'corr12'}
    E.(f{1}) = [E.(f{1}); F.(f{1})(:)];
end
E.win = [E.win; win(:)];
end

function X = sub(E, k)
X = E;
for f = fieldnames(E)'
    X.(f{1}) = E.(f{1})(k);
end
end

function write_ev(fn, E)
fid = fopen(fn, 'w');
fprintf(fid, ['record,rater,onset_s,offset_s,dur_s,class,component,matched,gap_other_s,' ...
    'n_partner,jump_uV,jump1_uV,jump_s,ptp_uV,slope_uVs,corr12,window\n']);
for i = 1:numel(E.on)
    fprintf(fid, '%s,%s,%.3f,%.3f,%.3f,%s,%d,%d,%.3f,%d,%.2f,%.2f,%.3f,%.2f,%.1f,%.3f,%g\n', ...
        E.record{i}, E.rater{i}, E.on(i), E.off(i), E.dur_s(i), E.cls{i}, E.comp(i), ...
        E.matched(i), E.gap(i), E.n_partner(i), E.jump_uV(i), E.jump1_uV(i), E.jump_s(i), E.ptp_uV(i), ...
        E.slope_uVs(i), E.corr12(i), E.win(i));
end
fclose(fid);
end

%% =================================================================== statistika
function auc_line(P, nm, x, y)
x = x(isfinite(x)); y = y(isfinite(y));
if isempty(x) || isempty(y), P('  %-34s -\n', nm); return; end
r = rank_ties([x(:); y(:)]);
auc = (sum(r(1:numel(x))) - numel(x) * (numel(x) + 1) / 2) / (numel(x) * numel(y));
P('  %-34s AUC %.3f (n %d vs %d)\n', nm, auc, numel(x), numel(y));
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

function q = quant(v, p)
v = sort(v(:)); n = numel(v);
q = zeros(size(p));
for k = 1:numel(p)
    h = (n - 1) * p(k) + 1; lo = floor(h); hi = min(n, lo + 1);
    q(k) = v(lo) + (h - lo) * (v(hi) - v(lo));
end
end

function m = nanmed(x)
x = x(isfinite(x)); m = NaN; if ~isempty(x), m = median(x); end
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
