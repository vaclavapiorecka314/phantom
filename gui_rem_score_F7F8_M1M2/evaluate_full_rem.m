function out = evaluate_full_rem(cfg)
% EVALUATE_FULL_REM  Shoda detektoru s úplným skórováním REM.
%
%   out = evaluate_full_rem(cfg)
%
%   cfg (povinné)
%     .set_dir    složka se soubory hodnotitelů a jejich výsledky
%     .key_file   klíč z export_full_rem (klic/<tag>_KEY.mat)
%     .raters     cell s ID hodnotitelů, např. {'R1','R2'}
%     .loader     @(f) načtení záznamu S detekcemi a maskou, typicky
%                 @(f) load_record_phantom(f, input_dir, scoring_dir, struct('channels', {{'EOG1'}}))
%   cfg (volitelné)
%     .tol_s        tolerance párování v s, výchozí [0 0.1 0.25 0.5]
%     .primary_tol  tolerance pro hlavní výpis, výchozí 0.5 (jako validate_against_expert)
%     .mini_s       délka mini-epochy, výchozí 4
%     .rem_label    výchozí 'RM'
%     .n_boot       bootstrap přes záznamy, výchozí 2000
%     .seed         výchozí 1
%     .out_prefix   předpona výstupních CSV, výchozí fullfile(set_dir, 'eval')
%
%   CO SE POROVNÁVÁ
%   Vyhodnocuje se jen uvnitř očištěné REM detektoru (bez hranic stadií,
%   arousalů a artefaktů) a jen v oknech, která hodnotitel dokončil a neoznačil
%   jako nehodnotitelná. Událost patří do oblasti, pokud v ní leží její začátek.
%   Párování: rem_match, překryv intervalů rozšířených o toleranci.
%
%   Srovnání (sloupec comparison):
%     det_vs_<R>        recall = podíl událostí hodnotitele nalezených detektorem
%                       precision = podíl detekcí, které má hodnotitel
%     raters            r1_found_by_r2, r2_found_by_r1 (shoda mezi hodnotiteli,
%                       v oknech dokončených oběma)
%     det_vs_consensus  recall vůči událostem označeným oběma hodnotiteli,
%                       precision vůči sjednocení obou hodnotitelů
%     expert_vs_<R>     jen pokud záznam má původní anotaci (FASTON):
%                       e1_confirmed = podíl původních značek, které má hodnotitel
%                       e1_completeness = podíl značek hodnotitele, které má původní expert
%   Na úrovni mini-epoch (4 s, fázická = alespoň jeden začátek události):
%     senzitivita, specificita, PPV, NPV a Cohenovo kappa pro detektor proti
%     každému hodnotiteli a konsenzu a pro hodnotitele mezi sebou.
%
%   Souhrn: poměr součtů přes záznamy s 95% intervalem z bootstrapu přes
%   záznamy, a medián hodnot po záznamech.

need = {'set_dir', 'key_file', 'raters', 'loader'};
for i = 1:numel(need)
    if ~isfield(cfg, need{i}), error('Chybí cfg.%s.', need{i}); end
end
cfg = setdef(cfg, 'tol_s', [0 0.1 0.25 0.5]);
cfg = setdef(cfg, 'primary_tol', 0.5);
cfg = setdef(cfg, 'mini_s', 4);
cfg = setdef(cfg, 'rem_label', 'RM');
cfg = setdef(cfg, 'n_boot', 2000);
cfg = setdef(cfg, 'seed', 1);
cfg = setdef(cfg, 'out_prefix', fullfile(cfg.set_dir, 'eval'));
raters = cellstr(cfg.raters);
nR = numel(raters);
tols = unique([cfg.tol_s(:)', cfg.primary_tol]);

K = load(cfg.key_file);
key = K.key;
rows = cell(0, 6);     % record, comparison, tol, metric, num, den
conf = cell(0, 3);     % record, comparison, [TP FP FN TN]
offs = [];             % posun začátku detekce proti hodnotiteli (primární tolerance)

for r = 1:numel(key)
    anon = key(r).anon_id;
    fprintf('[%d/%d] %s\n', r, numel(key), anon);
    rec = cfg.loader(key(r).file);
    fs = rec.fs;
    n = size(rec.data, 2);

    % očištěná REM detektoru
    remStage = false(1, n);
    st = rec.stages.start_s(strcmp(rec.stages.label, cfg.rem_label));
    for q = 1:numel(st)
        remStage(max(1, round(st(q) * fs) + 1):min(n, round((st(q) + 30) * fs))) = true;
    end
    clean = remStage & ~rec.mask;

    % výsledky hodnotitelů
    ev = cell(1, nR); reg = cell(1, nR); has = false(1, nR);
    for h = 1:nR
        f = fullfile(cfg.set_dir, [anon '_results_' raters{h} '.mat']);
        if ~exist(f, 'file'), continue; end
        L = load(f, 'R');
        Sx = load(fullfile(cfg.set_dir, [anon '.mat']), 'windows');
        m = false(1, n);
        ok = find(L.R.win_done(:) & ~L.R.win_unscorable(:));
        for q = ok(:)'
            w = Sx.windows(q);
            m(max(1, round(w.core_on * fs) + 1):min(n, round(w.core_off * fs))) = true;
        end
        reg{h} = clean & m;
        ev{h} = L.R.events;
        has(h) = true;
    end
    if ~any(has)
        fprintf('   žádné výsledky hodnotitelů, přeskakuji\n');
        continue;
    end

    D = [rec.det_on(:), rec.det_off(:)];
    E = [rec.expert_on(:), rec.expert_off(:)];
    hasE = ~isempty(E);

    for h = find(has)
        M = reg{h};
        Rr = in_mask(ev{h}, M, fs); Dr = in_mask(D, M, fs);
        for tol = tols
            [hR, hD] = rem_match(Rr(:, 1), Rr(:, 2), Dr(:, 1), Dr(:, 2), tol);
            rows(end + 1, :) = {anon, ['det_vs_' raters{h}], tol, 'recall', sum(hR), numel(hR)}; %#ok<AGROW>
            rows(end + 1, :) = {anon, ['det_vs_' raters{h}], tol, 'precision', sum(hD), numel(hD)}; %#ok<AGROW>
            if hasE
                Er = in_mask(E, M, fs);
                [hE, hR2] = rem_match(Er(:, 1), Er(:, 2), Rr(:, 1), Rr(:, 2), tol);
                rows(end + 1, :) = {anon, ['expert_vs_' raters{h}], tol, 'e1_confirmed', sum(hE), numel(hE)}; %#ok<AGROW>
                rows(end + 1, :) = {anon, ['expert_vs_' raters{h}], tol, 'e1_completeness', sum(hR2), numel(hR2)}; %#ok<AGROW>
            end
        end
        % posun začátku detekce proti hodnotiteli
        [hR, ~] = rem_match(Rr(:, 1), Rr(:, 2), Dr(:, 1), Dr(:, 2), cfg.primary_tol);
        for i = find(hR(:))'
            [~, j] = min(abs(Dr(:, 1) - Rr(i, 1)));
            offs(end + 1, 1) = Dr(j, 1) - Rr(i, 1); %#ok<AGROW>
        end
        % mini-epochy
        [lr, ld] = mini_labels(M, fs, cfg.mini_s, Rr, Dr);
        conf(end + 1, :) = {anon, ['det_vs_' raters{h}], confm(ld, lr)}; %#ok<AGROW>
    end

    % dva hodnotitelé: shoda a konsenzus v oknech dokončených oběma
    if nR >= 2 && all(has(1:2))
        M = reg{1} & reg{2};
        R1 = in_mask(ev{1}, M, fs); R2 = in_mask(ev{2}, M, fs); Dc = in_mask(D, M, fs);
        for tol = tols
            [h1, h2] = rem_match(R1(:, 1), R1(:, 2), R2(:, 1), R2(:, 2), tol);
            rows(end + 1, :) = {anon, 'raters', tol, 'r1_found_by_r2', sum(h1), numel(h1)}; %#ok<AGROW>
            rows(end + 1, :) = {anon, 'raters', tol, 'r2_found_by_r1', sum(h2), numel(h2)}; %#ok<AGROW>
            C = R1(h1, :);                      % označeno oběma
            U = [R1; R2(~h2, :)];               % sjednocení
            [hC, ~] = rem_match(C(:, 1), C(:, 2), Dc(:, 1), Dc(:, 2), tol);
            [~, hDU] = rem_match(U(:, 1), U(:, 2), Dc(:, 1), Dc(:, 2), tol);
            rows(end + 1, :) = {anon, 'det_vs_consensus', tol, 'recall', sum(hC), numel(hC)}; %#ok<AGROW>
            rows(end + 1, :) = {anon, 'det_vs_consensus', tol, 'precision', sum(hDU), numel(hDU)}; %#ok<AGROW>
        end
        [l1, ld] = mini_labels(M, fs, cfg.mini_s, R1, Dc);
        [l2, ~] = mini_labels(M, fs, cfg.mini_s, R2, Dc);
        conf(end + 1, :) = {anon, 'raters', confm(l2, l1)}; %#ok<AGROW>
        conf(end + 1, :) = {anon, 'det_vs_consensus', confm(ld, l1 & l2)}; %#ok<AGROW>
    end
end

%% Uložení po záznamech
f1 = [cfg.out_prefix '_per_record.csv'];
fid = fopen(f1, 'w');
fprintf(fid, 'record,comparison,tol_s,metric,numerator,denominator,value\n');
for i = 1:size(rows, 1)
    fprintf(fid, '%s,%s,%.3f,%s,%d,%d,%.4f\n', rows{i, 1:4}, rows{i, 5}, rows{i, 6}, ...
        safe_div(rows{i, 5}, rows{i, 6}));
end
fclose(fid);

%% Souhrn událostí
s0 = rng; rng(cfg.seed);
cmp = unique(rows(:, 2));
f2 = [cfg.out_prefix '_summary_events.csv'];
fid = fopen(f2, 'w');
fprintf(fid, 'comparison,tol_s,metric,n_records,pooled,boot_lo,boot_hi,median_per_record\n');
out = struct('comparison', {}, 'tol', {}, 'metric', {}, 'pooled', {}, 'ci', {}, 'median', {});
fprintf('\n===== Události, tolerance %.2f s =====\n', cfg.primary_tol);
for c = 1:numel(cmp)
    ic = strcmp(rows(:, 2), cmp{c});
    mets = unique(rows(ic, 4));
    for t = tols
        it = ic & abs(cell2mat(rows(:, 3)) - t) < 1e-9;
        for m = 1:numel(mets)
            ii = it & strcmp(rows(:, 4), mets{m});
            if ~any(ii), continue; end
            num = cell2mat(rows(ii, 5)); den = cell2mat(rows(ii, 6)); rid = rows(ii, 1);
            pooled = safe_div(sum(num), sum(den));
            ci = boot_ratio(rid, num, den, cfg.n_boot);
            v = num ./ den; v = v(den > 0);
            med = NaN; if ~isempty(v), med = median(v); end
            fprintf(fid, '%s,%.3f,%s,%d,%.4f,%.4f,%.4f,%.4f\n', cmp{c}, t, mets{m}, sum(ii), ...
                pooled, ci(1), ci(2), med);
            out(end + 1) = struct('comparison', cmp{c}, 'tol', t, 'metric', mets{m}, ... %#ok<AGROW>
                'pooled', pooled, 'ci', ci, 'median', med);
            if abs(t - cfg.primary_tol) < 1e-9
                fprintf('  %-22s %-16s %.3f [%.3f, %.3f]   medián %.3f   (%d záznamů)\n', ...
                    cmp{c}, mets{m}, pooled, ci(1), ci(2), med, sum(ii));
            end
        end
    end
end
fclose(fid);
if ~isempty(offs)
    fprintf('  posun začátku detekce: medián %+.3f s, IQR %.3f s (%d párů)\n', median(offs), ...
        iqr_(offs), numel(offs));
end

%% Souhrn mini-epoch
f3 = [cfg.out_prefix '_summary_mini.csv'];
fid = fopen(f3, 'w');
fprintf(fid, 'comparison,n_records,n_mini,sensitivity,specificity,ppv,npv,kappa,kappa_lo,kappa_hi\n');
fprintf('\n===== Mini-epochy %g s (fázická = alespoň 1 začátek) =====\n', cfg.mini_s);
cc = unique(conf(:, 2));
for c = 1:numel(cc)
    ii = find(strcmp(conf(:, 2), cc{c}));
    Mx = cell2mat(conf(ii, 3));
    T = sum(Mx, 1);
    [se, sp, pv, nv, ka] = conf_stats(T);
    kb = nan(cfg.n_boot, 1);
    for b = 1:cfg.n_boot
        ix = randi(numel(ii), numel(ii), 1);
        [~, ~, ~, ~, kb(b)] = conf_stats(sum(Mx(ix, :), 1));
    end
    kb = sort(kb(isfinite(kb)));
    kci = [NaN NaN];
    if ~isempty(kb)
        kci = [kb(max(1, round(0.025 * numel(kb)))), kb(max(1, round(0.975 * numel(kb))))];
    end
    fprintf(fid, '%s,%d,%d,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f\n', cc{c}, numel(ii), sum(T), ...
        se, sp, pv, nv, ka, kci(1), kci(2));
    fprintf('  %-22s sens %.3f  spec %.3f  PPV %.3f  NPV %.3f  kappa %.3f [%.3f, %.3f]\n', ...
        cc{c}, se, sp, pv, nv, ka, kci(1), kci(2));
end
fclose(fid);
rng(s0);
fprintf(['\nU srovnání "raters" je "senzitivita" podíl fázických mini-epoch R1, ' ...
         'které jsou fázické i u R2.\n']);
fprintf('Uloženo:\n  %s\n  %s\n  %s\n', f1, f2, f3);
end

%% ===================================================================
function X = in_mask(X, M, fs)
% události, jejichž začátek leží v masce
if isempty(X), X = zeros(0, 2); return; end
i = round(X(:, 1) * fs) + 1;
ok = i >= 1 & i <= numel(M);
ok(ok) = M(i(ok));
X = X(ok, :);
if isempty(X), X = zeros(0, 2); end
end

function [lr, ld] = mini_labels(M, fs, L, Rr, Dr)
% mini-epochy dlaždicované od začátku každého souvislého úseku masky
dd = diff([false, M, false]);
on = find(dd == 1); off = find(dd == -1) - 1;
nL = round(L * fs);
st = [];
for i = 1:numel(on)
    k = floor((off(i) - on(i) + 1) / nL);
    st = [st, on(i) + (0:k - 1) * nL]; %#ok<AGROW>
end
lr = false(numel(st), 1); ld = false(numel(st), 1);
if isempty(st), return; end
ri = round(Rr(:, 1) * fs) + 1; di = round(Dr(:, 1) * fs) + 1;
for j = 1:numel(st)
    a = st(j); b = a + nL - 1;
    lr(j) = any(ri >= a & ri <= b);
    ld(j) = any(di >= a & di <= b);
end
end

function c = confm(pred, ref)
% [TP FP FN TN], pred = posuzovaný, ref = reference
c = [sum(pred & ref), sum(pred & ~ref), sum(~pred & ref), sum(~pred & ~ref)];
end

function [se, sp, pv, nv, ka] = conf_stats(T)
tp = T(1); fp = T(2); fn = T(3); tn = T(4); N = sum(T);
se = safe_div(tp, tp + fn); sp = safe_div(tn, tn + fp);
pv = safe_div(tp, tp + fp); nv = safe_div(tn, tn + fn);
po = safe_div(tp + tn, N);
pe = safe_div((tp + fp) * (tp + fn) + (fn + tn) * (fp + tn), N ^ 2);
ka = safe_div(po - pe, 1 - pe);
end

function ci = boot_ratio(rid, num, den, nBoot)
ci = [NaN NaN];
[u, ~, g] = unique(rid);
nu = numel(u);
if nu < 2 || nBoot < 1, return; end
sn = accumarray(g(:), num(:), [nu 1]);
sd = accumarray(g(:), den(:), [nu 1]);
v = nan(nBoot, 1);
for b = 1:nBoot
    ix = randi(nu, nu, 1);
    v(b) = safe_div(sum(sn(ix)), sum(sd(ix)));
end
v = sort(v(isfinite(v)));
if isempty(v), return; end
ci = [v(max(1, round(0.025 * numel(v)))), v(max(1, round(0.975 * numel(v))))];
end

function q = iqr_(x)
x = sort(x(:)); n = numel(x);
q = x(max(1, round(0.75 * n))) - x(max(1, round(0.25 * n)));
end

function r = safe_div(a, b)
if b == 0, r = NaN; else, r = a / b; end
end

function cfg = setdef(cfg, f, v)
if ~isfield(cfg, f) || isempty(cfg.(f)), cfg.(f) = v; end
end
