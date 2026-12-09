function out = derive_merge_gap_labelfree(input_dir, work_dir, cfgIn)
% DERIVE_MERGE_GAP_LABELFREE Slucovaci mezera detektoru bez expertnich znacek.
%
% out = derive_merge_gap_labelfree(input_dir, work_dir)
% out = derive_merge_gap_labelfree(input_dir, work_dir, cfg)
%
% MYSLENKA
% Jeden ocni pohyb ma v rychlosti dve strme hrany (nabeh a navrat), ktere
% detektor najde jako dva nadprahove useky s kratkou mezerou mezi sebou.
% Mezery mezi ruznymi pohyby jsou delsi. Rozdeleni mezer mezi sousednimi
% nadprahovymi useky v REM je proto dvouvrcholove (na logaritmicke ose):
% kratke mezery uvnitr pohybu a delsi mezi pohyby. Slucovaci mezera se
% voli v minimu (antimodu) mezi obema vrcholy.
%
% Prah zavisi na slucovaci mezere (kalibruje se na hustotu udalosti v N2
% po slouceni), takze i rozdeleni mezer na ni zavisi. Mezera se proto voli
% jako PEVNY BOD: pro kazdou kandidatni mezeru g se spocita prah, z nej
% rozdeleni mezer v REM a jeho antimodus a(g). Vysledna mezera je g*, pro
% kterou a(g*) = g*. Expertni znacky se nepouzivaji; srovnani s nimi
% (sweep_merge_gap.m) je jen citlivostni analyza.
%
% Spousti score_phasic_rem (verze 2.1.0 a novejsi, pole runGapsSec) jednou
% pro kazdou kandidatni mezeru, se stejnou konfiguraci jako finalni beh.
% Pouzijte vyvojovy soubor (OSTROVY), ne validacni.
%
% input_dir   slozka se zaznamy (FieldTrip), stejna jako pro score_phasic_rem
% work_dir    pracovni slozka; pro kazdou mezeru podslozka gap_<ms>ms
%             s vystupy score_phasic_rem, a souhrnne vystupy merge_gap_*
%
% cfg (volitelne)
%   .gaps          kandidatni mezery v s, vychozi 0.025:0.025:0.3
%   .scoreCfg      konfigurace pro score_phasic_rem (bez mergeGapSec),
%                  vychozi struct() = vychozi hodnoty detektoru
%   .onlyIncluded  pouzit jen zaznamy, ktere prosly kriterii kvality
%                  v behu s danou mezerou, vychozi true
%   .rangeSec      rozsah mezer pro rozdeleni, vychozi [0.004 5]
%   .binsPerDecade jemnost osy, vychozi 60
%   .bwDecades     sirka gaussovskeho jadra v dekadach, vychozi 0.08
%   .minGapsRec    zaznam s mene mezerami se do prumeru nebere, vychozi 50
%   .reuse         pouzit existujici vystupy v gap_<ms>ms, vychozi true
%   .plot          ulozit obrazek, vychozi true
%   .runGaps       jen pro test: cell (kandidat) cell (zaznam) vektoru mezer;
%                  pak se score_phasic_rem nespousti
%
% VYSTUP
%   out.table      kandidat g, antimodus a(g), hloubka udoliho, vrcholy,
%                  pocet zaznamu a mezer
%   out.gapStar    pevny bod g* v s (NaN, pokud krivka a(g) - g neprotne nulu)
%   out.density    prumerna hustota po zaznamech pro kazdy kandidat
%   work_dir/merge_gap_table.csv, merge_gap_summary.txt, merge_gap_plot.png
%
% Hustota se pocita pro kazdy zaznam zvlast a pak se prumeruje, aby zaznamy
% s mnoha pohyby neprevazily. Antimodus je minimum hustoty mezi dvema
% nejvyssimi lokalnimi vrcholy. Hloubka udoliho = 1 - hustota v minimu
% delena nizsim z obou vrcholu (0 = zadne udoli, 1 = uplne oddelene).
%
% Verze 1.0.0 (2026-12-09), nova implementace podle Metodiky (puvodni
% skript se nedochoval). Bez toolboxu.

if nargin < 3, cfgIn = struct(); end
cfg = cfgIn;
cfg = setdef(cfg, 'gaps', 0.025:0.025:0.3);
cfg = setdef(cfg, 'scoreCfg', struct());
cfg = setdef(cfg, 'onlyIncluded', true);
cfg = setdef(cfg, 'rangeSec', [0.004 5]);
cfg = setdef(cfg, 'binsPerDecade', 60);
cfg = setdef(cfg, 'bwDecades', 0.08);
cfg = setdef(cfg, 'minGapsRec', 50);
cfg = setdef(cfg, 'reuse', true);
cfg = setdef(cfg, 'plot', true);
if ~isfield(cfg, 'runGaps'), cfg.runGaps = {}; end
if isfield(cfg.scoreCfg, 'mergeGapSec')
    error('cfg.scoreCfg nesmi obsahovat mergeGapSec, tu nastavuje tento skript.');
end
if ~exist(work_dir, 'dir'), mkdir(work_dir); end
G = cfg.gaps(:)';
nG = numel(G);

% ---------- mezery pro kazdeho kandidata ----------
gapsByCand = cell(1, nG);
if ~isempty(cfg.runGaps)
    if numel(cfg.runGaps) ~= nG, error('cfg.runGaps musi mit jednu bunku na kandidata.'); end
    gapsByCand = cfg.runGaps;
else
    for k = 1:nG
        d = fullfile(work_dir, sprintf('gap_%03dms', round(1000 * G(k))));
        sumFile = fullfile(d, 'skorovani_souhrn.mat');
        if ~(cfg.reuse && exist(sumFile, 'file'))
            sc = cfg.scoreCfg;
            sc.mergeGapSec = G(k);
            fprintf('\n===== kandidatni mezera %.0f ms =====\n', 1000 * G(k));
            Sum = score_phasic_rem(input_dir, d, sc); %#ok<NASGU>
            save(sumFile, 'Sum');
        end
        L = load(sumFile, 'Sum');
        Sum = L.Sum;
        recs = {};
        for i = 1:height(Sum)
            if cfg.onlyIncluded && Sum.excluded(i), continue; end
            S = load(fullfile(d, ['scoring_' char(Sum.file(i))]), 'scoring');
            if ~isfield(S.scoring, 'runGapsSec')
                error(['%s: chybi runGapsSec. Pouzijte score_phasic_rem 2.1.0 a novejsi ' ...
                       'a smazte stare vystupy v %s.'], char(Sum.file(i)), d);
            end
            recs{end + 1} = S.scoring.runGapsSec(:); %#ok<AGROW>
        end
        gapsByCand{k} = recs;
    end
end

% ---------- rozdeleni, antimodus ----------
lo = log10(cfg.rangeSec(1)); hi = log10(cfg.rangeSec(2));
xg = lo:1 / cfg.binsPerDecade:hi;
T = zeros(nG, 8);   % g, antimode, dip, peak1, peak2, nRec, nGaps, fracBelow
D = zeros(nG, numel(xg));
for k = 1:nG
    recs = gapsByCand{k};
    dens = zeros(0, numel(xg)); nGaps = 0; below = 0;
    for r = 1:numel(recs)
        g = recs{r}; g = g(g > 0 & isfinite(g));
        g = g(g >= cfg.rangeSec(1) & g <= cfg.rangeSec(2));
        if numel(g) < cfg.minGapsRec, continue; end
        dens(end + 1, :) = kde_log(log10(g), xg, cfg.bwDecades); %#ok<AGROW>
        nGaps = nGaps + numel(g);
        below = below + sum(g <= G(k));
    end
    if isempty(dens)
        T(k, :) = [G(k), NaN, NaN, NaN, NaN, 0, 0, NaN];
        continue;
    end
    m = mean(dens, 1);
    D(k, :) = m;
    [am, dip, p1, p2] = antimode(xg, m);
    T(k, :) = [G(k), am, dip, p1, p2, size(dens, 1), nGaps, below / nGaps];
end

% ---------- pevny bod ----------
dlt = T(:, 2) - T(:, 1);
gapStar = NaN;
ok = find(isfinite(dlt));
for j = 1:numel(ok) - 1
    a = ok(j); b = ok(j + 1);
    if dlt(a) == 0, gapStar = T(a, 1); break; end
    if sign(dlt(a)) ~= sign(dlt(b))
        gapStar = T(a, 1) + (0 - dlt(a)) * (T(b, 1) - T(a, 1)) / (dlt(b) - dlt(a));
        break;
    end
end
if isnan(gapStar) && ~isempty(ok) && dlt(ok(end)) == 0, gapStar = T(ok(end), 1); end

% ---------- vystupy ----------
fid = fopen(fullfile(work_dir, 'merge_gap_table.csv'), 'w');
fprintf(fid, 'gap_s,antimode_s,dip_depth,peak_short_s,peak_long_s,n_records,n_gaps,frac_gaps_below_g\n');
fprintf(fid, '%.4f,%.4f,%.3f,%.4f,%.4f,%d,%d,%.4f\n', T');
fclose(fid);
fid = fopen(fullfile(work_dir, 'merge_gap_summary.txt'), 'w');
P = @(varargin) say(fid, varargin{:});
P('=== Slucovaci mezera bez expertnich znacek ===\n');
P('Vstup %s, %d kandidatu %.0f az %.0f ms, %s\n', input_dir, nG, 1000 * G(1), 1000 * G(end), ...
    ternary(cfg.onlyIncluded, 'jen zaznamy, ktere prosly kriterii kvality', 'vsechny zaznamy'));
P('%8s %10s %7s %10s %10s %6s %8s %9s\n', 'g [ms]', 'a(g) [ms]', 'udoli', 'vrchol1', 'vrchol2', 'zazn.', 'mezer', 'pod g');
for k = 1:nG
    P('%8.0f %10.1f %7.2f %10.1f %10.1f %6d %8d %8.1f%%\n', 1000 * T(k, 1), 1000 * T(k, 2), T(k, 3), ...
        1000 * T(k, 4), 1000 * T(k, 5), T(k, 6), T(k, 7), 100 * T(k, 8));
end
if isfinite(gapStar)
    P('\nPevny bod a(g) = g: %.0f ms. Doporucena mezera: nejblizsi kandidat %.0f ms.\n', ...
        1000 * gapStar, 1000 * G(nearest(G, gapStar)));
else
    P('\nKrivka a(g) - g neprotina nulu v rozsahu kandidatu: rozsirte cfg.gaps.\n');
end
lowDip = T(:, 3) < 0.2 & isfinite(T(:, 3));
if any(lowDip)
    P('Pozor: u %d kandidatu je udoli mele (hloubka pod 0,2), antimodus je tam nejisty.\n', sum(lowDip));
end
P('Prah zavisi na mezere: po volbe mezery prepocitat vsechny vysledky (score_phasic_rem).\n');
fclose(fid);

if cfg.plot
    try
        f = figure('Visible', 'off', 'Color', 'w', 'Position', [100 100 1150 420]);
        subplot(1, 2, 1); hold on;
        cols = parula(max(nG, 2));
        for k = 1:nG
            if any(D(k, :)), plot(10 .^ xg * 1000, D(k, :), 'Color', cols(k, :)); end
        end
        set(gca, 'XScale', 'log'); box on; grid on;
        xlabel('mezera mezi nadprahovymi useky [ms]'); ylabel('hustota (prumer po zaznamech)');
        title('rozdeleni mezer pro kandidatni slucovaci mezery');
        subplot(1, 2, 2); hold on;
        plot(1000 * T(:, 1), 1000 * T(:, 2), 'ko-', 'MarkerFaceColor', 'k');
        lim = 1000 * [min(G) max(G)];
        plot(lim, lim, 'r--');
        if isfinite(gapStar), plot(1000 * gapStar, 1000 * gapStar, 'rs', 'MarkerSize', 12, 'LineWidth', 2); end
        box on; grid on; xlabel('kandidatni mezera g [ms]'); ylabel('antimodus a(g) [ms]');
        title('pevny bod a(g) = g');
        print(f, fullfile(work_dir, 'merge_gap_plot.png'), '-dpng', '-r130');
        close(f);
    catch err
        warning('Obrazek se nepodarilo ulozit: %s', err.message);
    end
end

out = struct('table', T, 'gapStar', gapStar, 'density', D, 'axisLog10Sec', xg, 'cfg', cfg);
end

% =========================================================================
function d = kde_log(x, xg, bw)
% gaussovske jadro na log10 ose, plocha 1
x = x(:);
d = zeros(1, numel(xg));
for i = 1:numel(xg)
    d(i) = sum(exp(-0.5 * ((xg(i) - x) / bw) .^ 2));
end
d = d / (numel(x) * bw * sqrt(2 * pi));
end

function [am, dip, p1, p2] = antimode(xg, m)
% minimum mezi dvema nejvyssimi lokalnimi vrcholy; vysledky v s
am = NaN; dip = NaN; p1 = NaN; p2 = NaN;
pk = find(m(2:end - 1) > m(1:end - 2) & m(2:end - 1) >= m(3:end)) + 1;
if numel(pk) < 2, return; end
[~, o] = sort(m(pk), 'descend');
two = sort(pk(o(1:2)));
[mn, j] = min(m(two(1):two(2)));
j = two(1) + j - 1;
am = 10 ^ xg(j);
dip = 1 - mn / min(m(two));
p1 = 10 ^ xg(two(1)); p2 = 10 ^ xg(two(2));
end

function k = nearest(G, v)
[~, k] = min(abs(G - v));
end

function s = ternary(c, a, b)
if c, s = a; else, s = b; end
end

function say(fid, varargin)
fprintf(varargin{:});
fprintf(fid, varargin{:});
end

function cfg = setdef(cfg, f, v)
if ~isfield(cfg, f) || isempty(cfg.(f)), cfg.(f) = v; end
end
