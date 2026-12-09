function [T, S] = calibrate_ocular_index(input_dir, cfgIn)
% CALIBRATE_OCULAR_INDEX  Prah pro index ocniho puvodu z nulove distribuce v NREM 2.
%
% PROC
% Porovnani sparovanych a nesparovanych detekci ukazalo, ze nesparovane maji
% ocni charakter, ale nizsi amplitudu. Zhruba desetina z nich ma ale profil
% neslucitelny s ocnim puvodem. Chceme prah, ktery je odstrani, a chceme ho
% odvodit poctive, ne odhadem.
%
% MYSLENKA
% V NREM 2 se rychle ocni pohyby prakticky nevyskytuji, takze detekce, ktere
% tam detektor udela, tvori PRIROZENOU NULOVOU DISTRIBUCI indexu. Je to tataz
% uvaha, na ktere stoji kalibrace prahu rychlosti, jen aplikovana na jiny
% ukazatel. Zadny expert k tomu neni potreba.
%
% INDEXY
%   R_eog  rozkmit bipolarniho EOG deleny rozkmitem AFz v okne udalosti
%   r_12   korelace mezi EOG1 a EOG2 v okne udalosti
%          ocni dipol dava zapornou korelaci, protoze se do obou svodu
%          promita velmi ruzne; korova aktivita dava kladnou
%
% CO SKRIPT ZODPOVI
%   1) jsou R_eog a r_12 jen prevlecena amplituda, nebo nesou vlastni informaci
%   2) jak vypada nulova distribuce obou indexu v NREM 2
%   3) jaky prah odstrani co nejvic detekci v N2 pri minimalni ztrate
%      sparovanych detekci v REM
%
% Pouziti:
%   [T, S] = calibrate_ocular_index(faston_dir, struct('excludeFiles', {excl}, ...
%            'saveDir', faston_results));

if nargin < 2, cfgIn = struct(); end
cfg = cfgIn;
cfg = setdef(cfg, 'excludeFiles', {});
cfg = setdef(cfg, 'maxFiles',     inf);
% --- shodne se score_phasic_rem ---
cfg = setdef(cfg, 'chanA',        'EOG1');
cfg = setdef(cfg, 'chanB',        'EOG2');
cfg = setdef(cfg, 'chanFrontal',  'AFz');
cfg = setdef(cfg, 'bpfreq',       [0.5 5]);
cfg = setdef(cfg, 'bpfiltord',    2);
cfg = setdef(cfg, 'epochSec',     30);
cfg = setdef(cfg, 'remLabel',     'RM');
cfg = setdef(cfg, 'nremLabel',    'S2');
cfg = setdef(cfg, 'stimTypes',    {'OS','OD','OF'});
cfg = setdef(cfg, 'stimGuardSec', 5);
cfg = setdef(cfg, 'edgeGuardSec', 30);
% ---- maskovani arousalu ----
% POZOR: znacky A+ a A- v tomto souboru NEJSOU apnoe, ale arousaly, stejne
% jako AR. Znaceni bylo nekonzistentni. Podle sdeleni skorujiciho se ma brat
% 15 s od znacky A+ nebo AR jako arousal. Konec A- se proto nepouziva.
cfg = setdef(cfg, 'maskArousal',    true);
cfg = setdef(cfg, 'arousalTypes',   {'A+','AR'});
cfg = setdef(cfg, 'arousalPreSec',  0);
cfg = setdef(cfg, 'arousalPostSec', 15);
cfg = setdef(cfg, 'ampCapUv',     300);
cfg = setdef(cfg, 'velCapUvS',    2000);
cfg = setdef(cfg, 'artGuardSec',  1.0);
cfg = setdef(cfg, 'targetN2',     2.0);
cfg = setdef(cfg, 'minDurSec',    0.03);
cfg = setdef(cfg, 'maxDurSec',    0.5);
cfg = setdef(cfg, 'mergeGapSec',  0.3);      % po citlivostni analyze
% --- indexy ---
cfg = setdef(cfg, 'winSec',       0.25);
% --- expert ---
cfg = setdef(cfg, 'phaStart',     'Pha+');
cfg = setdef(cfg, 'phaEnd',       ['Pha', char(45)]);
cfg = setdef(cfg, 'maxPhaDurSec', 60);
cfg = setdef(cfg, 'tolSec',       1.0);
% --- mrizka prahu ---
cfg = setdef(cfg, 'gridR',        [0 0.5 0.75 1.0 1.25 1.5 2.0 2.5 3.0]);
cfg = setdef(cfg, 'gridC',        [1.0 0.5 0.25 0 -0.25 -0.5]);   % ponechat r_12 pod mezi
cfg = setdef(cfg, 'maxRecallLoss', 2.0);     % procentni body
cfg = setdef(cfg, 'saveDir',      pwd);
cfg = setdef(cfg, 'plotFigures',  true);

if ~exist(cfg.saveDir, 'dir'), mkdir(cfg.saveDir); end
files = dir(fullfile(input_dir, '*.mat'));
if ~isempty(cfg.excludeFiles)
    files = files(~ismember(string({files.name}), string(cfg.excludeFiles)));
end
nF = min(cfg.maxFiles, numel(files));

rows = {};
for f = 1:nF
    fprintf('(%d/%d) %s ... ', f, nF, files(f).name);
    try
        tmp = load(fullfile(input_dir, files(f).name));
    catch ME
        fprintf('CHYBA: %s\n', ME.message); continue;
    end
    fn = fieldnames(tmp); data = tmp.(fn{1}); clear tmp;
    if ~isfield(data,'event') || ~isfield(data,'fsample'), fprintf('preskok\n'); clear data; continue; end
    fs = double(data.fsample); n = size(data.trial{1}, 2);

    iA = find(strcmpi(data.label, cfg.chanA), 1);
    iB = find(strcmpi(data.label, cfg.chanB), 1);
    iF = find(strcmpi(data.label, cfg.chanFrontal), 1);
    if isempty(iA) || isempty(iB) || isempty(iF), fprintf('chybi kanaly\n'); clear data; continue; end
    [bb, aa] = butter(cfg.bpfiltord, cfg.bpfreq/(fs/2), 'bandpass');
    E1 = filtfilt(bb, aa, double(data.trial{1}(iA,:)) - mean(data.trial{1}(iA,:)));
    E2 = filtfilt(bb, aa, double(data.trial{1}(iB,:)) - mean(data.trial{1}(iB,:)));
    AF = filtfilt(bb, aa, double(data.trial{1}(iF,:)) - mean(data.trial{1}(iF,:)));
    BIP = E1 - E2;
    v = abs([0, diff(BIP)]) * fs;
    [typ, smp] = ev_types_samples(data.event);
    clear data;

    [remM, n2M] = build_masks(typ, smp, n, fs, BIP, v, cfg);
    remMin = sum(remM)/fs/60; n2Min = sum(n2M)/fs/60;
    if remMin < 5 || n2Min < 5, fprintf('malo dat\n'); continue; end

    thr = find_threshold(v, n2M, n2Min, cfg.targetN2, fs, cfg);
    if isnan(thr), fprintf('nelze najit prah\n'); continue; end
    [onR, offR] = detect_events(v, remM, thr, fs, cfg);
    [onN, offN] = detect_events(v, n2M,  thr, fs, cfg);

    exp = pair_markers(smp(typ == string(cfg.phaStart)), smp(typ == string(cfg.phaEnd)), ...
                       fs, cfg.maxPhaDurSec);
    tol = round(cfg.tolSec*fs);

    w = round(cfg.winSec*fs);
    for k = 1:2
        if k == 1, on = onR; off = offR; stg = "REM"; else, on = onN; off = offN; stg = "N2"; end
        for j = 1:numel(on)
            a = max(1, on(j)-w); b = min(n, off(j)+w);
            if b-a < 5, continue; end
            ppB = range(BIP(a:b)); ppF = range(AF(a:b));
            r12 = corr2vec(E1(a:b), E2(a:b));
            mt = false;
            if k == 1 && ~isempty(exp)
                mt = any(exp(:,1) - tol <= on(j) & exp(:,2) + tol >= on(j));
            end
            rows(end+1,:) = { string(files(f).name), stg, on(j), mt, ppB, ppF, ...
                              ppB/max(ppF,eps), r12 }; %#ok<AGROW>
        end
    end
    fprintf('REM %d, N2 %d detekci\n', numel(onR), numel(onN));
    clear E1 E2 AF BIP v;
end

if isempty(rows), error('Zadne detekce.'); end
T = cell2table(rows, 'VariableNames', {'file','stadium','sample','matched', ...
    'pp_BIP','pp_AFz','R_eog','r_12'});
writetable(T, fullfile(cfg.saveDir, 'ocularni_index_detekce.csv'));

isREM = T.stadium == "REM";
isN2  = T.stadium == "N2";
mt    = logical(T.matched) & isREM;
um    = ~logical(T.matched) & isREM;

fprintf('\n=====================================================\n');
fprintf('Detekci celkem %d: REM %d (sparovanych %d), N2 %d\n', ...
    height(T), sum(isREM), sum(mt), sum(isN2));

% =====================================================================
% 1. Jsou indexy jen prevlecena amplituda?
% =====================================================================
fprintf('\n--- 1. REDUNDANCE INDEXU S AMPLITUDOU ---\n');
for nm = {'R_eog','r_12','pp_AFz'}
    a = T.(nm{1}); b = T.pp_BIP;
    ok = isfinite(a) & isfinite(b);
    rho = spearman(a(ok), b(ok));
    fprintf('Spearman %s proti rozkmitu bipolarniho EOG: %+.3f\n', nm{1}, rho);
end
fprintf(['Vyklad: hodnota nad zhruba 0,7 v absolutni hodnote znamena, ze index\n' ...
         'je do znacne miry jen prevlecena amplituda a jako nezavisly argument\n' ...
         'neobstoji. Korelace EOG1 a EOG2 je na amplitude nezavisla z konstrukce.\n']);

% =====================================================================
% 2. Nulova distribuce v NREM 2
% =====================================================================
fprintf('\n--- 2. NULOVA DISTRIBUCE V NREM 2 ---\n');
pct = [1 5 10 25 50 75 90 95 99];
for nm = {'R_eog','r_12'}
    vN = T.(nm{1})(isN2); vN = vN(isfinite(vN));
    vM = T.(nm{1})(mt);   vM = vM(isfinite(vM));
    vU = T.(nm{1})(um);   vU = vU(isfinite(vU));
    fprintf('%s\n', nm{1});
    fprintf('   percentil %s\n', sprintf('%7d', pct));
    fprintf('   N2        %s\n', sprintf('%7.2f', prctile(vN, pct)));
    fprintf('   REM spar. %s\n', sprintf('%7.2f', prctile(vM, pct)));
    fprintf('   REM nesp. %s\n', sprintf('%7.2f', prctile(vU, pct)));
end

% =====================================================================
% 3. Mrizka prahu
% =====================================================================
fprintf('\n--- 3. VOLBA PRAHU ---\n');
fprintf('%8s %8s %12s %12s %12s %12s\n', 'R_eog', 'r_12', 'N2 odstr.', 'nesp. odstr.', ...
    'spar. odstr.', 'zbyva REM');
rowsS = {};
for gR = cfg.gridR
    for gC = cfg.gridC
        keep = @(idx) (T.R_eog(idx) >= gR) & (T.r_12(idx) <= gC);
        kN = keep(isN2); kM = keep(mt); kU = keep(um);
        remN2 = 100*(1 - mean(kN));
        remM_ = 100*(1 - mean(kM));
        remU  = 100*(1 - mean(kU));
        zb    = 100*mean(keep(isREM));
        rowsS(end+1,:) = { gR, gC, remN2, remU, remM_, zb }; %#ok<AGROW>
        fprintf('%8.2f %8.2f %11.1f%% %11.1f%% %11.1f%% %11.1f%%\n', ...
            gR, gC, remN2, remU, remM_, zb);
    end
end
S = cell2table(rowsS, 'VariableNames', {'minR_eog','maxR_12','pctOdstranenoN2', ...
    'pctOdstranenoNesparovanych','pctOdstranenoSparovanych','pctZbyvaREM'});
writetable(S, fullfile(cfg.saveDir, 'ocularni_index_mrizka.csv'));

ok = S.pctOdstranenoSparovanych <= cfg.maxRecallLoss;
if any(ok)
    Sok = S(ok, :);
    [~, bi] = max(Sok.pctOdstranenoN2);
    fprintf('\nDOPORUCENI pri ztrate sparovanych do %.1f procentnich bodu:\n', cfg.maxRecallLoss);
    fprintf('   R_eog alespon %.2f a r_12 nejvyse %.2f\n', Sok.minR_eog(bi), Sok.maxR_12(bi));
    fprintf('   odstrani %.1f %% detekci v N2, %.1f %% nesparovanych v REM,\n', ...
        Sok.pctOdstranenoN2(bi), Sok.pctOdstranenoNesparovanych(bi));
    fprintf('   a jen %.1f %% sparovanych. V REM zbyva %.1f %% detekci.\n', ...
        Sok.pctOdstranenoSparovanych(bi), Sok.pctZbyvaREM(bi));
else
    fprintf('\nZadna kombinace nesplnila limit ztraty sparovanych.\n');
end
fprintf(['\nPozor: kriterium na indexy se pridava K prahu rychlosti, nenahrazuje ho.\n' ...
         'Pokud se zavede, musi se prah rychlosti prekalibrovat, protoze cilova\n' ...
         'hustota v N2 se po odfiltrovani zmeni.\n']);

% =====================================================================
% obrazky
% =====================================================================
if cfg.plotFigures
    fig = figure('Color','w','Position',[50 50 1400 760], 'Name','Ocularni index');

    subplot(2,3,1); hold on; grid on;
    hist3norm(T.R_eog(isN2), T.R_eog(mt), T.R_eog(um), linspace(0, 20, 60));
    xlabel('R_{eog}'); ylabel('podíl'); title('Poměr rozkmitu EOG ku AFz');
    legend({'N2','REM spárované','REM nespárované'}, 'Location','northeast');

    subplot(2,3,2); hold on; grid on;
    hist3norm(T.r_12(isN2), T.r_12(mt), T.r_12(um), linspace(-1, 1, 60));
    xlabel('r_{12}'); ylabel('podíl'); title('Korelace EOG1 a EOG2');

    subplot(2,3,3); hold on; grid on;
    hist3norm(log10(T.pp_BIP(isN2)), log10(T.pp_BIP(mt)), log10(T.pp_BIP(um)), linspace(0, 3, 60));
    xlabel('log_{10} rozkmit bipolárního EOG'); ylabel('podíl'); title('Amplituda');

    subplot(2,3,4); hold on; grid on;
    sc(T.R_eog(isN2), T.r_12(isN2), [0.75 0.75 0.78]);
    sc(T.R_eog(um),   T.r_12(um),   [0.90 0.60 0.25]);
    sc(T.R_eog(mt),   T.r_12(mt),   [0.10 0.45 0.70]);
    xlim([0 20]); ylim([-1 1]);
    xlabel('R_{eog}'); ylabel('r_{12}'); title('Dvourozměrné rozdělení');

    subplot(2,3,5); hold on; grid on;
    gr = unique(S.minR_eog);
    for c = unique(S.maxR_12)'
        m = S.maxR_12 == c;
        plot(S.pctOdstranenoSparovanych(m), S.pctOdstranenoN2(m), '-o', ...
            'LineWidth', 1.4, 'DisplayName', sprintf('r_{12} <= %.2f', c));
    end
    xline(cfg.maxRecallLoss, 'r--', 'HandleVisibility','off');
    xlabel('odstraněno spárovaných [%]'); ylabel('odstraněno v N2 [%]');
    title('Zisk proti ztrátě'); legend('show', 'Location','southeast');

    subplot(2,3,6); hold on; grid on;
    scatter(T.pp_BIP(mt), T.R_eog(mt), 6, [0.10 0.45 0.70], 'filled', 'MarkerFaceAlpha', 0.25);
    scatter(T.pp_BIP(um), T.R_eog(um), 6, [0.90 0.60 0.25], 'filled', 'MarkerFaceAlpha', 0.25);
    set(gca, 'XScale', 'log'); ylim([0 20]);
    xlabel('rozkmit bipolárního EOG [uV]'); ylabel('R_{eog}');
    title('Je index jen amplituda?');

    sgtitle('Kalibrace okulárního indexu, NREM 2 jako nulová distribuce');
    saveas(fig, fullfile(cfg.saveDir, 'ocularni_index.png'));
end
fprintf('\nUlozeno do %s\n', cfg.saveDir);
end

% ========================================================================
function hist3norm(a, b, c, edges)
for v = {a, b, c}
    x = v{1}; x = x(isfinite(x));
    if isempty(x), continue; end
    histogram(x, edges, 'Normalization', 'probability', 'FaceAlpha', 0.45, 'EdgeColor','none');
end
end

function sc(x, y, col)
ok = isfinite(x) & isfinite(y);
x = x(ok); y = y(ok);
if numel(x) > 4000
    i = randperm(numel(x), 4000); x = x(i); y = y(i);
end
scatter(x, y, 5, col, 'filled', 'MarkerFaceAlpha', 0.25);
end

function rho = spearman(x, y)
rx = tiedrank_(x); ry = tiedrank_(y);
rx = rx - mean(rx); ry = ry - mean(ry);
rho = sum(rx.*ry) / sqrt(sum(rx.^2)*sum(ry.^2));
end

function r = tiedrank_(x)
[~, i] = sort(x); r = zeros(size(x)); r(i) = 1:numel(x);
[u, ~, g] = unique(x);
for k = 1:numel(u)
    m = g == k;
    if sum(m) > 1, r(m) = mean(r(m)); end
end
end

function r = corr2vec(a, b)
a = a(:) - mean(a); b = b(:) - mean(b);
d = sqrt(sum(a.^2)*sum(b.^2));
if d == 0, r = NaN; else, r = sum(a.*b)/d; end
end

% ---- sdilene s ostatnimi skripty, parametry musi zustat shodne ----
function [remM, n2M] = build_masks(typ, smp, n, fs, x, v, cfg)
remM = erode_mask(stage_mask(typ, smp, string(cfg.remLabel),  n, fs, cfg.epochSec), round(cfg.edgeGuardSec*fs));
n2M  = erode_mask(stage_mask(typ, smp, string(cfg.nremLabel), n, fs, cfg.epochSec), round(cfg.edgeGuardSec*fs));
sg = round(cfg.stimGuardSec*fs);
bad = false(1, n);
for t = 1:numel(cfg.stimTypes)
    ss = smp(typ == string(cfg.stimTypes{t}));
    for j = 1:numel(ss), bad(max(1,ss(j)-sg):min(n,ss(j)+sg)) = true; end
end
% maska arousalu: 15 s od znacky A+ nebo AR
if cfg.maskArousal
    pre  = round(cfg.arousalPreSec  * fs);
    post = round(cfg.arousalPostSec * fs);
    for t = 1:numel(cfg.arousalTypes)
        ss = smp(typ == string(cfg.arousalTypes{t}));
        for j = 1:numel(ss)
            bad(max(1, ss(j)-pre) : min(n, ss(j)+post)) = true;
        end
    end
end
bad = bad | dilate_mask((abs(x) > cfg.ampCapUv) | (v > cfg.velCapUvS), round(cfg.artGuardSec*fs));
remM = remM & ~bad; n2M = n2M & ~bad;
end

function [on, off] = detect_events(sig, mask, thr, fs, cfg)
supra = (sig > thr) & mask;
dd = diff([false, supra, false]);
on = find(dd == 1); off = find(dd == -1) - 1;
dur = (off - on + 1)/fs;
keep = dur >= cfg.minDurSec & dur <= cfg.maxDurSec;
on = on(keep); off = off(keep);
[on, off] = merge_runs(on, off, round(cfg.mergeGapSec*fs));
end

function thr = find_threshold(sig, mask, maskMin, target, fs, cfg)
lo = median(sig(mask)); hi = max(sig(mask));
if ~isfinite(lo) || ~isfinite(hi) || hi <= lo, thr = NaN; return; end
cnt = @(t) numel(detect_events(sig, mask, t, fs, cfg))/maskMin;
if cnt(hi) > target, thr = hi; return; end
for it = 1:30
    mid = 0.5*(lo+hi);
    if cnt(mid) > target, lo = mid; else, hi = mid; end
    if (hi-lo)/max(hi,eps) < 1e-4, break; end
end
thr = 0.5*(lo+hi);
end

function pairs = pair_markers(sPlus, sMinus, fs, maxDurSec)
sPlus = sort(sPlus(:)); sMinus = sort(sMinus(:));
pairs = zeros(0,2);
for k = 1:numel(sPlus)
    nx = sMinus(find(sMinus > sPlus(k), 1, 'first'));
    if isempty(nx), continue; end
    if k < numel(sPlus) && nx > sPlus(k+1), continue; end
    if (nx - sPlus(k))/fs > maxDurSec, continue; end
    pairs(end+1,:) = [sPlus(k), nx]; %#ok<AGROW>
end
end

function m = stage_mask(typ, smp, label, n, fs, epochSec)
m = false(1, n); half = round(epochSec/2*fs);
ss = smp(typ == label);
for i = 1:numel(ss), m(max(1, ss(i)-half) : min(n, ss(i)+half-1)) = true; end
end

function [on, off] = find_runs(mask)
mask = logical(mask(:))'; dd = diff([false, mask, false]);
on = find(dd == 1); off = find(dd == -1) - 1;
end

function [on2, off2] = merge_runs(on, off, gap)
on2 = []; off2 = [];
if isempty(on), return; end
co = on(1); cf = off(1);
for j = 2:numel(on)
    if (on(j) - cf - 1) <= gap, cf = max(cf, off(j));
    else, on2(end+1) = co; off2(end+1) = cf; co = on(j); cf = off(j); end %#ok<AGROW>
end
on2(end+1) = co; off2(end+1) = cf;
end

function m2 = erode_mask(m, g)
m2 = false(size(m)); [on, off] = find_runs(m);
for i = 1:numel(on)
    a = on(i)+g; b = off(i)-g;
    if a <= b, m2(a:b) = true; end
end
end

function m2 = dilate_mask(m, g)
m2 = m; n = numel(m); [on, off] = find_runs(m);
for i = 1:numel(on), m2(max(1,on(i)-g):min(n,off(i)+g)) = true; end
end

function [typ, smp] = ev_types_samples(ev)
n = numel(ev); typ = strings(1, n); smp = nan(1, n);
for e = 1:n
    x = ev(e).type;
    if ~isempty(x)
        if iscell(x), x = x{1}; end
        if ischar(x), typ(e) = string(x(:).');
        elseif isstring(x), typ(e) = x(1); end
    end
    s = ev(e).sample;
    if ~isempty(s) && isnumeric(s), smp(e) = double(s(1)); end
end
end

function cfg = setdef(cfg, f, v)
if ~isfield(cfg, f) || isempty(cfg.(f)), cfg.(f) = v; end
end
