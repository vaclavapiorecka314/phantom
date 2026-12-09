function [G, R] = sweep_merge_gap(input_dir, cfgIn)
% SWEEP_MERGE_GAP  Volba slucovaci mezery podle shody s expertni anotaci.
%
% Proc to resime: validace ukazala fragmentaci 2,2, tedy na jednu expertni
% udalost pripadaji dve detekce. Expertni znacka trva medianove 0,75 s,
% detekovana 0,11 s. Expert tedy oznacuje cely ocni pohyb vcetne navratove
% faze, zatimco detektor zachyti jednotlive strme hrany zvlast. Slucovaci
% mezera 100 ms je na to kratka.
%
% Skript projde mrizku hodnot cfg.mergeGapSec a pro kazdou spocita
% fragmentaci, hustotu detekci a recall proti expertovi. Cilem je najit
% hodnotu, pri ktere fragmentace klesne k jedne, aniz by klesl recall.
%
% POZOR: prah zavisi na slucovani, protoze se hleda tak, aby hustota udalosti
% v N2 byla cilova. Prah se proto pro kazdou mezeru odvozuje znovu, stejne
% jako to dela score_phasic_rem.
%
% Pouziti:
%   [G, R] = sweep_merge_gap(faston_dir);
%   [G, R] = sweep_merge_gap(faston_dir, struct('gapList', [0.05 0.1 0.2 0.3 0.4 0.6]));

if nargin < 2, cfgIn = struct(); end
cfg = cfgIn;
cfg = setdef(cfg, 'gapList',      [0.05 0.10 0.15 0.20 0.30 0.40 0.60]);
cfg = setdef(cfg, 'excludeFiles', {});     % sem patri zaznamy vyrazene kontrolou kvality
cfg = setdef(cfg, 'maxFiles',     inf);
% --- parametry shodne se score_phasic_rem ---
cfg = setdef(cfg, 'chanA',        'EOG1');
cfg = setdef(cfg, 'chanB',        'EOG2');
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
cfg = setdef(cfg, 'miniLenSec',   4);
% --- expert ---
cfg = setdef(cfg, 'phaStart',     'Pha+');
cfg = setdef(cfg, 'phaEnd',       ['Pha', char(45)]);
cfg = setdef(cfg, 'maxPhaDurSec', 60);
cfg = setdef(cfg, 'tolSec',       0.5);
cfg = setdef(cfg, 'saveDir',      pwd);
cfg = setdef(cfg, 'plotFigures',  true);

files = dir(fullfile(input_dir, '*.mat'));
if ~isempty(cfg.excludeFiles)
    files = files(~ismember(string({files.name}), string(cfg.excludeFiles)));
end
nF = min(cfg.maxFiles, numel(files));
fprintf('Zpracovavam %d zaznamu krat %d hodnot mezery.\n', nF, numel(cfg.gapList));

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

    fs = double(data.fsample);
    n  = size(data.trial{1}, 2);
    iA = find(strcmpi(data.label, cfg.chanA), 1);
    iB = find(strcmpi(data.label, cfg.chanB), 1);
    if isempty(iA) || isempty(iB), fprintf('chybi EOG\n'); clear data; continue; end
    bip = double(data.trial{1}(iA,:)) - double(data.trial{1}(iB,:));
    [typ, smp] = ev_types_samples(data.event);
    clear data;

    [bb, aa] = butter(cfg.bpfiltord, cfg.bpfreq/(fs/2), 'bandpass');
    x = filtfilt(bb, aa, bip - mean(bip));
    v = abs([0, diff(x)]) * fs;
    clear bip;

    [remM, n2M] = build_masks(typ, smp, n, fs, x, v, cfg);
    remMin = sum(remM)/fs/60; n2Min = sum(n2M)/fs/60;
    if remMin < 5 || n2Min < 5, fprintf('malo dat\n'); continue; end

    exp = pair_markers(smp(typ == string(cfg.phaStart)), smp(typ == string(cfg.phaEnd)), ...
                       fs, cfg.maxPhaDurSec);

    for g = cfg.gapList
        c = cfg; c.mergeGapSec = g;
        thr = find_threshold(v, n2M, n2Min, cfg.targetN2, fs, c);
        if isnan(thr), continue; end
        [onR, offR] = detect_events(v, remM, thr, fs, c);
        dens = numel(onR)/remMin;
        durD = median((offR - onR + 1)/fs);

        rec = NaN; frag = NaN;
        if ~isempty(exp)
            tol = round(cfg.tolSec*fs);
            hit = false(size(exp,1),1); nDper = zeros(size(exp,1),1);
            for i = 1:size(exp,1)
                m = onR <= exp(i,2)+tol & offR >= exp(i,1)-tol;
                nDper(i) = sum(m); hit(i) = any(m);
            end
            rec = 100*mean(hit);
            frag = mean(nDper(hit));
        end
        rows(end+1,:) = { string(files(f).name), g, thr, dens, durD, rec, frag, ...
                          size(exp,1)/max(remMin,eps) }; %#ok<AGROW>
    end
    fprintf('hotovo\n');
    clear x v;
end

if isempty(rows), error('Zadny pouzitelny zaznam.'); end
R = cell2table(rows, 'VariableNames', {'file','gapSec','threshold','densDetekce', ...
    'medDurDetekce_s','recall_pct','fragmentace','densExpert'});
writetable(R, fullfile(cfg.saveDir, 'sweep_merge_gap_detail.csv'));

% ---------- souhrn ----------
gs = unique(R.gapSec);
rowsG = {};
for i = 1:numel(gs)
    m = R.gapSec == gs(i);
    rowsG(end+1,:) = { gs(i), median(R.threshold(m)), median(R.densDetekce(m)), ...
        median(R.medDurDetekce_s(m)), median(R.recall_pct(m),'omitnan'), ...
        median(R.fragmentace(m),'omitnan'), median(R.densExpert(m)) }; %#ok<AGROW>
end
G = cell2table(rowsG, 'VariableNames', {'gapSec','prah','densDetekce','medDurDetekce_s', ...
    'recall_pct','fragmentace','densExpert'});
writetable(G, fullfile(cfg.saveDir, 'sweep_merge_gap_souhrn.csv'));

fprintf('\n=====================================================\n');
fprintf('VOLBA SLUCOVACI MEZERY, mediany pres %d zaznamu\n', numel(unique(R.file)));
fprintf('=====================================================\n');
fprintf('%8s %8s %10s %10s %10s %12s\n', 'mezera', 'prah', 'hustota', 'trvani', 'recall', 'fragmentace');
for i = 1:height(G)
    fprintf('%8.2f %8.0f %10.2f %10.3f %10.1f %12.2f\n', G.gapSec(i), G.prah(i), ...
        G.densDetekce(i), G.medDurDetekce_s(i), G.recall_pct(i), G.fragmentace(i));
end
fprintf('\nExpertni hustota pro srovnani: %.2f udalosti za minutu\n', median(G.densExpert));
fprintf(['\nDoporuceni: vyberte nejmensi mezeru, pri ktere fragmentace klesne pod 1,2\n' ...
         'a recall neklesne o vic nez 2 procentni body proti vychozi hodnote 0,10 s.\n' ...
         'Podil fazicke REM se tim skoro nezmeni, protoze mini-epocha zustava 4 s,\n' ...
         'ale REM density bude srovnatelna s literaturou i s expertem.\n']);

if cfg.plotFigures
    fig = figure('Color','w','Position',[60 60 1200 400], 'Name','Volba slucovaci mezery');
    subplot(1,3,1); hold on; grid on;
    plot(G.gapSec, G.fragmentace, '-o', 'LineWidth', 1.8, 'Color', [0.72 0.53 0.10]);
    yline(1, 'k--'); yline(1.2, 'r--', 'hranice 1,2');
    xlabel('slučovací mezera [s]'); ylabel('detekcí na expertní událost');
    title('Fragmentace');
    subplot(1,3,2); hold on; grid on;
    plot(G.gapSec, G.recall_pct, '-o', 'LineWidth', 1.8, 'Color', [0.72 0.53 0.10]);
    xlabel('slučovací mezera [s]'); ylabel('recall [%]'); title('Senzitivita');
    subplot(1,3,3); hold on; grid on;
    plot(G.gapSec, G.densDetekce, '-o', 'LineWidth', 1.8, 'Color', [0.72 0.53 0.10]);
    yline(median(G.densExpert), 'b--', 'expert');
    xlabel('slučovací mezera [s]'); ylabel('hustota [/min]'); title('Hustota detekcí');
    sgtitle('Volba slučovací mezery proti expertní anotaci');
    saveas(fig, fullfile(cfg.saveDir, 'sweep_merge_gap.png'));
end
end

% ========================================================================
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
cnt = @(t) numel(first_out(@() detect_events(sig, mask, t, fs, cfg)))/maskMin;
if cnt(hi) > target, thr = hi; return; end
for it = 1:30
    mid = 0.5*(lo+hi);
    if cnt(mid) > target, lo = mid; else, hi = mid; end
    if (hi-lo)/max(hi,eps) < 1e-4, break; end
end
thr = 0.5*(lo+hi);
end

function o = first_out(fh), o = fh(); end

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
