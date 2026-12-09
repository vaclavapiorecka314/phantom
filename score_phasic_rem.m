function [Sum, Sens] = score_phasic_rem(input_dir, out_dir, cfgIn)
% SCORE_PHASIC_REM  Finalni skorovani fazicke a tonicke REM.
%
% Aplikuje volby zafixovane v protokolu:
%   signal        bipolarni EOG1 minus EOG2, velikost rychlosti |d/dt|
%   pasmo         0.5 az 5 Hz, Butterworth 2. radu, twopass
%   pracovni bod  prah per zaznam tak, aby hustota v N2 byla 2 udalosti/min
%   negativni kontrola  ocistene N2 (bez hranic stadii, stimulaci, arousalu
%                 a artefaktu)
%   maskovani     arousaly 15 s od znacky A+ nebo AR (A+ a A- NEJSOU apnoe,
%                 A- se nepouziva), okoli stimulacnich znacek, artefakty
%   mini-epocha   4 s, fazicka pri alespon 1 udalosti, dlazdicuje se uvnitr
%                 souvislych useku REM, nikdy nepresahne hranici stadia
%
% Vystupy:
%   Sum   souhrn na zaznam: prah, kvalita, REM density, % fazicke REM, TST
%         a priznaky vyrazeni (excl_ratio, excl_scale, excl_rem, excl_tst)
%   Sens  citlivostni tabulka: % fazicke pro mini-epochy 1 az 5 s a pravidla 1 a 2
%   a pro kazdy zaznam soubor scoring_<zaznam> v out_dir (struktura scoring):
%     events      detekce v REM, tabulka onset, offset (vzorky), durSec
%     events_n2   detekce v N2 ve stejnem formatu
%     maskRuns    .rem a .n2 = [zacatek konec] ocistenych useku ve vzorcich
%     mini, trl_phasic, trl_tonic, threshold, scale, remMin, n2Min, tstMin
%     runGapsSec  mezery mezi sousednimi nadprahovymi useky v REM (s),
%                 po filtru trvani a PRED slucovanim, jen uvnitr jednoho
%                 souvisleho useku ocistene REM
%     cfg         konfigurace vcetne cfg.version
%   Pole events_n2 a maskRuns potrebuje load_record_phantom (a pres nej
%   evaluate_full_rem a import_rem_markers).
%
% Zmeny ve verzi 2.1.0 (2026-12-09): uklada runGapsSec, mezery mezi
%   nadprahovymi useky v REM pred slucovanim, pro derive_merge_gap_labelfree.
%   Detekce ani prah se nemeni.
%
% Zmeny ve verzi 2.0.0 (2026-12-09), detekce ani prah se nemeni:
%   * uklada events_n2, maskRuns a cfg.version
%   * kriterium celkove doby spanku: TST pod minTstMin (vychozi 360 min,
%     podle Metodiky), TST = pocet 30 s epoch S1, S2, S3, RM
%   * popisny test skupin jen pokud je k dispozici ranksum
%
% Pouziti:
%   [Sum, Sens] = score_phasic_rem(input_dir, 'C:\...\scoring');
%   writetable(Sum,  'skorovani_souhrn.csv');
%   writetable(Sens, 'skorovani_citlivost.csv');

if nargin < 3, cfgIn = struct(); end
cfg = cfgIn;
% ---- signal ----
cfg = setdef(cfg, 'chanA',        'EOG1');
cfg = setdef(cfg, 'chanB',        'EOG2');
cfg = setdef(cfg, 'bpfreq',       [0.5 5]);
cfg = setdef(cfg, 'bpfiltord',    2);
% ---- stadia a znacky ----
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
% ---- artefakty ----
cfg = setdef(cfg, 'ampCapUv',     300);
cfg = setdef(cfg, 'velCapUvS',    2000);
cfg = setdef(cfg, 'artGuardSec',  1.0);
% ---- detekce ----
cfg = setdef(cfg, 'targetN2',     2.0);       % pracovni bod, udalosti/min v N2
cfg = setdef(cfg, 'minDurSec',    0.03);
cfg = setdef(cfg, 'maxDurSec',    0.5);
cfg = setdef(cfg, 'mergeGapSec',  0.1);
% ---- mini-epochy ----
cfg = setdef(cfg, 'miniLenSec',   4);         % shodne s delkou spektralniho okna
cfg = setdef(cfg, 'minEvents',    1);
cfg = setdef(cfg, 'sensLens',     [1 2 3 4 5]);
cfg = setdef(cfg, 'sensRules',    [1 2]);
% ---- REM periody ----
cfg = setdef(cfg, 'remMergeMin',  15);
cfg = setdef(cfg, 'minRemPerMin', 3);
% ---- vyrazovaci kriteria ----
cfg = setdef(cfg, 'minRatio',     2.0);
cfg = setdef(cfg, 'minRemMin',    40);
cfg = setdef(cfg, 'scaleFactor',  3.0);       % meritko mimo median krat tento faktor
cfg = setdef(cfg, 'minTstMin',    360);       % celkova doba spanku, min (Metodika: 6 h)
cfg = setdef(cfg, 'sleepLabels',  {'S1','S2','S3','RM'});
cfg = setdef(cfg, 'excludeFiles', {});
% ---- verze ----
% Pri kazde zmene kodu zvysit. Pro publikovane vysledky doplnit commit, napr.
% cfg.version = '2.0.0 (2026-12-09, commit abc1234)'.
cfg = setdef(cfg, 'version',      '2.1.0 (2026-12-09)');

if ~exist(out_dir, 'dir'), mkdir(out_dir); end

files = dir(fullfile(input_dir, '*.mat'));
if ~isempty(cfg.excludeFiles)
    files = files(~ismember(string({files.name}), string(cfg.excludeFiles)));
end

rows = {}; sensRows = {};

for f = 1:numel(files)
    fprintf('(%d/%d) %s ... ', f, numel(files), files(f).name);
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
    ok = isfinite(smp) & smp >= 1; typ = typ(ok); smp = smp(ok);
    grp = group_from_types(typ);

    % ---------- signal ----------
    [bb, aa] = butter(cfg.bpfiltord, cfg.bpfreq/(fs/2), 'bandpass');
    x = filtfilt(bb, aa, bip - mean(bip));
    v = abs([0, diff(x)]) * fs;
    clear bip;

    % ---------- masky ----------
    remRaw = stage_mask(typ, smp, string(cfg.remLabel),  n, fs, cfg.epochSec);   % pro REM periody
    remM   = erode_mask(remRaw, round(cfg.edgeGuardSec*fs));
    n2M    = erode_mask(stage_mask(typ, smp, string(cfg.nremLabel), n, fs, cfg.epochSec), ...
                        round(cfg.edgeGuardSec*fs));

    sg = round(cfg.stimGuardSec*fs);
    stimM = false(1, n);
    for t = 1:numel(cfg.stimTypes)
        ss = smp(typ == string(cfg.stimTypes{t}));
        for j = 1:numel(ss), stimM(max(1,ss(j)-sg):min(n,ss(j)+sg)) = true; end
    end

    apM = false(1, n);
    % maska arousalu: 15 s od znacky A+ nebo AR
    if cfg.maskArousal
        pre  = round(cfg.arousalPreSec  * fs);
        post = round(cfg.arousalPostSec * fs);
        for t = 1:numel(cfg.arousalTypes)
            ss = smp(typ == string(cfg.arousalTypes{t}));
            for j = 1:numel(ss)
                apM(max(1, ss(j)-pre) : min(n, ss(j)+post)) = true;
            end
        end
    end

    artM = dilate_mask((abs(x) > cfg.ampCapUv) | (v > cfg.velCapUvS), round(cfg.artGuardSec*fs));

    badM = stimM | apM | artM;   % apM je nyni maska arousalu
    remM = remM & ~badM;
    n2M  = n2M  & ~badM;

    remMin = sum(remM)/fs/60;  n2Min = sum(n2M)/fs/60;
    % celkova doba spanku z hypnogramu: pocet epoch spanku (duplicitni znacka
    % na stejnem vzorku se pocita jednou)
    tstMin = numel(unique(smp(ismember(typ, string(cfg.sleepLabels))))) * cfg.epochSec / 60;
    if remMin < 5 || n2Min < 5, fprintf('malo dat po maskovani\n'); continue; end

    % ---------- meritko a prah ----------
    base = v(remM); med = median(base); scale = 1.4826*median(abs(base-med));
    thr = find_threshold(v, n2M, n2Min, cfg.targetN2, fs, cfg);
    if isnan(thr), fprintf('nelze najit prah\n'); continue; end

    [onR, offR] = detect_events(v, remM, thr, fs, cfg);
    [onN, offN] = detect_events(v, n2M,  thr, fs, cfg);
    runGapsSec  = run_gaps(v, remM, thr, fs, cfg);
    densREM = numel(onR)/remMin;  densN2 = numel(onN)/n2Min;
    ratio = densREM/max(densN2, eps);

    % ---------- REM periody z nemaskovane masky ----------
    [pOn, pOff] = find_runs(remRaw);
    [pOn, pOff] = merge_runs(pOn, pOff, round(cfg.remMergeMin*60*fs));
    dur = (pOff-pOn+1)/fs/60;
    keep = dur >= cfg.minRemPerMin;
    pOn = pOn(keep); pOff = pOff(keep);
    nPer = numel(pOn);

    % ---------- mini-epochy, primarni definice ----------
    [mini, trlP, trlT] = build_mini(remM, onR, fs, cfg.miniLenSec, cfg.minEvents, pOn, pOff);
    nMini = height(mini);
    if nMini == 0
        fprintf('zadne mini-epochy po maskovani, preskakuji\n');
        continue;
    end
    pctPhasic = 100*mean(mini.isPhasic);

    % podil po REM periodach. Pri nulovem poctu period zustavaji NaN, coz je
    % zamerne: zaznam se nevyradi, jen se neda spocitat vyvoj napric noci.
    pctPerPeriod = nan(1, max(nPer,1));
    for p = 1:nPer
        m = mini.period == p;
        if any(m), pctPerPeriod(p) = 100*mean(mini.isPhasic(m)); end
    end
    if nPer >= 1
        pctFirst = pctPerPeriod(1);
        pctLast  = pctPerPeriod(nPer);
    else
        pctFirst = NaN; pctLast = NaN;
    end

    % ---------- citlivostni mrizka ----------
    for L = cfg.sensLens
        for rule = cfg.sensRules
            mm = build_mini(remM, onR, fs, L, rule, pOn, pOff);
            if isempty(mm), continue; end
            sensRows(end+1,:) = { string(files(f).name), grp, L, rule, ...
                height(mm), 100*mean(mm.isPhasic) }; %#ok<AGROW>
        end
    end

    % ---------- ulozeni ----------
    scoring = struct();
    scoring.file       = files(f).name;
    scoring.group      = grp;
    scoring.fsample    = fs;
    scoring.threshold  = thr;
    scoring.scale      = scale;
    scoring.events     = table(onR(:), offR(:), (offR(:)-onR(:)+1)/fs, ...
                               'VariableNames', {'onset','offset','durSec'});
    scoring.events_n2  = table(onN(:), offN(:), (offN(:)-onN(:)+1)/fs, ...
                               'VariableNames', {'onset','offset','durSec'});
    [mrOn, mrOff] = find_runs(remM);  [mnOn, mnOff] = find_runs(n2M);
    scoring.maskRuns   = struct('rem', [mrOn(:), mrOff(:)], 'n2', [mnOn(:), mnOff(:)]);
    scoring.mini       = mini;
    scoring.trl_phasic = trlP;      % [beg end offset period nEvents]
    scoring.trl_tonic  = trlT;
    scoring.remMin     = remMin;
    scoring.n2Min      = n2Min;
    scoring.tstMin     = tstMin;
    scoring.runGapsSec = runGapsSec;
    scoring.cfg        = cfg;
    save(fullfile(out_dir, ['scoring_' files(f).name]), 'scoring', '-v7.3');

    % kazda polozka se vynuti na skalar, jinak by se radek rozsiril a
    % cell2table by hlasil nesouhlas poctu nazvu sloupcu
    newRow = { string(files(f).name), grp, sc1(thr), sc1(scale), sc1(ratio), ...
        sc1(densREM), sc1(densN2), sc1(remMin), sc1(n2Min), sc1(nMini), ...
        sc1(pctPhasic), sc1(nPer), sc1(pctFirst), sc1(pctLast), ...
        sc1(size(trlP,1)), sc1(size(trlT,1)), sc1(tstMin) };
    if numel(newRow) ~= 17
        error('Radek ma %d polozek misto 17, soubor %s.', numel(newRow), files(f).name);
    end
    rows(end+1,:) = newRow; %#ok<AGROW>

    fprintf('prah %.0f, pomer %.1f, REM density %.1f/min, fazicka %.1f %%\n', ...
        thr, ratio, densREM, pctPhasic);
    clear x v;
end

if isempty(rows)
    error(['Nebyl zpracovan zadny zaznam. Nejcastejsi priciny:\n' ...
           '  1) ve slozce %s nejsou soubory .mat, nebo je zadana spatna cesta\n' ...
           '  2) vsechny soubory byly preskoceny, viz hlasky ve vypisu vyse\n' ...
           'Nalezeno souboru .mat: %d'], input_dir, numel(files));
end

Sum = cell2table(rows, 'VariableNames', {'file','group','threshold','scale','ratio', ...
    'densREM_perMin','densN2_perMin','REM_min','N2_min','nMini','pctPhasic','nRemPeriods', ...
    'pctPhasic_period1','pctPhasic_periodLast','nTrialsPhasic','nTrialsTonic','TST_min'});

Sens = cell2table(sensRows, 'VariableNames', {'file','group','miniLenSec','minEvents','nMini','pctPhasic'});

% ---------- vyrazovaci kriteria ----------
medScale = median(Sum.scale);
Sum.excl_ratio = Sum.ratio < cfg.minRatio;
Sum.excl_scale = Sum.scale > cfg.scaleFactor*medScale | Sum.scale < medScale/cfg.scaleFactor;
Sum.excl_rem   = Sum.REM_min < cfg.minRemMin;
Sum.excl_tst   = Sum.TST_min < cfg.minTstMin;
Sum.excluded   = Sum.excl_ratio | Sum.excl_scale | Sum.excl_rem | Sum.excl_tst;
Sum.version    = repmat(string(cfg.version), height(Sum), 1);

fprintf('\n=====================================================\n');
fprintf('SKOROVANI DOKONCENO: %d zaznamu, verze %s\n', height(Sum), cfg.version);
fprintf('=====================================================\n');
fprintf('Median prahu %.0f uV/s, median pomeru %.1f\n', median(Sum.threshold), median(Sum.ratio));
fprintf('REM density: median %.2f/min, rozsah %.2f az %.2f\n', ...
    median(Sum.densREM_perMin), min(Sum.densREM_perMin), max(Sum.densREM_perMin));
fprintf('Fazicka REM: median %.1f %%, IQR %.1f, rozsah %.1f az %.1f %%\n', ...
    median(Sum.pctPhasic), iqr(Sum.pctPhasic), min(Sum.pctPhasic), max(Sum.pctPhasic));
fprintf('\nVyrazeno %d zaznamu:\n', sum(Sum.excluded));
for i = find(Sum.excluded)'
    d = strings(0,1);
    if Sum.excl_ratio(i), d(end+1) = sprintf("pomer %.2f", Sum.ratio(i)); end %#ok<AGROW>
    if Sum.excl_scale(i), d(end+1) = sprintf("meritko %.0f", Sum.scale(i)); end %#ok<AGROW>
    if Sum.excl_rem(i),   d(end+1) = sprintf("REM %.0f min", Sum.REM_min(i)); end %#ok<AGROW>
    if Sum.excl_tst(i),   d(end+1) = sprintf("TST %.0f min", Sum.TST_min(i)); end %#ok<AGROW>
    fprintf('  %-18s %-5s %s\n', Sum.file(i), Sum.group(i), strjoin(d, ", "));
end
K = Sum(~Sum.excluded, :);
fprintf('\nZbyva %d zaznamu: stim %d, sham %d\n', height(K), sum(K.group=="stim"), sum(K.group=="sham"));
if sum(K.group=="stim") >= 3 && sum(K.group=="sham") >= 3 && exist('ranksum', 'file') == 2
    p1 = ranksum(K.pctPhasic(K.group=="stim"), K.pctPhasic(K.group=="sham"));
    p2 = ranksum(K.densREM_perMin(K.group=="stim"), K.densREM_perMin(K.group=="sham"));
    fprintf('POPISNE (ne hlavni hypoteza): %% fazicke p = %.3f, REM density p = %.3f\n', p1, p2);
end
end

% ========================================================================
function [mini, trlP, trlT] = build_mini(remM, onEv, fs, lenSec, minEv, pOn, pOff)
len = round(lenSec*fs);
[rOn, rOff] = find_runs(remM);
begs = []; ends = []; per = [];
for r = 1:numel(rOn)
    st = rOn(r);
    while st + len - 1 <= rOff(r)
        begs(end+1,1) = st; ends(end+1,1) = st+len-1; %#ok<AGROW>
        p = find(pOn <= st & pOff >= st, 1);
        if isempty(p), p = NaN; end
        per(end+1,1) = p; %#ok<AGROW>
        st = st + len;
    end
end
if isempty(begs)
    % prazdna tabulka MUSI mit stejne sloupce, jinak mini.isPhasic spadne
    mini = table(zeros(0,1), zeros(0,1), zeros(0,1), zeros(0,1), false(0,1), ...
        'VariableNames', {'begsample','endsample','period','nEvents','isPhasic'});
    trlP = zeros(0,5); trlT = zeros(0,5); return;
end
nEv = zeros(numel(begs),1);
for m = 1:numel(begs)
    nEv(m) = sum(onEv >= begs(m) & onEv <= ends(m));
end
isPha = nEv >= minEv;
mini = table(begs, ends, per, nEv, isPha, ...
    'VariableNames', {'begsample','endsample','period','nEvents','isPhasic'});
% trl pro FieldTrip: [begsample endsample offset period nEvents]
trlP = [begs(isPha), ends(isPha), zeros(sum(isPha),1), per(isPha), nEv(isPha)];
trlT = [begs(~isPha), ends(~isPha), zeros(sum(~isPha),1), per(~isPha), nEv(~isPha)];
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

function g = run_gaps(sig, mask, thr, fs, cfg)
% Mezery mezi sousednimi nadprahovymi useky (po filtru trvani, pred
% slucovanim) v s. Pocita se jen mezera uvnitr jednoho souvisleho useku
% masky, ne pres vyloucene misto.
supra = (sig > thr) & mask;
dd = diff([false, supra, false]);
on = find(dd == 1); off = find(dd == -1) - 1;
dur = (off - on + 1)/fs;
keep = dur >= cfg.minDurSec & dur <= cfg.maxDurSec;
on = on(keep); off = off(keep);
g = zeros(0,1);
if numel(on) < 2, return; end
[mOn, mOff] = find_runs(mask);
seg = zeros(size(on));
for k = 1:numel(on), seg(k) = find(mOn <= on(k) & mOff >= on(k), 1); end
same = seg(2:end) == seg(1:end-1);
gap = (on(2:end) - off(1:end-1) - 1)/fs;
g = gap(same); g = g(:);
end

function thr = find_threshold(sig, mask, maskMin, target, fs, cfg)
lo = median(sig(mask)); hi = max(sig(mask));
if ~isfinite(lo) || ~isfinite(hi) || hi <= lo, thr = NaN; return; end
cnt = @(t) numel_first(detect_events(sig, mask, t, fs, cfg))/maskMin;
if cnt(hi) > target, thr = hi; return; end
for it = 1:30
    mid = 0.5*(lo+hi);
    if cnt(mid) > target, lo = mid; else, hi = mid; end
    if (hi-lo)/max(hi,eps) < 1e-4, break; end
end
thr = 0.5*(lo+hi);
end

function k = numel_first(x), k = numel(x); end

function cfg = setdef(cfg, f, v)
if ~isfield(cfg, f) || isempty(cfg.(f)), cfg.(f) = v; end
end

function v = sc1(x)
% Vynuti skalar. Prazdna hodnota se stane NaN, delsi vektor se orizne na prvek.
if isempty(x), v = NaN; elseif isscalar(x), v = x; else, v = x(1); end
end

function m = stage_mask(typ, smp, label, n, fs, epochSec)
m = false(1, n); half = round(epochSec/2*fs);
ss = smp(typ == label);
for i = 1:numel(ss), m(max(1, ss(i)-half) : min(n, ss(i)+half-1)) = true; end
end

function [on, off] = find_runs(mask)
mask = logical(mask(:))';
dd = diff([false, mask, false]);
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
m2 = false(size(m));
[on, off] = find_runs(m);
for i = 1:numel(on)
    a = on(i)+g; b = off(i)-g;
    if a <= b, m2(a:b) = true; end
end
end

function m2 = dilate_mask(m, g)
m2 = m; n = numel(m);
[on, off] = find_runs(m);
for i = 1:numel(on), m2(max(1,on(i)-g):min(n,off(i)+g)) = true; end
end

function g = group_from_types(typ)
if any(typ == "OS"), g = "stim";
elseif any(typ == "OF"), g = "sham";
else, g = "neurceno"; end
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
