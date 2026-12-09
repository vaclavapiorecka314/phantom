function [R, S] = detector_roc_nrem(input_dir, cfgIn)
% DETECTOR_ROC_NREM  Krivka zachytu detektoru s N2 jako negativni tridou.
%
% Navazuje na diagnose_signal_variants, kde vyhrala varianta D, tedy bipolarni
% svod EOG1 minus EOG2 a velikost rychlosti. Dve zmeny proti tomu skriptu:
%
%   1) N2 se pred pouzitim ocisti od artefaktu. V puvodnim behu byl pracovni
%      bod u tri zaznamu nastaveny artefakty: prah vysel 546, 700 a dokonce
%      4233 uV/s proti 136 az 254 u zdravych zaznamu, cimz se v REM nedetekovalo
%      nic. Pri jedne udalosti za minutu a 200 minutach N2 hledate prah, ktery
%      propusti 200 nejvetsich vychylek, a ty jsou v postizenem zaznamu
%      artefaktove.
%
%   2) Misto jednoho pracovniho bodu se projede mrizka cilovych hustot v N2
%      a vykresli se hustota v REM proti hustote v N2. To je ROC krivka
%      detektoru a pozna se z ni, jestli je zaznam spatny v celem rozsahu,
%      nebo jen v extremnim chvostu.
%
% Pouziti viz konec souboru.

if nargin < 2, cfgIn = struct(); end
cfg = cfgIn;
cfg = setdef(cfg, 'maxFiles',     100);
cfg = setdef(cfg, 'fileList',     {});
cfg = setdef(cfg, 'excludeFiles', {'SR2-0581.mat', 'SR3-0547.mat'});
cfg = setdef(cfg, 'bands',        {[0.3 3], [0.5 5], [1 10], [2 15]});
cfg = setdef(cfg, 'chanA',        'EOG1');
cfg = setdef(cfg, 'chanB',        'EOG2');
cfg = setdef(cfg, 'bpfiltord',    2);
cfg = setdef(cfg, 'epochSec',     30);
cfg = setdef(cfg, 'remLabel',     'RM');
cfg = setdef(cfg, 'nremLabel',    'S2');
cfg = setdef(cfg, 'stimTypes',    {'OS','OD','OF'});
cfg = setdef(cfg, 'stimGuardSec', 5);
cfg = setdef(cfg, 'edgeGuardSec', 30);
% ---- cisteni artefaktu ----
cfg = setdef(cfg, 'rejectArtifacts', true);
cfg = setdef(cfg, 'ampCapUv',     300);    % rozkmit bipolarniho svodu nad tuto mez je artefakt
cfg = setdef(cfg, 'velCapUvS',    2000);   % rychlost nad tuto mez je fyziologicky nemozna
cfg = setdef(cfg, 'artGuardSec',  1.0);
% ---- maskovani arousalu ----
% POZOR: znacky A+ a A- v tomto souboru NEJSOU apnoe, ale arousaly, stejne
% jako AR. Znaceni bylo nekonzistentni. Podle sdeleni skorujiciho se ma brat
% 15 s od znacky A+ nebo AR jako arousal. Konec A- se proto nepouziva.
cfg = setdef(cfg, 'maskArousal',    true);
cfg = setdef(cfg, 'arousalTypes',   {'A+','AR'});
cfg = setdef(cfg, 'arousalPreSec',  0);
cfg = setdef(cfg, 'arousalPostSec', 15);
% ---- ROC mrizka ----
cfg = setdef(cfg, 'targetList',   [0.25 0.5 1 2 5 10 20]);   % udalosti/min v N2
cfg = setdef(cfg, 'minDurSec',    0.03);
cfg = setdef(cfg, 'maxDurSec',    0.5);
cfg = setdef(cfg, 'mergeGapSec',  0.1);
cfg = setdef(cfg, 'plotBand',     [0.5 5]);
cfg = setdef(cfg, 'plotFigures',  true);

files = dir(fullfile(input_dir, '*.mat'));
if isempty(files), error('Ve slozce %s nejsou .mat soubory.', input_dir); end
allNames = string({files.name});
if ~isempty(cfg.fileList)
    want = string(cfg.fileList);
    chybi = want(~ismember(want, allNames));
    if ~isempty(chybi), warning('Chybi soubory: %s', strjoin(chybi, ', ')); end
    files = files(ismember(allNames, want)); allNames = string({files.name});
end
if ~isempty(cfg.excludeFiles)
    bad = ismember(allNames, string(cfg.excludeFiles));
    if any(bad), fprintf('Vyrazeno: %s\n', strjoin(allNames(bad), ', ')); end
    files = files(~bad);
end
nFiles = min(cfg.maxFiles, numel(files));
fprintf('Ke zpracovani %d souboru.\n', nFiles);

nT = numel(cfg.targetList);
rows = {};

for f = 1:nFiles
    fprintf('\n(%d/%d) %s\n', f, nFiles, files(f).name);
    try
        tmp = load(fullfile(input_dir, files(f).name));
    catch ME
        fprintf('  CHYBA: %s\n', ME.message); continue;
    end
    fn = fieldnames(tmp); data = tmp.(fn{1}); clear tmp;
    if ~isfield(data,'event') || ~isfield(data,'fsample'), fprintf('  preskok\n'); clear data; continue; end

    fs = double(data.fsample);
    n  = size(data.trial{1}, 2);
    iA = find(strcmpi(data.label, cfg.chanA), 1);
    iB = find(strcmpi(data.label, cfg.chanB), 1);
    if isempty(iA) || isempty(iB), fprintf('  chybi EOG\n'); clear data; continue; end
    rawBip = double(data.trial{1}(iA,:)) - double(data.trial{1}(iB,:));

    [typ, smp] = ev_types_samples(data.event);
    clear data;
    ok = isfinite(smp) & smp >= 1; typ = typ(ok); smp = smp(ok);
    grp = group_from_types(typ);

    % ---------- masky stadii ----------
    remM0 = stage_mask(typ, smp, string(cfg.remLabel),  n, fs, cfg.epochSec);
    n2M0  = stage_mask(typ, smp, string(cfg.nremLabel), n, fs, cfg.epochSec);
    g = round(cfg.edgeGuardSec * fs);
    remM0 = erode_mask(remM0, g);  n2M0 = erode_mask(n2M0, g);

    sg = round(cfg.stimGuardSec * fs);
    stimM = false(1, n);
    for t = 1:numel(cfg.stimTypes)
        ss = smp(typ == string(cfg.stimTypes{t}));
        for j = 1:numel(ss)
            stimM(max(1,ss(j)-sg):min(n,ss(j)+sg)) = true;
        end
    end
    remM0 = remM0 & ~stimM;  n2M0 = n2M0 & ~stimM;

    % ---------- maska arousalu ----------
    remMinPre = sum(remM0)/fs/60;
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
    remM0 = remM0 & ~apM;  n2M0 = n2M0 & ~apM;
    pctRemArousal = 100*(1 - (sum(remM0)/fs/60)/max(remMinPre, eps));

    remMin0 = sum(remM0)/fs/60;  n2Min0 = sum(n2M0)/fs/60;
    if cfg.maskArousal
        fprintf('  maskovani arousalu odebralo %.1f %% REM, zbyva %.0f min\n', pctRemArousal, remMin0);
    end
    if remMin0 < 10 || n2Min0 < 10, fprintf('  malo dat\n'); continue; end

    for bi = 1:numel(cfg.bands)
        bnd = cfg.bands{bi};
        [bb, aa] = butter(cfg.bpfiltord, bnd/(fs/2), 'bandpass');
        x = filtfilt(bb, aa, rawBip - mean(rawBip));
        v = abs([0, diff(x)]) * fs;

        % ---------- artefaktova maska ----------
        if cfg.rejectArtifacts
            ag = round(cfg.artGuardSec * fs);
            artM = (abs(x) > cfg.ampCapUv) | (v > cfg.velCapUvS);
            artM = dilate_mask(artM, ag);
        else
            artM = false(1, n);
        end
        remM = remM0 & ~artM;  n2M = n2M0 & ~artM;
        remMin = sum(remM)/fs/60;  n2Min = sum(n2M)/fs/60;
        pctRemRej = 100*(1 - remMin/remMin0);
        pctN2Rej  = 100*(1 - n2Min/n2Min0);
        if remMin < 5 || n2Min < 5
            fprintf('  pasmo %.1f-%.0f: po cisteni malo dat, preskok\n', bnd(1), bnd(2));
            continue;
        end

        % ---------- ROC mrizka ----------
        for ti = 1:nT
            tgt = cfg.targetList(ti);
            thr = find_threshold(v, n2M, n2Min, tgt, fs, cfg);
            if isnan(thr), continue; end
            dR = count_events(v, remM, thr, fs, cfg) / remMin;
            dN = count_events(v, n2M,  thr, fs, cfg) / n2Min;
            rows(end+1,:) = { string(files(f).name), grp, bnd(1), bnd(2), tgt, thr, ...
                dR, dN, dR/max(dN,eps), remMin, n2Min, pctRemRej, pctN2Rej, pctRemArousal }; %#ok<AGROW>
        end
        fprintf('  pasmo %.1f-%.0f Hz: vyrazeno %.1f %% REM a %.1f %% N2 jako artefakt\n', ...
            bnd(1), bnd(2), pctRemRej, pctN2Rej);
    end
    clear rawBip x v;
end

if isempty(rows), error('Zadny pouzitelny zaznam.'); end

R = cell2table(rows, 'VariableNames', {'file','group','bandLow','bandHigh','targetN2', ...
    'threshold','densREM_perMin','densN2_perMin','ratio','REM_min','N2_min', ...
    'pctRemRejected','pctN2Rejected','pctRemArousalMasked'});

% ---------- souhrn ----------
key = string(R.bandLow) + "-" + string(R.bandHigh) + "@" + string(R.targetN2);
u = unique(key, 'stable');
bl = nan(numel(u),1); bh = nan(numel(u),1); tg = nan(numel(u),1);
mR = nan(numel(u),1); mRat = nan(numel(u),1); mThr = nan(numel(u),1);
nOk = nan(numel(u),1); nRec = nan(numel(u),1);
for i = 1:numel(u)
    m = key == u(i);
    bl(i) = R.bandLow(find(m,1)); bh(i) = R.bandHigh(find(m,1)); tg(i) = R.targetN2(find(m,1));
    mR(i) = median(R.densREM_perMin(m), 'omitnan');
    mRat(i) = median(R.ratio(m), 'omitnan');
    mThr(i) = median(R.threshold(m), 'omitnan');
    nOk(i) = sum(R.ratio(m) >= 2);
    nRec(i) = sum(m);
end
S = table(bl, bh, tg, nRec, nOk, mThr, mR, mRat, ...
    'VariableNames', {'bandLow','bandHigh','targetN2','nRecords','nRatioOver2', ...
                      'medianThreshold','medianDensREM','medianRatio'});

fprintf('\n=====================================================\n');
fprintf('KRIVKA ZACHYTU, N2 jako negativni trida\n');
fprintf('=====================================================\n');
disp(S);

% zaznamy, ktere selhaly i po cisteni
pb = cfg.plotBand;
sel = R.bandLow == pb(1) & R.bandHigh == pb(2) & R.targetN2 == 1;
if any(sel)
    Rb = R(sel, :);
    bad = Rb.ratio < 2;
    fprintf('\nPri pasmu %.1f az %.0f Hz a 1 udalosti/min v N2:\n', pb(1), pb(2));
    fprintf('  median prahu %.0f uV/s, median hustoty v REM %.2f/min\n', ...
        median(Rb.threshold), median(Rb.densREM_perMin));
    if any(bad)
        fprintf('  ZAZNAMY S POMEREM POD 2 (%d z %d):\n', sum(bad), height(Rb));
        for i = find(bad)'
            fprintf('    %-16s prah %7.0f uV/s, REM %5.2f/min, pomer %5.2f, vyrazeno %.0f %% N2\n', ...
                Rb.file(i), Rb.threshold(i), Rb.densREM_perMin(i), Rb.ratio(i), Rb.pctN2Rejected(i));
        end
        fprintf('  Zkontrolujte u nich prah. Pokud je stale nad 400 uV/s, cisteni nestacilo.\n');
    else
        fprintf('  Vsechny zaznamy maji pomer nad 2.\n');
    end
end

% ---------- obrazky ----------
if cfg.plotFigures
    figure('Color','w','Position',[80 80 1100 450], 'Name','Krivka zachytu');
    subplot(1,2,1); hold on; grid on;
    fl = unique(R.file, 'stable');
    for i = 1:numel(fl)
        m = R.file == fl(i) & R.bandLow == pb(1) & R.bandHigh == pb(2);
        if ~any(m), continue; end
        [xs, o] = sort(R.densN2_perMin(m));
        ys = R.densREM_perMin(m); ys = ys(o);
        plot(xs, ys, '-o', 'Color', [0.6 0.7 0.8], 'MarkerSize', 3);
    end
    mm = R.bandLow == pb(1) & R.bandHigh == pb(2);
    tg2 = unique(R.targetN2);
    med = arrayfun(@(t) median(R.densREM_perMin(mm & R.targetN2 == t), 'omitnan'), tg2);
    plot(tg2, med, '-s', 'Color', [0.85 0.33 0.10], 'LineWidth', 2, 'MarkerFaceColor', 'w');
    plot(tg2, tg2, 'k--');
    set(gca, 'XScale', 'log');
    xlabel('hustota v N2 [udalosti/min]'); ylabel('hustota v REM [udalosti/min]');
    title(sprintf('Pasmo %.1f az %.0f Hz', pb(1), pb(2)));

    subplot(1,2,2); hold on; grid on;
    for bi = 1:numel(cfg.bands)
        b = cfg.bands{bi};
        m = R.bandLow == b(1) & R.bandHigh == b(2);
        med = arrayfun(@(t) median(R.ratio(m & R.targetN2 == t), 'omitnan'), tg2);
        plot(tg2, med, '-o', 'LineWidth', 1.5, 'DisplayName', sprintf('%.1f-%.0f Hz', b(1), b(2)));
    end
    yline(2, 'r--', 'HandleVisibility', 'off');
    set(gca, 'XScale', 'log');
    xlabel('hustota v N2 [udalosti/min]'); ylabel('median pomeru REM ku N2');
    legend('show', 'Location', 'northeast'); title('Porovnani pasem');
end
end

% ========================================================================
function cfg = setdef(cfg, f, v)
if ~isfield(cfg, f) || isempty(cfg.(f)), cfg.(f) = v; end
end

function thr = find_threshold(sig, mask, maskMin, target, fs, cfg)
lo = median(sig(mask)); hi = max(sig(mask));
if ~isfinite(lo) || ~isfinite(hi) || hi <= lo, thr = NaN; return; end
if count_events(sig, mask, hi, fs, cfg)/maskMin > target, thr = hi; return; end
for it = 1:30
    mid = 0.5*(lo+hi);
    if count_events(sig, mask, mid, fs, cfg)/maskMin > target, lo = mid; else, hi = mid; end
    if (hi-lo)/max(hi,eps) < 1e-4, break; end
end
thr = 0.5*(lo+hi);
end

function nEv = count_events(sig, mask, thr, fs, cfg)
supra = (sig > thr) & mask;
dd = diff([false, supra, false]);
on = find(dd == 1); off = find(dd == -1) - 1;
dur = (off - on + 1) / fs;
keep = dur >= cfg.minDurSec & dur <= cfg.maxDurSec;
on = on(keep); off = off(keep);
nEv = 0;
if isempty(on), return; end
gap = round(cfg.mergeGapSec * fs);
cf = off(1); nEv = 1;
for j = 2:numel(on)
    if (on(j) - cf - 1) > gap, nEv = nEv + 1; end
    cf = max(cf, off(j));
end
end

function m = stage_mask(typ, smp, label, n, fs, epochSec)
m = false(1, n); half = round(epochSec/2 * fs);
ss = smp(typ == label);
for i = 1:numel(ss), m(max(1, ss(i)-half) : min(n, ss(i)+half-1)) = true; end
end

function m2 = erode_mask(m, g)
m2 = false(size(m));
dd = diff([false, m, false]);
on = find(dd == 1); off = find(dd == -1) - 1;
for i = 1:numel(on)
    a = on(i)+g; b = off(i)-g;
    if a <= b, m2(a:b) = true; end
end
end

function m2 = dilate_mask(m, g)
m2 = m;
dd = diff([false, m, false]);
on = find(dd == 1); off = find(dd == -1) - 1;
n = numel(m);
for i = 1:numel(on)
    m2(max(1, on(i)-g) : min(n, off(i)+g)) = true;
end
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

% ========================================================================
% JAK TO SPUSTIT
% ========================================================================
%
% 1) Nejdriv tychz osm zaznamu jako minule, aby slo primo porovnat:
%
%    input_dir = '\\srv-fs.ad.nudz.cz\BV_data\PRIOR\Projects\OSTROVY\data\raw_mat';
%    cfg = [];
%    cfg.fileList = {'SR2-0510.mat','SR2-0546.mat','SR3-0539.mat','SR3-0545.mat', ...
%                    'SR4-0551.mat','SR4-0557.mat','SR5-0536.mat','SR5-0550.mat'};
%    cfg.maxFiles = numel(cfg.fileList);
%    [R, S] = detector_roc_nrem(input_dir, cfg);
%    writetable(R, 'roc_detail.csv');
%    writetable(S, 'roc_souhrn.csv');
%
% 2) Co sledovat:
%    a) PRAHY u SR2-0510, SR3-0539 a SR2-0546. Minule vysly 546, 700 a 4233 uV/s.
%       Po cisteni maji spadnout do rozsahu 130 az 260 uV/s jako u ostatnich.
%       Pokud nespadnou, cisteni nestacilo a musime zprisnit ampCapUv.
%    b) Sloupec pctN2Rejected. Zdrave zaznamy maji vyradit jednotky procent.
%       Pokud nekde vyradite pres 30 %, je ten zaznam technicky spatny.
%    c) Pravy graf, porovnani pasem. Pokud pasmo 0.3 az 3 Hz vyjde LEPE nez
%       0.5 az 5 Hz, je rozlisujici slozka pomala a neni to sakada. To by byl
%       problem a musime ho vysvetlit.
%    d) Levy graf. Zdravy zaznam ma krivku vyrazne nad diagonalou v celem
%       rozsahu. Zaznam, ktery lezi na diagonale, detektor nerozlisi nijak.
%
% 3) Pokud vse sedi, pustte na vsech zaznamech s jednim pasmem:
%
%    cfg = [];
%    cfg.maxFiles = 56;
%    cfg.bands = {[0.5 5]};
%    [R, S] = detector_roc_nrem(input_dir, cfg);
%
% 3) Primarni a citlivostni beh. Poustejte OBA a porovnejte zavery.
%    Pokud se zaver nezmeni, je to silny argument. Pokud zmeni, mate
%    respiracni vysvetleni a je lepsi ho najit ted nez u recenze.
%
%    cfg = [];  cfg.maxFiles = 56;  cfg.bands = {[0.5 5]};
%    cfg.maskArousal = true;                     % PRIMARNI
%    [Rp, Sp] = detector_roc_nrem(input_dir, cfg);
%    cfg.maskArousal = false;                    % CITLIVOSTNI
%    [Rs, Ss] = detector_roc_nrem(input_dir, cfg);
%
%    Sledujte sloupec pctRemArousalMasked. Kde presahne 30 %, je ten zaznam
%    respiracne tezky a pro spektralni analyzu uz nemusi mit dost dat.
%
% POZNAMKY
%  - ampCapUv 300 uV je bezna mez pro EOG. Pokud se ukaze jako prisna,
%    zvednete ji, ale kazda zmena musi byt v protokolu, ne ad hoc podle vysledku.
%  - velCapUvS 2000 uV/s je zamerne velkorysy strop, ma chytat jen vypadky
%    elektrody a pohybove artefakty, ne velke sakady.
%  - Cisteni se pocita zvlast pro kazde pasmo, protoze amplituda zavisi na
%    filtru. Je to zamerne, ale znamena to, ze pctN2Rejected se mezi pasmy lisi.
