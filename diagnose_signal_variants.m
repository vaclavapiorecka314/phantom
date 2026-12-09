function [T, S] = diagnose_signal_variants(input_dir, cfgIn)
% DIAGNOSE_SIGNAL_VARIANTS  Ktera definice signalu vubec odlisuje REM od N2?
%
% Problem, ktery to resi: kalibrace prahu selhala, protoze detektor nachazel
% v N2 dvakrat az trikrat vic udalosti nez v REM, a to pri kazdem prahu.
% Ladit prah na spatnem signalu nema smysl, takze se tady misto prahu meni
% DEFINICE SIGNALU.
%
% Metrika je zamerne souměřitelná: pro kazdy zaznam a variantu se prah nastavi
% tak, aby hustota udalosti v N2 byla presne cfg.targetN2 za minutu, a teprve
% pak se zmeri hustota v REM. Porovnava se tedy zachyt pri STEJNE chybovosti.
%
% Kriterium uspechu: median pomeru REM ku N2 vyrazne nad 1. Pokud zadna
% varianta nepresahne zhruba 2, problem neni v predzpracovani, ale v tom,
% ze tato montaz rychle ocni pohyby dostatecne nezachycuje.
%
% VARIANTY:
%   A  soucasna: derivace usmernene magnitudy sqrt(A^2+B^2), proste odecteni AFz
%   B  velikost rychlosti sqrt(vA^2+vB^2), proste odecteni AFz
%   C  velikost rychlosti, regresni odstraneni EEG naucene na N2
%   D  velikost rychlosti z bipolarniho svodu EOG1 minus EOG2
%
% Pouziti viz konec souboru.

if nargin < 2, cfgIn = struct(); end
cfg = cfgIn;
cfg = setdef(cfg, 'maxFiles',     10);          % pro prvni beh staci podmnozina
cfg = setdef(cfg, 'fileList',     {});          % konkretni soubory, prazdne = vsechny ve slozce
cfg = setdef(cfg, 'excludeFiles', {'SR2-0581.mat', 'SR3-0547.mat'});  % nesmyslne meritko
cfg = setdef(cfg, 'bands',        {[0.5 5], [1 10], [2 15], [4 20]});
cfg = setdef(cfg, 'variants',     {'A','B','C','D'});
cfg = setdef(cfg, 'chanA',        'EOG1');
cfg = setdef(cfg, 'chanB',        'EOG2');
cfg = setdef(cfg, 'chanRef',      'AFz');
cfg = setdef(cfg, 'regressors',   {'AFz','Fz','F3','F4','Cz'});
cfg = setdef(cfg, 'bpfiltord',    2);
cfg = setdef(cfg, 'epochSec',     30);
cfg = setdef(cfg, 'remLabel',     'RM');
cfg = setdef(cfg, 'nremLabel',    'S2');
cfg = setdef(cfg, 'stimTypes',    {'OS','OD','OF'});
cfg = setdef(cfg, 'stimGuardSec', 5);
cfg = setdef(cfg, 'edgeGuardSec', 30);
cfg = setdef(cfg, 'targetN2',     1.0);         % cilova hustota v N2 [udalosti/min]
cfg = setdef(cfg, 'minDurSec',    0.03);
cfg = setdef(cfg, 'maxDurSec',    0.5);
cfg = setdef(cfg, 'mergeGapSec',  0.1);
cfg = setdef(cfg, 'plotFigures',  true);

files = dir(fullfile(input_dir, '*.mat'));
if isempty(files), error('Ve slozce %s nejsou .mat soubory.', input_dir); end

% ---------- vyber souboru ----------
allNames = string({files.name});
if ~isempty(cfg.fileList)
    want = string(cfg.fileList);
    chybi = want(~ismember(want, allNames));
    if ~isempty(chybi)
        warning('Ve slozce nejsou tyto soubory z cfg.fileList: %s', strjoin(chybi, ', '));
    end
    files = files(ismember(allNames, want));
    allNames = string({files.name});
end
if ~isempty(cfg.excludeFiles)
    bad = ismember(allNames, string(cfg.excludeFiles));
    if any(bad)
        fprintf('Vyrazeno podle cfg.excludeFiles: %s\n', strjoin(allNames(bad), ', '));
    end
    files = files(~bad);
end
if isempty(files), error('Po filtraci nezbyl zadny soubor.'); end

nFiles = min(cfg.maxFiles, numel(files));
fprintf('Ke zpracovani %d souboru z %d dostupnych.\n', nFiles, numel(files));

rows = {};

for f = 1:nFiles
    fprintf('\n(%d/%d) %s\n', f, nFiles, files(f).name);
    try
        tmp = load(fullfile(input_dir, files(f).name));
    catch ME
        fprintf('  CHYBA nacteni: %s\n', ME.message); continue;
    end
    fn = fieldnames(tmp); data = tmp.(fn{1}); clear tmp;
    if ~isfield(data,'event') || ~isfield(data,'fsample')
        fprintf('  preskok, chybi event nebo fsample\n'); clear data; continue;
    end

    fs = double(data.fsample);
    n  = size(data.trial{1}, 2);

    iA = find(strcmpi(data.label, cfg.chanA), 1);
    iB = find(strcmpi(data.label, cfg.chanB), 1);
    if isempty(iA) || isempty(iB)
        fprintf('  chybi kanaly EOG\n'); clear data; continue;
    end
    rawA = double(data.trial{1}(iA,:));
    rawB = double(data.trial{1}(iB,:));

    % referencni kanal a regresory
    iR = find(strcmpi(data.label, cfg.chanRef), 1);
    if isempty(iR), fprintf('  chybi %s\n', cfg.chanRef); clear data; continue; end
    rawR = double(data.trial{1}(iR,:));

    regIdx = []; regName = {};
    for r = 1:numel(cfg.regressors)
        j = find(strcmpi(data.label, cfg.regressors{r}), 1);
        if ~isempty(j), regIdx(end+1) = j; regName{end+1} = cfg.regressors{r}; end %#ok<AGROW>
    end
    rawX = double(data.trial{1}(regIdx,:));

    [typ, smp] = ev_types_samples(data.event);
    clear data;
    ok = isfinite(smp) & smp >= 1; typ = typ(ok); smp = smp(ok);

    % ---------- masky ----------
    remM = stage_mask(typ, smp, string(cfg.remLabel),  n, fs, cfg.epochSec);
    n2M  = stage_mask(typ, smp, string(cfg.nremLabel), n, fs, cfg.epochSec);
    g = round(cfg.edgeGuardSec * fs);
    remM = erode_mask(remM, g);  n2M = erode_mask(n2M, g);

    sg = round(cfg.stimGuardSec * fs);
    stimM = false(1, n);
    for t = 1:numel(cfg.stimTypes)
        ss = smp(typ == string(cfg.stimTypes{t}));
        for j = 1:numel(ss)
            stimM(max(1,ss(j)-sg):min(n,ss(j)+sg)) = true;
        end
    end
    remM = remM & ~stimM;  n2M = n2M & ~stimM;

    remMin = sum(remM)/fs/60;  n2Min = sum(n2M)/fs/60;
    fprintf('  REM %.0f min, N2 %.0f min, regresory: %s\n', remMin, n2Min, strjoin(regName, ' '));
    if remMin < 10 || n2Min < 10
        fprintf('  prilis malo dat, preskok\n'); continue;
    end

    grp = group_from_types(typ);

    % ---------- smycka pres pasma ----------
    for bi = 1:numel(cfg.bands)
        bnd = cfg.bands{bi};
        [bb, aa] = butter(cfg.bpfiltord, bnd/(fs/2), 'bandpass');

        Af = filtfilt(bb, aa, rawA - mean(rawA));
        Bf = filtfilt(bb, aa, rawB - mean(rawB));
        Rf = filtfilt(bb, aa, rawR - mean(rawR));
        Xf = zeros(size(rawX));
        for r = 1:size(rawX,1)
            Xf(r,:) = filtfilt(bb, aa, rawX(r,:) - mean(rawX(r,:)));
        end

        % prosty odecet AFz
        A1 = Af - Rf;
        B1 = Bf - Rf;

        % regresni odstraneni EEG, koeficienty POUZE z N2 (tam nejsou ocni pohyby)
        Xn = [Xf(:, n2M); ones(1, sum(n2M))]';     % vzorky krat regresory
        G  = Xn' * Xn;
        bA = G \ (Xn' * Af(n2M)');
        bB = G \ (Xn' * Bf(n2M)');
        Xfull = [Xf; ones(1, n)];
        A3 = Af - (bA' * Xfull);
        B3 = Bf - (bB' * Xfull);

        % bipolarni svod
        D1 = Af - Bf;

        for vi = 1:numel(cfg.variants)
            switch cfg.variants{vi}
                case 'A'    % soucasna: derivace usmernene magnitudy
                    E = sqrt(A1.^2 + B1.^2);
                    sig = [0, abs(diff(E))] * fs;
                case 'B'    % velikost rychlosti, prosty odecet
                    vA = [0, diff(A1)] * fs;  vB = [0, diff(B1)] * fs;
                    sig = sqrt(vA.^2 + vB.^2);
                case 'C'    % velikost rychlosti, regresni odstraneni EEG
                    vA = [0, diff(A3)] * fs;  vB = [0, diff(B3)] * fs;
                    sig = sqrt(vA.^2 + vB.^2);
                case 'D'    % bipolarni EOG1 minus EOG2
                    sig = abs([0, diff(D1)]) * fs;
            end

            % prah tak, aby hustota v N2 byla presne cilova hodnota
            thr = find_threshold(sig, n2M, n2Min, cfg.targetN2, fs, cfg);
            if isnan(thr), continue; end
            dR = count_events(sig, remM, thr, fs, cfg) / remMin;
            dN = count_events(sig, n2M,  thr, fs, cfg) / n2Min;

            rows(end+1,:) = { string(files(f).name), grp, string(cfg.variants{vi}), ...
                bnd(1), bnd(2), thr, dR, dN, dR/max(dN,eps), remMin, n2Min }; %#ok<AGROW>
        end
        fprintf('    pasmo %.1f az %.0f Hz hotovo\n', bnd(1), bnd(2));
    end
    clear rawA rawB rawR rawX Af Bf Rf Xf A1 B1 A3 B3 D1;
end

if isempty(rows), error('Zadny pouzitelny zaznam.'); end

T = cell2table(rows, 'VariableNames', {'file','group','variant','bandLow','bandHigh', ...
    'threshold','densREM_perMin','densN2_perMin','ratio','REM_min','N2_min'});

% ---------- souhrn ----------
key = T.variant + "_" + string(T.bandLow) + "-" + string(T.bandHigh);
u = unique(key, 'stable');
vn = strings(numel(u),1); bl = nan(numel(u),1); bh = nan(numel(u),1);
medR = nan(numel(u),1); medRatio = nan(numel(u),1); nRec = nan(numel(u),1); iqrRatio = nan(numel(u),1);
for i = 1:numel(u)
    m = key == u(i);
    vn(i) = T.variant(find(m,1));
    bl(i) = T.bandLow(find(m,1));  bh(i) = T.bandHigh(find(m,1));
    medR(i) = median(T.densREM_perMin(m), 'omitnan');
    medRatio(i) = median(T.ratio(m), 'omitnan');
    iqrRatio(i) = iqr(T.ratio(m));
    nRec(i) = sum(m);
end
S = table(vn, bl, bh, nRec, medR, medRatio, iqrRatio, ...
    'VariableNames', {'variant','bandLow','bandHigh','nRecords', ...
                      'medianDensREM','medianRatio','iqrRatio'});
S = sortrows(S, 'medianRatio', 'descend');

fprintf('\n=====================================================\n');
fprintf('SOUHRN pri vyrovnane chybovosti %.1f udalosti za minutu v N2\n', cfg.targetN2);
fprintf('=====================================================\n');
disp(S);

best = S(1,:);
fprintf('Nejlepsi: varianta %s, pasmo %.1f az %.0f Hz, median pomeru %.2f\n', ...
    best.variant, best.bandLow, best.bandHigh, best.medianRatio);
if best.medianRatio < 2
    fprintf(['\nZAVER: zadna varianta nedosahla pomeru 2. Problem neni v predzpracovani.\n' ...
             'Tato montaz zrejme rychle ocni pohyby dostatecne neodlisi od NREM aktivity\n' ...
             'a je to omezeni, ktere je nutne priznat.\n']);
else
    fprintf('\nZAVER: varianta %s je pouzitelna, pokracujte s ni do kalibrace prahu.\n', best.variant);
end

if cfg.plotFigures
    figure('Color','w','Position',[80 80 1000 450], 'Name','Varianty signalu');
    lbl = S.variant + " " + string(S.bandLow) + "-" + string(S.bandHigh);
    barh(flipud(S.medianRatio)); grid on;
    set(gca, 'YTick', 1:height(S), 'YTickLabel', flipud(lbl));
    xlabel(sprintf('median pomeru REM ku N2 pri %.1f udalosti/min v N2', cfg.targetN2));
    hold on; xline(1, 'k--'); xline(2, 'r--', 'hranice pouzitelnosti');
    title('Porovnani definic signalu');
end
end

% ========================================================================
function cfg = setdef(cfg, f, v)
if ~isfield(cfg, f) || isempty(cfg.(f)), cfg.(f) = v; end
end

function thr = find_threshold(sig, mask, maskMin, target, fs, cfg)
% Bisekce: hustota udalosti je s rostoucim prahem nerostouci funkce.
lo = median(sig(mask));
hi = max(sig(mask));
if ~isfinite(lo) || ~isfinite(hi) || hi <= lo, thr = NaN; return; end
if count_events(sig, mask, hi, fs, cfg)/maskMin > target, thr = hi; return; end
for it = 1:30
    mid = 0.5*(lo+hi);
    dens = count_events(sig, mask, mid, fs, cfg) / maskMin;
    if dens > target, lo = mid; else, hi = mid; end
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
m = false(1, n);
half = round(epochSec/2 * fs);
ss = smp(typ == label);
for i = 1:numel(ss)
    m(max(1, ss(i)-half) : min(n, ss(i)+half-1)) = true;
end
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
% 1) Prvni beh na podmnozine, orientacne 10 az 20 minut podle rychlosti disku:
%
%    input_dir = '\\srv-fs.ad.nudz.cz\BV_data\PRIOR\Projects\OSTROVY\data\raw_mat';
%    cfg = [];
%    cfg.maxFiles = 10;
%    [T, S] = diagnose_signal_variants(input_dir, cfg);
%    writetable(T, 'varianty_detail.csv');
%    writetable(S, 'varianty_souhrn.csv');
%
% 2) Cteni vysledku: v tabulce S je radek na kombinaci varianty a pasma,
%    serazeno podle medianRatio sestupne. Zajima jen prvni radek.
%      medianRatio pod 1   = v N2 je udalosti vic nez v REM, varianta je k nicemu
%      medianRatio 1 az 2  = slaby rozdil, na detektor to nestaci
%      medianRatio nad 2   = pouzitelne, pokracujte s touto variantou
%      medianRatio nad 5   = dobre
%
% 3) Pokud nejlepsi varianta prekroci 2, pustte ji na vsech zaznamech
%    a teprve pak kalibrujte prah:
%
%    cfg.maxFiles = 56;
%    cfg.variants = {'C'};                  % jen vitezna varianta
%    cfg.bands    = {[2 15]};               % jen vitezne pasmo
%    [T, S] = diagnose_signal_variants(input_dir, cfg);
%
% 4) Pokud ani nejlepsi varianta nepresahne 2, nepokracujte v ladeni.
%    Napiste mi vystup, budeme resit signal, ne parametry.
%
% POZNAMKY
%  - cfg.targetN2 je pracovni bod. Pri 1 udalosti za minutu v N2 pripada
%    na 200 minut N2 asi 200 falesnych detekci za noc. Pro prisnejsi
%    porovnani zkuste cfg.targetN2 = 0.5.
%  - Varianta C potrebuje alespon jeden regresor z cfg.regressors. Skript
%    vypise, ktere nasel. Pokud nenajde zadny, vysledek C bude shodny s B.
%  - Zaznamy SR2-0581 a SR3-0547 maji nesmyslne meritko (439 a 1032 uV/s proti
%    medianu 66) a jsou proto ve vychozim cfg.excludeFiles. Vyrazeni se vypise
%    na zacatku behu. Pokud je chcete naopak videt, nastavte cfg.excludeFiles = {}.
%
%  - Vyber konkretnich souboru misto prvnich N ze slozky:
%
%    cfg.fileList = {'SR2-0510.mat','SR3-0515.mat','SR4-0537.mat','SR5-0536.mat'};
%    cfg.maxFiles = numel(cfg.fileList);
%
%    Pro reprezentativni podmnozinu doporucuji nabrat po dvou az trech zaznamech
%    z kazdeho pokoje a vyvazene stim a sham, protoze prvnich deset souboru
%    v abecednim poradi je cele z pokoje SR2.
