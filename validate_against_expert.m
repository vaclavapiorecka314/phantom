function [V, M] = validate_against_expert(input_dir, scoring_dir, out_dir, cfgIn)
% VALIDATE_AGAINST_EXPERT  Porovnani detektoru s expertnim skorovanim.
%
% POSTUP
%   1) Na oskorovanem datasetu se pusti score_phasic_rem se STEJNOU konfiguraci
%      jako na cilovych datech. Detektor pritom znacky Pha+ a Pha- nijak
%      nepouziva, takze nehrozi, ze by se jimi ridil.
%   2) Tento skript nacte detekce ze scoring souboru a expertni intervaly
%      z puvodnich souboru, sparuje je a spocita metriky.
%   3) Volitelne ulozi kopie zaznamu, kde jsou puvodni znacky zachovany,
%      znacky Pha+ a Pha- odstraneny a doplneny znacky detektoru. Ty se daji
%      otevrit v ft_databrowser a porovnat vizualne.
%
% CO LZE A CO NELZE VYCIST
%   Referencni znacky jsou jednotlive ocni pohyby, medianove trvani kolem
%   0,76 s, a jejich hustota je zhruba petinova proti detektoru. Anotace tedy
%   neni vycerpavajici.
%     RECALL je interpretovatelny: co expert oznacil, to REM skoro jiste je.
%     PRECISION interpretovatelna NENI: detekce bez protejsku muze byt
%     falesne pozitivni, ale stejne dobre skutecny REM, ktery expert minul.
%   Jako castecne obejiti se precision pocita i omezene na 30 s epochy, ktere
%   obsahuji alespon jednu expertni znacku, tedy tam, kde expert prokazatelne
%   pracoval. Je to predpoklad, ne jistota, a musi byt v clanku receno.
%
% PAROVANI
%   Detekce a expertni udalost se povazuji za sparovane, pokud se jejich
%   intervaly prekryvaji, nebo pokud je pocatek detekce uvnitr expertniho
%   intervalu rozsireneho o cfg.tolSec na obe strany. Rozdilne delky tedy
%   nevadi. Rozpad jedne expertni udalosti do vice detekci ani sliti vice
%   udalosti do jedne se nepocitaji jako chyba, evidujii se zvlast.
%
% Pouziti:
%   [Sum, Sens] = score_phasic_rem(faston_dir, faston_scoring);   % krok 1
%   [V, M] = validate_against_expert(faston_dir, faston_scoring, faston_out);

if nargin < 4, cfgIn = struct(); end
cfg = cfgIn;
cfg = setdef(cfg, 'phaStart',     'Pha+');
cfg = setdef(cfg, 'phaEnd',       ['Pha', char(45)]);
cfg = setdef(cfg, 'maxPhaDurSec', 60);
cfg = setdef(cfg, 'tolSec',       0.5);    % tolerance pri parovani
cfg = setdef(cfg, 'epochSec',     30);
cfg = setdef(cfg, 'remLabel',     'RM');
cfg = setdef(cfg, 'writeFiles',   true);   % ulozit kopie se znackami detektoru
cfg = setdef(cfg, 'keepExpertAs', 'Ref');  % '' znamena expertni znacky neukladat
cfg = setdef(cfg, 'detPrefix',    'Det');
cfg = setdef(cfg, 'plotFigures',  true);
cfg = setdef(cfg, 'saveDir',      out_dir);

if ~exist(out_dir, 'dir'), mkdir(out_dir); end

sf = dir(fullfile(scoring_dir, 'scoring_*.mat'));
if isempty(sf), error('V %s nejsou soubory scoring_*.mat. Spustte nejdriv score_phasic_rem.', scoring_dir); end

rows = {}; allOff = []; allDurE = []; allDurD = [];

for f = 1:numel(sf)
    S = load(fullfile(scoring_dir, sf(f).name), 'scoring');
    sc = S.scoring;
    src = fullfile(input_dir, sc.file);
    if exist(src, 'file') ~= 2
        warning('Zdrojovy soubor %s nenalezen.', src); continue;
    end
    fprintf('(%d/%d) %s ... ', f, numel(sf), sc.file);

    tmp = load(src); vn = fieldnames(tmp); data = tmp.(vn{1}); clear tmp;
    fs = double(data.fsample);
    n  = size(data.trial{1}, 2);
    [typ, smp] = ev_types_samples(data.event);

    % ---------- expertni intervaly ----------
    exp = pair_markers(smp(typ == string(cfg.phaStart)), smp(typ == string(cfg.phaEnd)), ...
                       fs, cfg.maxPhaDurSec);
    if isempty(exp)
        fprintf('zadne expertni znacky\n'); clear data; continue;
    end

    % ---------- detekce ----------
    det = [sc.events.onset, sc.events.offset];

    % ---------- REM maska a epochy, ve kterych expert pracoval ----------
    half = round(cfg.epochSec/2 * fs);
    remC = sort(smp(typ == string(cfg.remLabel)));
    attended = false(numel(remC), 1);
    for e = 1:numel(remC)
        a = remC(e) - half; b = remC(e) + half - 1;
        attended(e) = any(exp(:,1) <= b & exp(:,2) >= a);
    end
    attMask = false(1, n);
    for e = find(attended)'
        attMask(max(1, remC(e)-half) : min(n, remC(e)+half-1)) = true;
    end

    % ---------- parovani ----------
    tol = round(cfg.tolSec * fs);
    nE = size(exp,1); nD = size(det,1);
    hitE = false(nE,1); hitD = false(nD,1);
    nDperE = zeros(nE,1); nEperD = zeros(nD,1);
    offs = [];
    for i = 1:nE
        a = exp(i,1) - tol; b = exp(i,2) + tol;
        m = det(:,1) <= b & det(:,2) >= a;      % prekryv intervalu s toleranci
        nDperE(i) = sum(m);
        if any(m)
            hitE(i) = true; hitD(m) = true;
            [~, k] = min(abs(det(m,1) - exp(i,1)));
            idx = find(m); 
            offs(end+1,1) = (det(idx(k),1) - exp(i,1)) / fs; %#ok<AGROW>
        end
    end
    for j = 1:nD
        a = det(j,1) - tol; b = det(j,2) + tol;
        nEperD(j) = sum(exp(:,1) <= b & exp(:,2) >= a);
    end

    recall = 100 * mean(hitE);
    % precision jen na epochach, kde expert pracoval
    inAtt = false(nD,1);
    for j = 1:nD
        s0 = min(max(det(j,1),1), n);
        inAtt(j) = attMask(s0);
    end
    if any(inAtt)
        precAtt = 100 * sum(hitD & inAtt) / sum(inAtt);
    else
        precAtt = NaN;
    end
    f1Att = 2*precAtt*recall / max(precAtt + recall, eps);

    frag  = mean(nDperE(hitE));           % detekci na jednu sparovanou expertni udalost
    merge = mean(nEperD(hitD & inAtt));   % expertnich udalosti na jednu sparovanou detekci

    durE = (exp(:,2) - exp(:,1)) / fs;
    durD = (det(:,2) - det(:,1) + 1) / fs;
    allDurE = [allDurE; durE]; allDurD = [allDurD; durD]; %#ok<AGROW>
    if ~isempty(offs), allOff = [allOff; offs]; end %#ok<AGROW>

    densE = nE / sc.remMin;
    densD = nD / sc.remMin;

    rows(end+1,:) = { string(sc.file), string(sc.group), sc.remMin, ...
        nE, nD, densE, densD, recall, precAtt, f1Att, frag, merge, ...
        median(durE), median(durD), 100*mean(attended), ...
        median(offs, 'omitnan'), iqr(offs) }; %#ok<AGROW>

    fprintf('expert %d, detekce %d, recall %.0f %%\n', nE, nD, recall);

    % ---------- ulozeni kopie se znackami ----------
    if cfg.writeFiles
        ev = data.event;
        keep = ~(typ == string(cfg.phaStart) | typ == string(cfg.phaEnd));
        newEv = ev(keep);
        tmpl = newEv(1);
        if ~isempty(cfg.keepExpertAs)
            for i = 1:nE
                newEv(end+1) = mk_ev(tmpl, [cfg.keepExpertAs '+'], exp(i,1)); %#ok<AGROW>
                newEv(end+1) = mk_ev(tmpl, [cfg.keepExpertAs char(45)], exp(i,2)); %#ok<AGROW>
            end
        end
        for j = 1:nD
            newEv(end+1) = mk_ev(tmpl, [cfg.detPrefix '+'], det(j,1)); %#ok<AGROW>
            newEv(end+1) = mk_ev(tmpl, [cfg.detPrefix char(45)], det(j,2)); %#ok<AGROW>
        end
        [~, si] = sort([newEv.sample]);
        data.event = newEv(si);
        outName = fullfile(out_dir, ['porovnani_' sc.file]);
        eval([vn{1} ' = data;']);
        save(outName, vn{1}, '-v7.3');
        clear(vn{1});
    end
    clear data;
end

if isempty(rows), error('Zadny zaznam s expertnimi znackami.'); end

V = cell2table(rows, 'VariableNames', {'file','group','REM_min','nExpert','nDetekce', ...
    'densExpert','densDetekce','recall_pct','precision_att_pct','F1_att_pct', ...
    'fragmentace','slevani','medDurExpert_s','medDurDetekce_s','pctEpochSeZnackou', ...
    'medOffset_s','iqrOffset_s'});
writetable(V, fullfile(cfg.saveDir, 'validace_proti_expertovi.csv'));

M = struct('offsets', allOff, 'durExpert', allDurE, 'durDetekce', allDurD);

% ---------- vypis ----------
fprintf('\n=====================================================\n');
fprintf('VALIDACE PROTI EXPERTNIMU SKOROVANI (%d zaznamu)\n', height(V));
fprintf('=====================================================\n');
fprintf('Recall, tedy podil expertnich udalosti nalezenych detektorem\n');
fprintf('   median %.1f %%, IQR %.1f, rozsah %.1f az %.1f %%\n', ...
    median(V.recall_pct), iqr(V.recall_pct), min(V.recall_pct), max(V.recall_pct));
fprintf('Precision na epochach se znackou (viz omezeni v hlavicce)\n');
fprintf('   median %.1f %%, IQR %.1f\n', median(V.precision_att_pct,'omitnan'), iqr(V.precision_att_pct));
fprintf('Hustota udalosti: expert %.2f/min, detektor %.2f/min, pomer %.1f\n', ...
    median(V.densExpert), median(V.densDetekce), median(V.densDetekce ./ V.densExpert));
fprintf('Trvani udalosti: expert %.2f s, detektor %.2f s\n', ...
    median(V.medDurExpert_s), median(V.medDurDetekce_s));
fprintf('Fragmentace: %.2f detekci na jednu sparovanou expertni udalost\n', median(V.fragmentace,'omitnan'));
fprintf('Slevani:     %.2f expertnich udalosti na jednu sparovanou detekci\n', median(V.slevani,'omitnan'));
fprintf('Casovy posun pocatku: median %.3f s, IQR %.3f s\n', ...
    median(allOff,'omitnan'), iqr(allOff));
fprintf('Podil REM epoch, kde expert oznacil alespon jednu udalost: median %.1f %%\n', ...
    median(V.pctEpochSeZnackou));
fprintf('\nPoznamka: nizka hustota expertnich znacek znamena, ze precision nelze\n');
fprintf('interpretovat globalne. Recall je platny bez vyhrad.\n');

% ---------- obrazky ----------
if cfg.plotFigures
    fig = figure('Color','w','Position',[50 50 1500 760], 'Name','Validace proti expertovi');

    subplot(2,3,1); hold on; grid on;
    histogram(V.recall_pct, 12, 'FaceColor', [0.85 0.65 0.25]);
    xline(median(V.recall_pct), 'k--', 'LineWidth', 1.5);
    xlabel('recall [%]'); ylabel('počet záznamů'); title('Senzitivita na záznam');

    subplot(2,3,2); hold on; grid on;
    scatter(V.densExpert, V.densDetekce, 45, 'filled');
    mx = max([V.densExpert; V.densDetekce]);
    plot([0 mx], [0 mx], 'k--');
    xlabel('hustota expert [/min]'); ylabel('hustota detektor [/min]');
    title('Hustota událostí');

    subplot(2,3,3); hold on; grid on;
    histogram(allOff, 40, 'FaceColor', [0.4 0.55 0.7]);
    xline(0, 'k-', 'LineWidth', 1.5);
    xlabel('posun počátku detekce proti expertovi [s]'); ylabel('počet');
    title('Časové zarovnání');

    subplot(2,3,4); hold on; grid on;
    histogram(allDurE, 40, 'Normalization','probability', 'FaceAlpha', 0.55);
    histogram(allDurD, 40, 'Normalization','probability', 'FaceAlpha', 0.55);
    xlabel('trvání události [s]'); ylabel('podíl');
    legend({'expert','detektor'}, 'Location','northeast'); title('Délky událostí');

    subplot(2,3,5); hold on; grid on;
    histogram(V.fragmentace, 12, 'FaceColor', [0.85 0.65 0.25]);
    xlabel('detekcí na jednu expertní událost'); ylabel('počet záznamů');
    title('Fragmentace');

    subplot(2,3,6); hold on; grid on;
    scatter(V.pctEpochSeZnackou, V.recall_pct, 45, 'filled');
    xlabel('% REM epoch se značkou experta'); ylabel('recall [%]');
    title('Úplnost anotace versus recall');

    sgtitle('Validace detektoru proti expertnímu skórování');
    saveas(fig, fullfile(cfg.saveDir, 'validace_proti_expertovi.png'));
end

if cfg.writeFiles
    fprintf('\nKopie se znackami ulozeny do %s jako porovnani_*.mat\n', out_dir);
    fprintf('Vizualni kontrola:\n');
    fprintf('   cfg = []; cfg.continuous = ''yes''; cfg.blocksize = 30;\n');
    fprintf('   cfg.channel = {''EOG1'',''EOG2'',''AFz''};\n');
    fprintf('   cfg.event = data.event; ft_databrowser(cfg, data);\n');
end
end

% ========================================================================
function e = mk_ev(tmpl, typ, smp)
e = tmpl;
if isfield(e,'type'),     e.type = typ; end
if isfield(e,'value'),    e.value = typ; end
if isfield(e,'sample'),   e.sample = smp; end
if isfield(e,'duration'), e.duration = 0; end
if isfield(e,'offset'),   e.offset = 0; end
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
