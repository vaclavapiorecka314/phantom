function [D, E] = inspect_detections_multi(porovnani_dir, cfgIn)
% INSPECT_DETECTIONS_MULTI  Vicekanalova kontrola detekci bez expertniho protejsku.
%
% Proti puvodni verzi tri zmeny:
%   1) kresli EOG1, EOG2, bipolarni svod a AFz pod sebou, plus volitelne
%      zadni svod jako kontrolu globalni EEG aktivity
%   2) vybira epochy nekolika zpusoby, ne jen podle absolutniho poctu
%      nesparovanych detekci, ktery upreferuje nejhustsi epochy
%   3) hlavni vystup NENI obrazek, ale KVANTITATIVNI ROZHODNUTI
%
% KVANTITATIVNI ROZHODNUTI
%   Pro kazdou detekci se v okne +-cfg.winSec pocitaji dva indexy:
%     R_eog   rozkmit bipolarniho EOG deleny rozkmitem AFz
%     r_12    korelace mezi EOG1 a EOG2 v okne
%   Ocni pohyb v teto hybridni montazi se od frontalni EEG aktivity lisi:
%     ocni pohyb   vysoke R_eog, protoze oba svody vidi oko silneji nez AFz,
%                  a nizka nebo zaporna r_12, protoze oko se do nich promita
%                  velmi ruzne
%     frontalni EEG nizke R_eog a r_12 blizka jedne, protoze korova aktivita
%                  se do obou svodu promita podobne a v AFz je stejne velka
%
%   Pokud se rozdeleni R_eog a r_12 u SPAROVANYCH a NESPAROVANYCH detekci
%   NELISI, jde o tentyz fyziologicky jev a nesparovane detekce jsou
%   nedoskorovane, nikoli falesne pozitivni. To je silnejsi dukaz nez
%   vizualni posouzeni a nezavisi na tom, kdo se diva.
%
% Pouziti:
%   [D, E] = inspect_detections_multi(faston_porovn, struct('excludeFiles', {excl}));
%   [D, E] = inspect_detections_multi(faston_porovn, struct('mode','expert_rich','nEpochs',8));

if nargin < 2, cfgIn = struct(); end
cfg = cfgIn;
cfg = setdef(cfg, 'excludeFiles', {});
cfg = setdef(cfg, 'files',        {});
cfg = setdef(cfg, 'mode',         'mixed');   % worst_abs | worst_pct | expert_rich | random | mixed
cfg = setdef(cfg, 'nEpochs',      12);
cfg = setdef(cfg, 'epochSec',     30);
cfg = setdef(cfg, 'remLabel',     'RM');
cfg = setdef(cfg, 'detPrefix',    'Det');
cfg = setdef(cfg, 'refPrefix',    'Ref');
cfg = setdef(cfg, 'chanA',        'EOG1');
cfg = setdef(cfg, 'chanB',        'EOG2');
cfg = setdef(cfg, 'chanFrontal',  'AFz');
cfg = setdef(cfg, 'chanControl',  'Pz');      % '' znamena nekreslit
cfg = setdef(cfg, 'bpfreq',       [0.5 5]);
cfg = setdef(cfg, 'bpfiltord',    2);
cfg = setdef(cfg, 'winSec',       0.25);      % polookno pro vypocet indexu
cfg = setdef(cfg, 'tolSec',       1.0);       % tolerance parovani s expertem
cfg = setdef(cfg, 'onlyAttended', true);
cfg = setdef(cfg, 'seed',         42);
cfg = setdef(cfg, 'saveDir',      fullfile(porovnani_dir, 'nahledy_multi'));
cfg = setdef(cfg, 'plotFigures',  true);

rng(cfg.seed, 'twister');
if ~exist(cfg.saveDir, 'dir'), mkdir(cfg.saveDir); end

fl = dir(fullfile(porovnani_dir, 'porovnani_*.mat'));
if ~isempty(cfg.files)
    fl = fl(ismember(string({fl.name}), "porovnani_" + string(cfg.files)));
end
if ~isempty(cfg.excludeFiles)
    bad = ismember(string({fl.name}), "porovnani_" + string(cfg.excludeFiles));
    if any(bad), fprintf('Vyrazeno %d zaznamu podle excludeFiles.\n', sum(bad)); end
    fl = fl(~bad);
end
if isempty(fl), error('V %s nejsou pouzitelne soubory porovnani_*.mat', porovnani_dir); end

detRows = {}; epRows = {}; store = {};

for f = 1:numel(fl)
    fprintf('(%d/%d) %s ... ', f, numel(fl), fl(f).name);
    tmp = load(fullfile(porovnani_dir, fl(f).name));
    fn = fieldnames(tmp); data = tmp.(fn{1}); clear tmp;
    fs = double(data.fsample); n = size(data.trial{1}, 2);
    [typ, smp] = ev_types_samples(data.event);

    det = sort(smp(typ == string([cfg.detPrefix '+'])));
    ref = sort(smp(typ == string([cfg.refPrefix '+'])));
    remC = sort(smp(typ == string(cfg.remLabel)));
    if isempty(det) || isempty(remC), fprintf('bez znacek\n'); clear data; continue; end

    % ---------- kanaly ----------
    [bb, aa] = butter(cfg.bpfiltord, cfg.bpfreq/(fs/2), 'bandpass');
    S = struct();
    S.EOG1 = getch(data, cfg.chanA, bb, aa);
    S.EOG2 = getch(data, cfg.chanB, bb, aa);
    S.AFz  = getch(data, cfg.chanFrontal, bb, aa);
    if ~isempty(cfg.chanControl), S.CTRL = getch(data, cfg.chanControl, bb, aa); else, S.CTRL = []; end
    clear data;
    if isempty(S.EOG1) || isempty(S.EOG2), fprintf('chybi EOG\n'); continue; end
    S.BIP = S.EOG1 - S.EOG2;

    % ---------- indexy na kazdou detekci ----------
    w = round(cfg.winSec * fs);
    tol = round(cfg.tolSec * fs);
    for j = 1:numel(det)
        a = max(1, det(j)-w); b = min(n, det(j)+w);
        if b-a < 5, continue; end
        ppB = range(S.BIP(a:b));
        ppF = NaN; if ~isempty(S.AFz), ppF = range(S.AFz(a:b)); end
        ppC = NaN; if ~isempty(S.CTRL), ppC = range(S.CTRL(a:b)); end
        c12 = corr2vec(S.EOG1(a:b), S.EOG2(a:b));
        matched = any(abs(ref - det(j)) <= tol);
        % epocha, do ktere detekce spada
        [~, ee] = min(abs(remC - det(j)));
        detRows(end+1,:) = { string(fl(f).name), det(j), matched, ppB, ppF, ppC, ...
                             ppB/max(ppF,eps), c12, ee }; %#ok<AGROW>
    end

    % ---------- prehled epoch ----------
    half = round(cfg.epochSec/2*fs);
    for e = 1:numel(remC)
        a = max(1, remC(e)-half); b = min(n, remC(e)+half-1);
        dIn = det(det >= a & det <= b);
        rIn = ref(ref >= a & ref <= b);
        if isempty(dIn), continue; end
        if cfg.onlyAttended && isempty(rIn), continue; end
        unm = sum(arrayfun(@(d) ~any(abs(rIn - d) <= tol), dIn));
        epRows(end+1,:) = { string(fl(f).name), e, a, b, numel(dIn), numel(rIn), unm, ...
                            100*unm/numel(dIn) }; %#ok<AGROW>
        store{end+1} = struct('file', fl(f).name, 'ep', e, 'a', a, 'b', b, 'fs', fs, ...
            'EOG1', S.EOG1(a:b), 'EOG2', S.EOG2(a:b), 'BIP', S.BIP(a:b), ...
            'AFz', pick(S.AFz, a, b), 'CTRL', pick(S.CTRL, a, b), ...
            'det', dIn - a + 1, 'ref', rIn - a + 1, 'unm', unm); %#ok<AGROW>
    end
    fprintf('%d detekci, %d epoch\n', numel(det), numel(epRows));
    clear S;
end

D = cell2table(detRows, 'VariableNames', {'file','sample','matched','pp_BIP','pp_AFz', ...
    'pp_CTRL','R_eog','r_12','epocha'});
E = cell2table(epRows, 'VariableNames', {'file','epocha','begsample','endsample', ...
    'nDet','nRef','nBezProtejsku','pctBezProtejsku'});
writetable(D, fullfile(cfg.saveDir, 'detekce_indexy.csv'));
writetable(E, fullfile(cfg.saveDir, 'epochy_prehled.csv'));

% =====================================================================
% KVANTITATIVNI ROZHODNUTI
% =====================================================================
m = logical(D.matched);
fprintf('\n=====================================================\n');
fprintf('SPAROVANE VERSUS NESPAROVANE DETEKCE\n');
fprintf('=====================================================\n');
fprintf('Sparovanych %d, nesparovanych %d\n', sum(m), sum(~m));
fprintf('%-28s %14s %14s %12s %8s\n', 'index', 'sparovane', 'nesparovane', 'p', 'r');
nm = {'R_eog','r_12','pp_BIP','pp_AFz'};
lb = {'rozkmit EOG ku AFz','korelace EOG1 a EOG2','rozkmit bipolarni EOG [uV]','rozkmit AFz [uV]'};
for i = 1:numel(nm)
    x = D.(nm{i})(m);  x = x(isfinite(x));
    y = D.(nm{i})(~m); y = y(isfinite(y));
    if numel(x) < 5 || numel(y) < 5, continue; end
    [p, ~, st] = ranksum(x, y);
    U = st.ranksum - numel(x)*(numel(x)+1)/2;
    r = 2*U/(numel(x)*numel(y)) - 1;
    fprintf('%-28s %14.2f %14.2f %12.2e %8.2f\n', lb{i}, median(x), median(y), p, r);
end
fprintf(['\nJak to cist: pokud se mediany temer nelisi a velikost ucinku je mala,\n' ...
         'tedy r pod zhruba 0,2, jde u sparovanych i nesparovanych detekci o tentyz\n' ...
         'jev a nesparovane jsou nedoskorovane, ne falesne pozitivni. Naopak vyrazne\n' ...
         'nizsi R_eog nebo vyssi r_12 u nesparovanych by svedcily pro kontaminaci\n' ...
         'frontalni EEG aktivitou.\n']);

% =====================================================================
% VYBER EPOCH K VYKRESLENI
% =====================================================================
if cfg.plotFigures && ~isempty(store)
    key = string(E.file) + "|" + string(E.begsample);
    skey = strings(numel(store),1);
    for i = 1:numel(store), skey(i) = string(store{i}.file) + "|" + string(store{i}.a); end

    sel = select_epochs(E, cfg);
    for k = 1:numel(sel)
        i = sel(k);
        j = find(skey == key(i), 1);
        if isempty(j), continue; end
        plot_epoch(store{j}, E(i,:), cfg, k);
    end
    fprintf('\nUlozeno %d nahledu do %s\n', numel(sel), cfg.saveDir);
end
end

% ========================================================================
function idx = select_epochs(E, cfg)
n = height(E);
switch lower(cfg.mode)
    case 'worst_abs'
        [~, o] = sort(E.nBezProtejsku, 'descend'); idx = o(1:min(cfg.nEpochs, n));
    case 'worst_pct'
        ok = find(E.nDet >= 5);
        [~, o] = sort(E.pctBezProtejsku(ok), 'descend'); idx = ok(o(1:min(cfg.nEpochs, numel(ok))));
    case 'expert_rich'
        [~, o] = sort(E.nRef, 'descend'); idx = o(1:min(cfg.nEpochs, n));
    case 'random'
        idx = randperm(n, min(cfg.nEpochs, n))';
    otherwise  % mixed: ctvrtina z kazde kategorie
        q = max(1, floor(cfg.nEpochs/4));
        [~, o1] = sort(E.nBezProtejsku, 'descend');
        [~, o2] = sort(E.nRef, 'descend');
        ok = find(E.nDet >= 5 & E.nDet <= 15);
        med = ok(randperm(numel(ok), min(q, numel(ok))));
        [~, o3] = sort(abs(E.nDet - median(E.nDet)));
        idx = unique([o1(1:q); o2(1:q); med(:); o3(1:q)], 'stable');
        idx = idx(1:min(cfg.nEpochs, numel(idx)));
end
end

% ========================================================================
function plot_epoch(s, erow, cfg, k)
chans = {'EOG1','EOG2','BIP','AFz'};
labs  = {cfg.chanA, cfg.chanB, [cfg.chanA ' minus ' cfg.chanB], cfg.chanFrontal};
if ~isempty(s.CTRL), chans{end+1} = 'CTRL'; labs{end+1} = cfg.chanControl; end
nP = numel(chans);
fig = figure('Color','w','Position',[50 50 1500 190*nP], 'Visible','off');
t = (0:numel(s.EOG1)-1)/s.fs;
ax = gobjects(nP,1);
for p = 1:nP
    ax(p) = subplot(nP,1,p); hold on; grid on;
    y = s.(chans{p});
    if isempty(y), axis off; continue; end
    plot(t, y, 'k', 'LineWidth', 0.9);
    yl = [min(y) max(y)]; if diff(yl) == 0, yl = yl + [-1 1]; end
    for q = 1:numel(s.det)
        xline((s.det(q)-1)/s.fs, '-', 'Color', [0.90 0.45 0.15], 'LineWidth', 0.9, 'Alpha', 0.75);
    end
    for q = 1:numel(s.ref)
        xline((s.ref(q)-1)/s.fs, '--', 'Color', [0.00 0.40 0.75], 'LineWidth', 1.6);
    end
    ylim(yl + [-0.12 0.12]*diff(yl));
    ylabel(sprintf('%s [uV]', labs{p}), 'FontSize', 9);
    if p < nP, set(gca, 'XTickLabel', []); end
end
xlabel(ax(nP), 'čas v epoše [s]');
title(ax(1), sprintf('%s, epocha %d: %d detekcí (oranžově), %d expertních (modře), %d bez protějšku', ...
    strrep(s.file, '_', ' '), s.ep, numel(s.det), numel(s.ref), s.unm), ...
    'Interpreter', 'none', 'FontSize', 11);
linkaxes(ax(isgraphics(ax)), 'x'); xlim(ax(1), [0 t(end)]);
nm = sprintf('multi_%02d_%s_ep%d.png', k, regexprep(s.file, '\W', ''), s.ep);
saveas(fig, fullfile(cfg.saveDir, nm));
close(fig);
end

% ========================================================================
function y = getch(data, name, bb, aa)
i = find(strcmpi(data.label, name), 1);
if isempty(i), y = []; return; end
x = double(data.trial{1}(i,:));
y = filtfilt(bb, aa, x - mean(x));
end

function y = pick(v, a, b)
if isempty(v), y = []; else, y = v(a:b); end
end

function r = corr2vec(a, b)
a = a(:) - mean(a); b = b(:) - mean(b);
d = sqrt(sum(a.^2)*sum(b.^2));
if d == 0, r = NaN; else, r = sum(a.*b)/d; end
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
