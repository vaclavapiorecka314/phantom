function info = export_full_rem(cfg)
% EXPORT_FULL_REM Připraví celý REM vybraných záznamů pro úplné skórování.
%
%   info = export_full_rem(cfg)
%
%   Pro každý záznam vytvoří jeden soubor pro hodnotitele s anonymním ID.
%   Export používá jen signál a stadia, NEZÁVISÍ na detektoru ani na
%   původní expertní anotaci, takže hodnotitel z nich nic nevidí.
%
%   VERZE M1M2 (listopad 2026)
%   EEG je rereferencované křížově na mastoidy: liché elektrody k M2,
%   sudé k M1 (Fp1-M2, Fp2-M1, F7-M2, F8-M1). EOG zůstává v referenci
%   záznamu. AFz se už nezobrazuje. Popis reference se ukládá do
%   souboru pro hodnotitele (pole reference) i do klíče.
%
%   cfg (povinné)
%     .records           cell s názvy souborů záznamů
%     .input_dir         složka se záznamy (FieldTrip)
%     .out_dir           výstupní složka pro hodnotitele
%     .tag               předpona anonymních ID, např. 'FA' nebo 'OS'
%   cfg (volitelné)
%     .seed              semínko pořadí záznamů, výchozí 1
%     .display_channels  {'EOG1-EOG2','EOG1','EOG2','Fp1-M2','Fp2-M1','F7-M2','F8-M1'}
%                        kanál 'A-B' se odvodí jako rozdíl A a B
%     .reference         textový popis reference, výchozí viz níže
%     .display_band      zobrazovací pásmo, výchozí [0.3 15] Hz
%     .display_order     řád Butterworthova filtru, výchozí 2
%     .rem_label         značka REM, výchozí 'RM'
%     .epoch_s           délka epochy, výchozí 30
%     .margin_s          přesah okna do sousedních epoch, výchozí 2
%     .spacing_uV        rozestup kanálů v zobrazení, výchozí 200
%     .require_sham      true = ověřit, že jde o sham noc, výchozí false
%     .sham_marker       značka sham noci, výchozí 'OF'
%     .stim_markers      značky stimulace, výchozí {'OS'}
%     .overwrite         true = povolit zápis do složky, kde už jsou soubory
%                        hodnotitelů nebo jejich výsledky, výchozí false
%
%   Výstup v cfg.out_dir:
%     <tag>_NN.mat           soubor pro hodnotitele (NN = pořadí skórování)
%     poradi_skorovani.csv   pořadí, ID, počet oken, minuty REM
%     klic/<tag>_KEY.mat     přiřazení ID ke skutečným záznamům, NEPOSÍLAT
%
%   Pořadí záznamů se náhodně zamíchá. Pokud by se skórování muselo zkrátit,
%   oskórované záznamy budou náhodným vzorkem.

if ~isfield(cfg, 'records') || ~isfield(cfg, 'input_dir') || ~isfield(cfg, 'out_dir') || ~isfield(cfg, 'tag')
    error('cfg musí obsahovat records, input_dir, out_dir a tag.');
end
cfg = setdef(cfg, 'seed', 1);
cfg = setdef(cfg, 'display_channels', {'EOG1-EOG2', 'EOG1', 'EOG2', 'Fp1-M2', 'Fp2-M1', 'F7-M2', 'F8-M1'});
cfg = setdef(cfg, 'reference', ['EEG: křížová reference na mastoidy, liché elektrody k M2, ' ...
    'sudé k M1 (Fp1-M2, Fp2-M1, F7-M2, F8-M1). EOG: bez rereference (reference záznamu).']);
cfg = setdef(cfg, 'display_band', [0.3 15]);
cfg = setdef(cfg, 'display_order', 2);
cfg = setdef(cfg, 'rem_label', 'RM');
cfg = setdef(cfg, 'epoch_s', 30);
cfg = setdef(cfg, 'margin_s', 2);
cfg = setdef(cfg, 'spacing_uV', 200);
cfg = setdef(cfg, 'require_sham', false);
cfg = setdef(cfg, 'sham_marker', 'OF');
cfg = setdef(cfg, 'stim_markers', {'OS'});
cfg = setdef(cfg, 'overwrite', false);
cfg.records = cellstr(cfg.records);
cfg.display_channels = cellstr(cfg.display_channels);

% ochrana před přepsáním starší sady: GUI by jinak navázalo na staré
% výsledky hodnotitelů nad novými daty
if exist(cfg.out_dir, 'dir') && ~cfg.overwrite
    old = [dir(fullfile(cfg.out_dir, [cfg.tag '_*.mat'])); ...
        dir(fullfile(cfg.out_dir, '*_results_*'))];
    if ~isempty(old)
        error(['Ve složce %s už jsou soubory hodnotitelů nebo výsledky (např. %s). ' ...
            'Zvolte novou out_dir, nebo nastavte cfg.overwrite = true.'], cfg.out_dir, old(1).name);
    end
end
if ~exist(cfg.out_dir, 'dir'), mkdir(cfg.out_dir); end
kdir = fullfile(cfg.out_dir, 'klic');
if ~exist(kdir, 'dir'), mkdir(kdir); end

% surové kanály potřebné pro zobrazení (včetně referencí M1, M2)
raw = {};
for i = 1:numel(cfg.display_channels)
    raw = [raw, strsplit(cfg.display_channels{i}, '-')]; %#ok<AGROW>
end
raw = unique(strtrim(raw));

nRec = numel(cfg.records);
s0 = rng; rng(cfg.seed);
order = randperm(nRec);
rng(s0);

key = struct('anon_id', {}, 'file', {}, 'n_windows', {}, 'rem_min', {}, 'n_segments', {});
for k = 1:nRec
    f = cfg.records{order(k)};
    anon = sprintf('%s_%02d', cfg.tag, k);
    fprintf('[%d/%d] %s -> %s\n', k, nRec, f, anon);
    rec = load_record_phantom(f, cfg.input_dir, '', struct('channels', {raw}));

    miss = raw(~ismember(lower(raw), lower(rec.chan_names)));
    if ~isempty(miss)
        error('%s: chybí kanály %s, export nelze dokončit.', f, strjoin(miss, ', '));
    end

    if cfg.require_sham
        isSham = any(strcmp(rec.event_types, cfg.sham_marker));
        isStim = any(ismember(rec.event_types, cfg.stim_markers));
        if ~isSham || isStim
            error('%s: nejde o sham noc (sham značka %d, stimulační značky %d).', f, isSham, isStim);
        end
    end

    fs = rec.fs;
    nS = size(rec.data, 2);
    % nejdřív rereference (odvozené kanály), potom filtr
    X = zeros(numel(cfg.display_channels), nS);
    for i = 1:numel(cfg.display_channels)
        X(i, :) = get_channel(rec, cfg.display_channels{i});
    end
    if ~isempty(cfg.display_band)
        [b, a] = butter(cfg.display_order, cfg.display_band / (fs / 2));
        X = filtfilt(b, a, X')';
    end

    % REM epochy uvnitř záznamu, v časovém pořadí
    st = rec.stages.start_s(strcmp(rec.stages.label, cfg.rem_label));
    st = sort(st(:));
    st = st(st >= 0 & st + cfg.epoch_s <= nS / fs);
    if isempty(st)
        warning('%s: žádné REM epochy, přeskakuji.', f);
        continue;
    end
    brk = [0; find(diff(st) > cfg.epoch_s + 1e-6); numel(st)];

    segments = struct('data', {}, 't0', {}, 'rem_on', {}, 'rem_off', {});
    windows = struct('core_on', {}, 'core_off', {}, 'seg', {});
    for g = 1:numel(brk) - 1
        e = st(brk(g) + 1:brk(g + 1));
        i0 = max(1, floor((e(1) - cfg.margin_s) * fs) + 1);
        i1 = min(nS, ceil((e(end) + cfg.epoch_s + cfg.margin_s) * fs));
        segments(g).data = single(X(:, i0:i1));
        segments(g).t0 = (i0 - 1) / fs;
        segments(g).rem_on = e(1);
        segments(g).rem_off = e(end) + cfg.epoch_s;
        for q = 1:numel(e)
            windows(end + 1) = struct('core_on', e(q), 'core_off', e(q) + cfg.epoch_s, 'seg', g); %#ok<AGROW>
        end
    end

    S = struct();
    S.mode = 'fullrem';
    S.record_id = anon;
    S.fs = fs;
    S.n_samples = nS;                  % délka celého záznamu, kontrola při importu značek
    S.chan_names = cfg.display_channels;
    S.reference = cfg.reference;
    S.display_band = cfg.display_band;
    S.segments = segments;
    S.windows = windows;
    S.margin_s = cfg.margin_s;
    S.spacing_uV = cfg.spacing_uV;
    save(fullfile(cfg.out_dir, [anon '.mat']), '-struct', 'S');

    key(end + 1) = struct('anon_id', anon, 'file', f, 'n_windows', numel(windows), ... %#ok<AGROW>
        'rem_min', numel(windows) * cfg.epoch_s / 60, 'n_segments', numel(segments));
end

fid = fopen(fullfile(cfg.out_dir, 'poradi_skorovani.csv'), 'w');
fprintf(fid, 'poradi,record_id,n_oken,rem_min\n');
for k = 1:numel(key)
    fprintf(fid, '%d,%s,%d,%.1f\n', k, key(k).anon_id, key(k).n_windows, key(k).rem_min);
end
fclose(fid);

created = datestr(now, 'yyyy-mm-dd HH:MM:SS'); %#ok<NASGU>
reference = cfg.reference; %#ok<NASGU>
save(fullfile(kdir, [cfg.tag '_KEY.mat']), 'key', 'cfg', 'order', 'created', 'reference');

info = key;
fprintf('\nHotovo: %d záznamů, %d oken, %.0f min REM celkem.\n', numel(key), ...
    sum([key.n_windows]), sum([key.rem_min]));
fprintf('Kanály: %s\n', strjoin(cfg.display_channels, ', '));
fprintf('Hodnotitelům pošlete soubory %s_NN.mat a poradi_skorovani.csv.\n', cfg.tag);
fprintf('Složku klic NEPOSÍLAT.\n');
end

%% ===================================================================
function x = get_channel(rec, name)
% kanál přímo ze záznamu, nebo rozdíl dvou kanálů zapsaný jako 'A-B'
k = find(strcmpi(rec.chan_names, name), 1);
if ~isempty(k), x = double(rec.data(k, :)); return; end
parts = strtrim(strsplit(name, '-'));
if numel(parts) == 2
    k1 = find(strcmpi(rec.chan_names, parts{1}), 1);
    k2 = find(strcmpi(rec.chan_names, parts{2}), 1);
    if ~isempty(k1) && ~isempty(k2)
        x = double(rec.data(k1, :)) - double(rec.data(k2, :));
        return;
    end
end
error('Kanál "%s" v záznamu není a nelze ho odvodit.', name);
end

function cfg = setdef(cfg, f, v)
if ~isfield(cfg, f) || isempty(cfg.(f)), cfg.(f) = v; end
end
