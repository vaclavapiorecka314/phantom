function out = import_rem_markers(cfg)
% IMPORT_REM_MARKERS Převede výsledky hodnotitelů na značky v celém záznamu.
%
%   out = import_rem_markers(cfg)
%
%   GUI ukládá začátky a konce pohybů v sekundách od začátku CELÉHO
%   záznamu (stejný čas jako load_record_phantom). Převod na vzorek
%   původního záznamu je tedy přímý: vzorek = round(t * fs) + 1.
%   Anonymní ID se přiřadí ke skutečnému souboru přes klíč z export_full_rem.
%
%   Funguje pro novou sadu (M1M2) i pro starší sadu skórovanou v původní
%   referenci. Reference, na které se skórovalo, se ukládá do výstupu.
%
%   cfg (povinné)
%     .set_dir      složka se soubory hodnotitelů a jejich výsledky
%     .key_file     klíč z export_full_rem (klic/<tag>_KEY.mat)
%     .raters       cell s ID hodnotitelů, např. {'R1','R2'}
%     .out_dir      kam uložit výstupy
%   cfg (volitelné)
%     .write_data   true = načíst původní FieldTrip záznam, přidat značky do
%                   data.event a uložit kopii do out_dir, výchozí false
%     .input_dir    složka s původními záznamy (nutná při write_data)
%     .label_on     formát typu značky začátku, výchozí 'EM+_%s' (%s = hodnotitel)
%     .label_off    formát typu značky konce, výchozí 'EM-_%s'
%     .window_markers  přidat i značky hodnocených oken, výchozí true
%                   typ 'WIN_<R>', hodnota 'done' / 'unscorable' / 'open',
%                   duration = délka okna ve vzorcích
%     .only_done    true = do značek dát jen pohyby z dokončených
%                   a hodnotitelných oken, výchozí false (CSV obsahuje vždy vše)
%     .save_version verze MAT souboru při write_data, výchozí '-v7.3'
%
%   Výstup v cfg.out_dir:
%     rem_markers_all.csv          všechny pohyby všech záznamů a hodnotitelů
%     rem_windows_all.csv          stav všech hodnocených oken
%     <zaznam>_rem_markers.mat     pro každý záznam: struktury events, windows
%                                  a ft_event (FieldTrip struktura připravená
%                                  ke spojení s data.event)
%     <zaznam>.mat                 jen při write_data: kopie záznamu se značkami
%
%   Původní záznamy se nikdy nepřepisují.

need = {'set_dir', 'key_file', 'raters', 'out_dir'};
for i = 1:numel(need)
    if ~isfield(cfg, need{i}), error('Chybí cfg.%s.', need{i}); end
end
cfg = setdef(cfg, 'write_data', false);
cfg = setdef(cfg, 'label_on', 'EM+_%s');
cfg = setdef(cfg, 'label_off', 'EM-_%s');
cfg = setdef(cfg, 'window_markers', true);
cfg = setdef(cfg, 'only_done', false);
cfg = setdef(cfg, 'save_version', '-v7.3');
raters = cellstr(cfg.raters);
if cfg.write_data
    if ~isfield(cfg, 'input_dir'), error('Při write_data je nutné cfg.input_dir.'); end
    if strcmpi(strip_sep(cfg.input_dir), strip_sep(cfg.out_dir))
        error('out_dir nesmí být stejná jako input_dir, původní záznamy se nepřepisují.');
    end
end
if ~exist(cfg.out_dir, 'dir'), mkdir(cfg.out_dir); end

K = load(cfg.key_file);
key = K.key;

fe = fopen(fullfile(cfg.out_dir, 'rem_markers_all.csv'), 'w');
fprintf(fe, ['record_file,record_id,rater,onset_s,offset_s,dur_s,onset_sample,offset_sample,' ...
    'window,window_done,window_unscorable\n']);
fw = fopen(fullfile(cfg.out_dir, 'rem_windows_all.csv'), 'w');
fprintf(fw, 'record_file,record_id,rater,window,core_on_s,core_off_s,on_sample,off_sample,done,unscorable\n');

out = struct('file', {}, 'record_id', {}, 'n_events', {}, 'raters', {});
for r = 1:numel(key)
    anon = key(r).anon_id;
    file = key(r).file;
    setf = fullfile(cfg.set_dir, [anon '.mat']);
    if ~exist(setf, 'file')
        warning('%s: soubor %s chybí, přeskakuji.', anon, setf);
        continue;
    end
    S = load(setf, 'fs', 'windows', 'record_id');
    Sinfo = whos('-file', setf);
    fs = double(S.fs);
    W = S.windows;
    nW = numel(W);
    nS = [];
    if any(strcmp({Sinfo.name}, 'n_samples'))
        T = load(setf, 'n_samples'); nS = double(T.n_samples);
    end
    reference = 'původní reference záznamu (sada bez pole reference)';
    if any(strcmp({Sinfo.name}, 'reference'))
        T = load(setf, 'reference'); reference = char(T.reference);
    end
    wOn = [W.core_on]'; wOff = [W.core_off]';

    events = empty_events();
    windows = empty_windows();
    ft = struct('type', {}, 'sample', {}, 'value', {}, 'duration', {}, 'offset', {});
    used = {};
    for h = 1:numel(raters)
        rf = fullfile(cfg.set_dir, [anon '_results_' raters{h} '.mat']);
        if ~exist(rf, 'file'), continue; end
        L = load(rf, 'R');
        R = L.R;
        if ~strcmp(char(R.record_id), char(S.record_id)) || numel(R.win_done) ~= nW
            error('%s: výsledky %s nepatří k tomuto souboru.', anon, rf);
        end
        used{end + 1} = raters{h}; %#ok<AGROW>
        done = logical(R.win_done(:));
        unsc = logical(R.win_unscorable(:));

        % okna
        for q = 1:nW
            a = round(wOn(q) * fs) + 1; b = round(wOff(q) * fs);
            fprintf(fw, '%s,%s,%s,%d,%.3f,%.3f,%d,%d,%d,%d\n', file, anon, raters{h}, q, ...
                wOn(q), wOff(q), a, b, done(q), unsc(q));
            windows(end + 1, :) = {raters{h}, q, wOn(q), wOff(q), a, b, done(q), unsc(q)}; %#ok<AGROW>
            if cfg.window_markers
                st = 'open';
                if unsc(q), st = 'unscorable'; elseif done(q), st = 'done'; end
                ft(end + 1) = mkev(['WIN_' raters{h}], a, st, b - a + 1); %#ok<AGROW>
            end
        end

        % pohyby
        ev = R.events;
        for i = 1:size(ev, 1)
            on = ev(i, 1); off = ev(i, 2);
            sOn = round(on * fs) + 1; sOff = round(off * fs) + 1;
            if ~isempty(nS) && (sOn < 1 || sOff > nS)
                warning('%s/%s: značka %.3f s mimo záznam, vynechávám.', anon, raters{h}, on);
                continue;
            end
            q = find(on >= wOn & on < wOff, 1);
            if isempty(q), q = 0; qd = false; qu = false;
            else, qd = done(q); qu = unsc(q);
            end
            fprintf(fe, '%s,%s,%s,%.4f,%.4f,%.4f,%d,%d,%d,%d,%d\n', file, anon, raters{h}, ...
                on, off, off - on, sOn, sOff, q, qd, qu);
            events(end + 1, :) = {raters{h}, on, off, off - on, sOn, sOff, q, qd, qu}; %#ok<AGROW>
            if cfg.only_done && ~(qd && ~qu), continue; end
            ft(end + 1) = mkev(sprintf(cfg.label_on, raters{h}), sOn, raters{h}, sOff - sOn); %#ok<AGROW>
            ft(end + 1) = mkev(sprintf(cfg.label_off, raters{h}), sOff, raters{h}, 0); %#ok<AGROW>
        end
    end
    if isempty(used)
        fprintf('[%d/%d] %s (%s): žádné výsledky hodnotitelů\n', r, numel(key), anon, file);
        continue;
    end
    if ~isempty(ft)
        [~, o] = sort([ft.sample]);
        ft = ft(o);
    end

    events = cell2struct(events, {'rater', 'onset_s', 'offset_s', 'dur_s', 'onset_sample', ...
        'offset_sample', 'window', 'window_done', 'window_unscorable'}, 2);
    windows = cell2struct(windows, {'rater', 'window', 'core_on_s', 'core_off_s', 'on_sample', ...
        'off_sample', 'done', 'unscorable'}, 2);
    [~, base] = fileparts(file);
    record_file = file; record_id = anon; rater_list = used; %#ok<NASGU>
    save(fullfile(cfg.out_dir, [base '_rem_markers.mat']), 'events', 'windows', 'ft', ...
        'fs', 'reference', 'record_file', 'record_id', 'rater_list');
    if cfg.write_data
        write_record(cfg, file, ft, fs);
    end
    fprintf('[%d/%d] %s -> %s: %d pohybů (%s)\n', r, numel(key), anon, file, ...
        numel(events), strjoin(used, ', '));
    out(end + 1) = struct('file', file, 'record_id', anon, 'n_events', numel(events), ... %#ok<AGROW>
        'raters', {used});
end
fclose(fe); fclose(fw);
fprintf('Uloženo do %s\n', cfg.out_dir);
end

%% ===================================================================
function write_record(cfg, file, ft, fs)
tmp = load(fullfile(cfg.input_dir, file));
fn = fieldnames(tmp);
data = tmp.(fn{1});
if abs(double(data.fsample) - fs) > 1e-9
    error('%s: vzorkovací frekvence záznamu a sady pro hodnotitele nesouhlasí.', file);
end
n = size(data.trial{1}, 2);
if ~isempty(ft) && max([ft.sample]) > n
    error('%s: značky přesahují délku záznamu.', file);
end
% nové značky se stejnými poli jako původní data.event
old = data.event;
if isempty(old)
    f = fieldnames(ft);
else
    f = union(fieldnames(old), fieldnames(ft), 'stable');
end
old = align_fields(old, f);
ft = align_fields(ft, f);
ev = [old(:); ft(:)];
smp = nan(numel(ev), 1);
for i = 1:numel(ev)
    if ~isempty(ev(i).sample), smp(i) = double(ev(i).sample(1)); end
end
[~, o] = sort(smp);
data.event = ev(o)';
tmp.(fn{1}) = data;
save(fullfile(cfg.out_dir, file), '-struct', 'tmp', cfg.save_version);
end

function s = align_fields(s, f)
if isempty(s)
    c = [f(:)'; repmat({{}}, 1, numel(f))];
    s = struct(c{:});
    return;
end
for i = 1:numel(f)
    if ~isfield(s, f{i}), [s.(f{i})] = deal([]); end
end
s = orderfields(s, f);
end

function e = mkev(typ, smp, val, dur)
e = struct('type', typ, 'sample', smp, 'value', val, 'duration', dur, 'offset', 0);
end

function t = empty_events()
t = cell(0, 9); % rater, onset_s, offset_s, dur_s, onset_sample, offset_sample, window, done, unscorable
end

function t = empty_windows()
t = cell(0, 8); % rater, window, core_on_s, core_off_s, on_sample, off_sample, done, unscorable
end

function p = strip_sep(p)
p = regexprep(char(p), '[\\/]+$', '');
end

function cfg = setdef(cfg, f, v)
if ~isfield(cfg, f) || isempty(cfg.(f)), cfg.(f) = v; end
end
