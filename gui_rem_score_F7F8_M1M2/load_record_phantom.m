function rec = load_record_phantom(file_name, input_dir, scoring_dir, opts)
% LOAD_RECORD_PHANTOM  Načte záznam ve formátu projektu pro build_scoring_sets.
%
%   rec = load_record_phantom('xyz.mat', input_dir, scoring_dir)
%
%   Použití v konfiguraci:
%     cfg.records = {'zaznam01.mat', 'zaznam02.mat', ...};
%     cfg.loader  = @(f) load_record_phantom(f, input_dir, scoring_dir);
%
%   input_dir    složka s původními záznamy (FieldTrip struktura: trial, label,
%                fsample, event), stejná jako vstup score_phasic_rem
%   scoring_dir  výstupní složka score_phasic_rem se soubory scoring_<soubor>.
%                Prázdná hodnota '' načte jen signál, stadia a značky, bez
%                detekcí a masek (použije export_full_rem, aby export na
%                detektoru vůbec nezávisel).
%
%   Detekce i masky se berou ze scoring souboru, nic se nepočítá znovu.
%   Scoring soubor proto musí obsahovat pole events_n2 a maskRuns, která
%   ukládá upravená verze score_phasic_rem (viz ZMENY_score_phasic_rem.md).
%
%   opts (volitelné)
%     .channels     kanály k načtení, výchozí {'EOG1','EOG2','AFz','Fp1','Fp2'}
%     .stageLabels  značky stadií, výchozí {'WK','S1','S2','S3','RM'}
%     .epochSec     délka epochy, výchozí 30
%     .phaStart     značka začátku expertní události, výchozí 'Pha+'
%     .phaEnd       značka konce, výchozí 'Pha-'
%     .maxPhaDurSec nejdelší přípustná expertní událost, výchozí 60
%
%   Časy se převádějí ze vzorků na sekundy jako (vzorek - 1) / fs.
%   Značka stadia leží uprostřed epochy, začátek epochy je tedy
%   (značka - epocha/2 - 1) / fs, stejně jako ve stage_mask projektu.

if nargin < 4 || isempty(opts), opts = struct(); end
chans    = getopt(opts, 'channels', {'EOG1', 'EOG2', 'AFz', 'Fp1', 'Fp2'});
stLabs   = getopt(opts, 'stageLabels', {'WK', 'S1', 'S2', 'S3', 'RM'});
epochSec = getopt(opts, 'epochSec', 30);
phaS     = getopt(opts, 'phaStart', 'Pha+');
phaE     = getopt(opts, 'phaEnd', ['Pha' char(45)]);
maxPha   = getopt(opts, 'maxPhaDurSec', 60);

%% záznam
tmp = load(fullfile(input_dir, file_name));
fn = fieldnames(tmp);
data = tmp.(fn{1});
clear tmp;
fs = double(data.fsample);
n = size(data.trial{1}, 2);
lab = cellstr(data.label);

rec.fs = fs;
rec.chan_names = {};
rec.data = zeros(0, n, 'single');
for i = 1:numel(chans)
    k = find(strcmpi(lab, chans{i}), 1);
    if isempty(k)
        warning('%s: kanál %s chybí, vynechávám.', file_name, chans{i});
        continue;
    end
    rec.data(end + 1, :) = single(data.trial{1}(k, :));
    rec.chan_names{end + 1} = lab{k};
end
[typ, smp] = ev_types_samples(data.event);
clear data;
ok = isfinite(smp) & smp >= 1;
typ = typ(ok); smp = smp(ok);

%% stadia
half = round(epochSec / 2 * fs);
isSt = ismember(typ, stLabs);
[ss, o] = sort(smp(isSt));
tl = typ(isSt);
rec.stages.start_s = (ss(:) - half - 1) / fs;
rec.stages.label = tl(o);
rec.stages.label = rec.stages.label(:);

%% expertní značky (pokud jsou)
pp = pair_markers(smp(strcmp(typ, phaS)), smp(strcmp(typ, phaE)), fs, maxPha);
rec.expert_on  = (pp(:, 1) - 1) / fs;
rec.expert_off = (pp(:, 2) - 1) / fs;

rec.event_types = unique(typ(~cellfun(@isempty, typ)));
rec.det2_on = []; rec.det2_off = [];
rec.version = '';
if isempty(scoring_dir)
    rec.det_on = []; rec.det_off = [];
    rec.mask = [];
    return;
end

%% detekce a masky ze score_phasic_rem
S = load(fullfile(scoring_dir, ['scoring_' file_name]), 'scoring');
sc = S.scoring;
if ~isfield(sc, 'events_n2') || ~isfield(sc, 'maskRuns')
    error(['%s: scoring soubor neobsahuje events_n2 nebo maskRuns. ' ...
           'Spusťte znovu upravenou verzi score_phasic_rem.'], file_name);
end
if abs(double(sc.fsample) - fs) > 1e-9
    error('%s: vzorkovací frekvence záznamu a scoring souboru nesouhlasí.', file_name);
end
[onR, offR] = ev_cols(sc.events);
[onN, offN] = ev_cols(sc.events_n2);
rec.det_on  = ([onR; onN] - 1) / fs;
rec.det_off = ([offR; offN] - 1) / fs;

% maska: vyloučeno vše mimo očištěnou REM a N2 ze score_phasic_rem
keep = false(1, n);
runs = [sc.maskRuns.rem; sc.maskRuns.n2];
for r = 1:size(runs, 1)
    keep(max(1, runs(r, 1)):min(n, runs(r, 2))) = true;
end
rec.mask = ~keep;

if isfield(sc, 'cfg') && isfield(sc.cfg, 'version'), rec.version = sc.cfg.version; end
end

%% ===================================================================
function [on, off] = ev_cols(T)
% funguje pro tabulku i struct s poli onset a offset (ve vzorcích)
on = double(T.onset(:)); off = double(T.offset(:));
end

function pairs = pair_markers(sPlus, sMinus, fs, maxDurSec)
% stejná logika jako ve validate_against_expert
sPlus = sort(sPlus(:)); sMinus = sort(sMinus(:));
pairs = zeros(0, 2);
for k = 1:numel(sPlus)
    nx = sMinus(find(sMinus > sPlus(k), 1, 'first'));
    if isempty(nx), continue; end
    if k < numel(sPlus) && nx > sPlus(k + 1), continue; end
    if (nx - sPlus(k)) / fs > maxDurSec, continue; end
    pairs(end + 1, :) = [sPlus(k), nx]; %#ok<AGROW>
end
end

function [typ, smp] = ev_types_samples(ev)
n = numel(ev); typ = repmat({''}, 1, n); smp = nan(1, n);
for e = 1:n
    x = ev(e).type;
    if ~isempty(x)
        if iscell(x), x = x{1}; end
        typ{e} = char(x);
        typ{e} = typ{e}(:)';
    end
    s = ev(e).sample;
    if ~isempty(s) && isnumeric(s), smp(e) = double(s(1)); end
end
end

function v = getopt(s, name, default)
if isfield(s, name), v = s.(name); else, v = default; end
end
