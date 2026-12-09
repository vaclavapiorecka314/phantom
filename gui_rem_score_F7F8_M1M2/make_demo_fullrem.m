function make_demo_fullrem(demo_dir)
% MAKE_DEMO_FULLREM Syntetická data pro vyzkoušení celého postupu.
%
%   make_demo_fullrem('demo')
%
%   Vytvoří tři umělé záznamy ve formátu projektu (FieldTrip) se stadii,
%   značkami Pha+ a Pha- a falešnými scoring soubory, a připraví z nich
%   export pro hodnotitele (verze M1M2, EEG vůči mastoidům). Poté vyzkoušejte:
%     rem_fullscore_gui('demo/export/DEMO_01.mat', 'TEST')
%   a po oskórování několika oken:
%     import_rem_markers(struct('set_dir', 'demo/export', ...
%         'key_file', 'demo/export/klic/DEMO_KEY.mat', 'raters', {{'TEST'}}, ...
%         'out_dir', 'demo/markers', 'write_data', true, 'input_dir', 'demo/raw'))
%   Signál je umělý, slouží jen k vyzkoušení ovládání a skriptů.

if nargin < 1 || isempty(demo_dir), demo_dir = 'demo'; end
rawd = fullfile(demo_dir, 'raw'); scd = fullfile(demo_dir, 'scoring');
if ~exist(rawd, 'dir'), mkdir(rawd); end
if ~exist(scd, 'dir'), mkdir(scd); end
fs = 250;
names = {};
for r = 1:3
    rng(r);
    labs = [repmat({'WK'}, 1, 4), repmat({'S2'}, 1, 20), repmat({'RM'}, 1, 8), ...
        repmat({'S2'}, 1, 16), repmat({'RM'}, 1, 10), repmat({'S2'}, 1, 6)];
    nEp = numel(labs); n = nEp * 30 * fs; t = (0:n - 1) / fs;
    on = [];
    for e = find(strcmp(labs, 'RM'))
        c = (e - 1) * 30 + 30 * rand(1, 1 + floor(4 * rand));
        for b = 1:numel(c)
            on = [on, c(b) + cumsum(0.4 + 0.8 * rand(1, 1 + floor(4 * rand)))]; %#ok<AGROW>
        end
    end
    on = sort(on(on < n / fs - 2));
    eye = zeros(1, n);
    for j = 1:numel(on)
        i0 = round(on(j) * fs); idx = max(1, i0 - 50):min(n, i0 + 150);
        eye(idx) = eye(idx) + (80 + 80 * rand) * sign(randn) * exp(-((t(idx) - on(j) - 0.15) / 0.08) .^ 2);
    end
    ctx = filter(ones(1, 25) / 5, 1, randn(1, n)) * 5;
    EOG1 = 0.6 * eye + 0.7 * ctx + 4 * randn(1, n);
    EOG2 = -0.8 * eye + 0.6 * ctx + 4 * randn(1, n);
    AFz = 0.4 * eye + ctx + 4 * randn(1, n);
    Fp1 = 0.3 * eye + 0.9 * ctx + 4 * randn(1, n);
    Fp2 = Fp1 + randn(1, n);
    F7 = 0.5 * eye + 0.8 * ctx + 4 * randn(1, n); % F7 a F8: opačná polarita očních pohybů
    F8 = -0.5 * eye + 0.8 * ctx + 4 * randn(1, n);
    % mastoidy: oční pohyby jen slabě, společná složka a vlastní šum
    M1 = 0.05 * eye + 0.5 * ctx + 3 * randn(1, n);
    M2 = -0.05 * eye + 0.5 * ctx + 3 * randn(1, n);
    data = struct();
    data.fsample = fs;
    data.label = {'Fp1'; 'Fp2'; 'AFz'; 'EOG1'; 'EOG2'; 'F7'; 'F8'; 'M1'; 'M2'};
    data.trial = {[Fp1; Fp2; AFz; EOG1; EOG2; F7; F8; M1; M2]};
    ev = struct('type', {}, 'sample', {}, 'value', {}, 'duration', {}, 'offset', {});
    for e = 1:nEp
        ev(end + 1) = mkev(labs{e}, round(((e - 1) * 30 + 15) * fs) + 1); %#ok<AGROW>
    end
    keep = on(rand(size(on)) < 0.4);
    for j = 1:numel(keep)
        ev(end + 1) = mkev('Pha+', round(keep(j) * fs) + 1); %#ok<AGROW>
        ev(end + 1) = mkev('Pha-', round((keep(j) + 0.76) * fs) + 1); %#ok<AGROW>
    end
    ev(end + 1) = mkev('OF', round(300 * fs)); %#ok<AGROW>
    data.event = ev;
    name = sprintf('demo%02d.mat', r);
    names{end + 1} = name; %#ok<AGROW>
    save(fullfile(rawd, name), 'data');

    % falešný výstup score_phasic_rem
    remM = false(1, n); n2M = false(1, n);
    for e = 1:nEp
        s0 = (e - 1) * 30 * fs + 1;
        if strcmp(labs{e}, 'RM'), remM(s0:s0 + 30 * fs - 1) = true; end
        if strcmp(labs{e}, 'S2'), n2M(s0:s0 + 30 * fs - 1) = true; end
    end
    remM = erode(remM, 30 * fs); n2M = erode(n2M, 30 * fs);
    d = on(rand(size(on)) < 0.88);
    ir = find(remM); d = sort([d, ir(randperm(numel(ir), 20)) / fs]);
    dS = round(d * fs) + 1;
    scoring = struct();
    scoring.fsample = fs; scoring.file = name;
    scoring.events = struct('onset', dS(:), 'offset', dS(:) + round(0.1 * fs));
    inn = find(n2M); dn = sort(inn(randperm(numel(inn), 40)));
    scoring.events_n2 = struct('onset', dn(:), 'offset', dn(:) + 20);
    [a1, b1] = runs(remM); [a2, b2] = runs(n2M);
    scoring.maskRuns = struct('rem', [a1(:) b1(:)], 'n2', [a2(:) b2(:)]);
    scoring.cfg.version = 'demo';
    save(fullfile(scd, ['scoring_' name]), 'scoring');
end

cfg = struct();
cfg.records = names;
cfg.input_dir = rawd;
cfg.out_dir = fullfile(demo_dir, 'export');
cfg.tag = 'DEMO';
cfg.require_sham = true;
cfg.overwrite = true; % demo se smí vytvářet opakovaně
export_full_rem(cfg);
end

function e = mkev(typ, smp)
e = struct('type', typ, 'sample', smp, 'value', [], 'duration', 0, 'offset', 0);
end

function m2 = erode(m, g)
[on, off] = runs(m); m2 = false(size(m));
for i = 1:numel(on)
    a = on(i) + g; b = off(i) - g;
    if a <= b, m2(a:b) = true; end
end
end

function [on, off] = runs(m)
dd = diff([false, logical(m(:))', false]); on = find(dd == 1); off = find(dd == -1) - 1;
end
