% RUN_ANALYZE_DISAGREEMENTS Rozbor neshod Matous vs DD, montáž M1M2.
% Spouštějte po částech. Na cestě musí být analyze_disagreements.m a
% rem_match.m (složka gui_rem_score_F7F8_M1M2). Data se nepřepisují,
% výsledky jdou do results\shoda vedle výstupů compare_scorings.
%
% Pravidla oblasti jsou stejná jako v hlavní analýze shody:
% Matous done_rule 'enter', DD done_rule 'visited', X okna vyloučená.
% Kontrolní řádek na začátku výpisu musí souhlasit s *_M1M2_raters_summary.txt
% (FASTON: A 4659, B 6338, symetrická 0.845; OSTROVY: A 4748, B 5713, 0.884).

base = '\\srv-fs.ad.nudz.cz\bv_data\PRIOR\Projects\PHANTOM';
m1m2 = fullfile(base, 'data', 'data2score_M1M2');
out_dir = fullfile(base, 'results', 'shoda');

addpath("gui_rem_score_F7F8_M1M2\");

if ~exist(out_dir, 'dir'), mkdir(out_dir); end

%% 1) FASTON a OSTROVY, hlavní kanál EOG1-EOG2
for s = {'FASTON', 'OSTROVY'}
    clear cfg
    cfg.a = struct('set_dir', fullfile(m1m2, s{1}), 'rater', 'Matous', 'done_rule', 'enter');
    cfg.b = struct('set_dir', fullfile(m1m2, s{1}), 'rater', 'DD', 'done_rule', 'visited');
    cfg.channel = 'EOG1-EOG2';
    cfg.thr_uV = 10:5:150;      % na rozdílovém kanálu je sdružený pohyb asi 2x větší
    cfg.out_prefix = fullfile(out_dir, [s{1} '_neshody']);
    res.(s{1}) = analyze_disagreements(cfg);
end

%% 2) Citlivostně: práh čtený na jednom kanálu (EOG1)
% Pravidlo "skok 30 µV kratší než 0.5 s" se při skórování nejspíš posuzuje
% na jednotlivém EOG kanálu. Sloupec jump1_uV v _events.csv to ukazuje
% vždy; tady se na EOG1 počítá i tabulka prahů.
for s = {'FASTON', 'OSTROVY'}
    clear cfg
    cfg.a = struct('set_dir', fullfile(m1m2, s{1}), 'rater', 'Matous', 'done_rule', 'enter');
    cfg.b = struct('set_dir', fullfile(m1m2, s{1}), 'rater', 'DD', 'done_rule', 'visited');
    cfg.channel = 'EOG1';
    cfg.thr_uV = 10:5:100;
    cfg.n_adjud = 0;
    cfg.out_prefix = fullfile(out_dir, [s{1} '_neshody_EOG1']);
    analyze_disagreements(cfg);
end
