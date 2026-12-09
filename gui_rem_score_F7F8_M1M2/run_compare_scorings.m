% RUN_COMPARE_SCORINGS Shoda skórování REM: mezi hodnotiteli a mezi montážemi.
% Spouštějte po částech. Na cestě musí být compare_scorings.m,
% check_scoring_status.m a rem_match.m (složka gui_rem_score_F7F8_M1M2).
%
% Před spuštěním vyplňte ID hodnotitelů podle názvů souborů
% *_results_<ID>.mat. Nejdřív spusťte část 0 a podle ní zkontrolujte, kdo
% se posouval šipkami (sloupec "šipky") a kdo Enterem (sloupec "Enter").
%
% Jedna hodnotitelka se posouvala šipkami bez Enteru a X používala pro
% artefakty na EOG (pohyby v X oknech jsou čtené z frontálních kanálů).
% U ní se proto:
%   * za skórované bere každé okno, které viděla (done_rule 'visited'),
%   * v hlavní analýze X okna vylučují jako u druhého hodnotitele,
%   * v citlivostní analýze (část 5) se její X okna započítají.
% Výsledky jdou do složky shoda, data se nepřepisují.

base = '\\srv-fs.ad.nudz.cz\bv_data\PRIOR\Projects\PHANTOM';
m1m2 = fullfile(base, 'data', 'data2score_M1M2');
orig = fullfile(base, 'data', 'data2score');
out_dir = fullfile(base, 'results', 'shoda');
if ~exist(out_dir, 'dir'), mkdir(out_dir); end

R_a = 'Matous';       % první hodnotitel
R_b = 'DD';       % druhý hodnotitel
R_mont = 'Matous';    % hodnotitel, který skóroval obě montáže
R_arrows = 'DD';  % hodnotitelka, která se posouvala šipkami (podle části 0)

rules = {'enter', 'visited'};
rule = @(r) rules{1 + strcmp(r, R_arrows)};

%% 0) Jak hodnotitelé prošli okna
check_scoring_status(fullfile(m1m2, 'FASTON'), R_a, fullfile(out_dir, ['stav_FASTON_M1M2_' R_a '.csv']));
check_scoring_status(fullfile(m1m2, 'FASTON'), R_b, fullfile(out_dir, ['stav_FASTON_M1M2_' R_b '.csv']));
check_scoring_status(fullfile(m1m2, 'OSTROVY'), R_a, fullfile(out_dir, ['stav_OSTROVY_M1M2_' R_a '.csv']));
check_scoring_status(fullfile(m1m2, 'OSTROVY'), R_b, fullfile(out_dir, ['stav_OSTROVY_M1M2_' R_b '.csv']));
check_scoring_status(fullfile(orig, 'FASTON'), R_mont, fullfile(out_dir, ['stav_FASTON_puvodni_' R_mont '.csv']));
check_scoring_status(fullfile(orig, 'OSTROVY'), R_mont, fullfile(out_dir, ['stav_OSTROVY_puvodni_' R_mont '.csv']));

%% 1) FASTON: R1 vs R2, montáž M1M2
clear cfg
cfg.a = struct('set_dir', fullfile(m1m2, 'FASTON'), 'rater', R_a, 'label', R_a, 'done_rule', rule(R_a));
cfg.b = struct('set_dir', fullfile(m1m2, 'FASTON'), 'rater', R_b, 'label', R_b, 'done_rule', rule(R_b));
cfg.out_prefix = fullfile(out_dir, 'FASTON_M1M2_raters');
out_fa = compare_scorings(cfg);

%% 2) OSTROVY: R1 vs R2, montáž M1M2
clear cfg
cfg.a = struct('set_dir', fullfile(m1m2, 'OSTROVY'), 'rater', R_a, 'label', R_a, 'done_rule', rule(R_a));
cfg.b = struct('set_dir', fullfile(m1m2, 'OSTROVY'), 'rater', R_b, 'label', R_b, 'done_rule', rule(R_b));
cfg.out_prefix = fullfile(out_dir, 'OSTROVY_M1M2_raters');
out_os = compare_scorings(cfg);

%% 3a) FASTON: tentýž hodnotitel, původní reference vs M1M2
clear cfg
cfg.a = struct('set_dir', fullfile(orig, 'FASTON'), 'rater', R_mont, 'label', 'puvodni', ...
    'done_rule', rule(R_mont), 'key_file', fullfile(orig, 'FASTON', 'klic', 'FA_KEY.mat'));
cfg.b = struct('set_dir', fullfile(m1m2, 'FASTON'), 'rater', R_mont, 'label', 'M1M2', ...
    'done_rule', rule(R_mont), 'key_file', fullfile(m1m2, 'FASTON', 'klic', 'FA_KEY.mat'));
cfg.out_prefix = fullfile(out_dir, ['FASTON_montaz_' R_mont]);
out_fa_mont = compare_scorings(cfg);

%% 3b) OSTROVY: tentýž hodnotitel, původní reference vs M1M2
% Sada, kterou hodnotitel v jedné montáži nedokončil: porovnává se jen čas
% skórovaný v obou montážích, pokrytí je ve výpisu i v _per_record.csv.
% Pozor: u done_rule 'visited' se nedá rozlišit okno jen proběhnuté od
% skórovaného. Pokud část 0 ukáže hodně oken ve sloupci "krátce",
% zvyšte min_visit_s (např. cfg.a.min_visit_s = 3).
clear cfg
cfg.a = struct('set_dir', fullfile(orig, 'OSTROVY'), 'rater', R_mont, 'label', 'puvodni', ...
    'done_rule', rule(R_mont), 'key_file', fullfile(orig, 'OSTROVY', 'klic', 'OS_KEY.mat'));
cfg.b = struct('set_dir', fullfile(m1m2, 'OSTROVY'), 'rater', R_mont, 'label', 'M1M2', ...
    'done_rule', rule(R_mont), 'key_file', fullfile(m1m2, 'OSTROVY', 'klic', 'OS_KEY.mat'));
cfg.out_prefix = fullfile(out_dir, ['OSTROVY_montaz_' R_mont]);
out_os_mont = compare_scorings(cfg);

%% 4) Souhrnná tabulka všech srovnání (tolerance 0,5 s)
res = {'FASTON R1 vs R2', out_fa; 'OSTROVY R1 vs R2', out_os; ...
    'FASTON montaze', out_fa_mont; 'OSTROVY montaze', out_os_mont};

%% 5) Citlivostní analýza: X okna hodnotitelky se šipkami se započítají
% Porovnává se i čas, který ona označila X (artefakt na EOG) a druhý
% hodnotitel skóroval. X okna druhého hodnotitele zůstávají vyloučená.
for s = {'FASTON', 'OSTROVY'}
    clear cfg
    cfg.a = struct('set_dir', fullfile(m1m2, s{1}), 'rater', R_a, 'label', R_a, 'done_rule', rule(R_a));
    cfg.b = struct('set_dir', fullfile(m1m2, s{1}), 'rater', R_b, 'label', R_b, 'done_rule', rule(R_b));
    if strcmp(R_a, R_arrows), cfg.a.x_rule = 'include'; else, cfg.b.x_rule = 'include'; end
    cfg.out_prefix = fullfile(out_dir, [s{1} '_M1M2_raters_vcetneX']);
    res(end + 1, :) = {[s{1} ' R1 vs R2 vcetne X'], compare_scorings(cfg)}; %#ok<SAGROW>
end

%% 6) Zápis souhrnné tabulky
fid = fopen(fullfile(out_dir, 'souhrn_shody.csv'), 'w');
fprintf(fid, 'srovnani,n_zaznamu,min_porovnano,symetricka_shoda,ci_lo,ci_hi,kappa_mini,kappa_lo,kappa_hi,pabak,icc_hustota,icc_fazicka\n');
for i = 1:size(res, 1)
    o = res{i, 2};
    if ~isfield(o, 'events'), continue; end
    e = o.events(strcmp({o.events.metric}, 'symmetric') & abs([o.events.tol] - 0.5) < 1e-9);
    fprintf(fid, '%s,%d,%.1f,%.3f,%.3f,%.3f,%.3f,%.3f,%.3f,%.3f,%.3f,%.3f\n', res{i, 1}, ...
        numel(o.per_record), sum([o.per_record.minutes]), e.pooled, e.ci(1), e.ci(2), ...
        o.mini.kappa, o.mini.kappa_ci(1), o.mini.kappa_ci(2), o.mini.pabak, ...
        o.record_level.icc_density, o.record_level.icc_phasic);
end
fclose(fid);
type(fullfile(out_dir, 'souhrn_shody.csv'));
