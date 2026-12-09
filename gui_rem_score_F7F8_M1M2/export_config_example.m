% EXPORT_CONFIG_EXAMPLE Celý postup úplného skórování REM, verze M1M2.
% Upravte cesty a seznamy záznamů, spouštějte po částech.
%
% Verze M1M2: EEG křížově vůči mastoidům (Fp1-M2, Fp2-M1, F7-M2, F8-M1),
% EOG bez rereference, bez AFz, rozestup kanálů 200 uV.
% Výstup jde do NOVÉ složky data2score_M1M2, starší sada v data2score
% zůstává beze změny (pro explorativní analýzu).

base = '\\srv-fs.ad.nudz.cz\bv_data\PRIOR\Projects\PHANTOM';

%% 1a) Export FASTON: záznamy, které prošly kritérii kvality
clear cfg
cfg.records = { ...
    'SR1-6778-pp1_analyza.mat', 'SR2-6779-pp1_analyza.mat', 'SR2-6829-pp1_analyza.mat', 'SR3-6157-pp1_analyza.mat', 'SR3-6392-pp1_analyza.mat', ...
    'SR4-6164-pp1_analyza.mat', 'SR4-6212-pp1_analyza.mat', 'SR4-6381-pp1_analyza.mat', 'SR4-6489-pp1_analyza.mat', 'SR4-6828-pp1_analyza.mat', ...
    'SR5-5997-pp1_analyza.mat', 'SR5-6017-pp1_analyza.mat', 'SR5-6178-pp1_analyza.mat', 'SR5-6218-pp1_analyza.mat', 'SR5-6327-pp1_analyza.mat', ...
    'SR5-6524-pp1_analyza.mat', 'SR5-6614-pp1_analyza.mat', 'SR5-6696-pp1_analyza.mat', 'SR5-6713-pp1_analyza.mat', 'SR6-6165-pp1_analyza.mat', ...
    'SR6-6326-pp1_analyza.mat', 'SR6-6491-pp1_analyza.mat', 'SR6-6525-pp1_analyza.mat', 'SR6-6826-pp1_analyza.mat', 'SR6-7351-pp1_analyza.mat' ...
    };
cfg.input_dir = fullfile(base, 'data', 'FASTON');
cfg.out_dir = fullfile(base, 'gui_rem_score', 'data2score_M1M2', 'FASTON');
cfg.tag = 'FA';
cfg.seed = 2026101301; % stejný seed jako původní sada, ID zůstávají stejná
cfg.display_channels = {'EOG1-EOG2', 'EOG1', 'EOG2', 'Fp1-M2', 'Fp2-M1', 'F7-M2', 'F8-M1'};
cfg.spacing_uV = 200;
export_full_rem(cfg);

%% 1b) Export OSTROVY: jen sham noci
clear cfg
cfg.records = { ...
    'SR2-0510.mat', 'SR2-0533.mat', 'SR2-0540.mat', 'SR2-0544.mat', 'SR2-0552.mat', ...
    'SR2-0564.mat', 'SR2-0579.mat', 'SR2-0581.mat', 'SR2-0583.mat', 'SR3-0539.mat', ...
    'SR3-0541.mat', 'SR3-0553.mat', 'SR3-0569.mat', 'SR3-0584.mat', 'SR3-0602.mat', ...
    'SR3-0614.mat', 'SR4-0557.mat', 'SR4-0561.mat', 'SR5-0550.mat', 'SR5-0558.mat', ...
    'SR5-0562.mat', 'SR5-0567.mat', 'SR5-0594.mat' ...
    };
cfg.input_dir = fullfile(base, 'data', 'OSTROVY');
cfg.out_dir = fullfile(base, 'gui_rem_score', 'data2score_M1M2', 'OSTROVY');
cfg.tag = 'OS';
cfg.seed = 2026101302;
cfg.require_sham = true; % export skončí chybou, pokud záznam není sham
cfg.display_channels = {'EOG1-EOG2', 'EOG1', 'EOG2', 'Fp1-M2', 'Fp2-M1', 'F7-M2', 'F8-M1'};
cfg.spacing_uV = 200;
export_full_rem(cfg);

%% 2) Skórování (u hodnotitele)
% rem_fullscore_gui                     % zeptá se na soubor a ID hodnotitele
% rem_fullscore_gui('...\FA_01.mat', 'R1')

%% 3) Vyhodnocení po skórování (detektor musí být spuštěný s finální verzí)
% clear cfg
% in = fullfile(base, 'data', 'FASTON');
% sc = '...\FASTON_scoring';                         % výstup score_phasic_rem
% cfg.set_dir = fullfile(base, 'gui_rem_score', 'data2score_M1M2', 'FASTON');
% cfg.key_file = fullfile(cfg.set_dir, 'klic', 'FA_KEY.mat');
% cfg.raters = {'R1', 'R2'};
% cfg.loader = @(f) load_record_phantom(f, in, sc, struct('channels', {{'EOG1'}}));
% cfg.out_prefix = fullfile(cfg.set_dir, 'eval');
% out = evaluate_full_rem(cfg);

%% 4) Import značek do celých záznamů pro další analýzy
% clear cfg
% cfg.set_dir = fullfile(base, 'gui_rem_score', 'data2score_M1M2', 'FASTON');
% cfg.key_file = fullfile(cfg.set_dir, 'klic', 'FA_KEY.mat');
% cfg.raters = {'R1', 'R2'};
% cfg.out_dir = fullfile(base, 'data', 'FASTON_rem_markers_M1M2');
% cfg.write_data = true;            % kopie záznamů se značkami v data.event
% cfg.input_dir = fullfile(base, 'data', 'FASTON');
% import_rem_markers(cfg);

%% 5) Explorativně: starší skórování v původní referenci
% Stejný postup jako v kroku 4, jen set_dir a key_file ukazují do původní
% složky data2score. Výstup do jiné out_dir, aby se sady nesmíchaly.
% clear cfg
% cfg.set_dir = fullfile(base, 'gui_rem_score', 'data2score', 'FASTON');
% cfg.key_file = fullfile(cfg.set_dir, 'klic', 'FA_KEY.mat');
% cfg.raters = {'R1', 'R2'};
% cfg.out_dir = fullfile(base, 'data', 'FASTON_rem_markers_puvodni_ref');
% import_rem_markers(cfg);
