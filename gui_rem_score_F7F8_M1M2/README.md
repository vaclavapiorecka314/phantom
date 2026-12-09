# gui_rem_score_F7F8_M1M2

Úplné skórování rychlých očních pohybů v REM, verze s EEG vůči mastoidům.
Vychází ze složky `gui_rem_score_F7F8`, ta zůstává beze změny.

## Změny proti gui_rem_score_F7F8

- **Kanály pro hodnotitele:** `EOG1-EOG2, EOG1, EOG2, Fp1-M2, Fp2-M1, F7-M2, F8-M1`.
- **AFz** se už nezobrazuje.
- **EEG** je rereferencované křížově na mastoidy: liché elektrody k M2, sudé k M1. Rereference proběhne před filtrací (0.3 až 15 Hz).
- **EOG** zůstává v referenci záznamu.
- **Rozestup kanálů** 200 µV (dříve 150), v GUI se dál mění šipkami.
- **Popis reference** se ukládá do souboru pro hodnotitele (`reference`) i do klíče. Soubor pro hodnotitele nově obsahuje i `n_samples` a `display_band`.
- **Ochrana proti přepsání:** export skončí chybou, pokud výstupní složka už obsahuje soubory hodnotitelů nebo jejich výsledky (jinak by GUI navázalo na staré skórování nad novými daty). Vypíná se `cfg.overwrite = true`.
- **Nová funkce `import_rem_markers`** převede výsledky hodnotitelů na značky v celém původním záznamu.
- **Demo** (`make_demo_fullrem`) obsahuje kanály M1 a M2.

Beze změny: `rem_fullscore_gui.m`, `evaluate_full_rem.m`, `load_record_phantom.m`, `rem_match.m`.

## Postup

1. **Export** (`export_config_example.m`, části 1a a 1b): vytvoří `data2score_M1M2\FASTON` a `data2score_M1M2\OSTROVY`. Seed je stejný jako u původní sady, ID záznamů jsou tedy stejná.
2. **Skórování:** hodnotitelé dostanou soubory `<tag>_NN.mat` a `poradi_skorovani.csv`, spouštějí `rem_fullscore_gui`. Složku `klic` neposílat.
3. **Vyhodnocení** proti detektoru: `evaluate_full_rem` (část 3).
4. **Import značek do celých záznamů:** `import_rem_markers` (část 4).
5. **Explorativně** lze stejnou funkcí převést i starší skórování v původní referenci (část 5).

## Import značek

GUI ukládá časy v sekundách od začátku celého záznamu, takže vzorek původního záznamu je `round(t * fs) + 1` (stejná konvence jako `load_record_phantom`).

Výstupy v `out_dir`:

- `rem_markers_all.csv`: všechny pohyby (záznam, ID, hodnotitel, čas v s i ve vzorcích, okno a jeho stav).
- `rem_windows_all.csv`: stav všech oken (hotovo, nehodnotitelné).
- `<zaznam>_rem_markers.mat`: struktury `events`, `windows`, FieldTrip události `ft` a popis `reference`.
- `<zaznam>.mat` (jen s `write_data = true`): kopie záznamu, kde `data.event` obsahuje i nové značky.

Typy značek: `EM+_<R>` a `EM-_<R>` (začátek a konec pohybu, `value` = hodnotitel, u začátku `duration` ve vzorcích), `WIN_<R>` (hodnocené okno, `value` = `done`, `unscorable` nebo `open`). Formát lze změnit v `cfg.label_on`, `cfg.label_off`. Pohyby z nedokončených nebo nehodnotitelných oken jsou v CSV označené; do značek se dají vynechat přes `cfg.only_done = true`.

Původní záznamy se nikdy nepřepisují.

## Požadavky

MATLAB R2020a nebo novější, Signal Processing Toolbox (`butter`, `filtfilt`).
