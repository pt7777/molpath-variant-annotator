# Merge_GeneBe_CLC.py (mit Chromosom-Bereinigung)
import pandas as pd
import numpy as np
import re
import warnings
from pipeline_exceptions import PipelineAborted

warnings.filterwarnings('ignore', category=UserWarning, module='openpyxl')


def merge_genebe_clc(genebe_path, clc_path, output_path,
                     output_queue=None, stop_event=None):
    """
    Führt den Merge der GeneBe-Annotationsdatei mit der CLC-Exceltabelle durch.
    Bereinigt Chromosomenangaben (entfernt ".0"), damit "7.0" == "7".
    """

    def log(msg):
        if output_queue:
            output_queue.put(msg + '\n')
        else:
            print(msg)

    if stop_event and stop_event.is_set():
        raise PipelineAborted("Pipeline vom Benutzer abgebrochen.")

    log("Lese Dateien ein...")
    df_genebe = pd.read_excel(genebe_path)
    df_clc = pd.read_excel(clc_path)

    # Entferne nicht benötigte Spalten aus GeneBe
    for spalte in ['ACMG_by_Gene_Details', 'Consequences_Details']:
        if spalte in df_genebe.columns:
            df_genebe = df_genebe.drop(columns=[spalte])

    # ── Hilfsfunktion: VCF → CLC-Format normalisieren ──
    def normalize_vcf(row):
        pos = float(row['POS'])
        ref = str(row['REF']).strip()
        alt = str(row['ALT']).strip()
        if len(ref) > len(alt) and ref.startswith(alt):
            return pos + len(alt), ref[len(alt):], '-'
        elif len(ref) < len(alt) and alt.startswith(ref):
            return pos, '-', alt[len(ref):]
        else:
            return pos, ref, alt

    # ── GeneBe vorbereiten ──
    col_chrom = 'CHROM' if 'CHROM' in df_genebe.columns else df_genebe.columns[0]
    # ★ Chromosom-Wert bereinigen: ".0" am Ende entfernen
    df_genebe['Join_Chr'] = (df_genebe[col_chrom]
                             .astype(str).str.strip()
                             .str.replace(r'\.0$', '', regex=True))

    normalized = df_genebe.apply(normalize_vcf, axis=1)
    df_genebe['Join_Pos'] = [x[0] for x in normalized]
    df_genebe['Join_Ref'] = [x[1] for x in normalized]
    df_genebe['Join_Alt'] = [x[2] for x in normalized]

    df_genebe = df_genebe.drop_duplicates(subset=['Join_Chr', 'Join_Pos', 'Join_Ref', 'Join_Alt'])
    df_genebe['_genebe_present'] = True

    # ── CLC vorbereiten ──
    # ★ Chromosom-Wert bereinigen: ".0" entfernen
    df_clc['Join_Chr'] = (df_clc['Chromosome']
                          .astype(str).str.strip()
                          .str.replace(r'\.0$', '', regex=True))

    def extract_start_pos(region_str):
        match = re.search(r'^(\d+)', str(region_str))
        return float(match.group(1)) if match else np.nan

    extracted_pos = df_clc['Region'].apply(extract_start_pos)
    is_variant_row = df_clc['Reference allele'].astype(str).str.strip().str.lower() == 'no'
    df_clc['Join_Pos'] = np.where(is_variant_row, extracted_pos, np.nan)

    df_clc['Join_Ref'] = df_clc['Reference'].astype(str).str.strip()
    df_clc['Join_Alt'] = df_clc['Allele'].astype(str).str.strip()

    if stop_event and stop_event.is_set():
        raise PipelineAborted("Pipeline vom Benutzer abgebrochen.")

    # ── Merge ──
    log("Führe Merge aus...")
    df_merged = pd.merge(
        df_clc,
        df_genebe,
        how='left',
        on=['Join_Chr', 'Join_Pos', 'Join_Ref', 'Join_Alt'],
        suffixes=('', '_VCF')
    )

    # ── Match‑Statistik ──
    match_mask = df_merged['_genebe_present'] == True
    matched = match_mask.sum()
    unmatched = (~match_mask).sum()
    total = len(df_merged)
    pct = (matched / total * 100) if total else 0

    log(f"Merge abgeschlossen: {matched} von {total} CLC‑Zeilen ({pct:.1f}%) "
        f"konnten einem GeneBe‑Eintrag zugeordnet werden.")

    if unmatched > 0:
        log(f"{unmatched} Zeilen blieben ohne Match. Erste 10 nicht gematchte Schlüssel:")
        unmatched_df = df_merged.loc[~match_mask, ['Join_Chr', 'Join_Pos', 'Join_Ref', 'Join_Alt']]
        for idx, row in unmatched_df.head(10).iterrows():
            log(f"  Zeile {idx}: Chr={row['Join_Chr']}, Pos={row['Join_Pos']}, "
                f"Ref={row['Join_Ref']}, Alt={row['Join_Alt']}")
        if unmatched > 10:
            log(f"  ... und {unmatched - 10} weitere.")

    # Hilfsspalten aufräumen, informative Spalte _Matched erhalten
    df_merged['_Matched'] = df_merged['_genebe_present'].fillna(False)
    df_merged = df_merged.drop(columns=['Join_Chr', 'Join_Pos', 'Join_Ref', 'Join_Alt',
                                        '_genebe_present'])

    # Speichern
    df_merged.to_excel(output_path, index=False)
    log(f"Erfolgreich! Die zusammengeführte Datei wurde als '{output_path}' gespeichert.")


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description='GeneBe-Ergebnisse mit CLC-XLSX mergen.')
    parser.add_argument('--genebe', required=True)
    parser.add_argument('--clc', required=True)
    parser.add_argument('--output', required=True)
    args = parser.parse_args()
    merge_genebe_clc(args.genebe, args.clc, args.output)