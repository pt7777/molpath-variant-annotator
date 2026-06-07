# Merge_GeneBe_CLC.py
import pandas as pd
import numpy as np
import re
import warnings
from pipeline_exceptions import PipelineAborted

# Unterdrückt die Warnung bezüglich fehlender Standard-Styles
warnings.filterwarnings('ignore', category=UserWarning, module='openpyxl')


def merge_genebe_clc(genebe_path, clc_path, output_path,
                     output_queue=None, stop_event=None):
    """
    Führt den Merge der GeneBe-Annotationsdatei mit der CLC-Exceltabelle durch.

    genebe_path:  Pfad zur GeneBe-Annotations-XLSX
    clc_path:     Pfad zur CLC-XLSX
    output_path:  Pfad für die gemergte Ausgabedatei
    output_queue: queue.Queue oder None, für GUI-Ausgaben
    stop_event:   threading.Event oder None, für Benutzerabbruch
    """

    def log(msg):
        if output_queue:
            output_queue.put(msg + '\n')
        else:
            print(msg)

    # Abbruch vor dem Einlesen prüfen
    if stop_event and stop_event.is_set():
        raise PipelineAborted("Pipeline vom Benutzer abgebrochen.")

    log("Lese Dateien ein...")
    df_genebe = pd.read_excel(genebe_path)
    df_clc = pd.read_excel(clc_path)

    # Spalten entfernen, falls vorhanden
    spalten_zum_entfernen = ['ACMG_by_Gene_Details', 'Consequences_Details']
    for spalte in spalten_zum_entfernen:
        if spalte in df_genebe.columns:
            df_genebe = df_genebe.drop(columns=[spalte])

    # ── Hilfsfunktion: VCF-Format in CLC-Format normalisieren ──
    def normalize_vcf(row):
        pos = float(row['POS'])
        ref = str(row['REF']).strip()
        alt = str(row['ALT']).strip()

        # Fall 1: VCF-Deletion (REF='TGGC', ALT='T')
        if len(ref) > len(alt) and ref.startswith(alt):
            return pos + len(alt), ref[len(alt):], '-'
        # Fall 2: VCF-Insertion (REF='A', ALT='ATG')
        elif len(ref) < len(alt) and alt.startswith(ref):
            return pos, '-', alt[len(ref):]
        # Fall 3: SNVs, MNVs etc.
        else:
            return pos, ref, alt

    # ── GeneBe-Datei vorbereiten ──
    col_chrom = 'CHROM' if 'CHROM' in df_genebe.columns else df_genebe.columns[0]
    df_genebe['Join_Chr'] = df_genebe[col_chrom].astype(str).str.strip()

    normalized = df_genebe.apply(normalize_vcf, axis=1)
    df_genebe['Join_Pos'] = [x[0] for x in normalized]
    df_genebe['Join_Ref'] = [x[1] for x in normalized]
    df_genebe['Join_Alt'] = [x[2] for x in normalized]

    df_genebe = df_genebe.drop_duplicates(subset=['Join_Chr', 'Join_Pos', 'Join_Ref', 'Join_Alt'])

    # ── CLC-Datei vorbereiten ──
    df_clc['Join_Chr'] = df_clc['Chromosome'].astype(str).str.strip()

    def extract_start_pos(region_str):
        match = re.search(r'^(\d+)', str(region_str))
        return float(match.group(1)) if match else np.nan

    extracted_pos = df_clc['Region'].apply(extract_start_pos)
    is_variant_row = df_clc['Reference allele'].astype(str).str.strip().str.lower() == 'no'
    df_clc['Join_Pos'] = np.where(is_variant_row, extracted_pos, np.nan)

    df_clc['Join_Ref'] = df_clc['Reference'].astype(str).str.strip()
    df_clc['Join_Alt'] = df_clc['Allele'].astype(str).str.strip()

    # Abbruch vor dem Merge prüfen
    if stop_event and stop_event.is_set():
        raise PipelineAborted("Pipeline vom Benutzer abgebrochen.")

    # ── Merge durchführen ──
    log("Führe Merge aus...")
    df_merged = pd.merge(
        df_clc,
        df_genebe,
        how='left',
        on=['Join_Chr', 'Join_Pos', 'Join_Ref', 'Join_Alt'],
        suffixes=('', '_VCF')
    )

    # Hilfsspalten entfernen
    df_merged = df_merged.drop(columns=['Join_Chr', 'Join_Pos', 'Join_Ref', 'Join_Alt'])

    # Ergebnis speichern
    df_merged.to_excel(output_path, index=False)
    log(f"Erfolgreich! Die zusammengeführte Datei wurde als '{output_path}' gespeichert.")


# Optional: eigenständige Ausführung von der Kommandozeile
if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description='GeneBe-Ergebnisse mit CLC-XLSX mergen.')
    parser.add_argument('--genebe', required=True)
    parser.add_argument('--clc', required=True)
    parser.add_argument('--output', required=True)
    args = parser.parse_args()
    merge_genebe_clc(args.genebe, args.clc, args.output)