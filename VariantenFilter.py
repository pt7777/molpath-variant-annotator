# VariantenFilter.py
import pandas as pd
import re
import numpy as np
from openpyxl import load_workbook

def run_variant_filter(input_path, output_path, output_queue=None):
    """
    Wendet die Variantenfilter-Regeln auf die Eingabe-Excel an und speichert
    das Ergebnis unter output_path. Zusätzlich werden die angegebenen Spalten
    als neue Spalten mit dem Suffix '_r' an den Anfang der Tabelle gestellt
    und eine leere Spalte 'report' eingefügt.
    """
    def log(msg):
        if output_queue:
            output_queue.put(msg + '\n')
        else:
            print(msg)

    log("Lese Excel-Datei...")
    df = pd.read_excel(input_path, sheet_name=0)

    required = ["gene_symbol", "Type", "hgvs_p", "Reference allele", "ACMG_classification"]
    missing = [c for c in required if c not in df.columns]
    if missing:
        raise KeyError(f"Spalten fehlen in der Eingabedatei: {', '.join(missing)}")

    new_col = "filtering"
    df[new_col] = ""

    acmg_lower = df["ACMG_classification"].astype(str).str.strip().str.lower()

    # Regel 1: EGFR Deletion 700-900 in hgvs_p
    log("Regel 1: EGFR Deletion 700-900 (hgvs_p)...")
    def check_egfr_del(row):
        if row["gene_symbol"] == "EGFR" and row["Type"] == "Deletion":
            val = row["hgvs_p"]
            if pd.notna(val) and isinstance(val, str):
                nums = re.findall(r"\d+", val)
                for n in nums:
                    try:
                        if 700 <= int(n) <= 900:
                            return True
                    except ValueError:
                        continue
        return False

    mask1 = df.apply(check_egfr_del, axis=1)
    df.loc[mask1, new_col] = "1_egfr_deletion_700_900"

    # Regel 2: EGFR Hotspots
    log("Regel 2: EGFR Hotspots (p.Leu858Arg, p.Leu861Gln, p.Ser768Ile, p.Thr790Met, p.Gly719*)...")
    def is_egfr_hotspot(hgvs):
        if not isinstance(hgvs, str):
            return False
        hgvs = hgvs.strip()
        if hgvs in ["p.Leu858Arg", "p.Leu861Gln", "p.Ser768Ile", "p.Thr790Met"]:
            return True
        if re.search(r"^p\.Gly719(?!\d)", hgvs):
            return True
        return False

    mask2 = (
        (df["gene_symbol"] == "EGFR") &
        (df[new_col] == "") &
        df["hgvs_p"].apply(lambda x: pd.notna(x) and is_egfr_hotspot(x))
    )
    df.loc[mask2, new_col] = "1_EGFR_hotspots"

    # Regel 3: ERBB2 Hotspot (700-800 in hgvs_p)
    log("Regel 3: ERBB2 Hotspot (700-800 in hgvs_p)...")
    def has_number_700_800(hgvs):
        if pd.isna(hgvs) or not isinstance(hgvs, str):
            return False
        nums = re.findall(r"\d+", hgvs)
        for n in nums:
            try:
                if 700 <= int(n) <= 800:
                    return True
            except ValueError:
                continue
        return False

    mask3 = (
        (df["gene_symbol"] == "ERBB2") &
        (df[new_col] == "") &
        df["hgvs_p"].apply(has_number_700_800)
    )
    df.loc[mask3, new_col] = "1_ERBB2_hotspot"

    # Regel 4: RAS Hotspots
    log("Regel 4: RAS Hotspots (HRAS/KRAS/NRAS, p.Gly13*/p.Gln61*/p.Ala146*, keine Zahl danach)...")
    ras_genes = {"HRAS", "KRAS", "NRAS"}
    def is_ras_hotspot(hgvs):
        if not isinstance(hgvs, str):
            return False
        hgvs = hgvs.strip()
        return bool(re.search(r"^p\.(Gly13|Gln61|Ala146)(?!\d)", hgvs))

    mask4 = (
        (df["gene_symbol"].isin(ras_genes)) &
        (df[new_col] == "") &
        df["hgvs_p"].apply(lambda x: pd.notna(x) and is_ras_hotspot(x))
    )
    df.loc[mask4, new_col] = "1_RAS_hotspot"

    # Regel 5: ACMG pathogenic / likely_pathogenic
    log("Regel 5: ACMG pathogenic/likely_pathogenic...")
    mask5 = (
        acmg_lower.isin(["pathogenic", "likely_pathogenic"]) &
        (df[new_col] == "")
    )
    df.loc[mask5, new_col] = "1_pathogenic_likely_pathogenic"

    # Regel 6: ACMG VUS
    log("Regel 6: ACMG uncertain_significance (VUS)...")
    mask6 = (
        acmg_lower.isin(["uncertain_significance"]) &
        (df[new_col] == "")
    )
    df.loc[mask6, new_col] = "1_VUS"

    # Regel 7: MUC16 Artefakt
    log("Regel 7: MUC16-Artefakt...")
    mask7 = (df["gene_symbol"] == "MUC16") & (df[new_col] == "")
    df.loc[mask7, new_col] = "0_Wahrscheinlich_MUC_Artefakt"

    # Regel 8: Reference allele = Yes
    log("Regel 8: Referenzallel...")
    mask8 = (df["Reference allele"] == "Yes") & (df[new_col] == "")
    df.loc[mask8, new_col] = "0_reference"

    # Regel 9: ACMG benign / likely_benign
    log("Regel 9: ACMG benign/likely_benign...")
    mask9 = (
        acmg_lower.isin(["benign", "likely_benign"]) &
        (df[new_col] == "")
    )
    df.loc[mask9, new_col] = "0_benign_likely_benign"

    # --- Tabellenstruktur umbauen ---
    log("Strukturiere Tabelle um...")
    # Gewünschte neue Spalten in exakter Reihenfolge
    target_columns = [
        "Chromosome", "Region", "Type", "MANE_transcript", "exon",
        "gene_symbol", "hgvs_c", "hgvs_p", "Count", "Coverage",
        "Frequency", "Forward/reverse balance", "Homopolymer",
        "Homopolymer length", "QUAL", "Count (singleton UMI)",
        "Count (big UMI)", "Proportion (singleton UMIs)", "effect",
        "ACMG_classification", "ACMG_criteria", "ACMG_score",
        "frequency_reference_population", "gnomad_genomes_af"
    ]

    original_cols = df.columns.tolist()  # vor dem Hinzufügen neuer Spalten

    # Für jede Zielspalte eine _r-Kopie anlegen (falls Original existiert, sonst leer)
    for col in target_columns:
        r_col = col + "_r"
        if col in df.columns:
            df[r_col] = df[col]
        else:
            df[r_col] = np.nan

    # Leere report-Spalte
    df["report"] = ""

    # Neue Spaltenreihenfolge: zuerst die _r-Spalten, dann report, dann die Original-Spalten
    new_order = [col + "_r" for col in target_columns] + ["report"] + original_cols
    df = df[new_order]

    # --- Speichern ---
    log(f"Speichere Ergebnis nach: {output_path}")
    df.to_excel(output_path, index=False)

    log("Aktiviere AutoFilter...")
    wb = load_workbook(output_path)
    ws = wb.active
    ws.auto_filter.ref = ws.dimensions
    wb.save(output_path)

    log("Filterung erfolgreich abgeschlossen. AutoFilter ist aktiv.")