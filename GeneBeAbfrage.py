# GeneBeAbfrage.py
import json
import sys
import pandas as pd
import genebe as gnb
import requests
from requests.auth import HTTPBasicAuth
import argparse
import gzip
import re
from pipeline_exceptions import PipelineAborted


# ═══════════════════════════════════════════════════════════════
# Hauptfunktion
# ═══════════════════════════════════════════════════════════════

def run_genebe_abfrage(vcf_path, output_path, username, api_key,
                       output_queue=None, stop_event=None):
    """
    Führt die GeneBe-Annotation durch.

    output_queue: queue.Queue oder None, für GUI-Ausgaben.
    stop_event:   threading.Event oder None, für Benutzerabbruch.
    """

    def log(msg):
        if output_queue:
            output_queue.put(msg + '\n')
        else:
            print(msg)

    # ── Hilfsklasse zur Umleitung von stdout/stderr ──
    class _QueueWriter:
        """Leitet alle Ausgaben auf die log-Funktion um."""
        def __init__(self, log_func):
            self.log = log_func
            self.buffer = ""

        def write(self, text):
            if text is None:
                return
            self.buffer += text
            # Zeilenweise verarbeiten
            while '\n' in self.buffer:
                line, self.buffer = self.buffer.split('\n', 1)
                line = line.rstrip('\r')
                if line:
                    self.log(line)
            # Fortschrittsbalken (tqdm) nutzen oft \r ohne \n
            if '\r' in self.buffer and '\n' not in self.buffer:
                lines = self.buffer.split('\r')
                if len(lines) > 1:
                    self.log(lines[-2].rstrip('\r'))
                    self.buffer = lines[-1]

        def flush(self):
            if self.buffer:
                self.log(self.buffer.rstrip('\r'))
                self.buffer = ""

        def isatty(self):
            return False  # verhindert Steuerzeichen von tqdm

    # ── Streams umleiten (nur im GUI-Modus) ──
    original_stdout = sys.stdout
    original_stderr = sys.stderr
    if output_queue is not None:
        qw = _QueueWriter(log)
        sys.stdout = qw
        sys.stderr = qw

    try:
        # ======== BISHERIGER CODE (unverändert) ========

        # ── Hilfsfunktionen ──

        def extract_mane_info(consequences):
            mane_refseq = None
            mane_ensembl = None
            for csq in consequences:
                if csq.get('mane_select'):
                    tx = csq.get('transcript', '')
                    if tx.startswith('NM_') and mane_refseq is None:
                        mane_refseq = csq
                    elif tx.startswith('ENST') and mane_ensembl is None:
                        mane_ensembl = csq
            return mane_refseq if mane_refseq else mane_ensembl

        def find_consequence_for_transcript(consequences, transcript_id):
            return next((csq for csq in consequences if csq.get('transcript') == transcript_id), None)

        def criteria_to_string(criteria):
            if isinstance(criteria, list):
                return ', '.join(criteria)
            return str(criteria) if criteria else ''

        def fetch_acmg_for_transcript_requests(chr_, pos_, ref_, alt_, transcript, gene_symbol, genome_build):
            url    = "https://api.genebe.net/cloud/api-public/v1/variant"
            params = {
                "genome":      genome_build,
                "chr":         chr_,
                "pos":         pos_,
                "ref":         ref_,
                "alt":         alt_,
                "transcript":  transcript,
                "gene_symbol": gene_symbol,
                "useRefseq":   True,
            }
            try:
                resp = requests.get(url, auth=HTTPBasicAuth(username, api_key),
                                    params=params, timeout=30)
                resp.raise_for_status()
                raw = resp.json()
                variants_list = raw.get("variants", [])
                if variants_list:
                    tx_var = variants_list[0]
                    return (
                        tx_var.get("acmg_classification", ""),
                        criteria_to_string(tx_var.get("acmg_criteria", "")),
                        tx_var.get("acmg_score", ""),
                        raw,
                    )
            except Exception as e:
                log(f"    Zusatzabfrage für {transcript} fehlgeschlagen: {e}")
            return '', '', '', None

        def process_variant_data(variant_data, row):
            consequences = variant_data.get('consequences', [])
            acmg_by_gene = variant_data.get('acmg_by_gene', [])

            frequency_ref  = variant_data.get('frequency_reference_population', '')
            gnomad_genomes = variant_data.get('gnomad_genomes_af', '')
            gnomad_exomes  = variant_data.get('gnomad_exomes_af', '')
            dbsnp          = variant_data.get('dbsnp', '')

            best_mane = extract_mane_info(consequences)
            if best_mane:
                gene_symbol     = best_mane.get('gene_symbol', '')
                mane_transcript = best_mane.get('transcript', '')
                effect          = ','.join(best_mane.get('consequences', []))
                hgvs_c          = best_mane.get('hgvs_c', '')
                hgvs_p          = best_mane.get('hgvs_p', '')
                exon            = best_mane.get('exon_rank', '')
                status          = 'MANE'
            else:
                mane_transcript = 'no_MANE_(fallback_ACMG_most disruptive_effect)'
                gene_symbol     = ''
                effect          = ''
                hgvs_c          = ''
                hgvs_p          = ''
                exon            = ''
                status          = 'Fallback'

            acmg_entry = acmg_by_gene[0] if acmg_by_gene else None
            if acmg_entry:
                acmg_transcript_most = acmg_entry.get('transcript', '')
                verdict              = acmg_entry.get('verdict', '')
                criteria_clean       = criteria_to_string(acmg_entry.get('criteria', ''))
                score                = acmg_entry.get('score', '')
            else:
                acmg_transcript_most = ''
                verdict              = ''
                criteria_clean       = ''
                score                = ''

            if not best_mane and acmg_entry and acmg_transcript_most:
                fallback_csq = find_consequence_for_transcript(consequences, acmg_transcript_most)
                if fallback_csq:
                    gene_symbol = fallback_csq.get('gene_symbol', '')
                    effect      = ','.join(fallback_csq.get('consequences', []))
                    hgvs_c      = fallback_csq.get('hgvs_c', '')
                    hgvs_p      = fallback_csq.get('hgvs_p', '')
                    exon        = fallback_csq.get('exon_rank', '')
                else:
                    gene_symbol = acmg_entry.get('gene_symbol', '')

            extra_raw = None
            if best_mane:
                if mane_transcript == acmg_transcript_most:
                    acmg_classification = verdict
                    acmg_criteria       = criteria_clean
                    acmg_score          = score
                else:
                    log(f"  ACMG-Transkript ({acmg_transcript_most}) weicht von MANE-Select "
                        f"({mane_transcript}) ab – führe REST-Zusatzabfrage durch...")
                    acmg_classification, acmg_criteria, acmg_score, extra_raw = \
                        fetch_acmg_for_transcript_requests(
                            row['chr'], row['pos'], row['REF'], row['alt_clean'],
                            mane_transcript, gene_symbol, detected_genome
                        )
                    if extra_raw is not None:
                        status = 'MANE_Zusatzabfrage'
            else:
                acmg_classification = verdict
                acmg_criteria       = criteria_clean
                acmg_score          = score

            comp_score      = variant_data.get('computational_score_selected', '')
            comp_prediction = variant_data.get('computational_prediction_selected', '')
            comp_source     = variant_data.get('computational_source_selected', '')
            clinvar_class   = variant_data.get('clinvar_classification', '')
            clinvar_review  = variant_data.get('clinvar_review_status', '')

            if extra_raw is not None:
                extra_variant = (extra_raw.get('variants') or [{}])[0]
                full_json = json.dumps(extra_variant, ensure_ascii=False)
            else:
                full_json = json.dumps(variant_data, ensure_ascii=False)

            return {
                'Variant_ID':                        row['Variant_ID'],
                'exon':                              exon,
                'gene_symbol':                       gene_symbol,
                'MANE_transcript':                   mane_transcript,
                'effect':                            effect,
                'hgvs_c':                            hgvs_c,
                'hgvs_p':                            hgvs_p,
                'transcript_most_disruptive_effect': acmg_transcript_most,
                'ACMG_classification':               acmg_classification,
                'ACMG_criteria':                     acmg_criteria,
                'ACMG_score':                        acmg_score,
                'frequency_reference_population':    frequency_ref,
                'gnomad_genomes_af':                 gnomad_genomes,
                'gnomad_exomes_af':                  gnomad_exomes,
                'dbsnp':                             dbsnp,
                'computational_score_selected':      comp_score,
                'computational_prediction_selected': comp_prediction,
                'computational_source_selected':     comp_source,
                'clinvar_classification':            clinvar_class,
                'clinvar_review_status':             clinvar_review,
                'full_json':                         full_json,
                'Status_Kategorie':                  status,
            }

        def empty_result(variant_id: int) -> dict:
            return {
                'Variant_ID':                        variant_id,
                'exon':                              '',
                'gene_symbol':                       '',
                'MANE_transcript':                   '',
                'effect':                            '',
                'hgvs_c':                            '',
                'hgvs_p':                            '',
                'transcript_most_disruptive_effect': '',
                'ACMG_classification':               '',
                'ACMG_criteria':                     '',
                'ACMG_score':                        '',
                'frequency_reference_population':    '',
                'gnomad_genomes_af':                 '',
                'gnomad_exomes_af':                  '',
                'dbsnp':                             '',
                'computational_score_selected':      '',
                'computational_prediction_selected': '',
                'computational_source_selected':     '',
                'clinvar_classification':            '',
                'clinvar_review_status':             '',
                'full_json':                         '',
                'Status_Kategorie':                  'Keine',
            }

        # ── Konstanten für Genom-Erkennung ──
        HG19_CHR1_LEN = 249250621
        HG38_CHR1_LEN = 248956422

        # ── 1. VCF-Header einlesen & Referenzgenom bestimmen ──
        log("Lese VCF-Header ein und bestimme Referenzgenom...")

        open_func = gzip.open if vcf_path.endswith('.gz') else open

        vcf_header       = None
        detected_genome  = None
        detection_method = "Unbekannt"

        with open_func(vcf_path, 'rt', encoding='utf-8', errors='ignore') as f:
            for line in f:
                if line.startswith('#CHROM'):
                    vcf_header = line.lstrip('#').strip().split('\t')
                    break
                if not line.startswith('##'):
                    continue

                line_lower = line.lower()
                if detected_genome is None and ("##assembly" in line_lower or "##reference" in line_lower):
                    if "hg38" in line_lower or "grch38" in line_lower:
                        detected_genome  = "hg38"
                        detection_method = "Namenssuche (hg38/GRCh38)"
                    elif "hg19" in line_lower or "grch37" in line_lower or "b37" in line_lower:
                        detected_genome  = "hg19"
                        detection_method = "Namenssuche (hg19/GRCh37)"

                if "##contig" in line_lower:
                    id_match     = re.search(r"id=(chr)?1\b", line_lower)
                    length_match = re.search(r"length=(\d+)", line_lower)
                    if id_match and length_match:
                        length = int(length_match.group(1))
                        if length == HG38_CHR1_LEN:
                            detected_genome  = "hg38"
                            detection_method = "Contig-Länge Chromosom 1 (248.956.422 bp)"
                        elif length == HG19_CHR1_LEN:
                            detected_genome  = "hg19"
                            detection_method = "Contig-Länge Chromosom 1 (249.250.621 bp)"

        if vcf_header is None:
            raise ValueError("Keine gültige #CHROM-Kopfzeile gefunden.")
        if detected_genome not in ("hg19", "hg38"):
            raise ValueError("Abbruch: Referenzgenom konnte nicht eindeutig als hg19 oder hg38 identifiziert werden.")

        log(f"-> Erkanntes Referenzgenom: {detected_genome} (Erkannt durch: {detection_method})")

        vcf = pd.read_csv(vcf_path, sep='\t', comment='#', names=vcf_header, header=None)
        vcf.rename(columns=dict(zip(vcf_header[:8],
                                    ['CHROM', 'POS', 'ID', 'REF', 'ALT', 'QUAL', 'FILTER', 'INFO'])),
                   inplace=True)

        log(f"VCF enthält {len(vcf)} Varianten (Loci).")

        # ── 2. VCF explodieren ──
        vcf['ALT_original'] = vcf['ALT']
        vcf = vcf.assign(ALT_list=vcf['ALT'].astype(str).str.split(',')).explode('ALT_list', ignore_index=True)
        vcf['ALT'] = vcf['ALT_list']
        vcf.drop(columns=['ALT_list'], inplace=True)

        # ── 3. QUAL-Anpassung ──
        vcf['n_alleles'] = vcf.groupby(['CHROM', 'POS', 'REF', 'ALT_original'])['ALT_original'].transform('count')
        vcf.loc[vcf['n_alleles'] > 1, 'QUAL'] = 'siehe_andere_QUAL_Spalte'
        vcf.drop(columns=['n_alleles'], inplace=True)

        # ── 4. Präfix-Trimmen ──
        ref_s = vcf['REF'].astype(str)
        alt_s = vcf['ALT'].astype(str)

        trim_mask = (ref_s.str.len() > 1) & (alt_s.str.len() > 1) & (ref_s.str[0] == alt_s.str[0])

        vcf.loc[trim_mask, 'REF'] = ref_s[trim_mask].str[1:]
        vcf.loc[trim_mask, 'ALT'] = alt_s[trim_mask].str[1:]
        vcf.loc[trim_mask, 'POS'] = vcf.loc[trim_mask, 'POS'] + 1
        vcf['prefix_trimmed'] = trim_mask

        log(f"Präfix-Trimmen angewendet auf {trim_mask.sum()} Zeilen.")

        # ── 5. Hilfsspalten & Filterung ──
        vcf['chr']       = vcf['CHROM'].astype(str).str.replace('chr', '', regex=False)
        vcf['pos']       = pd.to_numeric(vcf['POS'], errors='coerce').astype('Int64')
        vcf['alt_clean'] = vcf['ALT'].astype(str).replace('-', '', regex=False)

        valid_mask = (
            ~vcf['alt_clean'].isin(['', '.', 'None', 'nan']) &
            (vcf['REF'].astype(str) != vcf['alt_clean'])
        )
        vcf_annot = vcf[valid_mask].copy()
        vcf_skip  = vcf[~valid_mask]

        log(f"Nach Explosion und Trimming: {len(vcf)} Zeilen.")
        log(f"Zur Annotation vorgesehen: {len(vcf_annot)} Zeilen, übersprungen: {len(vcf_skip)}")

        vcf_annot['pos']       = vcf_annot['pos'].astype(int)
        vcf_annot['Variant_ID'] = vcf_annot.index

        # ── 6. Annotation in Chunks ──
        log(f"Führe Annotation durch (Genom: {detected_genome}) und bewerte MANE-Transkripte...")

        CHUNK_SIZE = 200
        all_rows   = []
        total_chunks = (len(vcf_annot) + CHUNK_SIZE - 1) // CHUNK_SIZE

        for i in range(0, len(vcf_annot), CHUNK_SIZE):
            if stop_event and stop_event.is_set():
                raise PipelineAborted("Pipeline vom Benutzer abgebrochen.")

            chunk = vcf_annot.iloc[i:i + CHUNK_SIZE].copy()
            chunk_index = i // CHUNK_SIZE + 1
            log(f"  Verarbeite Chunk {chunk_index} von {total_chunks}...")

            genebe_input  = (
                chunk['chr'] + '-' +
                chunk['pos'].astype(str) + '-' +
                chunk['REF'] + '-' +
                chunk['alt_clean']
            ).tolist()

            try:
                results = gnb.annotate_variants_list(
                    genebe_input , genome=detected_genome, flatten_consequences=False,
                    username=username, api_key=api_key
                )
                for variant_data, (_, original_row) in zip(results, chunk.iterrows()):
                    all_rows.append(process_variant_data(variant_data, original_row))
                log(f"  Chunk {chunk_index} erfolgreich.")

            except Exception as e:
                log(f"  Chunk {chunk_index} fehlgeschlagen – "
                    f"Varianten werden einzeln nachgefordert: {e}")
                for idx_in_chunk, (_, row) in enumerate(chunk.iterrows(), start=1):
                    if stop_event and stop_event.is_set():
                        raise PipelineAborted("Pipeline vom Benutzer abgebrochen.")

                    log(f"    Einzelabfrage {idx_in_chunk} von {len(chunk)}...")
                    single_hgvs = f"{row['chr']}-{int(row['pos'])}-{row['REF']}-{row['alt_clean']}"
                    try:
                        single_result = gnb.annotate_variants_list(
                            [single_hgvs], genome=detected_genome, flatten_consequences=False,
                            username=username, api_key=api_key
                        )
                        if single_result:
                            all_rows.append(process_variant_data(single_result[0], row))
                        else:
                            all_rows.append(empty_result(row['Variant_ID']))
                    except Exception as e2:
                        log(f"    Variant_ID {row['Variant_ID']} konnte nicht annotiert werden: {e2}")
                        all_rows.append(empty_result(row['Variant_ID']))

        df_annot = pd.DataFrame(all_rows)

        # ── 7. Merge mit VCF ──
        ANNOT_COLS = [
            'Variant_ID', 'exon',
            'gene_symbol', 'MANE_transcript', 'effect', 'hgvs_c',
            'hgvs_p',
            'transcript_most_disruptive_effect', 'ACMG_classification', 'ACMG_criteria',
            'ACMG_score', 'frequency_reference_population', 'gnomad_genomes_af',
            'gnomad_exomes_af', 'dbsnp',
            'computational_score_selected', 'computational_prediction_selected',
            'computational_source_selected', 'clinvar_classification', 'clinvar_review_status',
            'full_json',
            'Status_Kategorie',
        ]

        vcf_merged = vcf.merge(df_annot[ANNOT_COLS],
                               left_index=True, right_on='Variant_ID', how='left')

        vcf_merged['Status_Kategorie'] = vcf_merged['Status_Kategorie'].fillna('Keine')

        ref_block = vcf_merged['ALT'] == '.'
        vcf_merged.loc[ref_block, 'MANE_transcript']  = 'Referenzblock'
        vcf_merged.loc[ref_block, 'Status_Kategorie'] = 'Referenzblock'

        # ── 8. Ausgabe vorbereiten ──
        DROP_COLS = {'chr', 'pos', 'alt_clean', 'prefix_trimmed', 'Variant_ID'}

        vcf_merged.drop(columns=[c for c in DROP_COLS if c in vcf_merged.columns], inplace=True)

        output_columns = (
            [col for col in vcf.columns if col not in DROP_COLS] +
            [col for col in ANNOT_COLS if col != 'Variant_ID']
        )
        vorhanden   = [col for col in output_columns if col in vcf_merged.columns]
        ergebnis_df = vcf_merged[vorhanden]

        try:
            format_idx = vcf_header.index('FORMAT')
            sample_cols = vcf_header[format_idx+1:]
            if sample_cols:
                last_sample_col = sample_cols[-1]
                new_sample_col = f"{last_sample_col}_{detected_genome}"
                if last_sample_col in ergebnis_df.columns:
                    ergebnis_df.rename(columns={last_sample_col: new_sample_col}, inplace=True)
                    log(f"Sample-Spalte '{last_sample_col}' umbenannt in '{new_sample_col}'.")
                else:
                    log(f"Warnung: Sample-Spalte '{last_sample_col}' nicht in der Ausgabe gefunden.")
            else:
                log("Warnung: Keine Sample-Spalten nach FORMAT – Umbenennung übersprungen.")
        except ValueError:
            log("Warnung: Kein FORMAT-Eintrag im Header – Umbenennung übersprungen.")

        ergebnis_df.to_excel(output_path, index=False)

        # ── Differenzierte Statistik ──
        status_counts = ergebnis_df['Status_Kategorie'].value_counts()

        log(f"Fertig! Ausgabe gespeichert unter: {output_path}")
        log("Statistik:")
        log(f"  - {status_counts.get('MANE', 0)} Zeilen mit MANE-Transkript (Hauptabfrage)")
        log(f"  - {status_counts.get('MANE_Zusatzabfrage', 0)} Zeilen mit MANE-Transkript (REST-Zusatzabfrage)")
        log(f"  - {status_counts.get('Fallback', 0)} Zeilen ohne MANE (Fallback auf most_disruptive_effect ACMG-Daten)")
        log(f"  - {status_counts.get('Referenzblock', 0)} Zeilen übersprungen (Referenzblock)")
        log(f"  - {status_counts.get('Keine', 0)} Zeilen ohne Annotation (Fehler)")

    finally:
        # Streams wiederherstellen
        sys.stdout = original_stdout
        sys.stderr = original_stderr


# ═══════════════════════════════════════════════════════════════
# Eigenständige Ausführung (optional)
# ═══════════════════════════════════════════════════════════════
if __name__ == '__main__':
    parser = argparse.ArgumentParser(description='VCF mit GeneBe annotieren.')
    parser.add_argument('--vcf',      required=True, help='Pfad zur Eingabe-VCF-Datei')
    parser.add_argument('--output',   required=True, help='Pfad für die Excel-Ausgabedatei')
    parser.add_argument('--username', required=True, help='GeneBe-Benutzername')
    parser.add_argument('--api_key',  required=True, help='GeneBe-API-Key')
    args = parser.parse_args()

    run_genebe_abfrage(args.vcf, args.output, args.username, args.api_key)