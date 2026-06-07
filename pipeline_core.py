# pipeline_core.py
import os
from pathlib import Path
from dotenv import load_dotenv

from GeneBeAbfrage import run_genebe_abfrage
from Merge_GeneBe_CLC import merge_genebe_clc
from pipeline_exceptions import PipelineAborted


def run_pipeline_streaming(vcf_input, genebe_output, clc_input, final_output,
                           username=None, api_key=None, output_queue=None,
                           stop_event=None):
    """
    Führt die gesamte Pipeline aus:
    1. GeneBe-Abfrage (Annotation der VCF-Datei)
    2. Merge der annotierten VCF mit der CLC-Exceltabelle

    stop_event: threading.Event – wenn gesetzt, wird die Pipeline
                an definierten Punkten abgebrochen.
    output_queue: queue.Queue – für die GUI-Konsolenausgabe.
    """
    vcf_input = Path(vcf_input)
    genebe_output = Path(genebe_output)
    clc_input = Path(clc_input)
    final_output = Path(final_output)

    if username is None or api_key is None:
        load_dotenv()
        username = username or os.getenv("GENE_USERNAME")
        api_key = api_key or os.getenv("GENE_API_KEY")
    if not username or not api_key:
        raise ValueError("Zugangsdaten fehlen.")

    # ── Schritt 1: GeneBe-Abfrage ──
    header1 = f"\n{'='*60}\nStarte: GeneBeAbfrage\n{'='*60}\n"
    if output_queue:
        output_queue.put(header1)
    else:
        print(header1, end='')

    # Abbruch vor erstem Schritt (falls bereits gesetzt)
    if stop_event and stop_event.is_set():
        raise PipelineAborted("Pipeline vom Benutzer abgebrochen.")

    run_genebe_abfrage(
        vcf_path=str(vcf_input),
        output_path=str(genebe_output),
        username=username,
        api_key=api_key,
        output_queue=output_queue,
        stop_event=stop_event
    )

    # ── Schritt 2: Merge mit CLC ──
    header2 = f"\n{'='*60}\nStarte: Merge_GeneBe_CLC\n{'='*60}\n"
    if output_queue:
        output_queue.put(header2)
    else:
        print(header2, end='')

    if stop_event and stop_event.is_set():
        raise PipelineAborted("Pipeline vom Benutzer abgebrochen.")

    merge_genebe_clc(
        genebe_path=str(genebe_output),
        clc_path=str(clc_input),
        output_path=str(final_output),
        output_queue=output_queue,
        stop_event=stop_event
    )

    footer = "\nAlle Skripte erfolgreich abgeschlossen.\n"
    if output_queue:
        output_queue.put(footer)
    else:
        print(footer)

    return final_output