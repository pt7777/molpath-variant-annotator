# Annotation_GUI.py
import tkinter as tk
from tkinter import filedialog, messagebox, scrolledtext
import threading
import queue
import os
import sys
from pathlib import Path
from dotenv import load_dotenv
from pipeline_core import run_pipeline_streaming
from pipeline_exceptions import PipelineAborted
from VariantenFilter import run_variant_filter


class PipelineGUI:
    def __init__(self, root):
        self.root = root
        root.title("VCF-Annotations-Pipeline")

        # ══════════════════════════════════════
        root.tk_setPalette(background='#555555', foreground='white',
                           activeBackground='#505050', activeForeground='white')
        root.option_add('*Entry.background', '#2E2E2E')
        root.option_add('*Entry.foreground', 'white')
        root.option_add('*Entry.insertBackground', 'white')
        root.option_add('*Text.background', '#000000')
        root.option_add('*Text.foreground', 'white')
        root.option_add('*Text.insertBackground', 'white')
        root.option_add('*Button.background', '#505050')
        root.option_add('*Button.foreground', 'black')
        root.option_add('*Label.background', '#555555')
        root.option_add('*Label.foreground', 'white')
        root.option_add('*Frame.background', '#555555')
        # ──────────────────────────────────────────────────────────────

        # ── .env-Pfad (EXE- und Skript-Modus) ──
        if getattr(sys, 'frozen', False):
            base_path = Path(sys.executable).parent
        else:
            base_path = Path(__file__).resolve().parent
        self.env_path = base_path / ".env"

        # ── .env laden (mit Fallback für falsche Kodierung) ──
        try:
            load_dotenv(self.env_path, encoding="utf-8")
        except UnicodeDecodeError:
            try:
                load_dotenv(self.env_path, encoding="cp1252")
                messagebox.showwarning(
                    "Hinweis",
                    "Die .env-Datei ist nicht in UTF-8 gespeichert.\n"
                    "Beim nächsten Speichern wird sie in UTF-8 konvertiert."
                )
            except Exception as e:
                messagebox.showerror(
                    "Fehler",
                    f"Die .env-Datei konnte nicht gelesen werden.\n"
                    f"Bitte prüfen Sie die Datei oder löschen Sie sie.\n({e})"
                )
                os.environ["GENE_USERNAME"] = ""
                os.environ["GENE_API_KEY"] = ""

        self.original_username = os.getenv("GENE_USERNAME", "")
        self.original_api_key = os.getenv("GENE_API_KEY", "")

        self.last_dir = os.getcwd()
        self.vcf_dir = None

        # Dateipfad-Variablen (Annotation)
        self.vcf_path = tk.StringVar()
        self.genebe_out_path = tk.StringVar()
        self.clc_path = tk.StringVar()
        self.final_out_path = tk.StringVar()

        # Dateipfad-Variablen (Filter)
        self.filter_input_path = tk.StringVar()
        self.filter_output_path = tk.StringVar()

        # Speicher für den Pfad des letzten Merge-Ergebnisses
        self.last_merge_output = None

        # Zugangsdaten
        self.username_var = tk.StringVar(value=self.original_username)
        self.api_key_var = tk.StringVar(value=self.original_api_key)

        # Abbruch-Steuerung
        self.stop_event = None

        # ── GUI-Elemente ──
        row = 0
        tk.Label(root, text="VCF-Datei:").grid(row=row, column=0, sticky='e')
        tk.Entry(root, textvariable=self.vcf_path, width=50).grid(row=row, column=1)
        tk.Button(root, text="...", command=self.browse_vcf).grid(row=row, column=2)

        row += 1
        tk.Label(root, text="GeneBe-Ausgabe:").grid(row=row, column=0, sticky='e')
        tk.Entry(root, textvariable=self.genebe_out_path, width=50).grid(row=row, column=1)
        tk.Button(root, text="...", command=self.browse_genebe_out).grid(row=row, column=2)

        row += 1
        tk.Label(root, text="CLC-Exceltabelle:").grid(row=row, column=0, sticky='e')
        tk.Entry(root, textvariable=self.clc_path, width=50).grid(row=row, column=1)
        tk.Button(root, text="...", command=self.browse_clc).grid(row=row, column=2)

        row += 1
        tk.Label(root, text="Merge-GeneBe-CLC-Ausgabe:").grid(row=row, column=0, sticky='e')
        tk.Entry(root, textvariable=self.final_out_path, width=50).grid(row=row, column=1)
        tk.Button(root, text="...", command=self.browse_final_out).grid(row=row, column=2)

        row += 1
        tk.Label(root, text="GeneBe Username:").grid(row=row, column=0, sticky='e')
        tk.Entry(root, textvariable=self.username_var, width=50).grid(row=row, column=1)

        row += 1
        tk.Label(root, text="GeneBe API-Key:").grid(row=row, column=0, sticky='e')
        tk.Entry(root, textvariable=self.api_key_var, width=50, show="*").grid(row=row, column=1)

        row += 1
        btn_frame = tk.Frame(root)
        btn_frame.grid(row=row, column=1, pady=10)
        self.start_btn = tk.Button(btn_frame, text="GeneBe Abfrage starten", command=self.start_pipeline,
                                   bg='lightgreen')
        self.start_btn.pack(side='left', padx=5)
        self.stop_btn = tk.Button(btn_frame, text="Abbrechen", command=self.stop_pipeline,
                                  bg='lightcoral', state='disabled')
        self.stop_btn.pack(side='left', padx=5)

        row += 1
        self.status_label = tk.Label(root, text="Bereit", fg="white")
        self.status_label.grid(row=row, column=1)

        row += 1
        tk.Label(root, text="Konsolenausgabe:").grid(row=row, column=0, sticky='nw')
        self.output_text = scrolledtext.ScrolledText(root, width=80, height=18, state='normal')
        self.output_text.grid(row=row+1, column=0, columnspan=3, padx=5, pady=5, sticky='nsew')
        root.grid_rowconfigure(row+1, weight=1)

        # ── Filterhilfe-Panel ──
        row += 2
        tk.Label(root, text="─── Filterhilfe ───", font=("Arial", 10, "bold")).grid(
            row=row, column=0, columnspan=3, pady=(10, 5))

        row += 1
        tk.Label(root, text="Eingabe (Excel):").grid(row=row, column=0, sticky='e')
        tk.Entry(root, textvariable=self.filter_input_path, width=50).grid(row=row, column=1)
        tk.Button(root, text="...", command=self.browse_filter_input).grid(row=row, column=2)

        row += 1
        tk.Label(root, text="Ausgabe:").grid(row=row, column=0, sticky='e')
        tk.Entry(root, textvariable=self.filter_output_path, width=50).grid(row=row, column=1)
        tk.Button(root, text="...", command=self.browse_filter_output).grid(row=row, column=2)

        row += 1
        self.filter_btn = tk.Button(root, text="Sortieren", command=self.start_filter,
                                    bg='lightblue')
        self.filter_btn.grid(row=row, column=1, pady=5)

        self.output_queue = queue.Queue()
        self.after_id = None

    # ═══════════════════════════════════════════════════════════
    # Dateiauswahl (Annotation)
    # ═══════════════════════════════════════════════════════════
    def browse_vcf(self):
        path = filedialog.askopenfilename(
            title="VCF-Datei auswählen",
            initialdir=self.last_dir,
            filetypes=[("VCF Dateien", "*.vcf"), ("Alle Dateien", "*.*")]
        )
        if path:
            self.vcf_path.set(path)
            self.last_dir = os.path.dirname(path)
            self.vcf_dir = os.path.dirname(path)

            vcf_stem = Path(path).stem
            genebe_name = f"GeneBe_Abfrage_{vcf_stem}.xlsx"
            genebe_full = os.path.join(self.vcf_dir, genebe_name)
            self.genebe_out_path.set(genebe_full)

            # Automatische CLC-Auswahl
            clc_name = f"{vcf_stem}.xlsx"
            clc_full = os.path.join(self.vcf_dir, clc_name)
            if os.path.isfile(clc_full):
                self.clc_path.set(clc_full)
                clc_stem = Path(clc_full).stem
                final_name = f"Merge_GeneBe_{clc_stem}.xlsx"
                final_full = os.path.join(self.last_dir, final_name)
                self.final_out_path.set(final_full)
            else:
                self.clc_path.set("")
                self.final_out_path.set("")

    def browse_genebe_out(self):
        initial = self.vcf_dir if self.vcf_dir else self.last_dir
        path = filedialog.asksaveasfilename(
            title="GeneBe-Ausgabe speichern unter",
            initialdir=initial,
            defaultextension=".xlsx",
            filetypes=[("Excel Dateien", "*.xlsx"), ("Alle Dateien", "*.*")]
        )
        if path:
            self.genebe_out_path.set(path)
            self.last_dir = os.path.dirname(path)

    def browse_clc(self):
        path = filedialog.askopenfilename(
            title="CLC-Exceltabelle auswählen",
            initialdir=self.last_dir,
            filetypes=[("Excel Dateien", "*.xlsx"), ("Alle Dateien", "*.*")]
        )
        if path:
            self.clc_path.set(path)
            self.last_dir = os.path.dirname(path)

            clc_stem = Path(path).stem
            final_name = f"Merge_GeneBe_{clc_stem}.xlsx"
            final_full = os.path.join(self.last_dir, final_name)
            self.final_out_path.set(final_full)

    def browse_final_out(self):
        initial = self.vcf_dir if self.vcf_dir else self.last_dir
        path = filedialog.asksaveasfilename(
            title="Endergebnis speichern unter",
            initialdir=initial,
            defaultextension=".xlsx",
            filetypes=[("Excel Dateien", "*.xlsx"), ("Alle Dateien", "*.*")]
        )
        if path:
            self.final_out_path.set(path)
            self.last_dir = os.path.dirname(path)

    # ═══════════════════════════════════════════════════════════
    # Dateiauswahl (Filter)
    # ═══════════════════════════════════════════════════════════
    def browse_filter_input(self):
        path = filedialog.askopenfilename(
            title="Excel-Datei für Filterhilfe auswählen",
            initialdir=self.last_dir,
            filetypes=[("Excel Dateien", "*.xlsx"), ("Alle Dateien", "*.*")]
        )
        if path:
            self.filter_input_path.set(path)
            self.last_dir = os.path.dirname(path)
            input_stem = Path(path).stem
            output_name = f"sorted_{input_stem}.xlsx"
            output_full = os.path.join(self.last_dir, output_name)
            self.filter_output_path.set(output_full)

    def browse_filter_output(self):
        path = filedialog.asksaveasfilename(
            title="Gefilterte Datei speichern unter",
            initialdir=self.last_dir,
            defaultextension=".xlsx",
            filetypes=[("Excel Dateien", "*.xlsx"), ("Alle Dateien", "*.*")]
        )
        if path:
            self.filter_output_path.set(path)
            self.last_dir = os.path.dirname(path)

    # ═══════════════════════════════════════════════════════════
    # Zugangsdaten speichern
    # ═══════════════════════════════════════════════════════════
    def save_credentials_if_changed(self):
        new_username = self.username_var.get().strip()
        new_api_key = self.api_key_var.get().strip()
        if new_username != self.original_username or new_api_key != self.original_api_key:
            try:
                with open(self.env_path, "w", encoding="utf-8") as f:
                    f.write(f"GENE_USERNAME={new_username}\n")
                    f.write(f"GENE_API_KEY={new_api_key}\n")
            except Exception as e:
                messagebox.showerror("Fehler beim Speichern",
                                     f".env-Datei konnte nicht geschrieben werden:\n{e}")
                return
            self.original_username = new_username
            self.original_api_key = new_api_key
            os.environ["GENE_USERNAME"] = new_username
            os.environ["GENE_API_KEY"] = new_api_key

    # ═══════════════════════════════════════════════════════════
    # Pipeline (Annotation) starten und abbrechen
    # ═══════════════════════════════════════════════════════════
    def start_pipeline(self):
        vcf = self.vcf_path.get().strip()
        genebe = self.genebe_out_path.get().strip()
        kompl = self.clc_path.get().strip()
        final = self.final_out_path.get().strip()

        if not all([vcf, genebe, kompl, final]):
            messagebox.showerror("Fehler", "Bitte wählen Sie alle Dateien aus.")
            return
        if not os.path.isfile(vcf):
            messagebox.showerror("Fehler", f"VCF-Datei nicht gefunden:\n{vcf}")
            return
        if not os.path.isfile(kompl):
            messagebox.showerror("Fehler", f"CLC-Exceltabelle nicht gefunden:\n{kompl}")
            return

        for out in [genebe, final]:
            d = os.path.dirname(out)
            if d and not os.path.exists(d):
                os.makedirs(d, exist_ok=True)

        self.save_credentials_if_changed()

        username = self.username_var.get().strip()
        api_key = self.api_key_var.get().strip()
        if not username or not api_key:
            messagebox.showerror("Fehler", "Benutzername und API-Key dürfen nicht leer sein.")
            return

        # Ausgabefeld leeren
        self.output_text.config(state='normal')
        self.output_text.delete(1.0, tk.END)

        # Abbruch-Objekt vorbereiten
        self.stop_event = threading.Event()

        # Buttons umschalten
        self.start_btn.config(state='disabled')
        self.stop_btn.config(state='normal')
        self.status_label.config(text="GeneBe Abfrage wird ausgeführt...")

        # Queue-Polling starten
        self.process_queue()

        # Thread starten
        threading.Thread(
            target=self._run,
            args=(vcf, genebe, kompl, final, username, api_key),
            daemon=True
        ).start()

    def stop_pipeline(self):
        if self.stop_event:
            self.stop_event.set()
        self.status_label.config(text="GeneBe Abfrage wird abgebrochen...")
        self.stop_btn.config(state='disabled')

    # ═══════════════════════════════════════════════════════════
    # Filter starten
    # ═══════════════════════════════════════════════════════════
    def start_filter(self):
        input_file = self.filter_input_path.get().strip()
        output_file = self.filter_output_path.get().strip()

        if not input_file:
            messagebox.showerror("Fehler", "Bitte wählen Sie eine Eingabedatei für die Filterhilfe aus.")
            return
        if not os.path.isfile(input_file):
            messagebox.showerror("Fehler", f"Eingabedatei nicht gefunden:\n{input_file}")
            return
        if not output_file:
            messagebox.showerror("Fehler", "Bitte geben Sie einen Ausgabepfad an.")
            return

        out_dir = os.path.dirname(output_file)
        if out_dir and not os.path.exists(out_dir):
            os.makedirs(out_dir, exist_ok=True)

        self.filter_btn.config(state='disabled')
        self.status_label.config(text="Filterhilfe wird ausgeführt...")

        # Queue-Polling (wieder) starten – wichtig nach Pipeline-Ende!
        self.process_queue()

        threading.Thread(
            target=self._run_filter,
            args=(input_file, output_file),
            daemon=True
        ).start()

    def _run_filter(self, input_file, output_file):
        try:
            run_variant_filter(input_file, output_file, output_queue=self.output_queue)
            self.root.after(0, self._filter_done, "Filterhilfe abgeschlossen.", False)
        except Exception as e:
            self.root.after(0, self._filter_done, f"Fehler: {e}", True)

    def _filter_done(self, msg, is_error):
        self.filter_btn.config(state='normal')
        self.status_label.config(text=msg)
        # KEIN after_cancel – die Schleife soll weiterlaufen
        if is_error:
            messagebox.showerror("Fehler", msg)
        else:
            messagebox.showinfo("Fertig", msg)

    # ═══════════════════════════════════════════════════════════
    # Queue-Verarbeitung
    # ═══════════════════════════════════════════════════════════
    def process_queue(self):
        while not self.output_queue.empty():
            try:
                line = self.output_queue.get_nowait()
                self.output_text.insert(tk.END, line)
                self.output_text.see(tk.END)
            except queue.Empty:
                break
        self.after_id = self.root.after(100, self.process_queue)

    def _flush_queue(self):
        """Letztes Mal die Queue leeren, bevor der Polling-Loop beendet wird."""
        while not self.output_queue.empty():
            try:
                line = self.output_queue.get_nowait()
                self.output_text.insert(tk.END, line)
                self.output_text.see(tk.END)
            except queue.Empty:
                break

    def _run(self, vcf, genebe, kompl, final, username, api_key):
        try:
            result = run_pipeline_streaming(
                vcf_input=vcf,
                genebe_output=genebe,
                clc_input=kompl,
                final_output=final,
                username=username,
                api_key=api_key,
                output_queue=self.output_queue,
                stop_event=self.stop_event
            )
            self.last_merge_output = result   # Pfad merken
            self.root.after(0, self._done, f"Erfolg! Ergebnis: {result}", False)
        except PipelineAborted:
            self.root.after(0, self._done, "GeneBe Abfrage wurde abgebrochen.", True)
        except Exception as e:
            self.root.after(0, self._done, f"Fehler: {e}", True)

    def _done(self, msg, is_error_or_abort):
        if self.after_id:
            self.root.after_cancel(self.after_id)
            self.after_id = None
            # Queue ein letztes Mal leeren, um die letzten Zeilen des Worker-Threads anzuzeigen
            self._flush_queue()

        self.status_label.config(text=msg)
        self.start_btn.config(state='normal')
        self.stop_btn.config(state='disabled')

        if is_error_or_abort:
            if "abgebrochen" in msg.lower():
                messagebox.showinfo("Abgebrochen", msg)
            else:
                messagebox.showerror("Fehler", msg)
        else:
            messagebox.showinfo("Fertig", msg)
            # Nach erfolgreicher Pipeline die Merge-Datei in die Filterhilfe übernehmen
            self._set_filter_input_from_merge()

    def _set_filter_input_from_merge(self):
        """Setzt die Eingabe der Filterhilfe automatisch auf die letzte erzeugte Merge-Datei."""
        merge_file = self.last_merge_output
        if merge_file and os.path.isfile(merge_file):
            self.filter_input_path.set(merge_file)
            # Passenden Ausgabepfad vorschlagen
            stem = Path(merge_file).stem
            output_dir = os.path.dirname(merge_file)
            output_name = f"sorted_{stem}.xlsx"
            output_full = os.path.join(output_dir, output_name)
            self.filter_output_path.set(output_full)


if __name__ == "__main__":
    root = tk.Tk()
    app = PipelineGUI(root)
    root.mainloop()