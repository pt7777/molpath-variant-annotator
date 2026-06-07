| Feld / Information | Folgt MANE-Hierarchie? | Zusatzabfrage? | Quelle bei MANE ≠ most-disruptive |
| :--- | :---: | :---: | :--- |
| `ACMG_classification` | Ja | Ja | `extra_raw` (Zusatzabfrage) |
| `ACMG_criteria` | Ja | Ja | `extra_raw` (Zusatzabfrage) |
| `ACMG_score` | Ja | Ja | `extra_raw` (Zusatzabfrage) |
| `gene_symbol`, `effect`, `hgvs_c`, `hgvs_p`, `exon` | Ja | Nein | Hauptabfrage MANE aus `consequences` |
| `MANE_transcript` | Ja | Nein | Hauptabfrage oder Platzhalter |
| `transcript_most_disruptive_effect` | Nein | Nein | Hauptabfrage `acmg_by_gene[0]` |
| `computational_score_selected` etc. | Nein | Nein | Hauptabfrage |
| `clinvar_classification` etc. | Nein | Nein | Hauptabfrage |
| `frequency_`, `gnomad_`, `dbsnp` | Nein | Nein | Hauptabfrage |
| `full_json` | Ja | Ja | `extra_raw` (Zusatzabfrage) |