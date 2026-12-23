#!/usr/bin/env python3
"""
Step 9: Build the bilingual (English + Chinese) final table.

Reads the English-only final table and the reviewed/confirmed disease name
translation mapping produced by step 08, then adds:
  - `Has_Disease` (Yes/No, derived from Disease_Count)
  - `Diseases_List_EN` (renamed from `Diseases_List`)
  - `Diseases_List_CN` right after `Diseases_List_EN`

The column order of the output table is the canonical display order shared by
the HTML viewer (results/10_html_viewer/gene_disease_database.html).

Inputs:
  results/08_translation/gene_disease_final_table_en.csv
  results/08_translation/disease_name_translations.csv

Output:
  results/09_bilingual_table/gene_disease_final_table.csv

Rules:
  - the English disease names are never modified;
  - `Diseases_List_CN` contains Chinese only; untranslated terms stay empty
    instead of falling back to English.
"""

import os
import pandas as pd

# 项目根目录默认为本脚本上两级（scripts/ 的父目录）；换机无需修改，
# 也可用环境变量 GENE_DISEASE_HOME 显式覆盖
PROJECT_DIR = os.environ.get(
    "GENE_DISEASE_HOME",
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
)
RESULTS_DIR = os.path.join(PROJECT_DIR, "results")
TRANSLATION_DIR = os.path.join(RESULTS_DIR, "08_translation")
OUT_DIR = os.path.join(RESULTS_DIR, "09_bilingual_table")
os.makedirs(OUT_DIR, exist_ok=True)

EN_TABLE = os.path.join(TRANSLATION_DIR, "gene_disease_final_table_en.csv")
TRANSLATIONS_FILE = os.path.join(TRANSLATION_DIR, "disease_name_translations.csv")
BILINGUAL_TABLE = os.path.join(OUT_DIR, "gene_disease_final_table.csv")

# Canonical left-to-right column order shared by the CSV table and the HTML viewer.
CANONICAL_COLUMN_ORDER = [
    'Gene_Symbol', 'Chromosome', 'Has_Disease', 'Disease_Count',
    'Diseases_List_EN', 'Diseases_List_CN',
    'Gene_Name', 'UniProt_ID', 'Ensembl_ID',
    'Start', 'End', 'Strand', 'Gene_Type',
    'GO_Terms_Count', 'BP_Count', 'MF_Count', 'CC_Count', 'GO_Terms_List',
    'Canonical_Transcript', 'Assembly', 'Resolved_Symbol', 'Source',
    'Confidence_Max',
]


def main():
    print("=" * 60)
    print("STEP 9: Building bilingual (EN + ZH) final table")
    print("=" * 60)

    if not os.path.exists(EN_TABLE):
        print(f"  ERROR: {EN_TABLE} not found. Run 08_translate_diseases.py first.")
        return
    if not os.path.exists(TRANSLATIONS_FILE):
        print(f"  ERROR: {TRANSLATIONS_FILE} not found. Run 08_translate_diseases.py first.")
        return

    df = pd.read_csv(EN_TABLE, dtype=str).fillna('')
    tr = pd.read_csv(TRANSLATIONS_FILE, dtype=str).fillna('')
    cache = {
        str(r['english']).strip(): str(r['chinese']).strip()
        for _, r in tr.iterrows()
        if str(r.get('english', '')).strip()
    }

    if 'Diseases_List_EN' not in df.columns and 'Diseases_List' in df.columns:
        df = df.rename(columns={'Diseases_List': 'Diseases_List_EN'})

    def translate_diseases_field(s):
        if not s or s == '0':
            return ''
        parts = [p.strip() for p in str(s).split(';') if p.strip()]
        translated = [cache.get(d, '') for d in parts]
        translated = [t for t in translated if t]
        return '; '.join(translated)

    df['Diseases_List_CN'] = df['Diseases_List_EN'].apply(translate_diseases_field)

    if 'Has_Disease' not in df.columns and 'Disease_Count' in df.columns:
        df['Has_Disease'] = df['Disease_Count'].apply(
            lambda x: 'Yes' if str(x).strip() not in ('', '0', '0.0')
            and float(x) > 0 else 'No'
        )

    ordered = [c for c in CANONICAL_COLUMN_ORDER if c in df.columns]
    ordered += [c for c in df.columns if c not in ordered]
    df = df[ordered]

    df.to_csv(BILINGUAL_TABLE, index=False, encoding='utf-8-sig')
    print(f"  Saved bilingual table: {BILINGUAL_TABLE} "
          f"({len(df):,} rows, {len(df.columns)} columns)")
    print("\n" + "=" * 60)
    print("STEP 9 COMPLETE")
    print("=" * 60)


if __name__ == "__main__":
    main()
