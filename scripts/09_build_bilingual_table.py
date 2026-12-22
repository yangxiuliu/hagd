#!/usr/bin/env python3
"""
Step 9: Build the bilingual (English + Chinese) final table.

Reads the English-only final table and the reviewed/confirmed disease name
translation mapping produced by step 08, then adds the Chinese disease column
`Diseases_List_CN` right after `Diseases_List`.

Inputs:
  results/08_translation/gene_disease_final_table_en.csv
  results/08_translation/disease_name_translations.csv

Output:
  results/09_bilingual_table/gene_disease_final_table.csv

Rules:
  - the English column `Diseases_List` is never modified;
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

    def translate_diseases_field(s):
        if not s or s == '0':
            return ''
        parts = [p.strip() for p in str(s).split(';') if p.strip()]
        translated = [cache.get(d, '') for d in parts]
        translated = [t for t in translated if t]
        return '; '.join(translated)

    cn_col = df['Diseases_List'].apply(translate_diseases_field)
    if 'Diseases_List_CN' in df.columns:
        df['Diseases_List_CN'] = cn_col
    else:
        idx = list(df.columns).index('Diseases_List')
        df.insert(idx + 1, 'Diseases_List_CN', cn_col)

    df.to_csv(BILINGUAL_TABLE, index=False, encoding='utf-8-sig')
    print(f"  Saved bilingual table: {BILINGUAL_TABLE} "
          f"({len(df):,} rows, {len(df.columns)} columns)")
    print("\n" + "=" * 60)
    print("STEP 9 COMPLETE")
    print("=" * 60)


if __name__ == "__main__":
    main()
