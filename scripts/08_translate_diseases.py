#!/usr/bin/env python3
"""
Step 8: Build the English-only final table, deduplicate the English disease
list, and translate disease names from English to Chinese.

Outputs (results/08_translation/):
  - gene_disease_final_table_en.csv   English-only final table (cleaned columns)
  - disease_names_en.csv              Deduplicated English disease name list
  - disease_name_translations.csv     EN→ZH disease name mapping (english, chinese)

Translation workflow (documented in README and the paper):
  1. Machine translation: the script calls the MyMemory public API directly
     (free, no API key, accessible from China) for any disease name that is not
     yet in the cache.
  2. AI item-by-item review: every translation is then reviewed and corrected
     one by one by AI (all 6,855 disease names).
  3. Human confirmation: the reviewed translation table is confirmed item by
     item by the user before it is treated as final.

Validation rules:
  - only translations containing Chinese characters are accepted;
  - the English column (Diseases_List) is never modified;
  - the Chinese column (Diseases_List_CN) is generated later in step 09 and
    contains Chinese only; untranslatable terms stay empty instead of falling
    back to English;
  - valid existing cache entries are reused, so re-runs are incremental and
    reviewed translations are preserved.

This step does NOT create the bilingual table; step 09 builds it from the
English table and the confirmed translation mapping.
"""

import html
import os
import re
import time
import requests
import pandas as pd
from concurrent.futures import ThreadPoolExecutor, as_completed

# 项目根目录默认为本脚本上两级（scripts/ 的父目录）；换机无需修改，
# 也可用环境变量 GENE_DISEASE_HOME 显式覆盖
PROJECT_DIR = os.environ.get(
    "GENE_DISEASE_HOME",
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
)
RESULTS_DIR = os.path.join(PROJECT_DIR, "results")
INTEGRATED_DIR = os.path.join(RESULTS_DIR, "07_integrated_database")
OUT_DIR = os.path.join(RESULTS_DIR, "08_translation")
os.makedirs(OUT_DIR, exist_ok=True)

INTEGRATED_TABLE = os.path.join(INTEGRATED_DIR, "gene_disease_integrated_table.csv")
EN_TABLE = os.path.join(OUT_DIR, "gene_disease_final_table_en.csv")
DISEASE_LIST_FILE = os.path.join(OUT_DIR, "disease_names_en.csv")
CACHE_FILE = os.path.join(OUT_DIR, "disease_name_translations.csv")

API_URL = "https://api.mymemory.translated.net/get"

MAX_WORKERS = 5
PER_REQUEST_DELAY = 0.15
SAVE_BATCH = 200

CJK_RE = re.compile(r"[\u4e00-\u9fff]")


def build_english_table():
    """Create the cleaned English-only final table from the integrated table."""
    print("\n--- Building English-only final table ---")
    if not os.path.exists(INTEGRATED_TABLE):
        print(f"  ERROR: {INTEGRATED_TABLE} not found. Run 07_integrate_database.py first.")
        return None

    final = pd.read_csv(INTEGRATED_TABLE).drop_duplicates(subset=['Gene_Symbol'], keep='first')
    table = final.copy()

    preferred = [
        'Gene_Symbol', 'Gene_Name', 'UniProt_ID', 'Ensembl_ID',
        'Chromosome', 'Start', 'End', 'Strand', 'Gene_Type',
        'GO_Terms_Count', 'BP_Count', 'MF_Count', 'CC_Count', 'GO_Terms_List',
        'Disease_Count', 'Diseases_List',
        'Description', 'Canonical_Transcript', 'Assembly', 'Resolved_Symbol', 'Source',
        'PMID_Count', 'Confidence_Max',
    ]
    col_order = [c for c in preferred if c in table.columns]
    col_order += [c for c in table.columns if c not in col_order]
    table = table[col_order]

    # Drop columns that carry no information (all empty / all zero)
    drop_cols = []
    for c in table.columns:
        s = table[c].fillna('').astype(str).str.strip()
        if (s == '').all() or s.isin(['0', '0.0']).all():
            drop_cols.append(c)
    if drop_cols:
        print(f"  Dropping empty/all-zero columns: {drop_cols}")
        table = table.drop(columns=drop_cols)

    table.to_csv(EN_TABLE, index=False, encoding='utf-8-sig')
    print(f"  Saved: {EN_TABLE} ({len(table):,} rows, {len(table.columns)} columns)")
    return table


def extract_disease_names(df):
    diseases = set()
    for s in df['Diseases_List']:
        if pd.isna(s):
            continue
        s = str(s).strip()
        if not s or s == '0':
            continue
        for d in s.split(';'):
            d = d.strip()
            if d:
                diseases.add(d)
    return sorted(diseases)


def is_valid_cn(en, cn):
    """Accept only Chinese translations (must contain CJK, not equal to source)."""
    if not cn:
        return False
    cn = cn.strip()
    if not cn or cn == en:
        return False
    upper = cn.upper()
    if 'MYMEMORY WARNING' in upper or 'QUERY LENGTH LIMIT' in upper:
        return False
    if not CJK_RE.search(cn):
        return False
    return True


def translate_one(text, max_retries=4):
    for attempt in range(max_retries):
        try:
            resp = requests.get(
                API_URL,
                params={'q': text, 'langpair': 'en|zh-CN'},
                timeout=15,
            )
            data = resp.json()
            t = (data.get('responseData') or {}).get('translatedText', '')
            if isinstance(t, str):
                t = html.unescape(t).strip()
            if is_valid_cn(text, t):
                return t
            status = data.get('responseStatus')
            if status == 429 or 'WARNING' in str(t).upper() or 'QUOTA' in str(data).upper():
                time.sleep(2 + attempt * 3)
                continue
            return ''
        except Exception:
            time.sleep(1 + attempt)
    return ''


def save_cache(cache):
    tmp = CACHE_FILE + ".tmp"
    pd.DataFrame(
        [{'english': k, 'chinese': v} for k, v in sorted(cache.items())]
    ).to_csv(tmp, index=False, encoding='utf-8-sig')
    os.replace(tmp, CACHE_FILE)


def translate_disease_list(diseases):
    """Translate the deduplicated English disease list and save the mapping."""
    print("\n--- Translating disease names (EN→ZH) ---")
    print(f"  Total unique disease names: {len(diseases):,}", flush=True)

    # Reuse valid Chinese translations from the existing cache
    cache = {}
    if os.path.exists(CACHE_FILE):
        try:
            existing = pd.read_csv(CACHE_FILE, dtype=str).fillna('')
            for _, r in existing.iterrows():
                en = str(r.get('english', '')).strip()
                cn = str(r.get('chinese', '')).strip()
                if en and is_valid_cn(en, cn):
                    cache[en] = cn
            print(f"  Cache entries reused: {len(cache):,}", flush=True)
        except Exception:
            pass

    todo = [d for d in diseases if d not in cache]
    print(f"  To translate: {len(todo):,}", flush=True)

    if todo:
        completed = 0
        start = time.time()
        with ThreadPoolExecutor(max_workers=MAX_WORKERS) as ex:
            futures = {ex.submit(translate_one, d): d for d in todo}
            for fut in as_completed(futures):
                text = futures[fut]
                try:
                    cn = fut.result()
                except Exception:
                    cn = ''
                if is_valid_cn(text, cn):
                    cache[text] = cn
                completed += 1
                if completed % SAVE_BATCH == 0:
                    save_cache(cache)
                    elapsed = time.time() - start
                    rate = completed / max(elapsed, 1e-6)
                    rem = (len(todo) - completed) / max(rate, 1e-6)
                    print(f"  {completed}/{len(todo)} ({100*completed/len(todo):.1f}%) | "
                          f"elapsed {elapsed/60:.1f}min | remaining ~{rem/60:.1f}min | "
                          f"{rate:.1f} req/s", flush=True)
                time.sleep(PER_REQUEST_DELAY)
        save_cache(cache)

    # Save the EN↔ZH mapping table (keep only entries for current disease list)
    cache = {d: cache[d] for d in diseases if cache.get(d)}
    save_cache(cache)
    translated = sum(1 for d in diseases if cache.get(d))
    print(f"  Saved mapping: {CACHE_FILE} ({len(cache):,} entries)", flush=True)
    print(f"  Translated diseases: {translated:,}/{len(diseases):,} "
          f"({100*translated/max(len(diseases),1):.1f}%)", flush=True)
    return cache


def main():
    print("=" * 60)
    print("STEP 8: Build English table + translate disease names")
    print("=" * 60)
    en_table = build_english_table()
    if en_table is None:
        return
    diseases = extract_disease_names(en_table)
    pd.DataFrame({'english': diseases}).to_csv(
        DISEASE_LIST_FILE, index=False, encoding='utf-8-sig'
    )
    print(f"  Saved disease list: {DISEASE_LIST_FILE} ({len(diseases):,} unique names)")
    translate_disease_list(diseases)
    print("\n" + "=" * 60)
    print("STEP 8 COMPLETE")
    print("=" * 60)


if __name__ == "__main__":
    main()
