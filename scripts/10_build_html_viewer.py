"""
Step 9: Generate interactive HTML viewer for the gene-disease knowledge base.

Features:
  1. Big standalone search box on its own line
  2. Per-column filters built into the table header row (funnel button on every column)
  3. Bilingual UI (English default, toggle to Chinese via header button)
  4. Hyperlinks: UniProt accession / Ensembl gene ID / GO term IDs all clickable
  5. Separate English / Chinese disease columns (Diseases_List / Diseases_List_CN)
  6. Dynamic prominent result counter (updates on every search/filter)
  7. Chinese disease names are searchable in both UI languages
  8. Toolbar: reset filters, export dropdown (CSV / Excel)
  9. Fully offline: jQuery/DataTables assets from scripts/vendor are inlined

Data source: CSV text is embedded as JSON in the page (PapaParse not needed).
This avoids CORS issues when opening via file:// protocol.

Reads:  results/09_bilingual_table/gene_disease_final_table.csv
        results/08_translation/disease_name_translations.csv (optional, search support)
        scripts/vendor/jquery-3.7.1.min.js
        scripts/vendor/jquery.dataTables-1.13.7.min.{js,css}
Writes: results/10_html_viewer/gene_disease_database.html
"""

import os
import json
import re
import pandas as pd
from urllib.parse import quote

# 项目根目录默认为本脚本上两级（scripts/ 的父目录）；换机无需修改，
# 也可用环境变量 GENE_DISEASE_HOME 显式覆盖
PROJECT_DIR = os.environ.get(
    "GENE_DISEASE_HOME",
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
)
RESULTS_DIR = os.path.join(PROJECT_DIR, "results")
FINAL_TABLE_DIR = os.path.join(RESULTS_DIR, "09_bilingual_table")
TRANSLATION_DIR = os.path.join(RESULTS_DIR, "08_translation")
OUT_DIR = os.path.join(RESULTS_DIR, "10_html_viewer")
os.makedirs(OUT_DIR, exist_ok=True)
VENDOR_DIR = os.path.join(PROJECT_DIR, "scripts", "vendor")
INPUT_CSV = os.path.join(FINAL_TABLE_DIR, "gene_disease_final_table.csv")
TRANSLATIONS_CSV = os.path.join(TRANSLATION_DIR, "disease_name_translations.csv")
OUTPUT_HTML = os.path.join(OUT_DIR, "gene_disease_database.html")


def _read_vendor(filename, cdn_fallback):
    """Read a local vendor asset so the generated HTML works offline."""
    path = os.path.join(VENDOR_DIR, filename)
    if os.path.exists(path):
        with open(path, encoding="utf-8") as f:
            return f.read()
    print(f"  WARNING: vendor asset missing ({filename}); falling back to CDN.")
    if filename.endswith(".css"):
        return f'<link rel="stylesheet" href="{cdn_fallback}">'
    return f'<script src="{cdn_fallback}"></script>'


# ---- Bilingual column display names ----
# Each entry: { English title, Chinese title }
COLUMN_TITLES = {
    'Gene_Symbol':         ('Gene Symbol',    '基因符号'),
    'Gene_Name':           ('Gene Name',      '基因全名'),
    'UniProt_ID':          ('UniProt',         'UniProt编号'),
    'Ensembl_ID':          ('Ensembl',         'Ensembl编号'),
    'Chromosome':          ('Chromosome',      '染色体'),
    'Start':               ('Start',           '起始位置'),
    'End':                 ('End',             '终止位置'),
    'Strand':              ('Strand',          '链方向'),
    'Gene_Type':           ('Gene Type',       '基因类型'),
    'GO_Terms_Count':      ('GO Count',        'GO注释数'),
    'BP_Count':            ('BP',              '生物学过程数'),
    'MF_Count':            ('MF',              '分子功能数'),
    'CC_Count':            ('CC',              '细胞组分'),
    'GO_Terms_List':       ('GO Terms',        'GO术语列表'),
    'Disease_Count':       ('Diseases',        '疾病关联数'),
    'Has_Disease':         ('Has Disease',     '是否关联疾病'),
    'Diseases_List':       ('Disease List EN',    '关联疾病英文'),
    'Diseases_List_CN':    ('Disease List CN',    '关联疾病中文'),
    'PMID_Count':          ('PMIDs',           'PMID文献数'),
    'Confidence_Max':      ('Confidence',      '置信度'),
    'Description':         ('Description',      '描述'),
    'Canonical_Transcript':('Canonical Tx',    '标准转录本'),
    'Assembly':            ('Assembly',        '基因组组装'),
    'Resolved_Symbol':     ('Resolved Symbol', '解析符号'),
    'Source':              ('Source',          '数据来源'),
}


def gene_symbol_url(symbol):
    """NCBI Gene for standard symbols; UniProt for accession-like placeholders.

    A handful of rows carry a UniProt accession (e.g. A0A0G2JRQ6) instead of a
    real gene symbol, and NCBI Gene cannot resolve those.
    """
    sym = str(symbol).strip()
    if not sym:
        return ''
    if re.fullmatch(r'[A-Z0-9]{10}', sym):
        return f'https://www.uniprot.org/uniprotkb/{sym}'
    return f'https://www.ncbi.nlm.nih.gov/gene/?term={quote(sym)}'


def render_cell(value, col_name, disease_translations=None):
    """Render a cell value as HTML, with hyperlinks for ID columns.
    For Diseases_List, output bilingual spans if translation map is provided."""
    if value is None or value == '' or (isinstance(value, float) and pd.isna(value)):
        return ''
    s = str(value).strip()
    if not s or s == '0' or s == '0.0':
        return ''

    if col_name == 'Gene_Symbol':
        href = gene_symbol_url(s)
        esc = s.replace('&', '&amp;').replace('<', '&lt;').replace('>', '&gt;').replace('"', '&quot;')
        return f'<a href="{href}" target="_blank" rel="noopener noreferrer">{esc}</a>'

    if col_name == 'UniProt_ID':
        # May contain multiple accessions separated by ';'
        parts = [p.strip() for p in s.split(';') if p.strip()]
        return ' '.join(f'<a href="https://www.uniprot.org/uniprotkb/{p}" target="_blank">{p}</a>' for p in parts)

    if col_name == 'Ensembl_ID':
        parts = [p.strip() for p in s.split(';') if p.strip()]
        return ' '.join(f'<a href="https://www.ensembl.org/Human/Search/Details?g={p}" target="_blank">{p}</a>' for p in parts)

    if col_name == 'Canonical_Transcript':
        parts = [p.strip() for p in s.split(';') if p.strip()]
        return ' '.join(
            f'<a href="https://www.ensembl.org/Homo_sapiens/Transcript/Summary?t={p}" target="_blank">{p}</a>'
            if p.startswith('ENST') else p
            for p in parts
        )

    if col_name == 'GO_Terms_List':
        # Format: "GO:0001,GO:0002,GO:0003" or "GO:0001;GO:0002"
        parts = [p.strip() for p in s.replace(';', ',').split(',') if p.strip().startswith('GO:')]
        return ' '.join(f'<a href="http://amigo.geneontology.org/amigo/term/{p}" target="_blank">{p}</a>' for p in parts[:30]) + (f' <em>(+{len(parts)-30} more)</em>' if len(parts) > 30 else '')

    if col_name == 'Diseases_List_CN':
        # Chinese disease column: show Chinese names directly (already translated in CSV)
        parts = [p.strip() for p in s.split(';') if p.strip()]
        if not parts:
            return ''
        esc = lambda x: x.replace('&', '&amp;').replace('<', '&lt;').replace('>', '&gt;')
        return '; '.join(esc(d) for d in parts)

    if col_name == 'Diseases_List':
        # English disease column: keep English only (Chinese lives in Diseases_List_CN)
        parts = [p.strip() for p in s.split(';') if p.strip()]
        if not parts:
            return ''
        esc = lambda x: x.replace('&', '&amp;').replace('<', '&lt;').replace('>', '&gt;')
        return '; '.join(esc(d) for d in parts)

    # Default: escape HTML to prevent XSS
    return s.replace('&', '&amp;').replace('<', '&lt;').replace('>', '&gt;')


def build_html():
    print("=" * 60)
    print("STEP 9: Generating HTML viewer (bilingual + hyperlinks)")
    print("=" * 60)

    if not os.path.exists(INPUT_CSV):
        print(f"ERROR: {INPUT_CSV} not found.")
        return

    df = pd.read_csv(INPUT_CSV, dtype=str).fillna("")
    print(f"  Loaded CSV: {len(df):,} rows, {len(df.columns)} columns")
    print(f"  Columns: {list(df.columns)}")

    # Load disease translations (EN → ZH) if available
    disease_translations = {}
    if os.path.exists(TRANSLATIONS_CSV):
        try:
            tdf = pd.read_csv(TRANSLATIONS_CSV, dtype=str).fillna('')
            for _, r in tdf.iterrows():
                en = r.get('english', '').strip()
                cn = r.get('chinese', '').strip()
                if en and cn and cn != en:
                    disease_translations[en] = cn
            print(f"  Loaded disease translations: {len(disease_translations):,} terms")
        except Exception as e:
            print(f"  Warning: failed to load translations: {e}")
    else:
        print(f"  No disease_name_translations.csv found; disease names will remain in English")

    # Drop columns that are 100% empty
    empty_cols = [c for c in df.columns if (df[c] == "").all()]
    if empty_cols:
        print(f"  Dropping empty columns: {empty_cols}")
        df = df.drop(columns=empty_cols)

    # Format Start/End with thousands separator
    for col in ['Start', 'End']:
        if col in df.columns:
            df[col] = df[col].apply(
                lambda x: f"{int(float(x)):,}" if x not in ("", "0", "0.0") else ""
            )

    # Add convenience column for filter
    df['Has_Disease'] = df['Disease_Count'].apply(
        lambda x: 'Yes' if x not in ("", "0", "0.0") and int(float(x)) > 0 else 'No'
    ) if 'Disease_Count' in df.columns else 'No'

    # Display order: gene symbol, chromosome, disease status, disease count and
    # both disease lists first; every remaining column keeps its prior order.
    preferred_order = [
        'Gene_Symbol', 'Chromosome', 'Has_Disease', 'Disease_Count',
        'Diseases_List', 'Diseases_List_CN',
    ]
    ordered_cols = [c for c in preferred_order if c in df.columns]
    ordered_cols += [c for c in df.columns if c not in ordered_cols]
    df = df[ordered_cols]
    default_sort_col = (list(df.columns).index('Gene_Symbol') + 2
                        if 'Gene_Symbol' in df.columns else 2)

    # Build column definitions
    columns_def = []
    for col in df.columns:
        en_title, cn_title = COLUMN_TITLES.get(col, (col, col))
        columns_def.append({
            "title": en_title,
            "title_cn": cn_title,
            "data": col,
            "defaultContent": ""
        })
    def safe_json(obj):
        return json.dumps(obj, ensure_ascii=False).replace('</', '<\\/')

    columns_json = safe_json(columns_def)

    # Compact record rows (values only, aligned with df.columns); rebuilt into objects
    # client-side to keep the standalone HTML much smaller.
    records_json = safe_json([[row[c] for c in df.columns] for _, row in df.iterrows()])

    # Build column name → HTML render flag mapping
    hyperlink_cols = ['Gene_Symbol', 'UniProt_ID', 'Ensembl_ID', 'GO_Terms_List', 'Canonical_Transcript']
    render_map = {col: (col in hyperlink_cols) for col in df.columns}
    render_map_json = safe_json(render_map)

    # Disease translation map (EN -> ZH), used for search matching in CN mode
    translations_json = safe_json(disease_translations)

    datatables_css = _read_vendor(
        "jquery.dataTables-1.13.7.min.css",
        "https://cdn.datatables.net/1.13.7/css/jquery.dataTables.min.css",
    )
    jquery_js = _read_vendor(
        "jquery-3.7.1.min.js",
        "https://code.jquery.com/jquery-3.7.1.min.js",
    )
    datatables_js = _read_vendor(
        "jquery.dataTables-1.13.7.min.js",
        "https://cdn.datatables.net/1.13.7/js/jquery.dataTables.min.js",
    )

    n_rows = len(df)
    n_cols = len(df.columns)

    # Every column uses the exact same default width (can still be dragged)
    default_widths = {col: 220 for col in df.columns}
    col_widths_json = json.dumps(default_widths, ensure_ascii=False)

    # ------------------------------------------------------------------
    # Chart Studio: offline, vanilla JS + inline SVG charting for the
    # user-selected rows. chart_css / chart_html / chart_js are plain
    # (non-f) strings, so their JS/CSS braces need no doubling.
    # ------------------------------------------------------------------
    chart_css = r"""  /* ---- Chart Studio modal ---- */
  .chart-overlay {
    position: fixed; inset: 0; z-index: 100;
    background: rgba(15, 23, 42, 0.46);
    backdrop-filter: blur(3px); -webkit-backdrop-filter: blur(3px);
    display: flex; align-items: center; justify-content: center; padding: 28px;
  }
  .chart-overlay[hidden] { display: none; }
  .chart-overlay.max { padding: 0; }
  .chart-modal {
    width: min(1480px, 100%); height: min(90vh, 880px);
    background: #fff; border: 1px solid var(--line); border-radius: 20px;
    box-shadow: 0 30px 80px rgba(15, 23, 42, 0.30);
    display: flex; flex-direction: column; overflow: hidden;
  }
  .chart-overlay.max .chart-modal {
    width: 100%; height: 100%; max-height: none; border-radius: 0; border: none;
  }
  .chart-head {
    display: flex; align-items: center; justify-content: space-between;
    gap: 12px; padding: 12px 18px; flex: 0 0 auto;
    border-bottom: 1px solid var(--line);
    background: linear-gradient(135deg, #f8faff 0%, #eef4ff 100%);
  }
  .chart-title { font-size: 16px; font-weight: 800; color: var(--ink); letter-spacing: -0.01em; }
  .chart-sub { font-size: 12px; color: var(--muted); margin-top: 2px; font-weight: 500; }
  .chart-head-actions { display: flex; align-items: center; gap: 8px; flex-shrink: 0; flex-wrap: wrap; justify-content: flex-end; min-width: 0; }
  .chart-lang { display: inline-flex; border: 1px solid var(--line); border-radius: 10px; overflow: hidden; background: #fff; }
  .chart-lang button {
    border: 0; background: transparent; padding: 6px 11px; font-size: 12px; font-weight: 800;
    color: var(--muted); cursor: pointer; font-family: inherit; line-height: 1.2;
  }
  .chart-lang button.active { background: #4f46e5; color: #fff; }
  .chart-icon-btn {
    width: 34px; height: 34px; border-radius: 10px; border: 1px solid var(--line);
    background: #fff; color: #475569; font-size: 15px; line-height: 1;
    cursor: pointer; font-family: inherit; transition: all 0.15s;
  }
  .chart-icon-btn:hover { background: #eef2ff; border-color: #c7d2fe; color: #4338ca; }
  .chart-x {
    width: 34px; height: 34px; border-radius: 10px; border: 1px solid var(--line);
    background: #fff; color: #475569; font-size: 14px; line-height: 1;
    cursor: pointer; font-family: inherit; transition: all 0.15s;
  }
  .chart-x:hover { background: #fee2e2; border-color: #fca5a5; color: #b91c1c; }
  .chart-body { flex: 1 1 auto; display: flex; min-height: 0; position: relative; }
  .chart-controls {
    width: 324px; flex: 0 0 324px; overflow-y: auto;
    border-right: 1px solid var(--line); background: #fafbff;
    padding: 18px;
  }
  .ch-field { display: grid; grid-template-columns: 76px minmax(0, 1fr); align-items: center; gap: 10px; }
  .ch-field + .ch-field { margin-top: 9px; }
  #field-top { grid-template-columns: 1fr 74px; }
  #field-other, #field-display { grid-template-columns: 1fr; }
  .ch-field select { min-width: 0; text-overflow: ellipsis; }
  .ch-field[hidden] { display: none; }
  .ch-field > label {
    font-size: 12px; font-weight: 700; color: var(--muted); padding-left: 2px;
  }
  .ch-field select {
    width: 100%; padding: 8px 10px; border: 1px solid var(--line); border-radius: 10px;
    font-size: 13px; font-weight: 600; font-family: inherit; color: var(--ink);
    background: #fff; outline: none; cursor: pointer;
    transition: border-color 0.15s, box-shadow 0.15s;
  }
  .ch-field select:focus { border-color: #a5b4fc; box-shadow: 0 0 0 3px rgba(99, 102, 241, 0.12); }
  .ch-field select:disabled { background: #f1f5f9; color: #94a3b8; cursor: not-allowed; }
  .ch-field optgroup { font-weight: 800; color: #4338ca; }
  .ch-field-inline { flex-direction: row; align-items: center; }
  .ch-check { display: flex; gap: 8px; align-items: flex-start; font-size: 12.5px; font-weight: 600; color: #334155; cursor: pointer; line-height: 1.4; }
  .ch-check input { width: 15px; height: 15px; margin-top: 2px; accent-color: #4f46e5; flex: 0 0 auto; }
  .ch-field input[type="number"] {
    width: 100%; padding: 8px 10px; border: 1px solid var(--line); border-radius: 10px;
    font-size: 13px; font-weight: 700; font-family: inherit; color: var(--ink);
    background: #fff; outline: none; font-variant-numeric: tabular-nums;
    transition: border-color 0.15s, box-shadow 0.15s;
  }
  .ch-field input[type="number"]:focus { border-color: #a5b4fc; box-shadow: 0 0 0 3px rgba(99, 102, 241, 0.12); }
  .ch-hint { font-size: 11px; line-height: 1.5; color: var(--muted); padding-left: 2px; }
  .ch-axis-head, #lbl-type {
    display: flex; align-items: center; gap: 7px;
    font-size: 13px; font-weight: 700; color: #4338ca; padding: 0;
  }
  .ch-axis-head { margin-bottom: 10px; }
  .ch-axis-head::before, #lbl-type::before {
    content: ''; width: 3px; height: 13px; border-radius: 3px; background: #818cf8;
  }
  .ch-group + .ch-group { margin-top: 16px; padding-top: 15px; border-top: 1px solid #e3e8f2; }
  .ch-group[hidden], .ch-axis-head[hidden] { display: none; }
  .opt-row { display: flex; align-items: center; gap: 8px; padding: 5px 0; font-size: 12.5px; color: #334155; cursor: pointer; }
  .opt-row input[type="checkbox"] { width: 15px; height: 15px; margin: 0; accent-color: var(--primary); cursor: pointer; flex: 0 0 auto; }
  .opt-row label { font-size: 12px; color: var(--muted); cursor: pointer; }
  .opt-row input[type="number"] { flex: 0 0 74px; min-width: 0; margin-left: auto; }
  .ch-note {
    font-size: 11.5px; line-height: 1.6; color: var(--muted);
    background: #eef2ff; border: 1px solid #e0e7ff; border-radius: 10px; padding: 9px 11px;
  }
  .chart-stage {
    flex: 1 1 auto; min-width: 0; min-height: 0; position: relative; overflow: auto;
    padding: 18px 20px 52px;
    display: flex; flex-direction: column; align-items: safe center; justify-content: safe center;
    background: radial-gradient(760px 320px at 92% -12%, #eef2ff 0%, rgba(238,242,255,0) 60%), #ffffff;
  }
  .chart-svg-wrap { width: 100%; margin: auto 0; flex: 0 0 auto; }
  .chart-svg-wrap svg { width: 100%; height: auto; display: block; user-select: none; -webkit-user-select: none; }
  .chart-svg-wrap [data-tip] { cursor: crosshair; }
  .chart-tip {
    position: absolute; z-index: 8; pointer-events: none;
    background: rgba(15, 23, 42, 0.93); color: #f8fafc;
    font-size: 12px; line-height: 1.55; padding: 7px 11px; border-radius: 9px;
    max-width: 330px; box-shadow: 0 10px 28px rgba(15, 23, 42, 0.28);
    word-break: break-word;
  }
  .chart-tip[hidden] { display: none; }
  .chart-tip b { color: #c7d2fe; }
  .chart-empty {
    display: none; max-width: 440px; margin: 70px auto; text-align: center; color: var(--muted);
    font-size: 14px; line-height: 1.7; padding: 40px 20px;
  }
  .chart-empty.show { display: block; }
  .chart-zoombar {
    position: absolute; right: 16px; bottom: 14px; z-index: 7;
    display: flex; align-items: center; gap: 2px;
    background: rgba(255, 255, 255, 0.96); border: 1px solid var(--line); border-radius: 999px;
    padding: 4px; box-shadow: 0 8px 24px rgba(15, 23, 42, 0.16);
  }
  .chart-zoombar button {
    min-width: 30px; height: 28px; border: 0; background: transparent; border-radius: 999px;
    font-size: 14px; font-weight: 800; color: #475569; cursor: pointer; font-family: inherit; padding: 0 9px;
  }
  .chart-zoombar button:hover { background: #eef2ff; color: #4338ca; }
  .chart-zoombar #ch-zoom-val {
    font-size: 11.5px; font-weight: 800; color: var(--muted); min-width: 46px; text-align: center;
    font-variant-numeric: tabular-nums;
  }
  @media (max-width: 860px) {
    .chart-overlay { padding: 8px; }
    .chart-modal { width: 100%; max-width: 100%; height: 96vh; border-radius: 16px; }
    .chart-body { flex-direction: column; }
    .chart-controls {
      width: 100%; flex: 0 0 auto; min-height: 0; max-height: 224px;
      border-right: none; border-bottom: 1px solid var(--line);
    }
    .chart-stage { flex: 1 1 0; padding: 12px 12px 50px; }
    .chart-head { padding: 10px 12px; flex-wrap: wrap; row-gap: 8px; }
    .chart-head > div:first-child { min-width: 0; flex: 1 1 100%; }
    .chart-head-actions { flex: 1 1 100%; justify-content: flex-start; gap: 6px; }
    .chart-head-actions #chart-png { margin-left: auto; }
    .chart-sub { max-width: 100%; overflow: hidden; text-overflow: ellipsis; white-space: nowrap; }
    .chart-lang button { padding: 6px 8px; }
    #chart-png { padding: 8px 12px; }
  }
  @media (max-width: 480px) {
    .chart-overlay { padding: 0; }
    .chart-modal { height: 100vh; border-radius: 0; }
    .chart-head { padding: 9px 10px; }
    .chart-lang button { padding: 6px 7px; font-size: 11.5px; }
    #chart-png { padding: 8px 10px; font-size: 12.5px; }
    .chart-icon-btn, .chart-x { width: 32px; height: 32px; }
    .chart-stage { padding: 10px 8px 48px; }
    .chart-zoombar { right: 8px; bottom: 10px; }
  }
"""

    chart_html = r"""<div class="chart-overlay" id="chart-overlay" hidden>
  <div class="chart-modal" id="chart-modal" role="dialog" aria-modal="true" aria-labelledby="chart-title">
    <div class="chart-head">
      <div class="chart-title-wrap">
        <div class="chart-title" id="chart-title">Chart Studio</div>
        <div class="chart-sub" id="chart-sub"></div>
      </div>
      <div class="chart-head-actions">
        <div class="chart-lang" id="chart-lang" role="group" aria-label="Language">
          <button type="button" id="ch-lang-en">EN</button>
          <button type="button" id="ch-lang-cn">中文</button>
        </div>
        <button id="chart-png" class="tool-btn primary" type="button">Download PNG</button>
        <button id="chart-fullscreen" class="chart-icon-btn" type="button">&#9974;</button>
        <button id="chart-close" class="chart-x" type="button" aria-label="Close">&#10005;</button>
      </div>
    </div>
    <div class="chart-body" id="chart-body">
      <div class="chart-controls">
        <div class="ch-group" id="grp-type">
          <div class="ch-field" id="field-type">
            <label id="lbl-type" for="ch-type">Chart type</label>
            <select id="ch-type"></select>
          </div>
        </div>

        <div class="ch-group" id="grp-x">
          <div class="ch-axis-head" id="axis-head-x" hidden><span id="axis-head-x-t">X axis</span></div>
          <div class="ch-field" id="field-xcat">
            <label id="lbl-xcat" for="ch-xcat">X axis · category data</label>
            <select id="ch-xcat"></select>
          </div>
          <div class="ch-field" id="field-sort">
            <label id="lbl-sort" for="ch-sort">Category arrangement</label>
            <select id="ch-sort"></select>
          </div>
          <div class="ch-field" id="field-top">
            <label id="lbl-top" for="ch-top">Max categories (0 = all)</label>
            <input type="number" id="ch-top" min="0" step="1" value="0" inputmode="numeric">
          </div>
          <div class="ch-field" id="field-other">
            <label class="ch-check" for="ch-other">
              <input type="checkbox" id="ch-other">
              <span id="lbl-other">Merge remaining categories into &ldquo;Other&rdquo;</span>
            </label>
          </div>
        </div>

        <div class="ch-group" id="grp-y">
          <div class="ch-axis-head" id="axis-head-y" hidden><span id="axis-head-y-t">Y axis</span></div>
          <div class="ch-field" id="field-ycol">
            <label id="lbl-ycol" for="ch-ycol">Data</label>
            <select id="ch-ycol"></select>
          </div>
          <div class="ch-field" id="field-agg">
            <label id="lbl-agg" for="ch-agg">Measure</label>
            <select id="ch-agg"></select>
          </div>
        </div>

        <div class="ch-group" id="grp-o">
          <div class="ch-axis-head" id="axis-head-o" hidden><span id="axis-head-o-t">Other</span></div>
          <div class="ch-field" id="field-display">
            <div id="display-bar">
              <label class="opt-row"><input type="checkbox" id="ch-all-x-labels" checked> <span id="lbl-all-x-labels">Show all X-axis labels</span></label>
              <label class="opt-row"><input type="checkbox" id="ch-bar-values" checked> <span id="lbl-bar-values">Show bar values</span></label>
            </div>
            <div id="display-pie" hidden>
              <label class="opt-row"><input type="checkbox" id="ch-legend-all" checked> <span id="lbl-legend-all">Legend shows all labels, values and shares</span></label>
              <label class="opt-row"><input type="checkbox" id="ch-slice-labels" checked> <span id="lbl-slice-labels">Show default slice labels and shares</span></label>
              <div class="opt-row">
                <label for="ch-label-min"><span id="lbl-label-min">Min angle to show labels (1–360°)</span></label>
                <input type="number" id="ch-label-min" min="1" max="360" step="1" value="18" inputmode="numeric">
              </div>
            </div>
          </div>
        </div>

        <!-- Controls for other chart types (currently not offered; retained with the dormant renderers) -->
        <div class="ch-field" id="field-ycat" hidden>
          <label id="lbl-ycat" for="ch-ycat">Second category axis</label>
          <select id="ch-ycat"></select>
        </div>
        <div class="ch-field" id="field-xnum" hidden>
          <label id="lbl-xnum" for="ch-xnum">X numeric column</label>
          <select id="ch-xnum"></select>
        </div>
        <div class="ch-field" id="field-ynum" hidden>
          <label id="lbl-ynum" for="ch-ynum">Y numeric column</label>
          <select id="ch-ynum"></select>
        </div>
        <div class="ch-field" id="field-color" hidden>
          <label id="lbl-color" for="ch-color">Color grouping (optional)</label>
          <select id="ch-color"></select>
        </div>
        <div class="ch-field" id="field-sort-x" hidden>
          <label id="lbl-sort-x" for="ch-sort-x">X category order</label>
          <select id="ch-sort-x"></select>
        </div>
        <div class="ch-field" id="field-sort-y" hidden>
          <label id="lbl-sort-y" for="ch-sort-y">Y category order</label>
          <select id="ch-sort-y"></select>
        </div>
        <div class="ch-field" id="field-bins" hidden>
          <label id="lbl-bins" for="ch-bins">Histogram bins</label>
          <select id="ch-bins"></select>
        </div>
        <div class="ch-field" id="field-top-x" hidden>
          <label id="lbl-top-x" for="ch-top-x">Top N X categories (0 = all)</label>
          <select id="ch-top-x"></select>
        </div>
        <div class="ch-field" id="field-top-y" hidden>
          <label id="lbl-top-y" for="ch-top-y">Top N Y categories (0 = all)</label>
          <select id="ch-top-y"></select>
        </div>

        <div class="ch-note" id="ch-note"></div>
      </div>

      <div class="chart-stage" id="chart-stage">
        <div class="chart-svg-wrap" id="chart-svg-wrap"></div>
        <div class="chart-empty" id="chart-empty"></div>
        <div class="chart-tip" id="chart-tip" hidden></div>
      </div>

      <div class="chart-zoombar" id="chart-zoombar">
        <button type="button" id="ch-zoom-out" title="Zoom out">&#8722;</button>
        <span id="ch-zoom-val">100%</span>
        <button type="button" id="ch-zoom-in" title="Zoom in">+</button>
        <button type="button" id="ch-zoom-fit" title="Fit chart to area">Fit</button>
      </div>
    </div>
  </div>
</div>
"""

    chart_js = r"""(function () {
  'use strict';

  function __chartBoot() {
  if (!window.__chartApi) return;

  var SVGNS = 'http://www.w3.org/2000/svg';
  var W = 1200, H = 560;
  var PALETTE = ['#4f46e5', '#0ea5e9', '#10b981', '#f59e0b', '#ef4444', '#ec4899',
                 '#8b5cf6', '#14b8a6', '#84cc16', '#f97316', '#6366f1', '#64748b'];
  // Pick black or white text so in-slice labels stay readable on any fill.
  function contrastInk(hex) {
    var h = String(hex).replace('#', '');
    if (h.length === 3) h = h[0] + h[0] + h[1] + h[1] + h[2] + h[2];
    var r = parseInt(h.substr(0, 2), 16) / 255;
    var g = parseInt(h.substr(2, 2), 16) / 255;
    var b = parseInt(h.substr(4, 2), 16) / 255;
    function lin(c) { return c <= 0.03928 ? c / 12.92 : Math.pow((c + 0.055) / 1.055, 2.4); }
    var lum = 0.2126 * lin(r) + 0.7152 * lin(g) + 0.0722 * lin(b);
    return lum > 0.42 ? '#111827' : '#ffffff';
  }
  // Columns that must be treated as categories even though most values are numeric
  var FORCE_CAT = { Chromosome: 1, Strand: 1, Has_Disease: 1, Assembly: 1, Source: 1 };
  var FORCE_NUM = { Start: 1, End: 1, GO_Terms_Count: 1, BP_Count: 1,
                    MF_Count: 1, CC_Count: 1, Disease_Count: 1, PMID_Count: 1 };
  // Columns whose cells contain multiple delimiter-separated values
  var MULTI = { GO_Terms_List: 1, Diseases_List: 1, Diseases_List_CN: 1 };
  // Display-only translation of known coded category values
  var VALUE_I18N = { Has_Disease: { Yes: '有', No: '无' } };

  var BLANK = '__BLANK__', OTHER = '__OTHER__', NONE = '__none__';
  var DEFAULT_LABEL_ANGLE = 18;

  var overlay = document.getElementById('chart-overlay');
  var modal   = document.getElementById('chart-modal');
  var stage   = document.getElementById('chart-stage');
  var wrap    = document.getElementById('chart-svg-wrap');
  var tip     = document.getElementById('chart-tip');
  var emptyBox= document.getElementById('chart-empty');
  var sub     = document.getElementById('chart-sub');
  if (!overlay || !wrap || !stage) return;

  var ui = {
    type:    document.getElementById('ch-type'),
    xcat:    document.getElementById('ch-xcat'),
    ycat:    document.getElementById('ch-ycat'),
    xnum:    document.getElementById('ch-xnum'),
    ynum:    document.getElementById('ch-ynum'),
    color:   document.getElementById('ch-color'),
    allXLabels: document.getElementById('ch-all-x-labels'),
    barValues: document.getElementById('ch-bar-values'),
    legendAll: document.getElementById('ch-legend-all'),
    sliceLabels: document.getElementById('ch-slice-labels'),
    labelMin: document.getElementById('ch-label-min'),
    ycol:    document.getElementById('ch-ycol'),
    agg:     document.getElementById('ch-agg'),
    sort:    document.getElementById('ch-sort'),
    sortX:   document.getElementById('ch-sort-x'),
    sortY:   document.getElementById('ch-sort-y'),
    other:   document.getElementById('ch-other'),
    bins:    document.getElementById('ch-bins'),
    top:     document.getElementById('ch-top'),
    topX:    document.getElementById('ch-top-x'),
    topY:    document.getElementById('ch-top-y')
  };
  var field = {};
  ['type','xcat','ycat','xnum','ynum','color','ycol','agg','sort','sort-x','sort-y',
   'other','bins','top','top-x','top-y','display'].forEach(function (id) {
    field[id] = document.getElementById('field-' + id);
  });
  var axisHeadX = document.getElementById('axis-head-x');
  var axisHeadY = document.getElementById('axis-head-y');
  var axisHeadO = document.getElementById('axis-head-o');
  var zoomVal = document.getElementById('ch-zoom-val');

  // ---------------- i18n ----------------
  var DICT = {
    title:      { en: 'Chart Studio', cn: '绘图工作台' },
    png:        { en: 'Download PNG', cn: '下载 PNG' },
    close:      { en: 'Close', cn: '关闭' },
    fullscreen: { en: 'Toggle full screen', cn: '全屏切换' },
    zoomIn:     { en: 'Zoom in', cn: '放大' },
    zoomOut:    { en: 'Zoom out', cn: '缩小' },
    zoomFit:    { en: 'Fit', cn: '适应' },
    chartType:  { en: 'Chart type', cn: '图表类型' },
    lblXCat:    { en: 'Category axis (X)', cn: '分类轴（横轴 X）' },
    lblXCatBar: { en: 'Category data for the X axis (e.g. Chromosome)', cn: 'X 轴类别数据（如染色体）' },
    lblYCatH:   { en: 'Category axis (Y, labels on the left)', cn: '分类轴（纵轴 Y，标签在左侧）' },
    lblYCat2:   { en: 'Second category axis (Y)', cn: '第二个分类轴（纵轴 Y）' },
    lblXNum:    { en: 'Numeric column (X)', cn: '数值列（横轴 X）' },
    lblYNum:    { en: 'Numeric column (Y)', cn: '数值列（纵轴 Y）' },
    lblColor:   { en: 'Color grouping (optional)', cn: '颜色分组（可选分类列）' },
    colorNone:  { en: 'None (single color)', cn: '不分组（单色）' },
    axisXHead:  { en: 'X AXIS · DATA & ORDER', cn: 'X 轴 · 数据与顺序' },
    axisYHead:  { en: 'Y AXIS · DATA & MEASURE', cn: 'Y 轴 · 数据与指标' },
    lblData:    { en: 'Data', cn: '数据' },
    lblOrder:   { en: 'Order', cn: '顺序' },
    lblAgg:     { en: 'Measure', cn: '指标' },
    lblMeasure: { en: 'Value / measure (Y)', cn: '数值 / 度量（纵轴 Y）' },
    lblMeasureBar: { en: 'Y-axis measure: record count / total / average', cn: 'Y 轴计算指标：记录数 / 总数 / 平均值' },
    lblMeasureH:{ en: 'Value / measure (X)', cn: '数值 / 度量（横轴 X）' },
    lblMeasureHeat: { en: 'Cell measure', cn: '色块度量' },
    lblSort:    { en: 'Sort order', cn: '排列顺序' },
    lblSortBar: { en: 'X-axis category arrangement', cn: 'X 轴类别的排列方式' },
    lblSortX:   { en: 'X category order', cn: 'X 轴类别顺序' },
    lblSortY:   { en: 'Y category order', cn: 'Y 轴类别顺序' },
    sortN:      { en: 'Default', cn: '默认' },
    sortVD:     { en: 'By Y value: high → low', cn: '按 Y 轴指标值：从高到低' },
    sortVA:     { en: 'By Y value: low → high', cn: '按 Y 轴指标值：从低到高' },
    sortNA:     { en: 'By category name: A → Z', cn: '按类别名称：A → Z' },
    sortND:     { en: 'By category name: Z → A', cn: '按类别名称：Z → A' },
    sortTD:     { en: 'Total: high → low', cn: '按合计：从高到低' },
    sortTA:     { en: 'Total: low → high', cn: '按合计：从低到高' },
    mergeOther: { en: 'Merge remaining categories into “Other”', cn: '将剩余类别合并为「其他」' },
    lblBins:    { en: 'Number of bins', cn: '分箱数量' },
    lblTop:     { en: 'Max categories (0 = all)', cn: '最多类别数（0 = 全部）' },
    lblTopX:    { en: 'Top N X categories (0 = all)', cn: 'X 轴 Top N（0 = 全部）' },
    lblTopY:    { en: 'Top N Y categories (0 = all)', cn: 'Y 轴 Top N（0 = 全部）' },
    allN:       { en: '0 · All', cn: '0 · 全部' },
    blank:      { en: 'Blank', cn: '空值' },
    other:      { en: 'Other', cn: '其他' },
    metricCount:{ en: 'Record count (each row = 1)', cn: '记录数（每行计 1）' },
    optSum:     { en: 'Sum of numeric column', cn: '数值列求和' },
    optAvg:     { en: 'Mean of numeric column', cn: '数值列平均值' },
    mCount:     { en: 'Rows', cn: '行数' },
    mSum:       { en: 'Total', cn: '总和' },
    mAvg:       { en: 'Average', cn: '平均值' },
    rows:       { en: 'rows: ', cn: '行数：' },
    count:      { en: 'count: ', cn: '数量：' },
    sampled:    { en: 'Sampled {n} points', cn: '已抽样显示 {n} 个点' },
    noDataCat:  { en: 'No data to plot for the selected column.', cn: '所选分类列没有可绘制的数据。' },
    noDataNum:  { en: 'The selected column has no numeric values.', cn: '所选数值列没有可绘制的数值。' },
    noDataXY:   { en: 'No rows contain numeric values in both axis columns.', cn: '没有行在两个轴列上均为数值。' },
    renderErr:  { en: 'Cannot render chart: ', cn: '绘图失败：' },
    alertSelect:{ en: 'Please select at least one row to chart first (use the header checkbox to select all filtered rows).',
                  cn: '请先勾选要绘图的行（可点击表头全选框，选中当前筛选结果的全部行）。' },
    allData: { en: 'All data', cn: '全数据' },
    lblLabelMin: { en: 'Min angle to show labels (1–360°)', cn: '显示标签的最小角度（1–360°）' },
    legendAll: { en: 'Legend shows all labels, values and shares', cn: '图例显示所有标签及数值占比' },
    sliceLabels: { en: 'Show default slice labels and shares', cn: '扇区显示默认标签和数值占比' },
    otherHead: { en: 'Other', cn: '其他设置' },
    allXLabels: { en: 'Show all X-axis labels', cn: '显示所有横轴坐标标签' },
    barValues: { en: 'Show bar values', cn: '显示每个柱子的数值' },
    noteBarH:   { en: 'Same data options as the vertical bar chart; long category names are shown on the left.',
                  cn: '数据选项与纵向柱状图相同；长类别名显示在左侧。' },
    noteHist:   { en: 'Distribution of one numeric column across selected rows, split into equal-width bins (integer columns use integer bins).',
                  cn: '单个数值列在勾选行中的等宽分箱分布（整数列自动按整数分箱）。' },
    noteScatter:{ en: 'One point per selected gene; both axes must be numeric. Optionally color points by a category column.',
                  cn: '每个勾选基因一个点，两轴均需为数值列；可选一个分类列进行颜色分组。' },
    noteHeat:   { en: 'Cell color and number are the chosen measure for each pair of X/Y categories. Each axis has its own order and Top N.',
                  cn: '每个色块的颜色与数字为 X/Y 两个分类组合的所选度量；两个轴可分别设置顺序与 Top N。' },
    capNote:    { en: 'Too many categories — showing top {shown} of {total}; tail merged into “Other” (use Top N to tune).',
                  cn: '类别过多，仅显示前 {shown} / {total} 项，尾部已合并为「其他」（可用 Top N 调整）。' },
    capNoteSlice:{ en: 'Too many categories — showing first {shown} of {total}. Use Top N or tick “Merge remaining categories into Other”.',
                   cn: '类别过多，仅显示前 {shown} / {total} 项；可用 Top N，或勾选「将剩余类别合并为其他」。' },
    capNoteHeat:{ en: 'Too many categories on {axis} axis — showing first {shown} of {total} (use Top N to tune).',
                  cn: '{axis}轴类别过多，仅显示前 {shown} / {total} 项（可用 Top N 调整）。' }
  };
  // Only the vertical bar chart and pie chart are offered in the UI.
  // The other renderers (bar-h/hist/scatter/heat) remain in code but are unreachable.
  var TYPES = [
    { v: 'bar-v',   en: 'Vertical bar chart',        cn: '纵向柱状图' },
    { v: 'pie',     en: 'Pie chart',                 cn: '饼图' }
  ];

  // X-axis "Data" picker excludes IDs, free-text and long multi-value columns.
  var X_DATA_EXCLUDE = {
    Gene_Symbol: 1, Gene_Name: 1, UniProt_ID: 1, Ensembl_ID: 1,
    GO_Terms_List: 1, Diseases_List: 1, Diseases_List_CN: 1,
    Canonical_Transcript: 1, Assembly: 1, Resolved_Symbol: 1
  };
  // Coordinate columns are excluded from the Y-axis "Data" picker.
  var Y_DATA_EXCLUDE = { Start: 1, End: 1 };

  var state = {
    type: 'bar-v', xcat: '', ycat: '', xnum: '', ynum: '', color: NONE,
    allXLabels: true, barValues: true,
    legendAll: true, sliceLabels: true,
    labelMin: 18,
    labelCustom: false,
    agg: 'count', ycol: '', metric: '__count__',
    sort: 'natural', sortX: 'total-desc', sortY: 'total-desc',
    mergeOther: false, bins: 20, topn: 0, topX: 15, topY: 15,
    zoom: 1
  };
  var numCols = [], catCols = [], yNumCols = [], xCatCols = [];

  function api() { return window.__chartApi; }
  function lang() { return api().getLang(); }
  function t(key, arg) {
    var d = DICT[key];
    var s = d ? (lang() === 'cn' ? d.cn : d.en) : key;
    if (arg !== undefined && arg !== null) {
      if (typeof arg === 'object') {
        Object.keys(arg).forEach(function (k) { s = s.replace('{' + k + '}', arg[k]); });
      } else if (s.indexOf('{n}') !== -1) {
        s = s.replace('{n}', arg);
      }
    }
    return s;
  }
  function typeName(v) {
    for (var i = 0; i < TYPES.length; i++) if (TYPES[i].v === v) return lang() === 'cn' ? TYPES[i].cn : TYPES[i].en;
    return v;
  }
  function esc(s) {
    return String(s == null ? '' : s)
      .replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;')
      .replace(/"/g, '&quot;');
  }
  function colLabel(name) {
    if (name === '__count__') return t('mCount');
    var cols = api().getCols();
    for (var i = 0; i < cols.length; i++) {
      if (cols[i].data === name) return lang() === 'cn' ? (cols[i].title_cn || cols[i].title) : cols[i].title;
    }
    return name;
  }
  function dispKey(col, key) {
    if (key === BLANK) return t('blank');
    if (key === OTHER) return t('other');
    if (col && VALUE_I18N[col] && lang() === 'cn' && VALUE_I18N[col][key]) return VALUE_I18N[col][key];
    return key;
  }
  function toNum(v) {
    if (v === null || v === undefined) return NaN;
    var s = String(v).replace(/,/g, '').trim();
    if (s === '') return NaN;
    var n = Number(s);
    return isFinite(n) ? n : NaN;
  }

  // ---------------- column typing ----------------
  function classify() {
    var cols = api().getCols();
    var rows = api().getSelected();
    numCols = []; catCols = []; yNumCols = []; xCatCols = [];
    cols.forEach(function (c) {
      var name = c.data;
      if (FORCE_CAT[name]) { catCols.push(name); return; }
      if (FORCE_NUM[name]) { numCols.push(name); return; }
      var n = 0, ok = 0;
      for (var i = 0; i < rows.length && n < 400; i++) {
        var v = rows[i][name];
        if (v === '' || v === null || v === undefined) continue;
        n++;
        if (!isNaN(toNum(v))) ok++;
      }
      if (n > 0 && ok / n >= 0.9) numCols.push(name); else catCols.push(name);
    });
    yNumCols = numCols.filter(function (n) { return !Y_DATA_EXCLUDE[n]; });
    xCatCols = catCols.filter(function (n) { return !X_DATA_EXCLUDE[n]; });
  }
  function pick(list, preferred) {
    for (var i = 0; i < preferred.length; i++) if (list.indexOf(preferred[i]) !== -1) return preferred[i];
    return list.length ? list[0] : '';
  }
  function populate(sel, items, current) {
    sel.innerHTML = '';
    items.forEach(function (it) {
      var o = document.createElement('option');
      o.value = it.v; o.textContent = it.t;
      sel.appendChild(o);
    });
    var want = current || sel.value;
    if (want && items.some(function (i) { return i.v === want; })) sel.value = want;
    else if (items.length) sel.value = items[0].v;
    return sel.value;
  }
  function colItems(list) {
    return list.map(function (n) { return { v: n, t: colLabel(n) }; });
  }
  function topItems() {
    return [5, 10, 15, 20, 30, 50, 0].map(function (n) {
      return { v: String(n), t: n === 0 ? t('allN') : String(n) };
    });
  }
  function sortItems(heat) {
    if (heat) {
      return [{ v: 'total-desc', t: t('sortTD') }, { v: 'total-asc', t: t('sortTA') },
              { v: 'name-asc', t: t('sortNA') }, { v: 'name-desc', t: t('sortND') }];
    }
    return [{ v: 'natural', t: t('sortN') },
            { v: 'value-desc', t: t('sortVD') }, { v: 'value-asc', t: t('sortVA') },
            { v: 'name-asc', t: t('sortNA') }, { v: 'name-desc', t: t('sortND') }];
  }
  function buildTypeOptions() {
    ui.type.innerHTML = '';
    TYPES.forEach(function (d) {
      var o = document.createElement('option');
      o.value = d.v; o.textContent = lang() === 'cn' ? d.cn : d.en;
      ui.type.appendChild(o);
    });
    ui.type.value = state.type;
  }
  function aggItems() {
    if (state.ycol === '__count__') return [{ v: 'count', t: t('mCount') }];
    return [
      { v: 'count', t: t('mCount') },
      { v: 'sum',   t: t('mSum') },
      { v: 'avg',   t: t('mAvg') }
    ];
  }
  // The renderers still consume the composite "agg::Column" spec; compose it
  // from the two independent controls so rendering has one authority.
  function yDataItems() {
    return [{ v: '__count__', t: t('allData') }].concat(colItems(yNumCols));
  }
  function composeMetric() {
    if (state.ycol === '__count__' || !state.ycol) return '__count__';
    return state.agg + '::' + state.ycol;
  }
  function syncAggControl() {
    state.agg = populate(ui.agg, aggItems(), state.agg || 'count');
    ui.agg.disabled = state.ycol === '__count__';
  }
  function buildYControls() {
    if (!state.ycol || (state.ycol !== '__count__' && yNumCols.indexOf(state.ycol) === -1)) {
      state.ycol = '__count__';
    }
    state.ycol = populate(ui.ycol, yDataItems(), state.ycol);
    syncAggControl();
    state.metric = composeMetric();
  }
  function parseMetric(v) {
    v = v || '__count__';
    if (v === '__count__' || v === 'count') return { agg: 'count', col: '' };
    var i = v.indexOf('::');
    return { agg: v.slice(0, i), col: v.slice(i + 2) };
  }
  function metricLabel(spec) {
    spec = spec || parseMetric(state.metric);
    var sep = lang() === 'cn' ? '' : ' ';
    if (spec.agg === 'count') {
      return (spec.col ? colLabel(spec.col) : t('allData')) + sep + t('mCount');
    }
    return colLabel(spec.col) + sep + t(spec.agg === 'sum' ? 'mSum' : 'mAvg');
  }

  // ---------------- form build / language ----------------
  function buildForm() {
    classify();
    if (!state.xcat || X_DATA_EXCLUDE[state.xcat]) {
      state.xcat = pick(xCatCols, ['Chromosome', 'Gene_Type', 'Has_Disease', 'Strand', 'Source', 'Confidence_Max']);
    }
    if (!state.ycat) {
      var yp = pick(catCols, ['Gene_Type', 'Chromosome', 'Strand']);
      if (yp === state.xcat) {
        yp = '';
        for (var i = 0; i < catCols.length; i++) if (catCols[i] !== state.xcat) { yp = catCols[i]; break; }
      }
      state.ycat = yp;
    }
    if (!state.xnum) state.xnum = pick(numCols, ['GO_Terms_Count', 'Disease_Count', 'Start']);
    if (!state.ynum) state.ynum = pick(numCols, ['Disease_Count', 'GO_Terms_Count', 'BP_Count']);
    refreshAll();
  }

  function refreshAll() {
    buildTypeOptions();
    state.xcat = populate(ui.xcat, colItems(xCatCols), state.xcat);
    state.ycat = populate(ui.ycat, colItems(catCols), state.ycat);
    state.xnum = populate(ui.xnum, colItems(numCols), state.xnum);
    state.ynum = populate(ui.ynum, colItems(numCols), state.ynum);
    state.color = populate(ui.color,
      [{ v: NONE, t: t('colorNone') }].concat(colItems(catCols)), state.color || NONE);
    buildYControls();
    state.sort  = populate(ui.sort,  sortItems(false), state.sort);
    state.sortX = populate(ui.sortX, sortItems(true),  state.sortX);
    state.sortY = populate(ui.sortY, sortItems(true),  state.sortY);
    state.bins  = parseInt(populate(ui.bins, [10, 15, 20, 30, 40, 50].map(function (n) {
      return { v: String(n), t: String(n) };
    }), String(state.bins)), 10) || 20;
    ui.top.value = String(state.topn || 0);
    state.topX = parseInt(populate(ui.topX, topItems(), String(state.topX)), 10);
    state.topY = parseInt(populate(ui.topY, topItems(), String(state.topY)), 10);
    ui.other.checked = !!state.mergeOther;
    ui.labelMin.value = String(Math.min(360, Math.max(1, state.labelMin || DEFAULT_LABEL_ANGLE)));
    ui.legendAll.checked = state.legendAll;
    ui.sliceLabels.checked = state.sliceLabels;
    ui.allXLabels.checked = state.allXLabels;
    ui.barValues.checked = state.barValues;
    applyLanguage();
  }

  function applyLanguage() {
    document.getElementById('chart-title').textContent = t('title');
    document.getElementById('chart-png').textContent = t('png');
    document.getElementById('chart-close').setAttribute('aria-label', t('close'));
    document.getElementById('chart-fullscreen').title = t('fullscreen');
    document.getElementById('ch-zoom-in').title = t('zoomIn');
    document.getElementById('ch-zoom-out').title = t('zoomOut');
    document.getElementById('ch-zoom-fit').textContent = t('zoomFit');
    document.getElementById('ch-lang-en').classList.toggle('active', lang() === 'en');
    document.getElementById('ch-lang-cn').classList.toggle('active', lang() === 'cn');

    document.getElementById('lbl-all-x-labels').textContent = t('allXLabels');
    document.getElementById('lbl-bar-values').textContent = t('barValues');
    document.getElementById('lbl-type').textContent = t('chartType');
    document.getElementById('axis-head-x-t').textContent = t('axisXHead');
    document.getElementById('axis-head-y-t').textContent = t('axisYHead');
    document.getElementById('lbl-xcat').textContent = t('lblData');
    document.getElementById('lbl-ycol').textContent = t('lblData');
    document.getElementById('lbl-agg').textContent = t('lblAgg');
    document.getElementById('lbl-ycat').textContent = t('lblYCat2');
    document.getElementById('lbl-xnum').textContent = t('lblXNum');
    document.getElementById('lbl-ynum').textContent = t('lblYNum');
    document.getElementById('lbl-color').textContent = t('lblColor');
    document.getElementById('lbl-sort').textContent = t('lblOrder');
    document.getElementById('lbl-sort-x').textContent = t('lblSortX');
    document.getElementById('lbl-sort-y').textContent = t('lblSortY');
    document.getElementById('lbl-other').textContent = t('mergeOther');
    document.getElementById('lbl-bins').textContent = t('lblBins');
    document.getElementById('lbl-top').textContent = t('lblTop');
    document.getElementById('lbl-top-x').textContent = t('lblTopX');
    document.getElementById('lbl-top-y').textContent = t('lblTopY');
    document.getElementById('axis-head-o-t').textContent = t('otherHead');
    document.getElementById('lbl-legend-all').textContent = t('legendAll');
    document.getElementById('lbl-slice-labels').textContent = t('sliceLabels');
    document.getElementById('lbl-label-min').textContent = t('lblLabelMin');

    // Rebuild option text in the new language while preserving selections
    buildTypeOptions();
    state.ycol = populate(ui.ycol, yDataItems(), state.ycol);
    syncAggControl();
    populate(ui.sort,  sortItems(false), state.sort);
    populate(ui.sortX, sortItems(true), state.sortX);
    populate(ui.sortY, sortItems(true), state.sortY);
    populate(ui.topX, topItems(), String(state.topX));
    populate(ui.topY, topItems(), String(state.topY));

    syncVisibility();
  }

  function syncVisibility() {
    var ty = state.type;
    function show(id, on) { field[id].hidden = !on; }
    show('type', true);
    show('xcat', ty === 'bar-v' || ty === 'bar-h' || ty === 'pie' || ty === 'heat');
    show('ycat', ty === 'heat');
    show('xnum', ty === 'hist' || ty === 'scatter');
    show('ynum', ty === 'scatter');
    show('color', ty === 'scatter');
    show('ycol', ty === 'bar-v' || ty === 'bar-h' || ty === 'pie' || ty === 'heat');
    show('agg',  ty === 'bar-v' || ty === 'bar-h' || ty === 'pie' || ty === 'heat');
    show('sort', ty === 'bar-v' || ty === 'bar-h' || ty === 'pie');
    show('sort-x', ty === 'heat');
    show('sort-y', ty === 'heat');
    show('other', ty === 'bar-v' || ty === 'bar-h' || ty === 'pie');
    show('bins', ty === 'hist');
    show('top', ty === 'bar-v' || ty === 'bar-h' || ty === 'pie');
    show('top-x', ty === 'heat');
    show('top-y', ty === 'heat');

    // Grouped cards: type / X axis / Y axis / Other stay clearly separated
    var xLike = (ty === 'bar-v' || ty === 'bar-h' || ty === 'pie' || ty === 'heat');
    var yLike = (ty === 'bar-v' || ty === 'bar-h' || ty === 'pie' || ty === 'heat' || ty === 'scatter');
    var oLike = (ty === 'bar-v' || ty === 'pie');
    document.getElementById('grp-x').hidden = !xLike;
    document.getElementById('grp-y').hidden = !yLike;
    document.getElementById('grp-o').hidden = !oLike;
    axisHeadX.hidden = !xLike;
    axisHeadY.hidden = !yLike;
    axisHeadO.hidden = !oLike;
    field.display.hidden = !oLike;
    document.getElementById('display-bar').hidden = ty !== 'bar-v';
    document.getElementById('display-pie').hidden = ty !== 'pie';

    var note = document.getElementById('ch-note');
    var noteKey = ({ 'bar-h': 'BarH', hist: 'Hist', scatter: 'Scatter', heat: 'Heat' }[ty]);
    note.hidden = !noteKey;
    note.textContent = noteKey ? t('note' + noteKey) : '';
  }

  function readControls() {
    state.type = ui.type.value;
    state.xcat = ui.xcat.value;
    state.ycat = ui.ycat.value;
    state.xnum = ui.xnum.value;
    state.ynum = ui.ynum.value;
    state.color = ui.color.value || NONE;
    state.ycol = ui.ycol.value;
    state.agg = ui.agg.value;
    state.metric = composeMetric();
    state.sort = ui.sort.value;
    state.sortX = ui.sortX.value;
    state.sortY = ui.sortY.value;
    state.allXLabels = ui.allXLabels.checked;
    state.barValues = ui.barValues.checked;
    state.mergeOther = ui.other.checked;
    state.legendAll = ui.legendAll.checked;
    state.sliceLabels = ui.sliceLabels.checked;
    var rawMin = parseInt(ui.labelMin.value, 10);
    state.labelMin = Math.min(360, Math.max(1, isNaN(rawMin) ? DEFAULT_LABEL_ANGLE : rawMin));
    state.bins = parseInt(ui.bins.value, 10) || 20;
    state.topn = Math.max(0, parseInt(ui.top.value, 10) || 0);
    state.topX = parseInt(ui.topX.value, 10) || 0;
    state.topY = parseInt(ui.topY.value, 10) || 0;
  }

  // ---------------- data aggregation ----------------
  function catsOf(row, col) {
    var raw = row[col];
    var empty = raw === null || raw === undefined || String(raw).trim() === '';
    if (MULTI[col]) {
      // List columns are ';'-separated; item names themselves may contain commas.
      if (empty) return [];
      return String(raw).split(/[;；\r\n]+/).map(function (x) { return x.trim(); }).filter(Boolean);
    }
    if (empty) return [BLANK];
    return [String(raw).trim()];
  }
  function newAcc() { return { n: 0, cn: 0, sum: 0 }; }
  function accAdd(e, mv) {
    e.n += 1;
    // cn counts numeric (non-blank) values only, so averages ignore missing data
    // instead of treating blank cells as zero.
    if (!isNaN(mv)) { e.sum += mv; e.cn += 1; }
  }
  function accValue(e, agg) {
    if (agg === 'sum') return e.sum;
    if (agg === 'avg') return e.cn ? e.sum / e.cn : 0;
    return e.n;
  }
  function aggregateCat(rows, catCol, spec) {
    var m = new Map();
    rows.forEach(function (r) {
      var cats = catsOf(r, catCol);
      var mv = spec.agg === 'count' ? 1 : toNum(r[spec.col]);
      cats.forEach(function (c) {
        var e = m.get(c) || newAcc();
        accAdd(e, mv);
        m.set(c, e);
      });
    });
    var arr = [];
    m.forEach(function (e, c) { arr.push({ key: c, n: e.n, value: accValue(e, spec.agg) }); });
    return arr;
  }
  function aggregatePairs(rows, xk, yk, spec) {
    var pair = new Map(), xTot = new Map(), yTot = new Map();
    rows.forEach(function (r) {
      var xs = catsOf(r, xk), ys = catsOf(r, yk);
      var mv = spec.agg === 'count' ? 1 : toNum(r[spec.col]);
      xs.forEach(function (x) {
        var xe = xTot.get(x) || newAcc(); accAdd(xe, mv); xTot.set(x, xe);
        ys.forEach(function (y) {
          var ye = yTot.get(y) || newAcc(); accAdd(ye, mv); yTot.set(y, ye);
          var key = x + '||' + y;
          var pe = pair.get(key) || newAcc(); accAdd(pe, mv); pair.set(key, pe);
        });
      });
    });
    function finish(m) {
      var out = new Map();
      m.forEach(function (e, k) { out.set(k, { n: e.n, sum: e.sum, value: accValue(e, spec.agg) }); });
      return out;
    }
    return { pair: finish(pair), xTot: finish(xTot), yTot: finish(yTot) };
  }
  function nameCmp(a, b) {
    var sa = dispKey(null, a), sb = dispKey(null, b);
    return sa.localeCompare(sb, lang() === 'cn' ? 'zh-Hans-CN' : 'en');
  }
  // Canonical human chromosome rank: 1..22, then X=23, Y=24, MT/M=25.
  // Returns null for anything that is not a standard chromosome token.
  function chrRank(key) {
    var s = String(key == null ? '' : key).trim();
    var m = /^(?:chr)?([0-9]{1,2}|x|y|m|mt)$/i.exec(s);
    if (!m) return null;
    var t = m[1].toUpperCase();
    if (t === 'X') return 23;
    if (t === 'Y') return 24;
    if (t === 'M' || t === 'MT') return 25;
    var n = parseInt(t, 10);
    return (n >= 1 && n <= 22) ? n : null;
  }
  // Natural category order: synthetic Blank/Other sink to the end; canonical
  // chromosomes sort 1..22,X,Y,MT; everything else uses numeric-aware locale
  // collation (so e.g. HSCHR2_2 < HSCHR14_3 and "2" < "10").
  function naturalCmp(a, b, col) {
    if (a === BLANK) return 1;
    if (b === BLANK) return -1;
    if (a === OTHER) return 1;
    if (b === OTHER) return -1;
    var ra = chrRank(a), rb = chrRank(b);
    if (ra !== null && rb !== null) return ra - rb;
    if (col === 'Chromosome') {
      if (ra !== null) return -1;
      if (rb !== null) return 1;
    }
    var sa = dispKey(col, a), sb = dispKey(col, b);
    var na = toNum(sa), nb = toNum(sb);
    var saTrim = String(sa == null ? '' : sa).trim(), sbTrim = String(sb == null ? '' : sb).trim();
    if (saTrim !== '' && sbTrim !== '' && !isNaN(na) && !isNaN(nb) &&
        isFinite(Number(saTrim.replace(/,/g, ''))) && isFinite(Number(sbTrim.replace(/,/g, '')))) {
      return na - nb;
    }
    return sa.localeCompare(sb, lang() === 'cn' ? 'zh-Hans-CN' : 'en',
                            { numeric: true, sensitivity: 'base' });
  }
  function sortRows(arr, mode, col) {
    arr.sort(function (a, b) {
      if (mode === 'natural') return naturalCmp(a.key, b.key, col);
      if (mode === 'value-asc') return (a.value - b.value) || nameCmp(a.key, b.key);
      if (mode === 'name-asc') return nameCmp(a.key, b.key);
      if (mode === 'name-desc') return nameCmp(b.key, a.key);
      return (b.value - a.value) || nameCmp(a.key, b.key); // value-desc default
    });
    return arr;
  }
  function sortKeysFromTotals(totMap, mode) {
    var arr = [];
    totMap.forEach(function (e, k) { arr.push({ key: k, value: e.value }); });
    return sortRows(arr, mode).map(function (d) { return d.key; });
  }
  function applyTop(arr, topn, mergeOther) {
    if (!topn || topn <= 0 || arr.length <= topn) return arr;
    var head = arr.slice(0, topn), rest = arr.slice(topn);
    if (mergeOther) {
      var o = { key: OTHER, n: 0, value: 0 };
      rest.forEach(function (d) { o.n += d.n; o.value += d.value; });
      head.push(o);
    }
    return head;
  }
  // Absolute safety cap: a high-cardinality column with Top N = All must never
  // create thousands of SVG nodes / overlapping labels. When merge is true the
  // tail is summed into a synthetic OTHER; otherwise we only slice the head so
  // the axis scale stays driven by real categories.
  function hardCap(data, cap, merge) {
    if (data.length <= cap) return { data: data, capped: false, merged: false, total: data.length };
    var head = data.slice(0, cap);
    if (merge) {
      var rest = data.slice(cap);
      var o = { key: OTHER, n: 0, value: 0 };
      rest.forEach(function (d) { o.n += d.n || 0; o.value += d.value || 0; });
      if (head.length && head[head.length - 1].key === OTHER) {
        var ex = head[head.length - 1];
        ex.n += o.n; ex.value += o.value;
      } else {
        head.push(o);
      }
      return { data: head, capped: true, merged: true, total: data.length };
    }
    return { data: head, capped: true, merged: false, total: data.length };
  }
  function capNotice(svg, shown, total, x, y, anchor, merged) {
    return text(svg, x, y, t(merged ? 'capNote' : 'capNoteSlice', { shown: shown, total: total }), {
      'font-size': 10.5, fill: '#b45309', 'text-anchor': anchor || 'end',
      stroke: '#ffffff', 'stroke-width': 3.5, 'paint-order': 'stroke'
    });
  }

  // ---------------- SVG helpers ----------------
  function el(tag, attrs, parent) {
    var e = document.createElementNS(SVGNS, tag);
    if (attrs) Object.keys(attrs).forEach(function (k) { e.setAttribute(k, attrs[k]); });
    if (parent) parent.appendChild(e);
    return e;
  }
  function text(parent, x, y, str, attrs) {
    var tnode = el('text', Object.assign({ x: x, y: y }, attrs || {}), parent);
    tnode.textContent = str;
    return tnode;
  }
  function fmt(n) {
    if (n === null || n === undefined || !isFinite(n)) return '';
    if (Number.isInteger(n)) return n.toLocaleString('en-US');
    return (Math.round(n * 100) / 100).toLocaleString('en-US', { maximumFractionDigits: 2 });
  }
  function textW(s, fs) {
    s = String(s == null ? '' : s);
    var w = 0;
    for (var i = 0; i < s.length; i++) {
      var c = s.charCodeAt(i);
      w += (c > 255 || c === 0x2014 || c === 0x2013) ? fs : fs * 0.57;
    }
    return w;
  }
  function trunc(s, n) {
    s = String(s);
    return s.length > n ? s.slice(0, n - 1) + '…' : s;
  }
  function truncW(s, maxW, fs) {
    s = String(s == null ? '' : s);
    if (textW(s, fs) <= maxW) return s;
    var lo = 0, hi = s.length;
    while (lo < hi) {
      var mid = Math.ceil((lo + hi) / 2);
      if (textW(s.slice(0, mid) + '…', fs) <= maxW) lo = mid; else hi = mid - 1;
    }
    return s.slice(0, Math.max(1, lo)) + '…';
  }
  function niceTicks(min, max, count) {
    if (!isFinite(min) || !isFinite(max)) { min = 0; max = 1; }
    if (min === max) { if (max === 0) max = 1; else { min = min * 0.9; max = max * 1.1; } }
    var span = max - min;
    var step0 = span / Math.max(1, count);
    var mag = Math.pow(10, Math.floor(Math.log10(step0)));
    var norm = step0 / mag;
    var step = norm >= 5 ? 10 * mag : norm >= 2 ? 5 * mag : norm >= 1 ? 2 * mag : mag;
    var start = Math.floor(min / step) * step;
    var ticks = [];
    for (var v = start; v <= max + step * 0.5; v += step) ticks.push(Number(v.toFixed(6)));
    if (!ticks.length) ticks = [min, max];
    while (ticks[ticks.length - 1] < max - 1e-9) {
      ticks.push(Number((ticks[ticks.length - 1] + step).toFixed(6)));
    }
    return ticks;
  }
  function arcPath(cx, cy, r, a0, a1) {
    var x0 = cx + r * Math.cos(a0), y0 = cy + r * Math.sin(a0);
    var x1 = cx + r * Math.cos(a1), y1 = cy + r * Math.sin(a1);
    var large = (a1 - a0) > Math.PI ? 1 : 0;
    return 'M' + cx + ',' + cy + ' L' + x0.toFixed(3) + ',' + y0.toFixed(3) +
           ' A' + r + ',' + r + ' 0 ' + large + ' 1 ' + x1.toFixed(3) + ',' + y1.toFixed(3) + ' Z';
  }
  function makeSVG() {
    wrap.innerHTML = '';
    hideEmpty();
    return el('svg', { viewBox: '0 0 ' + W + ' ' + H, preserveAspectRatio: 'xMidYMid meet', role: 'img' }, wrap);
  }
  function addClip(svg, id, x, y, w, h) {
    var defs = el('defs', {}, svg);
    var cp = el('clipPath', { id: id }, defs);
    el('rect', { x: x, y: y, width: Math.max(1, w), height: Math.max(1, h) }, cp);
    return 'url(#' + id + ')';
  }
  function showEmpty(msg) {
    wrap.innerHTML = '';
    emptyBox.textContent = msg;
    emptyBox.classList.add('show');
  }
  function hideEmpty() {
    emptyBox.classList.remove('show');
  }
  function axisTitle(svg, x, y, str, rotate) {
    var attrs = { 'text-anchor': 'middle', 'font-size': 12.5, 'font-weight': 800, fill: '#64748b' };
    if (rotate) attrs.transform = 'rotate(-90 ' + x + ' ' + y + ')';
    text(svg, x, y, str, attrs);
  }
  function addBarGradient(svg, id, c1, c2) {
    var defs = el('defs', {}, svg);
    var g = el('linearGradient', { id: id, x1: '0', y1: '0', x2: '0', y2: '1' }, defs);
    el('stop', { offset: '0%', 'stop-color': c1 }, g);
    el('stop', { offset: '100%', 'stop-color': c2 }, g);
  }

  // ---------------- bar / horizontal bar ----------------
  function renderBar(horizontal) {
    var rows = api().getSelected();
    var spec = parseMetric(state.metric);
    var rawCats = sortRows(aggregateCat(rows, state.xcat, spec), state.sort, state.xcat);
    // The category cap is the user's free-number control: 0 means every category.
    var data = applyTop(rawCats, state.topn, state.mergeOther);
    if (!data.length) return showEmpty(t('noDataCat'));

    var svg = makeSVG();
    addBarGradient(svg, 'barGrad', '#6366f1', '#0ea5e9');
    var maxV = Math.max.apply(null, data.map(function (d) { return d.value; }).concat([0]));
    var ticks = niceTicks(0, maxV, 5);
    var dMax = ticks[ticks.length - 1] || 1;
    var mLabel = metricLabel(spec);
    var n = data.length;

    if (!horizontal) {
      var dense = n > 10;
      var maxLW = 0;
      data.forEach(function (d) {
        var raw = truncW(dispKey(state.xcat, d.key), dense ? (n > 24 ? 96 : 128) : 150, 11);
        maxLW = Math.max(maxLW, textW(raw, 11));
      });
      var ml = 66, mr = 20, mt = 34;
      var mb = dense ? Math.min(172, 50 + maxLW * 0.72) : 48;
      var iw = W - ml - mr, ih = H - mt - mb, base = mt + ih;
      var clip = addClip(svg, 'clipBarV', ml, mt - 2, iw, ih + 2);
      ticks.forEach(function (v) {
        var y = base - (v / dMax) * ih;
        el('line', { x1: ml, y1: y, x2: W - mr, y2: y, stroke: '#eef2f7', 'stroke-width': 1 }, svg);
        text(svg, ml - 8, y + 4, fmt(v), { 'text-anchor': 'end', 'font-size': 11, fill: '#94a3b8' });
      });
      el('line', { x1: ml, y1: base, x2: W - mr, y2: base, stroke: '#cbd5e1' }, svg);
      var gBars = el('g', { 'clip-path': clip }, svg);
      var band = iw / n, bw = Math.min(68, band * 0.68);
      data.forEach(function (d, k) {
        var cx = ml + k * band + band / 2;
        var bh = Math.max(0, (d.value / dMax) * ih);
        var y = base - bh;
        var r = el('rect', { x: cx - bw / 2, y: y, width: bw, height: Math.max(1, bh), rx: 5,
                             fill: 'url(#barGrad)' }, gBars);
        r.setAttribute('data-tip',
          '<b>' + esc(dispKey(state.xcat, d.key)) + '</b><br>' + fmt(d.value));
        if (state.barValues) {
          text(svg, cx, y - 6, fmt(d.value), { 'text-anchor': 'middle', 'font-size': 10.5,
                'font-weight': 700, fill: '#334155' });
        }
        if (!dense) {
          text(svg, cx, base + 17, truncW(dispKey(state.xcat, d.key), band - 6, 11),
            { 'font-size': 11, fill: '#475569', 'text-anchor': 'middle' });
        } else {
          var xstep = state.allXLabels ? 1 : Math.ceil(n / 16);
          if (k % xstep === 0 || k === n - 1) {
            var lab = truncW(dispKey(state.xcat, d.key), n > 24 ? 96 : 128, 10.5);
            var ly = base + 14;
            var tx = text(svg, cx, ly, lab, { 'font-size': 10.5, fill: '#475569', 'text-anchor': 'end' });
            tx.setAttribute('transform', 'rotate(-42 ' + cx + ' ' + ly + ')');
          }
        }
      });
      axisTitle(svg, W / 2, H - 12, colLabel(state.xcat));
      axisTitle(svg, 17, mt + ih / 2, mLabel, true);
    } else {
      var maxLW2 = 0;
      data.forEach(function (d) {
        maxLW2 = Math.max(maxLW2, textW(truncW(dispKey(state.xcat, d.key), 240, 11), 11));
      });
      var ml2 = Math.min(280, Math.max(78, maxLW2 + 22));
      var mr2 = 74, mt2 = 18, mb2 = 48;
      var iw2 = W - ml2 - mr2, ih2 = H - mt2 - mb2, base2 = mt2 + ih2;
      var clip2 = addClip(svg, 'clipBarH', ml2, mt2 - 2, iw2, ih2 + 2);
      ticks.forEach(function (v) {
        var x = ml2 + (v / dMax) * iw2;
        el('line', { x1: x, y1: mt2, x2: x, y2: base2, stroke: '#eef2f7' }, svg);
        text(svg, x, base2 + 18, fmt(v), { 'text-anchor': 'middle', 'font-size': 11, fill: '#94a3b8' });
      });
      el('line', { x1: ml2, y1: mt2, x2: ml2, y2: base2, stroke: '#cbd5e1' }, svg);
      var gBars2 = el('g', { 'clip-path': clip2 }, svg);
      var band2 = ih2 / n, bh2 = Math.min(34, band2 * 0.66);
      data.forEach(function (d, kk) {
        var cy = mt2 + kk * band2 + band2 / 2;
        var w = Math.max(1, (d.value / dMax) * iw2);
        var r = el('rect', { x: ml2, y: cy - bh2 / 2, width: w, height: Math.max(1, bh2), rx: 5,
                             fill: 'url(#barGrad)' }, gBars2);
        r.setAttribute('data-tip',
          '<b>' + esc(dispKey(state.xcat, d.key)) + '</b><br>' + fmt(d.value));
        text(svg, ml2 - 9, cy + 4, truncW(dispKey(state.xcat, d.key), ml2 - 20, 11),
             { 'text-anchor': 'end', 'font-size': 11, fill: '#475569' });
        if (band2 >= 15 && w + 46 < iw2) {
          text(svg, ml2 + w + 6, cy + 4, fmt(d.value),
               { 'font-size': 10.5, 'font-weight': 700, fill: '#334155' });
        }
      });
      axisTitle(svg, W / 2, H - 10, mLabel);
    }
  }

  // ---------------- pie ----------------
  function renderPie() {
    var rows = api().getSelected();
    var spec = parseMetric(state.metric);
    var rawCats = sortRows(aggregateCat(rows, state.xcat, spec), state.sort, state.xcat);
    var totalCats = rawCats.length;
    // Merge into "Other" only when the checkbox is ticked (default off); the
    // 60-slice cap below stays as a pure rendering safety net.
    var data = applyTop(rawCats, state.topn, state.mergeOther);
    var hc = hardCap(data, 60, true);
    data = hc.data;
    if (!data.length) return showEmpty(t('noDataCat'));

    var svg = makeSVG();
    var cx = 348, cy = H / 2 + 2, R = Math.min(132, H / 2 - 52);
    var total = data.reduce(function (s, d) { return s + d.value; }, 0) || 1;
    // Labels show on slices whose angle reaches the value in the angle box.
    // Checking the label switch defaults that box to 18°; editing it by hand
    // switches the checkbox off. Labels always sit outside the pie (tiny
    // wedges cannot hold text inside without clipping or colliding).
    var effAngle = Math.max(1, state.labelMin || 1);
    var mLabel = metricLabel(spec);

    // Slices + tooltips; remember mid-angles of slices that get labels
    var a0 = -Math.PI / 2;
    var labels = [];
    data.forEach(function (d, i) {
      var ang = Math.max(0, (d.value / total) * Math.PI * 2);
      var a1 = a0 + ang;
      // Hairline slices must not all paint white radial strokes that overlap
      // into a white wedge at the pie center.
      var strokeW = ang < 0.05 ? 0 : (ang < 0.15 ? 0.6 : 1.6);
      var path = el('path', {
        d: arcPath(cx, cy, R, a0, a1),
        fill: PALETTE[i % PALETTE.length], stroke: '#ffffff', 'stroke-width': strokeW
      }, svg);
      path.setAttribute('data-tip',
        '<b>' + esc(dispKey(state.xcat, d.key)) + '</b><br>' + fmt(d.value));
      if ((state.sliceLabels || state.labelCustom) &&
          ang * 180 / Math.PI >= effAngle) {
        labels.push({ a0: a0, a1: a1, am: (a0 + a1) / 2,
                      key: d.key, value: d.value, i: i });
      }
      a0 = a1;
    });

    // Big wedges carry their label inside; only labels whose text does not
    // fit inside the wedge fall back to the outside callout layout below.
    // A label fits when all four corners of its horizontal text box stay
    // inside the wedge's sector (radial bounds and both radial edges).
    function wedgeFitRadius(a0, a1, am, tw, fs, lines) {
      var half = (a1 - a0) / 2;
      var ux = Math.cos(am), uy = Math.sin(am);
      var hh = fs * (lines === 2 ? 1.15 : 0.62);
      var corners = [[-tw / 2, -hh], [tw / 2, -hh], [-tw / 2, hh], [tw / 2, hh]];
      for (var r = R * 0.82; r >= R * 0.2; r -= R * 0.04) {
        var ok = true;
        for (var k = 0; k < 4; k++) {
          var vx = r * ux + corners[k][0];
          var vy = r * uy + corners[k][1];
          if (Math.sqrt(vx * vx + vy * vy) > R - 4) { ok = false; break; }
          var da = Math.atan2(vx * uy - vy * ux, vx * ux + vy * uy);
          if (Math.abs(da) > half - 0.03) { ok = false; break; }
        }
        if (ok) return r;
      }
      return 0;
    }

    // Slice labels sit outside the pie, radiating from the centre so they
    // follow the circumference instead of lining up in fixed vertical
    // columns. Each label hugs the pie edge at its slice's natural height;
    // labels on the same side are then packed apart vertically so no two
    // labels can overlap. Each leader is a single straight segment from the
    // midpoint of the wedge's outer arc to the label; the label anchor is
    // kept in the outer half-plane of the tangent at that midpoint so the
    // segment can never cut through the pie.
    var CLEAR = R + 10;   // label near edge stays this far from the centre
    var TOP_PAD = 14, BOT_PAD = 22;
    var LABEL_MAX_W = 220;
    var extMinX = 0, extMaxX = 0;
    var legendW = 484;

    var outsideL = [], outsideR = [];
    labels.forEach(function (L) {
      var labText = dispKey(state.xcat, L.key);
      var pctText = (L.value / total * 100).toFixed(1) + '%';
      var insideR = 0, insideFs = 0, insideLines = 0, chosen = null;
      var singleText = labText + ' ' + pctText;
      var insideVariants = [
        { fs: 11,  lines: 1, one: singleText, two1: '',       two2: '' },
        { fs: 9.5, lines: 1, one: singleText, two1: '',       two2: '' },
        { fs: 10,  lines: 2, one: '',         two1: labText, two2: pctText },
        { fs: 8.5, lines: 2, one: '',         two1: labText, two2: pctText }
      ];
      for (var s = 0; s < insideVariants.length && !insideR; s++) {
        var v = insideVariants[s];
        var tw = v.lines === 2
          ? Math.max(textW(v.two1, v.fs), textW(v.two2, v.fs))
          : textW(v.one, v.fs);
        if (tw > R * 1.6) continue;
        var fr = wedgeFitRadius(L.a0, L.a1, L.am, tw, v.fs, v.lines);
        if (fr > 0) { insideR = fr; insideFs = v.fs; insideLines = v.lines; chosen = v; }
      }
      if (insideR) {
        var ix = cx + insideR * Math.cos(L.am);
        var iy = cy + insideR * Math.sin(L.am);
        var ink = contrastInk(PALETTE[L.i % PALETTE.length]);
        if (insideLines === 1) {
          text(svg, ix, iy + insideFs * 0.34, chosen.one,
            { 'text-anchor': 'middle', 'font-size': insideFs, 'font-weight': 700,
              fill: ink });
        } else {
          var tn = el('text', {
            x: ix, y: iy, 'text-anchor': 'middle',
            'font-size': insideFs, 'font-weight': 700, fill: ink
          }, svg);
          var ts1 = el('tspan', { x: ix, y: (iy - insideFs * 0.22).toFixed(2) }, tn);
          ts1.textContent = chosen.two1;
          var ts2 = el('tspan', { x: ix, y: (iy + insideFs * 0.98).toFixed(2) }, tn);
          ts2.textContent = chosen.two2;
        }
        return;
      }
      var side = Math.cos(L.am) >= 0 ? 1 : -1;
      (side === 1 ? outsideR : outsideL).push({
        am: L.am, key: L.key, value: L.value, i: L.i,
        label: labText, side: side,
        want: cy + (R + 16) * Math.sin(L.am)
      });
    });

    function layoutOutside(list, side) {
      if (!list.length) return;
      list.sort(function (a, b) { return a.want - b.want; });
      var lo = TOP_PAD, hi = H - BOT_PAD;
      var rowH = Math.min(14, (hi - lo) / list.length);
      var fs = Math.min(11, Math.max(7.5, rowH - 3));
      // Push rows downward to enforce spacing, then shift back if the
      // stack overflows either edge of the canvas.
      var y = lo;
      list.forEach(function (it) {
        y = Math.max(it.want, y);
        it.y = y;
        y += rowH;
      });
      if (list[list.length - 1].y > hi) {
        list[list.length - 1].y = hi;
        for (var k = list.length - 2; k >= 0; k--) {
          list[k].y = Math.min(list[k].y, list[k + 1].y - rowH);
        }
      }
      if (list[0].y < lo) {
        var shift = lo - list[0].y;
        list.forEach(function (it) { it.y += shift; });
      }
      list.forEach(function (it) {
        var dy = it.y - cy;
        var ux = Math.cos(it.am), uy = Math.sin(it.am);
        var ddy = Math.max(0, Math.abs(dy) - fs * 0.65);
        var u = (ddy < CLEAR ? Math.sqrt(CLEAR * CLEAR - ddy * ddy) : 0) + 2;
        // Straight leader from arc midpoint A to the label anchor D stays
        // outside the pie only when (D - A)·A >= 0. The vertical rows are
        // already fixed, so push D sideways (never vertically) until that
        // half-plane condition holds — rows keep their spacing, so labels
        // cannot overlap. The viewBox is widened later if D moves far out.
        if (Math.abs(ux) > 1e-6) {
          var needU = (R - dy * uy) / Math.abs(ux);
          if (needU > u) u = needU + 1;
        }
        it.x = cx + side * u;
        var startX = it.x + side * 4;
        it.text = truncW(it.label, LABEL_MAX_W, fs);
        var tw = textW(it.text, fs);
        if (side === 1) extMaxX = Math.max(extMaxX, startX + tw + 6);
        else extMinX = Math.min(extMinX, startX - tw - 6);

        // One straight leader from the wedge's arc midpoint to the label.
        var ax = cx + (R + 1) * ux;
        var ay = cy + (R + 1) * uy;
        el('line', {
          x1: ax.toFixed(1), y1: ay.toFixed(1),
          x2: it.x.toFixed(1), y2: it.y.toFixed(1),
          stroke: '#cbd5e1', 'stroke-width': 1
        }, svg);
        el('circle', { cx: ax.toFixed(1), cy: ay.toFixed(1), r: 1.6, fill: '#94a3b8' }, svg);
        text(svg, startX, it.y + fs * 0.34, it.text,
          { 'text-anchor': side === 1 ? 'start' : 'end', 'font-size': fs,
            'font-weight': 700, fill: '#0f172a' });
      });
    }
    layoutOutside(outsideL, -1);
    layoutOutside(outsideR, 1);

    // Legend: every visible category, auto-fit into 1-2 columns
    if (state.legendAll) {
    var lx = Math.max(700, extMaxX + 18);
    var availH = H - 60;
    var n = data.length;
    var cols = 1, rowH = n ? availH / n : 19;
    if (rowH < 15) { cols = 2; rowH = availH / Math.ceil(n / 2); }
    rowH = Math.min(22, Math.max(11, rowH));
    var perCol = Math.ceil(n / cols);
    var capacity = Math.floor(availH / rowH) * cols;
    var shown = data, extra = 0;
    if (n > capacity) { shown = data.slice(0, capacity); extra = n - capacity; }
    var valTexts = shown.map(function (d) {
      return fmt(d.value) + ' (' + (d.value / total * 100).toFixed(1) + '%)';
    });
    var colGap = cols === 2 ? 20 : 0;
    var colDesired = [];
    for (var c = 0; c < cols; c++) {
      var maxW = 0;
      for (var j = c * perCol; j < Math.min((c + 1) * perCol, shown.length); j++) {
        maxW = Math.max(maxW, 24 + textW(dispKey(state.xcat, shown[j].key), 11) + textW(valTexts[j], 11));
      }
      colDesired.push(maxW);
    }
    var sumDesired = colDesired.reduce(function (a, b) { return a + b; }, 0);
    var availableW = Math.max(100, legendW - colGap * (cols - 1));
    var colWidths = colDesired.map(function (w) {
      return sumDesired > availableW ? Math.max(100, availableW * w / sumDesired) : w;
    });
    var rowCount = Math.ceil(shown.length / cols);
    var blockH = rowCount * rowH + (extra > 0 ? 22 : 0);
    var top = Math.max(14, (H - blockH) / 2);
    var colLeft = [lx];
    for (var c2 = 1; c2 < cols; c2++) colLeft.push(colLeft[c2 - 1] + colWidths[c2 - 1] + colGap);
    shown.forEach(function (d, i) {
      var col = Math.floor(i / perCol), row = i % perCol;
      var x = colLeft[col], y = top + row * rowH + 10;
      var valTxt = valTexts[i];
      el('rect', { x: x, y: y - 10, width: 11, height: 11, rx: 3,
                   fill: PALETTE[i % PALETTE.length] }, svg);
      // Chip, name and value flow left-aligned; measure the rendered name
      // with getComputedTextLength so the value never overlaps it
      var valW = textW(valTxt, 11);
      var name = truncW(dispKey(state.xcat, d.key), Math.max(36, colWidths[col] - 26 - valW), 11);
      var nameEl = text(svg, x + 16, y, name, { 'font-size': 11, fill: '#334155' });
      var nw = nameEl.getComputedTextLength ? nameEl.getComputedTextLength() : textW(name, 11);
      text(svg, x + 16 + nw + 8, y, valTxt,
        { 'font-size': 11, 'font-weight': 700, fill: '#0f172a' });
    });
    if (extra > 0) {
      text(svg, lx, top + rowCount * rowH + 10,
        '+' + extra + ' ' + (lang() === 'cn' ? '个更多类别（可调大显示数量）' : 'more categories (raise the display limit)'),
        { 'font-size': 11, fill: '#94a3b8' });
    }
    }
    if (hc.capped) capNotice(svg, data.length, totalCats, cx, H - 12, 'middle', hc.merged);
    // Expand the viewBox when labels were pushed sideways past the fixed
    // canvas, so no label text is clipped.
    var vbLeft = Math.min(0, extMinX);
    var rightNeed = Math.max(W, extMaxX + 12);
    if (state.legendAll) rightNeed = Math.max(rightNeed, lx + legendW + 12);
    svg.setAttribute('viewBox',
      vbLeft.toFixed(1) + ' 0 ' + (rightNeed - vbLeft).toFixed(1) + ' ' + H);
  }

  // ---------------- histogram ----------------
  function renderHist() {
    var rows = api().getSelected();
    var vals = [];
    rows.forEach(function (r) {
      var v = toNum(r[state.xnum]);
      if (!isNaN(v)) vals.push(v);
    });
    if (vals.length < 1) return showEmpty(t('noDataNum'));

    var min = Math.min.apply(null, vals), max = Math.max.apply(null, vals);
    if (min === max) { min -= 1; max += 1; }
    var allInt = vals.every(function (v) { return Math.abs(v - Math.round(v)) < 1e-9; });
    var bmin = min, nb = state.bins, step = (max - min) / nb;
    if (allInt) {
      var loInt = Math.floor(min), hiInt = Math.ceil(max), spanInt = hiInt - loInt + 1;
      var widthInt = spanInt <= state.bins ? 1 : Math.ceil(spanInt / state.bins);
      bmin = loInt; step = widthInt; nb = Math.ceil(spanInt / widthInt);
    }
    var counts = new Array(nb).fill(0);
    vals.forEach(function (v) {
      var idx = Math.floor((v - bmin) / step);
      if (idx < 0) idx = 0;
      if (idx >= nb) idx = nb - 1;
      counts[idx]++;
    });

    var svg = makeSVG();
    addBarGradient(svg, 'histGrad', '#0ea5e9', '#6366f1');
    var maxC = Math.max.apply(null, counts.concat([0]));
    var ticks = niceTicks(0, maxC, 5), cMax = ticks[ticks.length - 1] || 1;
    var ml = 68, mr = 22, mt = 28, mb = 66;
    var iw = W - ml - mr, ih = H - mt - mb, base = mt + ih;
    var clip = addClip(svg, 'clipHist', ml, mt - 2, iw, ih + 2);
    ticks.forEach(function (v) {
      var y = base - (v / cMax) * ih;
      el('line', { x1: ml, y1: y, x2: W - mr, y2: y, stroke: '#eef2f7' }, svg);
      text(svg, ml - 8, y + 4, fmt(v), { 'text-anchor': 'end', 'font-size': 11, fill: '#94a3b8' });
    });
    el('line', { x1: ml, y1: base, x2: W - mr, y2: base, stroke: '#cbd5e1' }, svg);
    var gBars = el('g', { 'clip-path': clip }, svg);
    var band = iw / nb;
    counts.forEach(function (c, k) {
      var bh = (c / cMax) * ih;
      var x = ml + k * band + 1, y = base - bh;
      var r = el('rect', { x: x, y: y, width: Math.max(1, band - 2), height: Math.max(1, bh),
                           fill: 'url(#histGrad)' }, gBars);
      var lo = bmin + k * step, hi = lo + step;
      r.setAttribute('data-tip', '[' + fmt(lo) + ' ~ ' + fmt(hi) + ')<br>' +
        t('count') + '<b>' + fmt(c) + '</b>');
    });
    var labelEvery = Math.max(1, Math.ceil(nb / 6));
    for (var k = 0; k <= nb; k += labelEvery) {
      var edge = bmin + k * step;
      var x = ml + (k / nb) * iw;
      text(svg, x, base + 18, fmt(edge), { 'text-anchor': 'middle', 'font-size': 10.5, fill: '#94a3b8' });
    }
    if (labelEvery > 1) {
      var edgeLast = bmin + nb * step;
      text(svg, ml + iw, base + 18, fmt(edgeLast), { 'text-anchor': 'middle', 'font-size': 10.5, fill: '#94a3b8' });
    }
    axisTitle(svg, W / 2, H - 16, colLabel(state.xnum));
    axisTitle(svg, 17, mt + ih / 2, t('mCount'), true);
  }

  // ---------------- scatter ----------------
  function renderScatter() {
    var rows = api().getSelected();
    var grouped = state.color && state.color !== NONE;
    var pts = [];
    rows.forEach(function (r) {
      var x = toNum(r[state.xnum]), y = toNum(r[state.ynum]);
      if (isNaN(x) || isNaN(y)) return;
      var g = NONE;
      if (grouped) {
        var cs = catsOf(r, state.color);
        g = cs.length ? cs[0] : BLANK;
      }
      pts.push({ x: x, y: y, g: g, label: r['Gene_Symbol'] || '' });
    });
    if (pts.length < 1) return showEmpty(t('noDataXY'));

    var MAX_PTS = 5000, sampled = false;
    if (pts.length > MAX_PTS) {
      var stride = Math.ceil(pts.length / MAX_PTS), picked = [];
      for (var i = 0; i < pts.length; i += stride) picked.push(pts[i]);
      pts = picked; sampled = true;
    }
    var xs = pts.map(function (p) { return p.x; }), ys = pts.map(function (p) { return p.y; });
    var xTicks = niceTicks(Math.min.apply(null, xs), Math.max.apply(null, xs), 5);
    var yTicks = niceTicks(Math.min.apply(null, ys), Math.max.apply(null, ys), 5);
    var xMin = xTicks[0], xMax = xTicks[xTicks.length - 1];
    var yMin = yTicks[0], yMax = yTicks[yTicks.length - 1];

    // Group legend layout (wrapped rows at top)
    var groups = [];
    if (grouped) {
      var gm = new Map();
      pts.forEach(function (p) { gm.set(p.g, (gm.get(p.g) || 0) + 1); });
      groups = Array.from(gm.entries()).sort(function (a, b) { return b[1] - a[1]; })
                     .map(function (e) { return e[0]; });
    }
    var ml = 78, mr = 28, mb = 62;
    // Pack legend chips into at most 2 wrapped rows; the overflow becomes a "+N" chip.
    var legendLayout = [];
    if (grouped) {
      var availW = W - ml - mr;
      var packRows = [[]], usedW = 0, packed = 0;
      for (var gi2 = 0; gi2 < groups.length; gi2++) {
        var gk0 = groups[gi2];
        var lab0 = truncW(dispKey(state.color, gk0), 170, 11);
        var iwItem = 15 + textW(lab0, 11) + 14;
        if (usedW + iwItem > availW && packRows[packRows.length - 1].length) {
          if (packRows.length >= 2) break;
          packRows.push([]); usedW = 0;
        }
        packRows[packRows.length - 1].push({ key: gk0, label: lab0, w: iwItem });
        usedW += iwItem; packed++;
      }
      if (packed < groups.length) {
        var moreLab = '+' + (groups.length - packed);
        var moreW = 15 + textW(moreLab, 11) + 10;
        var lastRow = packRows[packRows.length - 1];
        var lastUsed = lastRow.reduce(function (s, it) { return s + it.w; }, 0);
        if (lastUsed + moreW > availW && packRows.length < 2) packRows.push([]);
        packRows[packRows.length - 1].push({ more: moreLab, w: moreW });
      }
      legendLayout = packRows;
    }
    var legendRows = legendLayout.length;
    var mt = grouped ? (14 + legendRows * 18 + 12) : 30;
    var iw = W - ml - mr, ih = H - mt - mb, base = mt + ih;

    var svg = makeSVG();
    var clip = addClip(svg, 'clipScatter', ml, mt, iw, ih);
    function mx(v) { return ml + ((v - xMin) / (xMax - xMin || 1)) * iw; }
    function my(v) { return base - ((v - yMin) / (yMax - yMin || 1)) * ih; }

    yTicks.forEach(function (v) {
      var y = my(v);
      el('line', { x1: ml, y1: y, x2: W - mr, y2: y, stroke: '#eef2f7' }, svg);
      text(svg, ml - 8, y + 4, fmt(v), { 'text-anchor': 'end', 'font-size': 11, fill: '#94a3b8' });
    });
    xTicks.forEach(function (v) {
      var x = mx(v);
      el('line', { x1: x, y1: mt, x2: x, y2: base, stroke: '#f4f7fb' }, svg);
      text(svg, x, base + 18, fmt(v), { 'text-anchor': 'middle', 'font-size': 11, fill: '#94a3b8' });
    });
    el('line', { x1: ml, y1: base, x2: W - mr, y2: base, stroke: '#cbd5e1' }, svg);
    el('line', { x1: ml, y1: mt, x2: ml, y2: base, stroke: '#cbd5e1' }, svg);

    var gPts = el('g', { 'clip-path': clip }, svg);
    var colorOf = {};
    groups.forEach(function (gk, gi) { colorOf[gk] = PALETTE[gi % PALETTE.length]; });
    pts.forEach(function (p) {
      var fill = grouped ? colorOf[p.g] : '#4f46e5';
      var c = el('circle', { cx: mx(p.x), cy: my(p.y), r: 4,
        fill: fill, 'fill-opacity': grouped ? 0.72 : 0.55,
        stroke: '#ffffff', 'stroke-width': 0.6 }, gPts);
      c.setAttribute('data-tip',
        (p.label ? '<b>' + esc(p.label) + '</b><br>' : '') +
        (grouped ? esc(colLabel(state.color)) + ': ' + esc(dispKey(state.color, p.g)) + '<br>' : '') +
        esc(colLabel(state.xnum)) + ': ' + fmt(p.x) + '<br>' +
        esc(colLabel(state.ynum)) + ': ' + fmt(p.y));
    });

    // Draw legend (SVG so it is included in PNG export)
    if (grouped) {
      legendLayout.forEach(function (rowItems, ri) {
        var lx = ml, ly = 18 + ri * 18;
        rowItems.forEach(function (it) {
          if (it.more) {
            text(svg, lx + 2, ly, it.more, { 'font-size': 11, 'font-weight': 800, fill: '#94a3b8' });
          } else {
            el('rect', { x: lx, y: ly - 10, width: 11, height: 11, rx: 3,
                         fill: colorOf[it.key] }, svg);
            text(svg, lx + 15, ly, it.label, { 'font-size': 11, fill: '#334155' });
          }
          lx += it.w;
        });
      });
    }

    if (sampled) {
      text(svg, W - mr - 4, mt + 14, t('sampled', MAX_PTS.toLocaleString('en-US')),
        { 'text-anchor': 'end', 'font-size': 11, fill: '#94a3b8' });
    }
    axisTitle(svg, W / 2, H - 14, colLabel(state.xnum));
    axisTitle(svg, 19, mt + ih / 2, colLabel(state.ynum), true);
  }

  // ---------------- heatmap ----------------
  function heatColor(tv) {
    var a = [238, 242, 255], b = [79, 70, 229];
    tv = Math.pow(Math.max(0, Math.min(1, tv)), 0.6);
    var ch = a.map(function (av, i) { return Math.round(av + (b[i] - av) * tv); });
    return 'rgb(' + ch[0] + ',' + ch[1] + ',' + ch[2] + ')';
  }
  function renderHeat() {
    var rows = api().getSelected();
    var xk = state.xcat, yk = state.ycat;
    var spec = parseMetric(state.metric);
    var agg = aggregatePairs(rows, xk, yk, spec);

    var xCatsAll = sortKeysFromTotals(agg.xTot, state.sortX);
    var yCatsAll = sortKeysFromTotals(agg.yTot, state.sortY);
    var xCats = state.topX > 0 ? xCatsAll.slice(0, state.topX) : xCatsAll;
    var yCats = state.topY > 0 ? yCatsAll.slice(0, state.topY) : yCatsAll;
    // Hard safety caps so a high-cardinality axis cannot create huge grids.
    var xTruncInfo = null, yTruncInfo = null;
    if (xCats.length > 40) { xTruncInfo = { shown: 40, total: xCats.length }; xCats = xCats.slice(0, 40); }
    if (yCats.length > 30) { yTruncInfo = { shown: 30, total: yCats.length }; yCats = yCats.slice(0, 30); }
    if (!xCats.length || !yCats.length) return showEmpty(t('noDataCat'));

    var maxV = 0;
    xCats.forEach(function (x) { yCats.forEach(function (y) {
      var e = agg.pair.get(x + '||' + y);
      if (e && e.value > maxV) maxV = e.value;
    }); });

    var svg = makeSVG();
    var maxYLW = 0, maxXLW = 0;
    yCats.forEach(function (y) { maxYLW = Math.max(maxYLW, textW(truncW(dispKey(yk, y), 220, 11), 11)); });
    xCats.forEach(function (x) { maxXLW = Math.max(maxXLW, textW(truncW(dispKey(xk, x), 132, 10.5), 10.5)); });
    var ml = Math.min(260, Math.max(74, maxYLW + 18));
    var mr = 22, mt = 22;
    var mb = Math.min(168, 46 + maxXLW * 0.72);
    var iw = W - ml - mr, ih = H - mt - mb;
    var cw = iw / xCats.length, chh = ih / yCats.length;

    yCats.forEach(function (y, yi) {
      var cy = mt + yi * chh + chh / 2;
      text(svg, ml - 8, cy + 4, truncW(dispKey(yk, y), ml - 18, 11),
        { 'text-anchor': 'end', 'font-size': 11, fill: '#475569' });
      xCats.forEach(function (x, xi) {
        var e = agg.pair.get(x + '||' + y);
        var v = e ? e.value : 0;
        var rx = ml + xi * cw, ry = mt + yi * chh;
        var r = el('rect', { x: rx + 1, y: ry + 1, width: Math.max(1, cw - 2),
          height: Math.max(1, chh - 2), rx: 4,
          fill: v ? heatColor(v / (maxV || 1)) : '#f8fafc',
          stroke: '#ffffff', 'stroke-width': 1 }, svg);
        r.setAttribute('data-tip', '<b>' + esc(dispKey(xk, x)) + '</b> × <b>' + esc(dispKey(yk, y)) + '</b><br>' +
          esc(metricLabel(spec)) + ': <b>' + fmt(v) + '</b>' +
          (spec.agg !== 'count' && e ? '<br>' + t('rows') + fmt(e.n) : ''));
        if (cw >= 40 && chh >= 22 && v > 0) {
          text(svg, rx + cw / 2, ry + chh / 2 + 4, fmt(v), {
            'text-anchor': 'middle', 'font-size': 10, 'font-weight': 700,
            fill: (v / (maxV || 1) > 0.55) ? '#ffffff' : '#1e293b'
          });
        }
      });
    });
    xCats.forEach(function (x, xi) {
      var cx = ml + xi * cw + cw / 2, ly = mt + ih + 12;
      var tx = text(svg, cx, ly, truncW(dispKey(xk, x), Math.max(40, cw * 2.4), 10.5),
        { 'font-size': 10.5, fill: '#475569', 'text-anchor': 'end' });
      tx.setAttribute('transform', 'rotate(-45 ' + cx + ' ' + ly + ')');
    });
    axisTitle(svg, W / 2, H - 11, colLabel(xk));
    axisTitle(svg, 15, mt + ih / 2, colLabel(yk), true);
    if (xTruncInfo || yTruncInfo) {
      var heatNotes = [];
      if (xTruncInfo) heatNotes.push(t('capNoteHeat', Object.assign({ axis: 'X' }, xTruncInfo)));
      if (yTruncInfo) heatNotes.push(t('capNoteHeat', Object.assign({ axis: 'Y' }, yTruncInfo)));
      text(svg, W - mr, 14, heatNotes.join('   ·   '), {
        'font-size': 10.5, fill: '#b45309', 'text-anchor': 'end',
        stroke: '#ffffff', 'stroke-width': 3.5, 'paint-order': 'stroke'
      });
    }
  }

  // ---------------- dispatch ----------------
  function render() {
    if (overlay.hidden) return;
    readControls();
    applyZoom();
    var rows = api().getSelected();
    sub.textContent = lang() === 'cn'
      ? ('已选 ' + rows.length.toLocaleString('en-US') + ' 行 · ' + typeName(state.type))
      : (rows.length.toLocaleString('en-US') + ' selected rows · ' + typeName(state.type));
    wrap.innerHTML = '';
    hideEmpty();
    tip.hidden = true;
    try {
      if (state.type === 'bar-v') renderBar(false);
      else if (state.type === 'bar-h') renderBar(true);
      else if (state.type === 'pie') renderPie();
      else if (state.type === 'hist') renderHist();
      else if (state.type === 'scatter') renderScatter();
      else if (state.type === 'heat') renderHeat();
    } catch (err) {
      if (window.console) console.error('Chart Studio render error:', err);
      showEmpty(t('renderErr') + (err && err.message ? err.message : err));
    }
  }

  // ---------------- fit / zoom / fullscreen ----------------
  function fitWidth() {
    var cs = window.getComputedStyle(stage);
    var aw = stage.clientWidth - parseFloat(cs.paddingLeft) - parseFloat(cs.paddingRight);
    var ah = stage.clientHeight - parseFloat(cs.paddingTop) - parseFloat(cs.paddingBottom);
    var ratio = W / H;
    return Math.max(240, Math.min(aw, ah * ratio));
  }
  function applyZoom() {
    if (overlay.hidden) return;
    wrap.style.maxWidth = 'none';
    wrap.style.width = Math.round(fitWidth() * state.zoom) + 'px';
    zoomVal.textContent = Math.round(state.zoom * 100) + '%';
  }
  function setZoom(z) {
    state.zoom = Math.max(0.5, Math.min(4, Math.round(z * 100) / 100));
    applyZoom();
  }
  document.getElementById('ch-zoom-in').addEventListener('click', function () { setZoom(state.zoom + 0.15); });
  document.getElementById('ch-zoom-out').addEventListener('click', function () { setZoom(state.zoom - 0.15); });
  document.getElementById('ch-zoom-fit').addEventListener('click', function () { setZoom(1); });
  zoomVal.addEventListener('click', function () { setZoom(1); });
  stage.addEventListener('wheel', function (e) {
    if (e.ctrlKey || e.metaKey) {
      e.preventDefault();
      setZoom(state.zoom + (e.deltaY < 0 ? 0.1 : -0.1));
    }
  }, { passive: false });
  document.getElementById('chart-fullscreen').addEventListener('click', function () {
    overlay.classList.toggle('max');
    setTimeout(applyZoom, 60);
  });
  if (window.ResizeObserver) {
    var ro = new ResizeObserver(function () { applyZoom(); });
    ro.observe(stage);
  }
  window.addEventListener('resize', applyZoom);

  // ---------------- tooltip ----------------
  wrap.addEventListener('mousemove', function (e) {
    var node = e.target;
    var hit = node && node.closest ? node.closest('[data-tip]') : null;
    if (!hit) { tip.hidden = true; return; }
    tip.innerHTML = hit.getAttribute('data-tip');
    tip.hidden = false;
    var sr = stage.getBoundingClientRect();
    var x = e.clientX - sr.left + 14, y = e.clientY - sr.top + 14;
    var trRect = tip.getBoundingClientRect();
    if (x + trRect.width > sr.width - 8) x = e.clientX - sr.left - trRect.width - 14;
    if (y + trRect.height > sr.height - 8) y = e.clientY - sr.top - trRect.height - 14;
    tip.style.left = Math.max(4, x + stage.scrollLeft) + 'px';
    tip.style.top = Math.max(4, y + stage.scrollTop) + 'px';
  });
  wrap.addEventListener('mouseleave', function () { tip.hidden = true; });

  // ---------------- open / close ----------------
  function openChart() {
    var rows = api().getSelected();
    if (!rows.length) { alert(t('alertSelect')); return; }
    state.zoom = 1;
    buildForm();
    overlay.hidden = false;
    document.body.style.overflow = 'hidden';
    requestAnimationFrame(function () { applyZoom(); render(); });
  }
  function closeChart() {
    overlay.hidden = true;
    overlay.classList.remove('max');
    document.body.style.overflow = '';
    tip.hidden = true;
  }
  document.getElementById('btn-chart').addEventListener('click', openChart);
  document.getElementById('chart-close').addEventListener('click', closeChart);
  overlay.addEventListener('click', function (e) { if (e.target === overlay) closeChart(); });
  document.addEventListener('keydown', function (e) {
    if (e.key === 'Escape' && !overlay.hidden) closeChart();
  });

  // ---------------- controls events ----------------
  ui.type.addEventListener('change', function () {
    readControls();
    applyLanguage();
    render();
  });
  [ui.xcat, ui.ycat, ui.xnum, ui.ynum, ui.color, ui.sort, ui.sortX, ui.sortY,
   ui.legendAll, ui.allXLabels, ui.barValues, ui.other, ui.bins, ui.top, ui.topX, ui.topY].forEach(function (ctl) {
    ctl.addEventListener('change', function () { readControls(); render(); });
  });
  // The label switch is a preset for the default 18° angle. Typing a custom
  // angle unchecks the switch but keeps labels active at the custom threshold.
  ui.sliceLabels.addEventListener('change', function () {
    if (ui.sliceLabels.checked) ui.labelMin.value = String(DEFAULT_LABEL_ANGLE);
    state.labelCustom = false;
    readControls();
    render();
  });
  function onLabelAngleInput() {
    var v = parseInt(ui.labelMin.value, 10);
    if (isNaN(v)) return;
    v = Math.min(360, Math.max(1, v));
    ui.labelMin.value = String(v);
    state.labelCustom = true;
    ui.sliceLabels.checked = false;
    readControls();
    render();
  }
  ui.labelMin.addEventListener('input', onLabelAngleInput);
  ui.labelMin.addEventListener('change', onLabelAngleInput);
  ui.ycol.addEventListener('change', function () {
    state.ycol = ui.ycol.value;
    syncAggControl();
    state.metric = composeMetric();
    render();
  });
  ui.agg.addEventListener('change', function () {
    readControls();
    render();
  });

  // In-modal language switch forwards to the single page language controller
  document.getElementById('ch-lang-en').addEventListener('click', function () {
    var b = document.getElementById('lang-en'); if (b) b.click();
  });
  document.getElementById('ch-lang-cn').addEventListener('click', function () {
    var b = document.getElementById('lang-cn'); if (b) b.click();
  });
  document.addEventListener('gene:langchange', function () {
    if (overlay.hidden) return;
    refreshAll();
    render();
  });

  // ---------------- PNG export ----------------
  document.getElementById('chart-png').addEventListener('click', function () {
    var svg = wrap.querySelector('svg');
    if (!svg) return;
    var clone = svg.cloneNode(true);
    clone.setAttribute('xmlns', SVGNS);
    clone.setAttribute('width', W);
    clone.setAttribute('height', H);
    clone.setAttribute('font-family',
      "system-ui, -apple-system, 'Segoe UI', Roboto, 'Helvetica Neue', Arial, 'PingFang SC', 'Microsoft YaHei', sans-serif");
    var bg = document.createElementNS(SVGNS, 'rect');
    bg.setAttribute('x', 0); bg.setAttribute('y', 0);
    bg.setAttribute('width', W); bg.setAttribute('height', H);
    bg.setAttribute('fill', '#ffffff');
    clone.insertBefore(bg, clone.firstChild);
    var xml = new XMLSerializer().serializeToString(clone);
    var img = new Image();
    img.onload = function () {
      var scale = 2;
      var canvas = document.createElement('canvas');
      canvas.width = W * scale; canvas.height = H * scale;
      var ctx = canvas.getContext('2d');
      ctx.scale(scale, scale);
      ctx.fillStyle = '#ffffff';
      ctx.fillRect(0, 0, W, H);
      ctx.drawImage(img, 0, 0, W, H);
      canvas.toBlob(function (blob) {
        if (!blob) return;
        var url = URL.createObjectURL(blob);
        var a = document.createElement('a');
        a.href = url;
        a.download = 'gene_disease_chart_' + state.type + '.png';
        document.body.appendChild(a);
        a.click();
        setTimeout(function () { document.body.removeChild(a); URL.revokeObjectURL(url); }, 0);
      }, 'image/png');
    };
    img.src = 'data:image/svg+xml;base64,' + btoa(unescape(encodeURIComponent(xml)));
  });
  } // end __chartBoot

  // The main table script injects window.__chartApi inside a jQuery ready
  // callback, which may run after this IIFE; wait for its ready event.
  if (window.__chartApi) __chartBoot();
  else document.addEventListener('gene:api-ready', __chartBoot);
})();
"""

    html = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>HAGD · Human All Gene-Disease Association Database / 人类全基因-疾病对应数据库</title>
<style>
{datatables_css}
</style>
<style>
  :root {{
    --bg: #f4f6fb;
    --card: #ffffff;
    --ink: #1e293b;
    --muted: #64748b;
    --line: #e2e8f0;
    --primary: #4f46e5;
    --primary-2: #6366f1;
    --primary-soft: #eef2ff;
    --accent: #0ea5e9;
    --shadow: 0 12px 34px rgba(15, 23, 42, 0.07);
    --shadow-sm: 0 2px 10px rgba(15, 23, 42, 0.04);
  }}
  * {{ box-sizing: border-box; }}
  html, body {{ margin: 0; }}
  body {{
    font-family: -apple-system, BlinkMacSystemFont, "SF Pro Text", "PingFang SC", "Microsoft YaHei", sans-serif;
    font-size: 13px;
    color: var(--ink);
    background:
      radial-gradient(1100px 520px at 8% -12%, #e0e7ff 0%, transparent 58%),
      radial-gradient(900px 480px at 100% 0%, #e0f2fe 0%, transparent 52%),
      var(--bg);
    min-height: 100vh;
    -webkit-font-smoothing: antialiased;
  }}
  header {{
    position: sticky;
    top: 0;
    z-index: 30;
    display: flex;
    align-items: center;
    justify-content: space-between;
    gap: 16px;
    padding: 12px 28px;
    background: rgba(255, 255, 255, 0.84);
    backdrop-filter: blur(14px);
    -webkit-backdrop-filter: blur(14px);
    border-bottom: 1px solid rgba(226, 232, 240, 0.9);
  }}
  .brand-wrap {{ display: flex; align-items: center; gap: 12px; min-width: 0; }}
  .logo {{
    width: 40px;
    height: 40px;
    border-radius: 14px;
    background: linear-gradient(135deg, #4f46e5 0%, #0ea5e9 100%);
    color: #fff;
    display: flex;
    align-items: center;
    justify-content: center;
    box-shadow: 0 8px 20px rgba(79, 70, 229, 0.25);
    flex-shrink: 0;
  }}
  .logo svg {{ width: 22px; height: 22px; }}
  .brand {{ min-width: 0; }}
  header h1 {{
    margin: 0;
    font-size: 19px;
    font-weight: 800;
    letter-spacing: -0.02em;
    background: linear-gradient(135deg, #4f46e5 0%, #0ea5e9 100%);
    -webkit-background-clip: text;
    background-clip: text;
    color: transparent;
  }}
  .subtitle {{ margin: 2px 0 0; font-size: 12px; color: var(--muted); font-weight: 500; }}
  header h1 .cn, .subtitle .cn {{ display: none; }}
  body.cn header h1 .en {{ display: none; }}
  body.cn header h1 .cn {{ display: inline; }}
  body.cn .subtitle .en {{ display: none; }}
  body.cn .subtitle .cn {{ display: inline; }}
  .lang-switch {{
    display: inline-flex;
    padding: 4px;
    background: var(--primary-soft);
    border-radius: 999px;
    gap: 4px;
    flex-shrink: 0;
  }}
  .lang-switch button {{
    padding: 7px 16px;
    font-size: 13px;
    font-weight: 700;
    border: none;
    border-radius: 999px;
    background: transparent;
    color: var(--primary);
    cursor: pointer;
    font-family: inherit;
    transition: all 0.18s ease;
  }}
  .lang-switch button:hover {{ background: rgba(255, 255, 255, 0.7); }}
  .lang-switch button.active {{
    background: #fff;
    color: #4338ca;
    box-shadow: 0 3px 10px rgba(79, 70, 229, 0.18);
  }}

  /* ---- Page layout ---- */
  .page {{
    max-width: 1680px;
    margin: 0 auto;
    padding: 20px 28px 40px;
  }}
  .panel {{
    background: var(--card);
    border: 1px solid var(--line);
    border-radius: 20px;
    box-shadow: var(--shadow);
    padding: 18px;
  }}

  /* ---- Search ---- */
  .data-panel {{
    background: var(--card);
    border: 1px solid var(--line);
    border-radius: 20px;
    box-shadow: var(--shadow);
    padding: 18px;
  }}
  .search-row {{ display: flex; justify-content: center; margin-bottom: 22px; }}
  .controls-block {{
    padding-bottom: 14px;
  }}
  .search-box {{ position: relative; width: min(900px, 100%); }}
  .search-box svg {{
    position: absolute;
    left: 22px;
    top: 50%;
    transform: translateY(-50%);
    width: 22px;
    height: 22px;
    color: #818cf8;
    pointer-events: none;
    z-index: 2;
  }}
  .search-box input[type="search"] {{
    width: 100%;
    padding: 18px 132px 18px 58px;
    font-size: 17px;
    color: var(--ink);
    background: linear-gradient(#fff, #fff) padding-box,
                linear-gradient(135deg, #c7d2fe, #bae6fd) border-box;
    border: 2px solid transparent;
    border-radius: 999px;
    font-family: inherit;
    outline: none;
    box-shadow: 0 12px 32px rgba(79, 70, 229, 0.12), 0 2px 6px rgba(15, 23, 42, 0.04);
    transition: box-shadow 0.2s, transform 0.2s;
  }}
  .search-box input[type="search"]:hover {{
    box-shadow: 0 14px 36px rgba(79, 70, 229, 0.16), 0 2px 6px rgba(15, 23, 42, 0.05);
  }}
  .search-box input[type="search"]:focus {{
    background: linear-gradient(#fff, #fff) padding-box,
                linear-gradient(135deg, #6366f1, #0ea5e9) border-box;
    box-shadow: 0 16px 40px rgba(79, 70, 229, 0.20), 0 0 0 5px rgba(99, 102, 241, 0.10);
    transform: translateY(-1px);
  }}
  .search-box input[type="search"]::placeholder {{ color: #94a3b8; font-size: 15px; }}
  .search-btn {{
    position: absolute;
    right: 8px;
    top: 50%;
    transform: translateY(-50%);
    padding: 12px 24px;
    border: none;
    border-radius: 999px;
    background: linear-gradient(135deg, #4f46e5, #6366f1 60%, #0ea5e9);
    color: #fff;
    font-size: 14px;
    font-weight: 700;
    font-family: inherit;
    cursor: pointer;
    box-shadow: 0 6px 18px rgba(79, 70, 229, 0.30);
    transition: background 0.15s, transform 0.15s, box-shadow 0.15s;
  }}
  .search-btn:hover {{ box-shadow: 0 8px 22px rgba(79, 70, 229, 0.38); }}
  .search-btn:hover {{ background: linear-gradient(135deg, #4338ca, #4f46e5); }}
  .search-btn:active {{ transform: translateY(-50%) scale(0.98); }}
  .search-btn .cn {{ display: none; }}
  body.cn .search-btn .cn {{ display: inline; }}
  body.cn .search-btn .en {{ display: none; }}

  /* ---- Single-row table toolbar: reset + wrap left, count/chart/download right ---- */
  .table-toolbar {{
    display: flex;
    align-items: center;
    justify-content: space-between;
    gap: 12px;
    flex-wrap: nowrap;
  }}
  .toolbar-group {{
    display: flex;
    align-items: center;
    gap: 10px;
    flex: 0 0 auto;
    min-width: 0;
  }}
  .toolbar-right {{ justify-content: flex-end; }}
  /* ---- Per-column header filter ---- */
  table.dataTable thead > tr > th.col-filterable {{ padding-right: 8px !important; }}
  /* Enhanced headers use their own sort button, so hide DataTables' caret */
  table.dataTable thead th.col-filterable.sorting,
  table.dataTable thead th.col-filterable.sorting_asc,
  table.dataTable thead th.col-filterable.sorting_desc,
  table.dataTable thead th.col-filterable.sorting_asc_disabled,
  table.dataTable thead th.col-filterable.sorting_desc_disabled {{
    background-image: none !important;
  }}
  /* DataTables 1.13 also paints ▲/▼ arrows as pseudo-elements at the far right */
  table.dataTable thead th.col-filterable::before,
  table.dataTable thead th.col-filterable::after {{
    content: none !important;
    display: none !important;
  }}
  table.dataTable thead tr.letter-row th {{
    background: #edf2fa;
    border-bottom: 1px solid #e2e8f0;
    color: #63748d;
    font-size: 10.5px;
    font-weight: 800;
    letter-spacing: 0.05em;
    text-align: center;
    padding: 4px 6px !important;
    user-select: none;
    white-space: nowrap;
  }}
  .col-head {{
    display: flex;
    align-items: center;
    justify-content: flex-end;
    gap: 2px;
    width: 100%;
    min-width: 0;
  }}
  .col-head .col-title {{
    flex: 1 1 auto;
    min-width: 0;
    margin-right: auto;
    overflow: hidden;
    text-overflow: ellipsis;
    white-space: nowrap;
  }}
  .col-filterable {{ cursor: default; }}
  .col-head {{ cursor: default; }}
  .col-head .col-title {{ cursor: default; }}
  .ui-tip {{
    position: fixed;
    z-index: 6000;
    pointer-events: none;
    background: #0f172a;
    color: #fff;
    font-size: 12px;
    font-weight: 600;
    line-height: 1.3;
    padding: 4px 8px;
    border-radius: 6px;
    white-space: nowrap;
    box-shadow: 0 4px 14px rgba(15, 23, 42, 0.22);
  }}
  .ui-tip[hidden] {{ display: none; }}
  .col-filter-btn, .col-sort-btn {{
    position: relative;
    flex: 0 0 auto;
    display: inline-flex;
    align-items: center;
    justify-content: center;
    width: 22px;
    height: 22px;
    padding: 0;
    border: none;
    border-radius: 7px;
    background: transparent;
    color: #94a3b8;
    cursor: pointer;
    opacity: 0.45;
    transition: opacity 0.15s, background 0.15s, color 0.15s;
  }}
  table.dataTable thead th:hover .col-filter-btn,
  .col-filter-btn:focus-visible,
  table.dataTable thead th:hover .col-sort-btn,
  .col-sort-btn:focus-visible {{ opacity: 1; }}
  /* Touch devices have no hover: keep every header action discoverable */
  @media (hover: none) {{
    .col-filter-btn, .col-sort-btn {{ opacity: 0.6; }}
    .col-filter-btn.active, .col-sort-btn.sort-active {{ opacity: 1; }}
  }}
  .col-filter-btn:hover, .col-sort-btn:hover {{ background: #e0e7ff; color: #4338ca; }}
  .col-filter-btn svg, .col-sort-btn svg {{ width: 13px; height: 13px; display: block; }}
  .col-filter-btn.active,
  .col-sort-btn.sort-active {{
    opacity: 1;
    color: #4338ca;
    background: #e0e7ff;
  }}
  .col-filter-btn.active::after,
  .col-sort-btn.sort-active::after {{
    content: "";
    position: absolute;
    top: 3px;
    right: 3px;
    width: 6px;
    height: 6px;
    border-radius: 50%;
    background: #4f46e5;
    border: 1.5px solid #e0e7ff;
  }}
  /* DataTables re-clones the visible header (including our A/B/C letter row)
     into a zero-height sizing table inside .dataTables_scrollBody. Hide every
     row of that clone so it never adds a visible strip above the first row. */
  .dataTables_scrollBody thead tr {{ height: 0 !important; visibility: collapse !important; }}
  .dataTables_scrollBody thead th {{ height: 0 !important; padding: 0 !important; border: 0 !important; }}
  .dataTables_scrollBody thead .col-filter-btn,
  .dataTables_scrollBody thead .col-sort-btn {{ display: none !important; }}

  /* ---- Header sort menu (same order choices as the filter value list) ---- */
  .col-sort-menu {{
    position: fixed;
    z-index: 350;
    display: flex;
    flex-direction: column;
    gap: 2px;
    min-width: 204px;
    max-width: calc(100vw - 16px);
    padding: 6px;
    background: #fff;
    border: 1px solid var(--line);
    border-radius: 13px;
    box-shadow: 0 16px 38px rgba(15, 23, 42, 0.16);
  }}
  .col-sort-menu[hidden] {{ display: none; }}
  .sort-opt {{
    display: flex;
    align-items: center;
    justify-content: space-between;
    gap: 10px;
    width: 100%;
    padding: 8px 10px;
    border: 0;
    border-radius: 8px;
    background: transparent;
    color: #334155;
    font-family: inherit;
    font-size: 12.5px;
    font-weight: 600;
    text-align: left;
    cursor: pointer;
    white-space: nowrap;
  }}
  .sort-opt:hover {{ background: #eef2ff; color: #4338ca; }}
  .sort-opt.active {{ background: #e0e7ff; color: #4338ca; }}
  .sort-opt.active::after {{ content: "\\2713"; font-size: 12px; font-weight: 800; }}

  /* ---- Column filter popover ---- */
  .col-filter-pop {{
    position: fixed;
    z-index: 300;
    display: flex;
    flex-direction: column;
    width: 292px;
    max-width: calc(100vw - 16px);
    max-height: min(480px, calc(100vh - 16px));
    padding: 10px;
    background: #fff;
    border: 1px solid var(--line);
    border-radius: 14px;
    box-shadow: 0 22px 55px rgba(15, 23, 42, 0.24);
    font-size: 12.5px;
    color: #334155;
  }}
  .col-filter-pop[hidden] {{ display: none; }}
  .cf-head {{
    display: flex;
    align-items: center;
    justify-content: space-between;
    gap: 8px;
    padding: 1px 2px 8px;
  }}
  .cf-title {{
    min-width: 0;
    font-size: 13px;
    font-weight: 800;
    color: #1e293b;
    overflow: hidden;
    text-overflow: ellipsis;
    white-space: nowrap;
  }}
  .cf-x {{
    flex: 0 0 auto;
    width: 24px;
    height: 24px;
    padding: 0;
    border: none;
    border-radius: 7px;
    background: transparent;
    color: #94a3b8;
    font-size: 18px;
    line-height: 1;
    cursor: pointer;
  }}
  .cf-x:hover {{ background: #f1f5f9; color: #334155; }}
  .cf-search-wrap {{ position: relative; margin-bottom: 8px; }}
  .cf-search-wrap > svg {{
    position: absolute;
    left: 9px;
    top: 50%;
    transform: translateY(-50%);
    width: 13px;
    height: 13px;
    color: #94a3b8;
    pointer-events: none;
  }}
  .cf-search {{
    width: 100%;
    padding: 8px 10px 8px 29px;
    border: 1px solid var(--line);
    border-radius: 9px;
    background: #fff;
    font-size: 12.5px;
    font-family: inherit;
    color: var(--ink);
    outline: none;
  }}
  .cf-search:focus {{ border-color: #a5b4fc; box-shadow: 0 0 0 3px rgba(99, 102, 241, 0.12); }}
  .cf-all-row {{
    display: flex;
    align-items: center;
    justify-content: space-between;
    gap: 8px;
    padding: 2px 2px 7px;
    margin-bottom: 4px;
    border-bottom: 1px solid #eef2f7;
    font-weight: 700;
  }}
  .cf-all-row > .cf-item {{ flex: 0 0 auto; white-space: nowrap; }}
  .cf-sort-row {{ display: flex; align-items: center; gap: 4px; min-width: 0; margin-left: auto; font-size: 12px; color: var(--muted); }}
  .cf-sort-row svg {{ flex: 0 0 auto; width: 16px; height: 16px; color: var(--primary); }}
  .cf-sort {{ width: 155px; max-width: 100%; min-width: 0; padding: 6px; border: 1px solid var(--line); border-radius: 7px; background: #fff; color: var(--ink); font: inherit; }}
  .cf-list {{
    flex: 1 1 auto;
    min-height: 60px;
    overflow-y: auto;
    display: flex;
    flex-direction: column;
    gap: 1px;
    padding-right: 2px;
  }}
  .cf-item {{
    display: flex;
    align-items: center;
    gap: 8px;
    padding: 5px 6px;
    border-radius: 8px;
    cursor: pointer;
  }}
  .cf-item:hover {{ background: #f1f5f9; }}
  .cf-item input[type="checkbox"],
  .cf-all-row input[type="checkbox"] {{
    flex: 0 0 auto;
    width: 14px;
    height: 14px;
    margin: 0;
    accent-color: var(--primary);
    cursor: pointer;
  }}
  .cf-item-label {{
    flex: 1 1 auto;
    min-width: 0;
    overflow: hidden;
    text-overflow: ellipsis;
    white-space: nowrap;
  }}
  .cf-item-count {{
    flex: 0 0 auto;
    color: #94a3b8;
    font-size: 11px;
    font-variant-numeric: tabular-nums;
  }}
  .cf-empty {{ padding: 16px 8px; text-align: center; color: #94a3b8; }}
  .cf-hint {{
    padding: 7px 8px 0;
    color: #b45309;
    font-size: 11px;
    line-height: 1.45;
  }}
  .cf-foot {{
    display: flex;
    align-items: center;
    justify-content: space-between;
    gap: 8px;
    padding-top: 8px;
    margin-top: 6px;
    border-top: 1px solid #eef2f7;
  }}
  .cf-status {{
    min-width: 0;
    color: var(--muted);
    font-size: 11.5px;
    overflow: hidden;
    text-overflow: ellipsis;
    white-space: nowrap;
  }}
  .cf-actions {{
    flex: 0 0 auto;
    display: flex;
    align-items: center;
    gap: 6px;
  }}
  .cf-clear,
  .cf-apply {{
    flex: 0 0 auto;
    padding: 6px 12px;
    border-radius: 9px;
    font-size: 12px;
    font-weight: 700;
    font-family: inherit;
    cursor: pointer;
    transition: background 0.15s, border-color 0.15s;
  }}
  .cf-clear {{
    border: 1px solid var(--line);
    background: #fff;
    color: #4338ca;
  }}
  .cf-clear:hover {{ background: #eef2ff; border-color: #c7d2fe; }}
  .cf-apply {{
    border: 1px solid var(--primary);
    background: var(--primary);
    color: #fff;
  }}
  .cf-apply:hover {{ filter: brightness(0.92); }}
  .count {{
    display: inline-flex;
    align-items: center;
    justify-content: flex-end;
    height: 38px;
    min-width: 48px;
    padding: 0 2px;
    border: none;
    background: none;
    box-shadow: none;
    font-size: 19px;
    font-weight: 800;
    line-height: 1;
    color: var(--primary);
    font-variant-numeric: tabular-nums;
    white-space: nowrap;
  }}
  .count.empty {{ color: #94a3b8; }}

  /* ---- Download menu ---- */
  .download-menu {{ position: relative; flex: 0 0 auto; }}
  .chart-btn svg, #btn-reset .reset-ic, #wrap-toggle svg, #btn-export-toggle svg {{ width: 15px; height: 15px; flex: 0 0 auto; }}
  #btn-reset .reset-ic {{ display: inline-block; }}
  .download-menu .tool-btn {{ display: inline-flex; align-items: center; gap: 6px; }}
  .download-menu .caret {{ font-size: 11px; opacity: 0.85; }}
  .download-dropdown {{
    position: absolute;
    right: 0;
    top: calc(100% + 8px);
    z-index: 60;
    width: 250px;
    padding: 12px;
    background: #fff;
    border: 1px solid var(--line);
    border-radius: 16px;
    box-shadow: 0 18px 44px rgba(15, 23, 42, 0.16);
  }}
  .download-dropdown[hidden] {{ display: none; }}
  .dd-title {{
    font-size: 12px;
    font-weight: 700;
    color: var(--muted);
    margin: 0 0 8px 2px;
  }}
  .dd-option {{
    display: flex;
    align-items: center;
    gap: 9px;
    padding: 9px 10px;
    border-radius: 10px;
    font-size: 13px;
    font-weight: 600;
    color: var(--ink);
    cursor: pointer;
    transition: background 0.15s;
  }}
  .dd-option:hover {{ background: var(--primary-soft); }}
  .dd-option input {{ accent-color: var(--primary); width: 15px; height: 15px; margin: 0; cursor: pointer; }}
  .dd-confirm {{ width: 100%; margin-top: 8px; }}
  .download-dropdown .cn {{ display: none; }}
  body.cn .download-dropdown .en {{ display: none; }}
  body.cn .download-dropdown .cn {{ display: inline; }}
  .tool-btn {{
    display: inline-flex;
    align-items: center;
    justify-content: center;
    gap: 6px;
    white-space: nowrap;
    padding: 9px 16px;
    font-size: 13px;
    font-weight: 600;
    border: 1px solid var(--line);
    border-radius: 12px;
    background: var(--card);
    color: #334155;
    cursor: pointer;
    font-family: inherit;
    box-shadow: var(--shadow-sm);
    transition: all 0.18s ease;
  }}
  .tool-btn:hover {{
    border-color: #a5b4fc;
    color: #4338ca;
    background: var(--primary-soft);
    transform: translateY(-1px);
  }}
  .tool-btn:active {{ transform: translateY(0); }}
  .tool-btn.primary {{
    border-color: transparent;
    background: linear-gradient(135deg, #4f46e5, #6366f1);
    color: #fff;
    box-shadow: 0 6px 16px rgba(79, 70, 229, 0.25);
  }}
  .tool-btn.primary:hover {{
    color: #fff;
    background: linear-gradient(135deg, #4338ca, #4f46e5);
    border-color: transparent;
  }}
  .tool-btn .cn {{ display: none; }}
  body.cn .tool-btn .cn {{ display: inline; }}
  body.cn .tool-btn .en {{ display: none; }}
  /* Wrap toggle: plain button, distinct colors for on/off (no checkbox) */
  #wrap-toggle.wrap-btn[aria-pressed="true"] {{
    border-color: #a5b4fc;
    background: var(--primary);
    color: #fff;
    box-shadow: 0 6px 16px rgba(79, 70, 229, 0.28);
  }}
  #wrap-toggle.wrap-btn[aria-pressed="true"]:hover {{
    border-color: #4338ca;
    background: #4338ca;
    color: #fff;
  }}
  #wrap-toggle.wrap-btn:focus-visible {{
    outline: 2px solid #818cf8;
    outline-offset: 2px;
  }}

  /* ---- Table card ---- */
  .table-card {{
    margin-top: 18px;
    background: var(--card);
    border: 1px solid var(--line);
    border-radius: 20px;
    box-shadow: var(--shadow);
    padding: 16px 18px 12px;
  }}
  .table-card-head {{
    display: flex;
    flex-direction: column;
    align-items: center;
    justify-content: center;
    gap: 4px;
    text-align: center;
    margin-bottom: 8px;
  }}
  .table-card-head h2 {{ margin: 0; font-size: 15px; font-weight: 800; color: #334155; }}
  .table-card-head h2 .cn {{ display: none; }}
  body.cn .table-card-head h2 .en {{ display: none; }}
  body.cn .table-card-head h2 .cn {{ display: inline; }}
  .table-card-head .hint {{ font-size: 12px; color: var(--muted); }}
  .table-card-head .hint .cn {{ display: none; }}
  body.cn .table-card-head .hint .cn {{ display: inline; }}
  body.cn .table-card-head .hint .en {{ display: none; }}
  .dataTables_scroll {{
    border: 1px solid var(--line);
    border-radius: 14px;
    overflow: hidden;
    margin-top: 6px;
    background: #fff;
  }}
  .dataTables_scrollHead {{ background: #f8fafc; }}
  .dataTables_scrollBody {{
    background: #fff;
    overflow-y: auto !important;
    overflow-x: auto !important;
  }}
  .dataTables_scrollBody::-webkit-scrollbar {{ width: 11px; height: 11px; }}
  .dataTables_scrollBody::-webkit-scrollbar-track {{ background: #f1f5f9; border-radius: 999px; }}
  .dataTables_scrollBody::-webkit-scrollbar-thumb {{ background: #cbd5e1; border-radius: 999px; border: 2px solid #f1f5f9; }}
  .dataTables_scrollBody::-webkit-scrollbar-thumb:hover {{ background: #94a3b8; }}
  table.dataTable {{
    border-collapse: separate;
    border-spacing: 0;
    font-size: 12.5px;
    margin: 0 !important;
  }}
  .dataTables_scrollHead table.dataTable,
  .dataTables_scrollBody table.dataTable {{
    width: auto;
    table-layout: fixed !important;
  }}
  .dataTables_scrollHeadInner {{ min-width: 0; }}
  table.dataTable thead th {{
    position: relative;
    background: #f8fafc;
    color: #475569;
    padding: 11px 14px 11px 12px;
    white-space: nowrap;
    overflow: hidden;
    text-overflow: ellipsis;
    font-weight: 700;
    font-size: 12px;
    letter-spacing: 0.01em;
    border-bottom: 1px solid #e2e8f0;
    border-right: 1px solid #e2e8f0;
  }}
  #dt_wrapper .dataTables_scrollBody {{ border-bottom: 0; }}
  #dt_wrapper table.dataTable :is(th, td) {{ box-sizing: border-box; }}
  table.dataTable tbody td {{
    background: inherit;
    padding: 9px 12px;
    border-bottom: 1px solid #e7edf5;
    vertical-align: top;
    max-width: none;
    overflow: hidden;
    text-overflow: ellipsis;
    white-space: nowrap;
    color: #334155;
    line-height: 1.5;
  }}
  body.wrap-text table.dataTable tbody td {{
    white-space: normal;
    overflow: visible;
    text-overflow: clip;
    word-break: break-word;
    overflow-wrap: anywhere;
  }}
  table.dataTable tbody tr {{ background: #fff; }}
  table.dataTable tbody tr:nth-child(even) {{ background: #f8faff; }}
  table.dataTable tbody tr:hover {{ background: #edf2ff; }}
  table.dataTable tbody tr:last-child td {{ border-bottom: none; }}
  .gs {{ color: #4338ca; font-weight: 700; }}
  table.dataTable th.select-col,
  table.dataTable td.select-col {{
    text-align: center !important;
    padding-left: 8px !important;
    padding-right: 8px !important;
  }}
  table.dataTable th.row-num-col,
  table.dataTable td.row-num-col {{
    text-align: center !important;
    color: #64748b;
    font-size: 11px;
    font-weight: 600;
    font-variant-numeric: tabular-nums;
    padding-inline: 3px;
  }}
  .select-col input[type="checkbox"] {{
    width: 16px;
    height: 16px;
    margin: 0;
    accent-color: var(--primary);
    cursor: pointer;
    vertical-align: middle;
  }}
  td a {{
    color: #2563eb;
    text-decoration: none;
    font-weight: 500;
    padding: 1px 3px;
    border-radius: 6px;
    display: inline-block;
    transition: background 0.15s;
  }}
  td a:hover {{ background: #dbeafe; text-decoration: none; }}

  /* ---- Column resizer ---- */
  .col-resizer {{
    position: absolute;
    top: 0;
    right: 0;
    width: 8px;
    height: 100%;
    cursor: col-resize;
    z-index: 4;
    touch-action: none;
  }}
  .col-resizer::after {{
    content: "";
    position: absolute;
    right: 2px;
    top: 22%;
    bottom: 22%;
    width: 2px;
    border-radius: 2px;
    background: transparent;
    transition: background 0.15s;
  }}
  table.dataTable thead th:hover .col-resizer::after {{ background: #a5b4fc; }}
  body.col-resizing, body.col-resizing * {{ cursor: col-resize !important; user-select: none !important; }}

  /* ---- Bottom pagination row: rows-per-page left, pager + jump right ---- */
  .dataTables_wrapper .bottom {{
    display: flex;
    align-items: center;
    gap: 12px;
    flex-wrap: wrap;
    margin-top: 10px;
  }}
  .dataTables_wrapper .bottom .pg-left,
  .dataTables_wrapper .bottom .pg-center,
  .dataTables_wrapper .bottom .pg-right {{
    display: flex;
    align-items: center;
    gap: 12px;
    flex-wrap: wrap;
  }}
  .dataTables_wrapper .bottom .pg-center {{ flex: 1 1 auto; justify-content: center; }}
  .dataTables_wrapper .bottom .pg-right {{ margin-left: auto; }}
  .dataTables_wrapper .bottom .dataTables_length,
  .dataTables_wrapper .bottom .dataTables_info,
  .dataTables_wrapper .bottom .dataTables_paginate {{
    float: none !important;
    margin: 0 !important;
    padding: 0 !important;
  }}
  .page-jump {{ display: flex; align-items: center; gap: 6px; color: var(--muted); font-size: 13px; white-space: nowrap; }}
  .page-jump-input {{ width: 52px; padding: 5px 6px; border: 1px solid var(--line); border-radius: 8px; background: #fff; color: var(--ink); font: inherit; text-align: center; }}
  .page-jump-input:focus {{ outline: 2px solid #a5b4fc; outline-offset: 1px; }}
  .page-jump .page-jump-go {{ padding: 5px 11px; border-radius: 8px; font-size: 12.5px; }}
  .page-jump-input:disabled, .page-jump-go:disabled {{ opacity: 0.45; cursor: default; }}
  .dataTables_wrapper .dataTables_length {{ color: var(--muted); font-weight: 500; }}
  .dataTables_wrapper .dataTables_length select {{
    border: 1px solid var(--line);
    border-radius: 10px;
    padding: 5px 26px 5px 10px;
    margin: 0 6px;
    background-color: #fff;
    color: var(--ink);
    font-weight: 600;
    font-family: inherit;
  }}
  .dataTables_wrapper .dataTables_info {{
    color: var(--muted) !important;
    font-weight: 500;
  }}
  .dataTables_wrapper .dataTables_paginate {{
    margin-left: 0 !important;
    padding-bottom: 2px;
    display: flex;
    justify-content: center;
    align-items: center;
    gap: 2px;
    flex-wrap: wrap;
  }}
  .dataTables_wrapper .dataTables_paginate .paginate_button {{
    border-radius: 10px !important;
    border: 1px solid transparent !important;
    padding: 6px 11px !important;
    margin: 0 2px !important;
    color: #475569 !important;
    font-weight: 600;
    background: #fff !important;
    transition: all 0.15s;
  }}
  .dataTables_wrapper .dataTables_paginate .paginate_button:hover {{
    background: var(--primary-soft) !important;
    color: #4338ca !important;
    border-color: #c7d2fe !important;
  }}
  .dataTables_wrapper .dataTables_paginate .paginate_button.current,
  .dataTables_wrapper .dataTables_paginate .paginate_button.current:hover {{
    background: linear-gradient(135deg, #4f46e5, #6366f1) !important;
    color: #fff !important;
    border-color: transparent !important;
    box-shadow: 0 3px 10px rgba(79, 70, 229, 0.25);
  }}
  .dataTables_wrapper .dataTables_paginate .paginate_button.disabled,
  .dataTables_wrapper .dataTables_paginate .paginate_button.disabled:hover {{
    opacity: 0.45;
    background: transparent !important;
    border-color: transparent !important;
    color: #94a3b8 !important;
  }}
  table.dataTable tbody td.dataTables_empty {{
    text-align: center;
    color: var(--muted);
    padding: 36px 12px;
  }}

  @media (max-width: 760px) {{
    header {{ padding: 10px 16px; }}
    header h1 {{ font-size: 17px; }}
    .subtitle {{ display: block; font-size: 11.5px; margin-top: 1px; max-width: 62vw; white-space: nowrap; overflow: hidden; text-overflow: ellipsis; }}
    .logo {{ width: 34px; height: 34px; border-radius: 12px; }}
    .page {{ padding: 14px 14px 28px; }}
    .data-panel {{ padding: 14px; border-radius: 16px; }}
    .col-filter-pop {{ width: calc(100vw - 20px); }}
    /* Keep the whole toolbar on one compact row */
    .table-toolbar {{ gap: 8px; }}
    .toolbar-group {{ gap: 8px; }}
    .table-toolbar .tool-btn {{ padding: 8px 12px; }}
    .count {{ min-width: 40px; font-size: 17px; }}
    .download-dropdown {{ right: 0; left: auto; width: 240px; max-width: calc(100vw - 28px); }}
  }}

  @media (max-width: 430px) {{
    .data-panel {{ padding: 12px; }}
    .table-toolbar {{ gap: 4px; overflow-x: auto; }}
    .toolbar-group {{ gap: 4px; }}
    .table-toolbar .tool-btn {{ padding: 7px 6px; font-size: 11px; gap: 3px; border-radius: 10px; }}
    .table-toolbar .tool-btn > svg {{ width: 13px; height: 13px; }}
    .download-menu .caret {{ font-size: 9px; }}
    .count {{ min-width: 0; font-size: 15px; }}
  }}

  /* Very small phones: keep icon + text on every toolbar button */
  @media (max-width: 380px) {{
    .table-toolbar {{ gap: 3px; }}
    .toolbar-group {{ gap: 3px; }}
    .table-toolbar .tool-btn {{ padding: 6px 5px; font-size: 10.5px; gap: 2px; }}
    .table-toolbar .tool-btn > svg {{ width: 12px; height: 12px; }}
    .count {{ font-size: 14px; }}
  }}

  @media print {{
    header, .panel, .table-card-head, .dataTables_length,
    .dataTables_paginate, .dataTables_info {{ display: none !important; }}
    body {{ background: #fff; }}
    .page {{ padding: 0; max-width: none; }}
    .table-card {{ border: none; box-shadow: none; padding: 0; margin: 0; }}
    table.dataTable tbody td {{ white-space: normal; max-width: none; }}
  }}
</style>
<style>
{chart_css}
</style>
<script>
{jquery_js}
</script>
<script>
{datatables_js}
</script>
</head>
<body>

<header>
  <div class="brand-wrap">
    <div class="logo" aria-hidden="true">
      <svg viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.9" stroke-linecap="round" stroke-linejoin="round">
        <path d="M4 7h16M4 12h16M4 17h10"></path>
      </svg>
    </div>
    <div class="brand">
      <h1>HAGD</h1>
      <p class="subtitle">
        <span class="en">Human All Gene-Disease Association Database</span>
        <span class="cn">人类全基因-疾病对应数据库</span>
      </p>
    </div>
  </div>
  <div class="lang-switch">
    <button id="lang-en" class="active">EN</button>
    <button id="lang-cn">中文</button>
  </div>
</header>

<div class="page">
  <div class="search-row">
    <div class="search-box">
      <svg viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true">
        <circle cx="11" cy="11" r="7"></circle>
        <path d="M20 20l-3.5-3.5"></path>
      </svg>
      <input type="search" id="f-search" placeholder="Search: gene symbol (e.g. TP53), disease name, chromosome, UniProt/Ensembl ID...">
      <button id="btn-search" class="search-btn" type="button"><span class="en">Search</span><span class="cn">搜索</span></button>
    </div>
  </div>

  <section class="data-panel">
    <div class="controls-block">
      <div class="table-toolbar">
        <div class="toolbar-group toolbar-left">
          <button id="wrap-toggle" class="tool-btn wrap-btn" type="button" aria-pressed="false">
            <svg viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true">
              <path d="M4 6h16"></path>
              <path d="M4 12h12a3 3 0 0 1 0 6h-4"></path>
              <path d="M14 15l-3 3 3 3"></path>
              <path d="M4 18h5"></path>
            </svg>
            <span class="en btn-label">Wrap text</span><span class="cn btn-label">自动换行</span>
          </button>
          <button id="btn-reset" class="tool-btn" type="button" aria-label="Reset filters">
            <svg class="reset-ic" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true">
              <polyline points="1 4 1 10 7 10"></polyline>
              <path d="M3.51 15a9 9 0 1 0 2.13-9.36L1 10"></path>
            </svg>
            <span class="en btn-label">Reset filters</span><span class="cn btn-label">重置筛选</span>
          </button>
        </div>
        <div class="toolbar-group toolbar-right">
          <span class="count" id="result-count" role="status" aria-live="polite" aria-label="Result count">{n_rows:,}</span>
          <button id="btn-chart" class="tool-btn chart-btn" type="button" title="Chart selected rows" aria-label="Chart">
            <svg viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true">
              <line x1="6" y1="20" x2="6" y2="12"></line>
              <line x1="12" y1="20" x2="12" y2="6"></line>
              <line x1="18" y1="20" x2="18" y2="14"></line>
            </svg>
            <span class="en btn-label">Chart</span><span class="cn btn-label">绘图</span>
          </button>
          <div class="download-menu">
            <button id="btn-export-toggle" class="tool-btn primary" type="button" aria-haspopup="true" aria-expanded="false">
              <svg viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true">
                <path d="M12 3v12"></path>
                <path d="M7 10l5 5 5-5"></path>
                <path d="M4 19h16"></path>
              </svg>
              <span class="en">Download</span><span class="cn">下载</span><span class="caret">▾</span>
            </button>
            <div class="download-dropdown" id="download-dropdown" hidden>
              <div class="dd-title"><span class="en">Choose export format</span><span class="cn">选择导出格式</span></div>
              <label class="dd-option">
                <input type="radio" name="export-format" value="csv" checked>
                <span><span class="en">CSV file</span><span class="cn">CSV 文件</span> (.csv)</span>
              </label>
              <label class="dd-option">
                <input type="radio" name="export-format" value="xls">
                <span><span class="en">Excel file</span><span class="cn">Excel 表格</span> (.xls)</span>
              </label>
              <button id="btn-export-confirm" class="tool-btn primary dd-confirm" type="button">
                <span class="en">Confirm download</span><span class="cn">确认下载</span>
              </button>
            </div>
          </div>
        </div>
      </div>
    </div>

    <table id="dt"></table>
  </section>
</div>

{chart_html}

<script>
var COLS = {columns_json};
var COL_WIDTHS = {col_widths_json};
var RECORD_ROWS = {records_json};
var RECORDS = RECORD_ROWS.map(function(arr) {{
  var o = {{}};
  for (var ci = 0; ci < COLS.length; ci++) o[COLS[ci].data] = arr[ci];
  return o;
}});
RECORD_ROWS = null;
var RENDER_MAP = {render_map_json};
var DISEASE_TR = {translations_json};
var LANG = 'en';

function escCellHtml(s) {{
  return String(s).replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;');
}}

// Build hyperlinked HTML only for the rows actually displayed (lazy rendering).
function renderCellHtml(colName, value) {{
  if (value === null || value === undefined) return '';
  var s = String(value).trim();
  if (!s || s === '0' || s === '0.0') return '';
  if (colName === 'Gene_Symbol') {{
    var href = /^[A-Z0-9]{{10}}$/.test(s)
      ? 'https://www.uniprot.org/uniprotkb/' + s
      : 'https://www.ncbi.nlm.nih.gov/gene/?term=' + encodeURIComponent(s);
    return '<a href="' + href + '" target="_blank" rel="noopener noreferrer">' + escCellHtml(s) + '</a>';
  }}
  if (colName === 'UniProt_ID') {{
    return s.split(';').map(function(p) {{ return p.trim(); }}).filter(Boolean).map(function(p) {{
      return '<a href="https://www.uniprot.org/uniprotkb/' + encodeURIComponent(p) + '" target="_blank" rel="noopener noreferrer">' + escCellHtml(p) + '</a>';
    }}).join(' ');
  }}
  if (colName === 'Ensembl_ID') {{
    return s.split(';').map(function(p) {{ return p.trim(); }}).filter(Boolean).map(function(p) {{
      return '<a href="https://www.ensembl.org/Human/Search/Details?g=' + encodeURIComponent(p) + '" target="_blank" rel="noopener noreferrer">' + escCellHtml(p) + '</a>';
    }}).join(' ');
  }}
  if (colName === 'Canonical_Transcript') {{
    return s.split(';').map(function(p) {{ return p.trim(); }}).filter(Boolean).map(function(p) {{
      if (p.indexOf('ENST') === 0) {{
        return '<a href="https://www.ensembl.org/Homo_sapiens/Transcript/Summary?t=' + encodeURIComponent(p) + '" target="_blank" rel="noopener noreferrer">' + escCellHtml(p) + '</a>';
      }}
      return escCellHtml(p);
    }}).join(' ');
  }}
  if (colName === 'GO_Terms_List') {{
    var parts = s.replace(/;/g, ',').split(',').map(function(p) {{ return p.trim(); }}).filter(function(p) {{ return p.indexOf('GO:') === 0; }});
    var html = parts.slice(0, 30).map(function(p) {{
      return '<a href="http://amigo.geneontology.org/amigo/term/' + encodeURIComponent(p) + '" target="_blank" rel="noopener noreferrer">' + escCellHtml(p) + '</a>';
    }}).join(' ');
    if (parts.length > 30) html += ' <em>(+' + (parts.length - 30) + ' more)</em>';
    return html;
  }}
  return escCellHtml(s);
}}

// Column name → index map
function colIdx(name) {{
  for (var i = 0; i < COLS.length; i++) if (COLS[i].data === name) return i;
  return -1;
}}

// Pre-build searchable text per row (includes both English and Chinese disease names)
var ROW_TEXT = RECORDS.map(function(r) {{
  var parts = [];
  for (var k in r) parts.push(r[k]);
  // Also add translated disease names for Chinese-language search
  if (r['Diseases_List']) {{
    var diseases = String(r['Diseases_List']).split(';');
    diseases.forEach(function(d) {{
      d = d.trim();
      if (DISEASE_TR[d]) parts.push(DISEASE_TR[d]);
    }});
  }}
  return parts.join(' | ').toLowerCase();
}});

RECORDS.forEach(function(r, i) {{ r._rid = i; }});

$(function() {{
  var selected = {{}};
  RECORDS.forEach(function(r, i) {{ selected[i] = true; }});

  // ---- Shared filter helpers ----
  var FILTER_BLANK = '__BLANK__';
  function isBlankVal(v) {{ return v === null || v === undefined || String(v).trim() === ''; }}

  // ---- Filter state: global text query + per-column allowed-value sets ----
  // colAllowed[colName] is a Set of allowed raw cell values (FILTER_BLANK for empties).
  // A missing entry means the column is unfiltered.
  var state = {{ q: '' }};
  var colAllowed = {{}};

  function rowMatches(idx) {{
    if (state.q && ROW_TEXT[idx].indexOf(state.q) === -1) return false;
    var row = RECORDS[idx];
    var names = Object.keys(colAllowed);
    for (var n = 0; n < names.length; n++) {{
      var allowed = colAllowed[names[n]];
      if (!allowed) continue;
      var raw = row[names[n]];
      var key = isBlankVal(raw) ? FILTER_BLANK : String(raw);
      if (!allowed.has(key)) return false;
    }}
    return true;
  }}

  function applyFilters() {{
    selected = {{}};
    filteredIndices().forEach(function(i) {{ selected[i] = true; }});
    $.fn.dataTable.ext.search = [];
    $.fn.dataTable.ext.search.push(function(settings, data, idx) {{
      return rowMatches(idx);
    }});
    table.draw();
  }}

  // ---- Build column defs with bilingual titles ----
  var selectCol = {{
    title: '<input type="checkbox" id="select-all" title="Select all filtered rows">',
    data: null,
    width: '60px',
    orderable: false,
    searchable: false,
    className: 'select-col',
    defaultContent: '',
    render: function(data, type, row) {{
      if (type === 'display') {{
        var checked = selected[row._rid] ? ' checked' : '';
        return '<input type="checkbox" class="row-select" data-rid="' + row._rid + '"' + checked + '>';
      }}
      return '';
    }}
  }};

  // Page-local row number column (1..N per page, like Excel's row gutter)
  var rowNumCol = {{
    title: '#',
    data: null,
    width: '44px',
    orderable: false,
    searchable: false,
    className: 'row-num-col',
    defaultContent: '<span class="row-num"></span>'
  }};
  // ---- Custom table sort modes shared by every data column ----
  var TABLE_SORT_MODES = ['natural', 'az', 'za', 'numAsc', 'numDesc', 'countAsc', 'countDesc'];
  var tableSortMode = {{}};
  var tableFreq = {{}};
  function sortFrequency(name) {{
    if (tableFreq[name]) return tableFreq[name];
    var map = {{}};
    for (var i = 0; i < RECORDS.length; i++) {{
      var raw = RECORDS[i][name];
      var k = (raw === null || raw === undefined) ? '' : String(raw).trim();
      map[k] = (map[k] || 0) + 1;
    }}
    tableFreq[name] = map;
    return map;
  }}
  function alphaCompare(a, b) {{
    return a.localeCompare(b, LANG === 'cn' ? 'zh-Hans-CN' : 'en', {{ numeric: true, sensitivity: 'base' }});
  }}
  function registerTableSortTypes() {{
    COLS.forEach(function(c) {{
      var name = c.data;
      function compare(a, b) {{
        var sa = (a === null || a === undefined) ? '' : String(a).trim();
        var sb = (b === null || b === undefined) ? '' : String(b).trim();
        var mode = tableSortMode[name] || 'natural';
        if (mode === 'numAsc' || mode === 'numDesc') {{
          var an = Number(sa.replace(/,/g, ''));
          var bn = Number(sb.replace(/,/g, ''));
          var af = sa !== '' && isFinite(an), bf = sb !== '' && isFinite(bn);
          if (af !== bf) return af ? -1 : 1;
          var ndir = mode === 'numDesc' ? -1 : 1;
          if (af && an !== bn) return (an - bn) * ndir;
          return alphaCompare(sa, sb) * ndir;
        }}
        if (mode === 'countAsc' || mode === 'countDesc') {{
          var freq = sortFrequency(name);
          var ca = freq[sa] || 0, cb = freq[sb] || 0;
          if (ca !== cb) return (ca - cb) * (mode === 'countDesc' ? -1 : 1);
          return alphaCompare(sa, sb);
        }}
        if (mode === 'za') return -alphaCompare(sa, sb);
        if (mode === 'az') return alphaCompare(sa, sb);
        if (name === 'Chromosome') {{
          var ar = chrRankKey(sa), br = chrRankKey(sb);
          if (ar !== null && br !== null && ar !== br) return ar - br;
          if (ar !== null && br === null) return -1;
          if (ar === null && br !== null) return 1;
        }}
        return alphaCompare(sa, sb);
      }}
      var typeKey = 'gds-' + name;
      $.fn.dataTable.ext.type.order[typeKey + '-asc'] = compare;
      $.fn.dataTable.ext.type.order[typeKey + '-desc'] = function(a, b) {{ return -compare(a, b); }};
    }});
  }}
  registerTableSortTypes();

  var dtColumns = [rowNumCol, selectCol].concat(COLS.map(function(c) {{
    return {{
      title: (LANG === 'cn') ? c.title_cn : c.title,
      data: c.data,
      type: 'gds-' + c.data,
      width: (COL_WIDTHS[c.data] || 140) + 'px',
      defaultContent: '',
      // Use rendered HTML for hyperlink columns; plain text for others (DataTables escapes by default)
      render: function(data, type, row, meta) {{
        if (type === 'display') {{
          var colName = COLS[meta.col - 2].data;
          if (RENDER_MAP[colName]) {{
            return renderCellHtml(colName, data);
          }}
          // Escape HTML for non-hyperlink columns
          return (data !== null && data !== undefined) ? String(data)
            .replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;') : '';
        }}
        return data;
      }}
    }};
  }}));

  // ---- Fixed column widths & resizable columns ----
  var colWidths = [44, 60].concat(COLS.map(function(c) {{ return COL_WIDTHS[c.data] || 140; }}));

  function applyColWidths() {{
    var total = colWidths.reduce(function(a, b) {{ return a + b; }}, 0);
    var $headInner = $('#dt_wrapper .dataTables_scrollHeadInner');
    if ($headInner.length) {{
      $headInner[0].style.setProperty('width', total + 'px', 'important');
    }}
    $('#dt_wrapper .dataTables_scrollHead table, #dt_wrapper .dataTables_scrollBody table').each(function() {{
      var $t = $(this);
      var $cg = $t.children('colgroup');
      if (!$cg.length) {{
        $cg = $('<colgroup></colgroup>');
        $t.prepend($cg);
      }}
      $cg.empty();
      colWidths.forEach(function(w) {{
        $cg.append('<col style="width:' + w + 'px">');
      }});
      // Force the same total width on both header and body tables
      this.style.setProperty('width', total + 'px', 'important');
      $t.find('thead tr:not(.letter-row) > th').each(function(i) {{
        if (i < colWidths.length) this.style.width = colWidths[i] + 'px';
      }});
    }});
  }}

  function initResizableColumns() {{
    $('#dt_wrapper .dataTables_scrollHead thead tr:not(.letter-row) > th').each(function(i) {{
      if (i < 2) return;  // row-number and checkbox columns are fixed width
      var $th = $(this);
      if ($th.find('.col-resizer').length) return;
      $th.css('position', 'relative');
      var $handle = $('<span class="col-resizer" title="Drag to resize column"></span>');
      $th.append($handle);
      $handle.on('mousedown', function(e) {{
        e.preventDefault();
        e.stopPropagation();
        var startX = e.pageX;
        var startW = colWidths[i];
        $('body').addClass('col-resizing');
        function onMove(ev) {{
          var w = Math.max(60, Math.round(startW + (ev.pageX - startX)));
          if (w !== colWidths[i]) {{
            colWidths[i] = w;
            applyColWidths();
          }}
        }}
        function onUp() {{
          $('body').removeClass('col-resizing');
          $(document).off('mousemove', onMove).off('mouseup', onUp);
        }}
        $(document).on('mousemove', onMove).on('mouseup', onUp);
      }});
      $handle.on('click', function(e) {{ e.stopPropagation(); }});
    }});
    applyColWidths();
  }}

  // ---- Per-column header filter (Excel-style popover) ----
  var FUNNEL_SVG = '<svg viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true"><polygon points="22 3 2 3 10 12.46 10 19 14 21 14 12.46 22 3"></polygon></svg>';
  var SORT_SVG = '<svg viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true"><path d="M8 4v16"></path><path d="M5 17l3 3 3-3"></path><path d="M16 20V4"></path><path d="M13 7l3-3 3 3"></path></svg>';
  var SEARCH_MINI_SVG = '<svg viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true"><circle cx="11" cy="11" r="7"></circle><path d="M20 20l-3.5-3.5"></path></svg>';
  var CF_CAP = 300;
  var CF_I18N = {{
    sort: {{ en: 'Value order', cn: '选项排列' }},
    sorttip: {{ en: 'Sort', cn: '排序' }},
    natural: {{ en: 'Default', cn: '默认' }},
    az: {{ en: 'Name A → Z', cn: '名称 A → Z' }},
    za: {{ en: 'Name Z → A', cn: '名称 Z → A' }},
    numAsc: {{ en: 'Number: smallest first', cn: '数值从小到大' }},
    numDesc: {{ en: 'Number: largest first', cn: '数值从大到小' }},
    countAsc: {{ en: 'Frequency: lowest first', cn: '出现次数从少到多' }},
    countDesc: {{ en: 'Frequency: highest first', cn: '出现次数从多到少' }},
    ftitle: {{ en: 'Filter this column', cn: '筛选此列' }},
    ftip: {{ en: 'Filter', cn: '筛选' }},
    clickSort: {{ en: 'Sort', cn: '排序' }},
    title: {{ en: 'Filter', cn: '筛选' }},
    search: {{ en: 'Search values…', cn: '搜索值…' }},
    all: {{ en: 'Select all', cn: '全选' }},
    blank: {{ en: 'Blank', cn: '空值' }},
    clear: {{ en: 'Clear filter', cn: '清除筛选' }},
    apply: {{ en: 'Apply', cn: '确定' }},
    close: {{ en: 'Close', cn: '关闭' }},
    status: {{ en: '{{n}} of {{total}} selected', cn: '已选 {{n}} / {{total}} 项' }},
    hint: {{ en: 'Showing first {{n}} of {{total}} matches — type to narrow.', cn: '仅显示前 {{n}} / {{total}} 个匹配项，请输入关键词缩小范围。' }},
    empty: {{ en: 'No matching values', cn: '没有匹配的值' }},
    yes: {{ en: 'Yes', cn: '有' }},
    no: {{ en: 'No', cn: '无' }}
  }};
  function cfT(key, vars) {{
    var dict = CF_I18N[key];
    var s = dict ? (dict[LANG === 'cn' ? 'cn' : 'en'] || dict.en || key) : key;
    if (vars) {{
      Object.keys(vars).forEach(function(k) {{
        s = s.replace('{{' + k + '}}', vars[k]);
      }});
    }}
    return s;
  }}
  function escCf(s) {{
    return String(s === null || s === undefined ? '' : s)
      .replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;').replace(/"/g, '&quot;');
  }}
  // Canonical chromosome ordering: 1..22, X=23, Y=24, MT/M=25
  function chrRankKey(key) {{
    var m = /^(?:chr)?([0-9]{{1,2}}|x|y|m|mt)$/i.exec(key);
    if (!m) return null;
    var t = m[1].toLowerCase();
    if (t === 'x') return 23;
    if (t === 'y') return 24;
    if (t === 'm' || t === 'mt') return 25;
    var n = parseInt(t, 10);
    return (n >= 1 && n <= 22) ? n : null;
  }}
  function cfValueLabel(name, item) {{
    if (item.blank) return cfT('blank');
    if (name === 'Has_Disease') {{
      if (item.key === 'Yes') return cfT('yes');
      if (item.key === 'No') return cfT('no');
    }}
    return item.key;
  }}
  var uniqCache = {{}};
  function columnValues(name) {{
    if (uniqCache[name]) return uniqCache[name];
    var counts = {{}};
    var blankCount = 0;
    for (var i = 0; i < RECORDS.length; i++) {{
      var v = RECORDS[i][name];
      if (isBlankVal(v)) {{ blankCount++; continue; }}
      var key = String(v);
      counts[key] = (counts[key] || 0) + 1;
    }}
    var arr = Object.keys(counts).map(function(k) {{
      return {{ key: k, count: counts[k], blank: false }};
    }});
    if (blankCount) arr.push({{ key: FILTER_BLANK, count: blankCount, blank: true }});
    arr.sort(function(a, b) {{
      if (a.blank !== b.blank) return a.blank ? -1 : 1;
      if (name === 'Chromosome') {{
        var ra = chrRankKey(a.key), rb = chrRankKey(b.key);
        if (ra !== null && rb !== null && ra !== rb) return ra - rb;
        if (ra !== null && rb === null) return -1;
        if (ra === null && rb !== null) return 1;
      }}
      return cfValueLabel(name, a).localeCompare(
        cfValueLabel(name, b), LANG === 'cn' ? 'zh-Hans-CN' : 'en',
        {{ numeric: true, sensitivity: 'base' }}
      );
    }});
    uniqCache[name] = arr;
    return arr;
  }}
  function ensureAllowed(name) {{
    if (!colAllowed[name]) {{
      var s = new Set();
      columnValues(name).forEach(function(it) {{ s.add(it.key); }});
      colAllowed[name] = s;
    }}
    return colAllowed[name];
  }}
  function isColActive(name) {{
    var a = colAllowed[name];
    return !!(a && uniqCache[name] && a.size < uniqCache[name].length);
  }}
  function updateFunnelStates() {{
    $('#dt_wrapper .dataTables_scrollHead .col-filter-btn').each(function() {{
      $(this).toggleClass('active', isColActive($(this).attr('data-col')));
    }});
  }}
  function columnTitle(name) {{
    for (var i = 0; i < COLS.length; i++) {{
      if (COLS[i].data === name) return LANG === 'cn' ? COLS[i].title_cn : COLS[i].title;
    }}
    return name;
  }}

  // Excel-style column letters: A..Z, then AA, AB, ...
  function colLetter(n) {{
    var s = '';
    n = n + 1;
    while (n > 0) {{
      var m = (n - 1) % 26;
      s = String.fromCharCode(65 + m) + s;
      n = Math.floor((n - 1) / 26);
    }}
    return s;
  }}

  // Excel-style letter row: a dedicated row of A/B/C... above the title row
  function initColumnLetters() {{
    var $thead = $('#dt_wrapper .dataTables_scrollHead thead').first();
    if (!$thead.length) return;
    $thead.find('tr.letter-row').remove();
    var $row = $('<tr class="letter-row"></tr>');
    $row.append('<th class="letter-corner"></th><th class="letter-corner"></th>');
    for (var i = 0; i < COLS.length; i++) {{
      $row.append('<th class="letter-cell">' + colLetter(i) + '</th>');
    }}
    $thead.prepend($row);
    applyColWidths();
  }}

  function initColumnFilters() {{
    $('#dt_wrapper .dataTables_scrollHead thead tr:not(.letter-row) > th').each(function(i) {{
      if (i < 2) return;  // keep the row-number and select-all checkbox columns untouched
      var $th = $(this);
      if ($th.find('.col-filter-btn').length) return;
      var col = COLS[i - 2];
      if (!col) return;
      var title = $th.text();
      $th.addClass('col-filterable');
      $th.empty();
      var $head = $('<span class="col-head"></span>');
      $head.append($('<span class="col-title"></span>').text(title));
      $th.removeAttr('title').removeAttr('data-tip-text');
      var sortLabel = cfT('clickSort');
      var $sortBtn = $('<button type="button"></button>')
        .addClass('col-sort-btn')
        .attr('data-col', col.data)
        .attr('data-tip-text', sortLabel)
        .attr('aria-label', sortLabel + ' — ' + title)
        .attr('aria-haspopup', 'menu')
        .attr('aria-expanded', 'false')
        .html(SORT_SVG);
      var $btn = $('<button type="button"></button>')
        .addClass('col-filter-btn')
        .attr('data-col', col.data)
        .attr('data-tip-text', cfT('ftip'))
        .attr('aria-label', cfT('ftitle') + ' — ' + title)
        .html(FUNNEL_SVG);
      $head.append($btn);
      $head.append($sortBtn);
      $th.append($head);
      // Stop header clicks from reaching DataTables' own sort handler.
      $sortBtn.on('mousedown', function(e) {{ e.stopPropagation(); }});
      $sortBtn.on('click', function(e) {{
        e.preventDefault();
        e.stopPropagation();
        if (sortMenuCol === col.data && $sortMenu && !$sortMenu.prop('hidden')) closeSortMenu();
        else openSortMenu(col.data, $sortBtn);
      }});
      $btn.on('mousedown click', function(e) {{ e.stopPropagation(); }});
      $btn.on('click', function(e) {{
        e.preventDefault();
        toggleColFilter(col.data, $btn);
      }});
    }});
    updateFunnelStates();
    setSortButtonState();
  }}

  // ---- Header sort menu: same order choices as the filter value list ----
  var $sortMenu = null, sortMenuCol = null, sortMenuBtn = null;
  function setSortButtonState() {{
    $('#dt_wrapper .col-sort-btn').each(function() {{
      var name = $(this).attr('data-col');
      $(this).toggleClass('sort-active', (tableSortMode[name] || 'natural') !== 'natural');
    }});
  }}
  function ensureSortMenu() {{
    if ($sortMenu) return $sortMenu;
    $sortMenu = $('<div id="col-sort-menu" class="col-sort-menu" role="menu" hidden></div>').appendTo(document.body);
    $sortMenu.on('click', '.sort-opt', function(e) {{
      e.preventDefault();
      e.stopPropagation();
      applyTableSort(sortMenuCol, $(this).attr('data-mode'));
      closeSortMenu();
    }});
    return $sortMenu;
  }}
  function openSortMenu(name, $btn) {{
    ensureSortMenu();
    sortMenuCol = name;
    sortMenuBtn = $btn;
    var current = tableSortMode[name] || 'natural';
    $sortMenu.html(TABLE_SORT_MODES.map(function(mode) {{
      var active = mode === current;
      return '<button type="button" class="sort-opt' + (active ? ' active' : '') +
        '" data-mode="' + mode + '" role="menuitemradio" aria-checked="' + (active ? 'true' : 'false') + '">' +
        escCf(cfT(mode)) + '</button>';
    }}).join('')).prop('hidden', false);
    $btn.attr('aria-expanded', 'true');
    var r = $btn[0].getBoundingClientRect();
    var mw = $sortMenu.outerWidth(), mh = $sortMenu.outerHeight();
    var left = Math.max(6, Math.min(window.innerWidth - mw - 6, r.left));
    var top = r.bottom + 6;
    if (top + mh > window.innerHeight - 6) top = Math.max(6, r.top - mh - 6);
    $sortMenu.css({{ left: left + 'px', top: top + 'px' }});
  }}
  function closeSortMenu() {{
    if (!$sortMenu) return;
    $sortMenu.prop('hidden', true);
    if (sortMenuBtn) sortMenuBtn.attr('aria-expanded', 'false');
    sortMenuCol = null;
    sortMenuBtn = null;
  }}
  function applyTableSort(name, mode) {{
    if (!name) return;
    tableSortMode[name] = mode;
    cfSortByCol[name] = mode;
    var col = colIdx(name);
    if (col >= 0) table.order([[col + 2, 'asc']]).draw();
    setSortButtonState();
  }}
  function resetTableSort() {{
    Object.keys(tableSortMode).forEach(function(k) {{ delete tableSortMode[k]; }});
    cfSortByCol = {{}};
    closeSortMenu();
    table.order([[{default_sort_col}, 'asc']]).draw();
    setSortButtonState();
  }}
  $(document).on('mousedown', function(e) {{
    if ($sortMenu && !$sortMenu.prop('hidden') && !$(e.target).closest('#col-sort-menu, .col-sort-btn').length) closeSortMenu();
  }});
  $(document).on('keydown', function(e) {{
    if (e.key === 'Escape') closeSortMenu();
  }});
  $(window).on('scroll.uiSort resize.uiSort', closeSortMenu);

  var $cfPop = null;
  var cfActiveCol = null;
  var cfLastVisible = [];
  var cfDraftAllowed = null;
  var cfSortByCol = {{}};
  function cfSortItems(items, name, mode) {{
    return items.slice().sort(function(a, b) {{
      if (a.blank !== b.blank) return a.blank ? -1 : 1;
      var av = cfValueLabel(name, a), bv = cfValueLabel(name, b);
      var alpha = av.localeCompare(bv, LANG === 'cn' ? 'zh-Hans-CN' : 'en', {{ sensitivity: 'base' }});
      if (mode === 'az') return alpha;
      if (mode === 'za') return -alpha;
      if (mode === 'countAsc' || mode === 'countDesc') {{
        return (a.count - b.count) * (mode === 'countDesc' ? -1 : 1) || alpha;
      }}
      if (mode === 'numAsc' || mode === 'numDesc') {{
        var an = Number(String(a.key).replace(/,/g, ''));
        var bn = Number(String(b.key).replace(/,/g, ''));
        if (isFinite(an) !== isFinite(bn)) return isFinite(an) ? -1 : 1;
        if (isFinite(an) && an !== bn) return (an - bn) * (mode === 'numDesc' ? -1 : 1);
        return av.localeCompare(bv, undefined, {{ numeric: true }}) * (mode === 'numDesc' ? -1 : 1);
      }}
      if (name === 'Chromosome') {{
        var ar = chrRankKey(a.key), br = chrRankKey(b.key);
        if (ar !== null && br !== null && ar !== br) return ar - br;
        if (ar !== null && br === null) return -1;
        if (ar === null && br !== null) return 1;
      }}
      return av.localeCompare(bv, LANG === 'cn' ? 'zh-Hans-CN' : 'en', {{ numeric: true, sensitivity: 'base' }});
    }});
  }}
  function refreshCfSort() {{
    var modes = ['natural', 'az', 'za', 'numAsc', 'numDesc', 'countAsc', 'countDesc'];
    $cfPop.find('.cf-sort-row').attr('data-tip-text', cfT('sorttip')).removeAttr('title');
    $cfPop.find('.cf-sort').removeAttr('title').attr('aria-label', cfT('sorttip')).html(modes.map(function(mode) {{
      return '<option value="' + mode + '">' + escCf(cfT(mode)) + '</option>';
    }}).join('')).val(cfSortByCol[cfActiveCol] || 'natural');
  }}

  function ensurePop() {{
    if ($cfPop) return $cfPop;
    $cfPop = $(
      '<div id="col-filter-pop" class="col-filter-pop" hidden>' +
        '<div class="cf-head"><span class="cf-title"></span>' +
        '<button type="button" class="cf-x" aria-label="' + escCf(cfT('close')) + '">&times;</button></div>' +
        '<div class="cf-search-wrap">' + SEARCH_MINI_SVG +
          '<input type="text" class="cf-search" autocomplete="off" spellcheck="false" placeholder="' + escCf(cfT('search')) + '"></div>' +
        '<div class="cf-all-row"><label class="cf-item">' +
          '<input type="checkbox" class="cf-all"><span class="cf-all-label"></span></label>' +
          '<label class="cf-sort-row"><svg viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true"><path d="M8 3v18m-4-4 4 4 4-4M16 21V3m-4 4 4-4 4 4"></path></svg><select class="cf-sort"></select></label></div>' +
        '<div class="cf-list"></div>' +
        '<div class="cf-hint" hidden></div>' +
        '<div class="cf-foot"><span class="cf-status"></span>' +
          '<div class="cf-actions">' +
            '<button type="button" class="cf-clear">' + escCf(cfT('clear')) + '</button>' +
            '<button type="button" class="cf-apply">' + escCf(cfT('apply')) + '</button>' +
          '</div></div>' +
      '</div>'
    );
    $('body').append($cfPop);
    $cfPop.on('click', function(e) {{ e.stopPropagation(); }});
    $cfPop.find('.cf-x').on('click', function() {{ closeColFilter(); }});
    $cfPop.find('.cf-sort').on('change', function() {{
      cfSortByCol[cfActiveCol] = this.value;
      renderCfList();
    }});
    $cfPop.find('.cf-search').on('input', function() {{ renderCfList(); }});
    $cfPop.find('.cf-clear').on('click', function() {{
      if (!cfActiveCol || !cfDraftAllowed) return;
      cfDraftAllowed = new Set();
      columnValues(cfActiveCol).forEach(function(it) {{ cfDraftAllowed.add(it.key); }});
      $cfPop.find('.cf-search').val('');
      renderCfList();
    }});
    $cfPop.find('.cf-all').on('change', function() {{
      if (!cfActiveCol || !cfDraftAllowed) return;
      var check = this.checked;
      cfLastVisible.forEach(function(k) {{
        if (check) cfDraftAllowed.add(k); else cfDraftAllowed.delete(k);
      }});
      renderCfList();
    }});
    $cfPop.find('.cf-list').on('change', '.cf-item-check', function() {{
      if (!cfActiveCol || !cfDraftAllowed) return;
      var k = $(this).val();
      if (this.checked) cfDraftAllowed.add(k); else cfDraftAllowed.delete(k);
      syncCfAllAndStatus();
    }});
    $cfPop.find('.cf-apply').on('click', function() {{
      if (!cfActiveCol || !cfDraftAllowed) return;
      var all = columnValues(cfActiveCol);
      if (cfDraftAllowed.size === all.length) delete colAllowed[cfActiveCol];
      else colAllowed[cfActiveCol] = new Set(cfDraftAllowed);
      applyFilters();
      updateFunnelStates();
      closeColFilter();
    }});
    $(document).on('mousedown', function(e) {{
      if (cfActiveCol && $cfPop && !$.contains($cfPop[0], e.target) &&
          !$(e.target).closest('.col-filter-btn').length) {{
        closeColFilter();
      }}
    }});
    $(document).on('keydown', function(e) {{
      if (e.key === 'Escape') closeColFilter();
    }});
    window.addEventListener('resize', repositionCfPop);
    window.addEventListener('scroll', repositionCfPop, true);
    return $cfPop;
  }}

  function positionCfPop($btn) {{
    if (!$cfPop || !$btn || !$btn.length) return;
    var pop = $cfPop[0];
    var r = $btn[0].getBoundingClientRect();
    var w = $cfPop.outerWidth() || 292;
    var left = Math.min(Math.max(8, r.left), window.innerWidth - w - 8);
    pop.style.left = left + 'px';
    pop.style.top = '0px';
    var h = pop.offsetHeight;
    var top = r.bottom + 6;
    if (top + h > window.innerHeight - 8) {{
      var above = r.top - h - 6;
      top = above >= 8 ? above : Math.max(8, window.innerHeight - h - 8);
    }}
    pop.style.top = top + 'px';
  }}
  function repositionCfPop() {{
    if (!cfActiveCol || !$cfPop || $cfPop.prop('hidden')) return;
    var $btn = $('#dt_wrapper .dataTables_scrollHead .col-filter-btn[data-col="' + cfActiveCol + '"]');
    if (!$btn.length) {{ closeColFilter(); return; }}
    positionCfPop($btn);
  }}
  function openColFilter(name, $btn) {{
    var $pop = ensurePop();
    cfActiveCol = name;
    cfDraftAllowed = new Set(ensureAllowed(name));
    $pop.prop('hidden', false);
    $pop.find('.cf-title').text(cfT('title') + ' · ' + columnTitle(name));
    $pop.find('.cf-search').val('').attr('placeholder', cfT('search'));
    $pop.find('.cf-clear').text(cfT('clear'));
    $pop.find('.cf-x').attr('aria-label', cfT('close'));
    refreshCfSort();
    renderCfList();
    positionCfPop($btn);
    setTimeout(function() {{ $pop.find('.cf-search').focus(); }}, 0);
  }}
  function closeColFilter() {{
    if (!$cfPop) return;
    $cfPop.prop('hidden', true);
    cfActiveCol = null;
    cfDraftAllowed = null;
    cfLastVisible = [];
  }}
  function toggleColFilter(name, $btn) {{
    if (cfActiveCol === name && $cfPop && !$cfPop.prop('hidden')) {{
      closeColFilter();
      return;
    }}
    openColFilter(name, $btn);
  }}
  function renderCfList() {{
    if (!cfActiveCol || !$cfPop) return;
    var name = cfActiveCol;
    var all = columnValues(name);
    var draft = cfDraftAllowed || new Set();
    var q = $cfPop.find('.cf-search').val().trim().toLowerCase();
    var matched = all.filter(function(it) {{
      if (!q) return true;
      return it.key.toLowerCase() === q ||
             cfValueLabel(name, it).toLowerCase() === q;
    }});
    matched = cfSortItems(matched, name, cfSortByCol[name] || 'natural');
    cfLastVisible = matched.map(function(it) {{ return it.key; }});
    var shown = matched.slice(0, CF_CAP);
    var html = shown.map(function(it) {{
      var lab = cfValueLabel(name, it);
      var checked = draft.has(it.key) ? ' checked' : '';
      return '<label class="cf-item" title="' + escCf(lab) + '">' +
        '<input type="checkbox" class="cf-item-check" value="' + escCf(it.key) + '"' + checked + '>' +
        '<span class="cf-item-label">' + escCf(lab) + '</span>' +
        '<span class="cf-item-count">' + it.count.toLocaleString() + '</span></label>';
    }}).join('');
    $cfPop.find('.cf-list').html(html || '<div class="cf-empty">' + escCf(cfT('empty')) + '</div>');
    var $hint = $cfPop.find('.cf-hint');
    if (matched.length > CF_CAP) {{
      $hint.prop('hidden', false).text(cfT('hint', {{ n: CF_CAP, total: matched.length }}));
    }} else {{
      $hint.prop('hidden', true).text('');
    }}
    syncCfAllAndStatus();
  }}
  function syncCfAllAndStatus() {{
    if (!cfActiveCol || !$cfPop) return;
    var draft = cfDraftAllowed || new Set();
    var allCb = $cfPop.find('.cf-all')[0];
    var sel = 0;
    cfLastVisible.forEach(function(k) {{ if (draft.has(k)) sel++; }});
    allCb.checked = cfLastVisible.length > 0 && sel === cfLastVisible.length;
    allCb.indeterminate = sel > 0 && sel < cfLastVisible.length;
    $cfPop.find('.cf-all-label').text(cfT('all'));
    var total = columnValues(cfActiveCol).length;
    $cfPop.find('.cf-status').text(cfT('status', {{ n: draft.size, total: total }}));
  }}
  function refreshColFilterI18n() {{
    if (!$cfPop || !cfActiveCol) return;
    var name = cfActiveCol;
    $cfPop.find('.cf-title').text(cfT('title') + ' · ' + columnTitle(name));
    $cfPop.find('.cf-search').attr('placeholder', cfT('search'));
    $cfPop.find('.cf-clear').text(cfT('clear'));
    $cfPop.find('.cf-apply').text(cfT('apply'));
    $cfPop.find('.cf-x').attr('aria-label', cfT('close'));
    refreshCfSort();
    renderCfList();
  }}

  // ---- Init DataTables ----
  var table = $('#dt').DataTable({{
    data: RECORDS,
    columns: dtColumns,
    pageLength: 50,
    lengthMenu: [[25, 50, 100, 250, -1], [25, 50, 100, 250, 'All']],
    scrollY: '60vh',
    scrollX: true,
    scrollCollapse: true,
    deferRender: true,
    autoWidth: false,
    order: [[{default_sort_col}, 'asc']],
    dom: 'rt<"bottom"<"pg-left"l><"pg-center"i p><"pg-right"<"page-jump">>>',
    language: {{
      search: '',
      lengthMenu: (LANG === 'cn' ? '每页 _MENU_ 条' : '_MENU_ per page'),
      info: '_START_-_END_ / _TOTAL_',
      infoEmpty: (LANG === 'cn' ? '无数据' : 'No data'),
      infoFiltered: '',
      zeroRecords: (LANG === 'cn' ? '无匹配记录' : 'No matching records'),
      paginate: {{
        first: (LANG === 'cn' ? '首页' : 'First'),
        last: (LANG === 'cn' ? '末页' : 'Last'),
        next: (LANG === 'cn' ? '下一页' : 'Next'),
        previous: (LANG === 'cn' ? '上一页' : 'Previous')
      }}
    }},
    columnDefs: [
      {{ targets: {default_sort_col}, className: 'gs' }}  // bold gene symbol
    ],
    drawCallback: function(settings) {{
      var api = this.api();
      var total = api.page.info().recordsDisplay;
      var $box = $('#result-count');
      $box.toggleClass('empty', total === 0);
      $box.text(total.toLocaleString());
      applyColWidths();
      syncSelectAll();
      syncPageJump(api);
      // Excel-style page-local row numbers: 1..N restarting on every page
      var curRows = api.rows({{ page: 'current' }}).indexes();
      for (var r = 0; r < curRows.length; r++) {{
        $(api.row(curRows[r]).node()).find('.row-num').text(r + 1);
      }}
    }}
  }});

  function syncPageJump(api) {{
    var info = api.page.info();
    var pages = info.pages;
    var $jump = $('#dt_wrapper .page-jump');
    if (!$jump.find('.page-jump-input').length) {{
      $jump.html('<input class="page-jump-input" type="number" min="1" step="1" inputmode="numeric">' +
        '<span class="page-jump-total"></span>' +
        '<button type="button" class="page-jump-go tool-btn"></button>');
    }}
    $jump.find('.page-jump-total').text(LANG === 'cn' ? '/ ' + pages + ' 页' : '/ ' + pages);
    $jump.find('.page-jump-input').attr({{ max: Math.max(1, pages),
      'aria-label': LANG === 'cn' ? '跳转页码' : 'Page number' }})
      .val(pages ? info.page + 1 : '').prop('disabled', pages <= 1);
    $jump.find('.page-jump-go').text(LANG === 'cn' ? '跳转' : 'Go').prop('disabled', pages <= 1);
  }}
  function jumpToPage() {{
    var $input = $('#dt_wrapper .page-jump-input');
    var info = table.page.info();
    var value = $input.val().trim();
    var page = Number(value);
    if (!value || !Number.isFinite(page) || !Number.isInteger(page)) {{
      $input.val(info.pages ? info.page + 1 : '');
      return;
    }}
    page = Math.max(1, Math.min(info.pages, page));
    if (info.pages) table.page(page - 1).draw('page');
  }}
  $('#dt_wrapper').on('click', '.page-jump-go', jumpToPage);
  $('#dt_wrapper').on('keydown', '.page-jump-input', function(e) {{
    if (e.key === 'Enter') {{ e.preventDefault(); jumpToPage(); }}
  }});
  syncPageJump(table);

  // ---- Instant tooltips for table header filter / sort controls ----
  var $uiTip = $('<div class="ui-tip" role="tooltip" hidden></div>').appendTo(document.body);
  function showUiTip(text, el) {{
    if (!text) return;
    $uiTip.text(text).prop('hidden', false);
    var r = el.getBoundingClientRect();
    var tw = $uiTip.outerWidth(), th = $uiTip.outerHeight();
    var left = r.left + r.width / 2 - tw / 2;
    left = Math.max(6, Math.min(window.innerWidth - tw - 6, left));
    var top = r.bottom + 6;
    if (top + th > window.innerHeight - 6) top = r.top - th - 6;
    $uiTip.css({{ left: left + 'px', top: top + 'px' }});
  }}
  function hideUiTip() {{ $uiTip.prop('hidden', true); }}
  $(document).on('mouseover.uiTip focusin.uiTip', '[data-tip-text]', function(e) {{
    var $el = $(e.target).closest('[data-tip-text]');
    if ($el.length) showUiTip($el.attr('data-tip-text'), $el[0]);
  }});
  $(document).on('mouseout.uiTip focusout.uiTip', '[data-tip-text]', function(e) {{
    var to = e.relatedTarget;
    if (to && $(to).closest('[data-tip-text]').length) return;
    hideUiTip();
  }});
  $(window).on('scroll.uiTip resize.uiTip', hideUiTip);

  // Enhance header with sort / filter buttons; clicking a title itself does nothing
  function stopTitleSort(e) {{
    var t = e.target;
    if (!t || !t.closest) return;
    var th = t.closest('thead tr:not(.letter-row) > th');
    if (!th) return;
    if (t.closest('.col-filter-btn, .col-sort-btn, .col-resizer')) return;
    e.stopPropagation();
    e.preventDefault();
  }}
  var dtWrapEl = document.getElementById('dt_wrapper');
  if (dtWrapEl) {{
    dtWrapEl.addEventListener('click', stopTitleSort, true);
    dtWrapEl.addEventListener('mousedown', stopTitleSort, true);
  }}
  initColumnFilters();
  initColumnLetters();
  initResizableColumns();

  // ---- Bind controls ----
  var timer = null;
  function runSearch() {{
    state.q = $('#f-search').val().trim().toLowerCase();
    clearTimeout(timer);
    applyFilters();
  }}
  $('#f-search').on('input', function() {{
    state.q = $(this).val().trim().toLowerCase();
    clearTimeout(timer);
    timer = setTimeout(applyFilters, 200);
  }});
  $('#f-search').on('keydown', function(e) {{
    if (e.key === 'Enter') {{ e.preventDefault(); runSearch(); }}
  }});
  $('#btn-search').on('click', runSearch);
  $('#wrap-toggle').on('click', function() {{
    var on = !$('body').hasClass('wrap-text');
    $('body').toggleClass('wrap-text', on);
    this.setAttribute('aria-pressed', on ? 'true' : 'false');
    applyColWidths();
    setTimeout(applyColWidths, 0);
  }});
  $(window).on('resize', function() {{ applyColWidths(); }});

  // ---- Filtered records (same predicate as applyFilters) ----
  function filteredIndices() {{
    var out = [];
    for (var i = 0; i < RECORDS.length; i++) {{
      if (rowMatches(i)) out.push(i);
    }}
    return out;
  }}

  function filteredRecords() {{
    return filteredIndices().map(function(i) {{ return RECORDS[i]; }});
  }}

  function selectedRecords() {{
    var out = [];
    for (var i = 0; i < RECORDS.length; i++) {{
      if (selected[i]) out.push(RECORDS[i]);
    }}
    return out;
  }}

  // Expose selection/data to the standalone Chart Studio module
  window.__chartApi = {{
    getSelected: selectedRecords,
    getLang: function () {{ return LANG; }},
    getCols: function () {{ return COLS; }}
  }};
  document.dispatchEvent(new Event('gene:api-ready'));

  function syncSelectAll() {{
    var idxs = filteredIndices();
    var selCount = 0;
    for (var k = 0; k < idxs.length; k++) {{
      if (selected[idxs[k]]) selCount++;
    }}
    var $sa = $('#select-all');
    if ($sa.length) {{
      $sa.prop('checked', idxs.length > 0 && selCount === idxs.length);
      $sa.prop('indeterminate', selCount > 0 && selCount < idxs.length);
    }}
    $('.row-select').each(function() {{
      var rid = parseInt($(this).attr('data-rid'), 10);
      this.checked = !!selected[rid];
    }});
  }}

  // ---- Row selection events ----
  $('#dt_wrapper').on('click', '#select-all', function(e) {{ e.stopPropagation(); }});
  $('#dt_wrapper').on('change', '#select-all', function() {{
    var idxs = filteredIndices();
    var check = this.checked;
    for (var k = 0; k < idxs.length; k++) {{
      if (check) selected[idxs[k]] = true; else delete selected[idxs[k]];
    }}
    syncSelectAll();
  }});
  $('#dt_wrapper').on('change', '.row-select', function() {{
    var rid = parseInt($(this).attr('data-rid'), 10);
    if (this.checked) selected[rid] = true; else delete selected[rid];
    syncSelectAll();
  }});

  function downloadBlob(content, filename, mime) {{
    var blob = new Blob([content], {{ type: mime }});
    var url = URL.createObjectURL(blob);
    var a = document.createElement('a');
    a.href = url;
    a.download = filename;
    document.body.appendChild(a);
    a.click();
    setTimeout(function() {{ document.body.removeChild(a); URL.revokeObjectURL(url); }}, 0);
  }}

  function escHtml(v) {{
    return String(v === null || v === undefined ? '' : v)
      .replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;');
  }}

  function csvCell(v) {{
    var s = String(v === null || v === undefined ? '' : v);
    if (/[",\\r\\n]/.test(s)) return '"' + s.replace(/"/g, '""') + '"';
    return s;
  }}

  function colNames() {{
    return COLS.map(function(c) {{ return c.data; }});
  }}

  // ---- Reset all filters (global search + every column filter) ----
  $('#btn-reset').on('click', function() {{
    state.q = '';
    colAllowed = {{}};
    $('#f-search').val('');
    closeColFilter();
    resetTableSort();
    updateFunnelStates();
    applyFilters();
  }});

  // ---- Export helpers (selected rows only) ----
  function exportCsv() {{
    var cols = colNames();
    var rows = selectedRecords();
    if (!rows.length) {{
      alert(LANG === 'cn' ? '请先勾选要导出的行' : 'Please select at least one row to export.');
      return;
    }}
    var lines = [cols.map(csvCell).join(',')];
    rows.forEach(function(r) {{
      lines.push(cols.map(function(c) {{ return csvCell(r[c]); }}).join(','));
    }});
    downloadBlob('\\ufeff' + lines.join('\\r\\n'), 'gene_disease_selected.csv', 'text/csv;charset=utf-8;');
  }}

  function exportExcel() {{
    var cols = colNames();
    var rows = selectedRecords();
    if (!rows.length) {{
      alert(LANG === 'cn' ? '请先勾选要导出的行' : 'Please select at least one row to export.');
      return;
    }}
    var html = '<html><head><meta charset="utf-8"></head><body><table border="1"><thead><tr>';
    cols.forEach(function(c) {{ html += '<th>' + escHtml(c) + '</th>'; }});
    html += '</tr></thead><tbody>';
    rows.forEach(function(r) {{
      html += '<tr>';
      cols.forEach(function(c) {{ html += '<td>' + escHtml(r[c]) + '</td>'; }});
      html += '</tr>';
    }});
    html += '</tbody></table></body></html>';
    downloadBlob('\\ufeff' + html, 'gene_disease_selected.xls', 'application/vnd.ms-excel;charset=utf-8;');
  }}

  // ---- Export dropdown menu ----
  var $dd = $('#download-dropdown');
  var $ddToggle = $('#btn-export-toggle');
  $ddToggle.on('click', function(e) {{
    e.stopPropagation();
    var open = $dd.prop('hidden');
    $dd.prop('hidden', !open);
    $ddToggle.attr('aria-expanded', open ? 'true' : 'false');
  }});
  $('#btn-export-confirm').on('click', function() {{
    var fmt = $('input[name="export-format"]:checked').val();
    if (fmt === 'xls') exportExcel(); else exportCsv();
    $dd.prop('hidden', true);
    $ddToggle.attr('aria-expanded', 'false');
  }});
  $(document).on('click', function(e) {{
    if (!$(e.target).closest('.download-menu').length) {{
      $dd.prop('hidden', true);
      $ddToggle.attr('aria-expanded', 'false');
    }}
  }});

  // ---- Language toggle: two mutually-exclusive buttons ----
  function setLang(newLang) {{
    if (LANG === newLang) return;
    LANG = newLang;
    $('body').toggleClass('cn', LANG === 'cn');
    $('#lang-en').toggleClass('active', LANG === 'en');
    $('#lang-cn').toggleClass('active', LANG === 'cn');

    // Keep compact/icon-only toolbar buttons accessible in both languages
    $('#btn-reset').attr('aria-label', LANG === 'cn' ? '重置筛选' : 'Reset filters');
    $('#btn-chart').attr('aria-label', LANG === 'cn' ? '绘图' : 'Chart');

    // Update search placeholder
    $('#f-search').attr('placeholder',
      LANG === 'cn'
        ? '搜索：基因符号（如 TP53）、疾病名称、染色体号、UniProt/Ensembl 编号、转录本编号...'
        : 'Search: gene symbol (e.g. TP53), disease name, chromosome, UniProt/Ensembl/Transcript ID...'
    );

    // Column-filter popover language is refreshed together with the headers below.

    // 更新实际表格实例的语言配置。
    var oSettings = table.settings()[0];
    var oLang = oSettings.oLanguage;
    oLang.sLengthMenu = (LANG === 'cn' ? '每页 _MENU_ 条' : '_MENU_ per page');
    oLang.sInfo = '_START_-_END_ / _TOTAL_';
    oLang.sInfoEmpty = (LANG === 'cn' ? '无数据' : 'No data');
    oLang.sInfoFiltered = '';
    oLang.sZeroRecords = (LANG === 'cn' ? '无匹配记录' : 'No matching records');
    var oPag = oLang.oPaginate || (oLang.oPaginate = {{}});
    oPag.sFirst = (LANG === 'cn' ? '首页' : 'First');
    oPag.sLast = (LANG === 'cn' ? '末页' : 'Last');
    oPag.sNext = (LANG === 'cn' ? '下一页' : 'Next');
    oPag.sPrevious = (LANG === 'cn' ? '上一页' : 'Previous');
    // Update "All" label in page-length select (DataTables re-renders select on draw)
    oSettings.aLengthMenu = [[25, 50, 100, 250, -1], [25, 50, 100, 250, (LANG === 'cn' ? '全部' : 'All')]];

    // Update column headers in place (no full re-init needed)
    closeSortMenu();
    var $hdr = $('#dt_wrapper .dataTables_scrollHead thead tr:not(.letter-row) > th');
    if (!$hdr.length) $hdr = $('#dt thead tr:not(.letter-row) > th');
    $hdr.each(function(i) {{
      if (i < 2) return;  // keep row-number and select-all checkbox headers
      var c = COLS[i - 2];
      if (c) {{
        var txt = LANG === 'cn' ? c.title_cn : c.title;
        var $title = $(this).find('.col-title');
        if ($title.length) $title.text(txt); else $(this).text(txt);
        var $th = $(this);
        $th.removeAttr('title').removeAttr('data-tip-text');
        $th.find('.col-sort-btn')
          .removeAttr('title')
          .attr('data-tip-text', cfT('clickSort'))
          .attr('aria-label', cfT('clickSort') + ' — ' + txt);
        $th.find('.col-filter-btn')
          .removeAttr('title')
          .attr('data-tip-text', cfT('ftip'))
          .attr('aria-label', cfT('ftitle') + ' — ' + txt);
      }}
    }});
    initColumnFilters();
    initColumnLetters();
    initResizableColumns();
    refreshColFilterI18n();
    // Force DataTables to re-render the length select with updated label
    var $len = $('select[name="dt_length"]');
    if ($len.length) {{
      var cur = $len.val();
      $len.empty();
      oSettings.aLengthMenu[1].forEach(function(label, i) {{
        $len.append($('<option>').val(oSettings.aLengthMenu[0][i]).text(label));
      }});
      $len.val(cur);
      var $label = $len.closest('label');
      $len.detach();
      $label.empty();
      if (LANG === 'cn') {{
        $label.append(document.createTextNode('每页 '), $len, document.createTextNode(' 条'));
      }} else {{
        $label.append($len, document.createTextNode(' per page'));
      }}
    }}
    table.draw(false);
    document.dispatchEvent(new Event('gene:langchange'));
  }}

  $('#lang-en').on('click', function() {{ setLang('en'); }});
  $('#lang-cn').on('click', function() {{ setLang('cn'); }});
}});
</script>
<script>
{chart_js}
</script>

</body>
</html>
"""

    with open(OUTPUT_HTML, "w", encoding="utf-8") as f:
        f.write(html)

    size_mb = os.path.getsize(OUTPUT_HTML) / 1024 / 1024
    print(f"  HTML written: {OUTPUT_HTML}")
    print(f"  Size: {size_mb:.2f} MB | Rows: {n_rows:,} | Columns: {n_cols}")
    print(f"  Features: bilingual toggle (EN/CN), hyperlinks for UniProt/Ensembl/GO/Transcript")
    print(f"  Done.")


if __name__ == "__main__":
    build_html()
