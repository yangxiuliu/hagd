"""
Step 6: Enrich gene-disease associations with NCBI GeneID and ClinVar links.

This fixes issues in the original step 3 output:
1. Lost GeneID column (needed for NCBI Gene database links)
2. Empty PMID column (the gene_condition_source_id file has no PMID field)

Strategy:
  - Read raw ClinVar file to recover GeneID for each gene-disease pair
  - Build NCBI Gene URL: https://www.ncbi.nlm.nih.gov/gene/{GeneID}
  - Build ClinVar search URL: https://www.ncbi.nlm.nih.gov/clinvar/?term={GeneSymbol}[gene]
  - If variant_summary.txt.gz happens to contain a PMID column, extract PMIDs per GeneID.
    Current ClinVar variant_summary releases (43 columns) do NOT include PMIDs; in that
    case PMID fields are set to 0/'' and a warning is printed.

Inputs:
    data/clinvar_gene_condition_source_id_*.tsv              (newest raw ClinVar download)
    results/03_disease_associations/gene_disease_associations_raw.csv  (step 3 output)
Outputs:
    results/06_disease_links/gene_disease_associations_complete.csv
        (with GeneID, NCBI_Gene_URL, ClinVar_Gene_URL, NumberOfPMIDs, PMIDs)
"""

import os
import glob
import gzip
import time
import requests
import pandas as pd
from collections import defaultdict

# 项目根目录默认为本脚本上两级（scripts/ 的父目录）；换机无需修改，
# 也可用环境变量 GENE_DISEASE_HOME 显式覆盖
PROJECT_DIR = os.environ.get(
    "GENE_DISEASE_HOME",
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
)
DATA_DIR = os.path.join(PROJECT_DIR, "data")
RESULTS_DIR = os.path.join(PROJECT_DIR, "results")
IN_DIR = os.path.join(RESULTS_DIR, "03_disease_associations")
OUT_DIR = os.path.join(RESULTS_DIR, "06_disease_links")
os.makedirs(OUT_DIR, exist_ok=True)
IN_FILE = os.path.join(IN_DIR, "gene_disease_associations_raw.csv")
OUT_FILE = os.path.join(OUT_DIR, "gene_disease_associations_complete.csv")

CLINVAR_VARIANT_URL = "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz"


def find_clinvar_file():
    """Find the newest downloaded ClinVar gene_condition_source_id file."""
    files = sorted(glob.glob(os.path.join(DATA_DIR, "clinvar_gene_condition_source_id_*.tsv")))
    return files[-1] if files else None


def build_geneid_map(clinvar_file):
    """Build {Gene_Symbol: GeneID} mapping from raw ClinVar file."""
    df = pd.read_csv(clinvar_file, sep='\t', dtype=str).fillna('')
    geneid_map = {}
    for gene_field, gid in zip(df.get('AssociatedGenes', []), df.get('#GeneID', [])):
        gid = str(gid).strip()
        if not gid:
            continue
        for gene in str(gene_field).replace(';', ',').replace('|', ',').split(','):
            gene = gene.strip()
            if gene and gene not in geneid_map:
                geneid_map[gene] = gid
    return geneid_map


def download_variant_summary(refresh=False):
    """Use local variant_summary.txt.gz when present; download only if missing or refresh=True."""
    local_file = os.path.join(DATA_DIR, "clinvar_variant_summary.txt.gz")
    if os.path.exists(local_file) and not refresh:
        print(f"  Using local variant_summary.txt.gz ({os.path.getsize(local_file)/1024/1024:.1f} MB)")
        return local_file

    print("  Downloading variant_summary.txt.gz from ClinVar FTP...")
    tmp_file = local_file + ".part"
    try:
        with requests.get(CLINVAR_VARIANT_URL, timeout=(15, 180), stream=True) as r:
            if r.status_code == 200:
                with open(tmp_file, 'wb') as f:
                    for chunk in r.iter_content(chunk_size=65536):
                        if chunk:
                            f.write(chunk)
                os.replace(tmp_file, local_file)
                size_mb = os.path.getsize(local_file) / 1024 / 1024
                print(f"  Downloaded: {size_mb:.1f} MB")
                return local_file
            print(f"  Download failed (HTTP {r.status_code})")
    except Exception as e:
        print(f"  Download error: {e}")
        if os.path.exists(tmp_file):
            os.remove(tmp_file)

    if os.path.exists(local_file):
        print(f"  Falling back to existing local variant_summary.txt.gz")
        return local_file
    return None


def build_pmid_counts(variant_file, geneid_set):
    """Build {GeneID_str: (pmid_count, pmid_list)} from variant_summary.

    variant_summary.txt.gz columns (selected):
      #AlleleID, Type, Name, GeneID, GeneSymbol, HGNC_ID, ClinicalSignificance,
      ...
      LastEvaluated, ...
      PhenotypeIDs, ...
      SubmittedPMIDs (column with semicolon-separated PMIDs)
    """
    print(f"  Parsing variant_summary for PMID data...")
    pmid_data = defaultdict(lambda: {'count': 0, 'pmids': set()})

    try:
        with gzip.open(variant_file, 'rt', encoding='utf-8') as f:
            header = f.readline().strip().split('\t')
            # Find column indices
            geneid_idx = header.index('GeneID') if 'GeneID' in header else -1
            pmid_idx = -1
            for i, col in enumerate(header):
                if 'PMID' in col:
                    pmid_idx = i
                    break

            if geneid_idx < 0:
                print(f"  ERROR: GeneID column not found in variant_summary")
                return pmid_data
            if pmid_idx < 0:
                print("  WARNING: variant_summary has no PMID column; PMID fields will remain 0/empty.")
                print(f"  Available columns: {header}")
                return pmid_data

            line_count = 0
            matched = 0
            for line in f:
                parts = line.strip().split('\t')
                if len(parts) <= max(geneid_idx, pmid_idx):
                    continue
                line_count += 1

                geneid = parts[geneid_idx].strip()
                if not geneid or geneid == '-1':
                    continue

                # Only track GeneIDs in our set
                if geneid not in geneid_set:
                    continue

                if pmid_idx >= 0:
                    pmid_field = parts[pmid_idx].strip()
                    if pmid_field:
                        pmids = [p.strip() for p in pmid_field.replace('|', ';').split(';') if p.strip()]
                        for p in pmids:
                            if p.isdigit():
                                pmid_data[geneid]['pmids'].add(p)
                matched += 1

            print(f"  Processed {line_count:,} variants; {matched:,} matched our genes")
            return pmid_data

    except Exception as e:
        print(f"  Error parsing variant_summary: {e}")
        return pmid_data


def main(argv=None):
    import argparse
    parser = argparse.ArgumentParser(description="Step 6: ClinVar GeneID/URL enrichment")
    parser.add_argument("--refresh-variant-summary", action="store_true",
                        help="Force re-downloading variant_summary.txt.gz")
    args, _ = parser.parse_known_args(argv)

    print("=" * 60)
    print("STEP 6: Enriching gene-disease data with GeneID, URLs, and PMIDs")
    print("=" * 60)

    if not os.path.exists(IN_FILE):
        print(f"ERROR: {IN_FILE} not found. Run 03_fetch_disease_associations.py first.")
        return

    assoc = pd.read_csv(IN_FILE, dtype=str).fillna('')
    print(f"Loaded {len(assoc):,} gene-disease associations")

    # Step A: Recover GeneID from raw ClinVar file
    clinvar_file = find_clinvar_file()
    if not clinvar_file:
        print("ERROR: ClinVar gene_condition_source_id file not found in data/")
        return

    print(f"\n[A] Recovering GeneID from {os.path.basename(clinvar_file)}...")
    geneid_map = build_geneid_map(clinvar_file)
    print(f"  Built gene→GeneID map: {len(geneid_map):,} genes")

    # Add GeneID column
    assoc['GeneID'] = assoc['Gene_Symbol'].map(lambda g: geneid_map.get(g, ''))

    # Build URLs
    print("\n[B] Building NCBI Gene and ClinVar URLs...")
    assoc['NCBI_Gene_URL'] = assoc['GeneID'].apply(
        lambda gid: f"https://www.ncbi.nlm.nih.gov/gene/{gid}" if gid else ''
    )
    assoc['ClinVar_Gene_URL'] = assoc['Gene_Symbol'].apply(
        lambda g: f"https://www.ncbi.nlm.nih.gov/clinvar/?term={g}%5Bgene%5D" if g else ''
    )

    found_geneid = (assoc['GeneID'] != '').sum()
    print(f"  GeneID found for {found_geneid:,}/{len(assoc):,} associations")

    # Step C: Get PMID data from variant_summary (only if a PMID column exists)
    print("\n[C] Fetching PMID data from ClinVar variant_summary.txt.gz...")
    variant_file = download_variant_summary(refresh=args.refresh_variant_summary)
    if variant_file:
        geneid_set = set(assoc['GeneID'].unique()) - {''}
        print(f"  Need PMID data for {len(geneid_set):,} unique GeneIDs")
        pmid_data = build_pmid_counts(variant_file, geneid_set)

        # Map back to associations
        def get_pmid_count(gid):
            if gid and gid in pmid_data:
                return len(pmid_data[gid]['pmids'])
            return 0

        def get_pmid_list(gid):
            if gid and gid in pmid_data:
                return ';'.join(sorted(pmid_data[gid]['pmids'])[:20])
            return ''

        assoc['NumberOfPMIDs'] = assoc['GeneID'].apply(get_pmid_count)
        assoc['PMIDs'] = assoc['GeneID'].apply(get_pmid_list)

        genes_with_pmids = (assoc['NumberOfPMIDs'].astype(int) > 0).sum()
        total_pmids = assoc['NumberOfPMIDs'].astype(int).sum()
        print(f"  Associations with PMIDs: {genes_with_pmids:,}/{len(assoc):,}")
        print(f"  Total PMID references: {total_pmids:,}")
    else:
        print("  Skipped PMID enrichment (no variant_summary file available)")
        assoc['NumberOfPMIDs'] = '0'
        assoc['PMIDs'] = ''

    # Save
    assoc.to_csv(OUT_FILE, index=False, encoding='utf-8-sig')
    print(f"\nSaved: {OUT_FILE}")

    # Sample
    print("\n--- Sample rows (TP53) ---")
    tp53 = assoc[assoc['Gene_Symbol'] == 'TP53'].head(3)
    if len(tp53) > 0:
        for _, r in tp53.iterrows():
            print(f"  {r['Gene_Symbol']} | GeneID={r['GeneID']} | {r['DiseaseName']}")
            print(f"    NCBI Gene: {r['NCBI_Gene_URL']}")
            print(f"    ClinVar:   {r['ClinVar_Gene_URL']}")
            print(f"    PMIDs:     {r['NumberOfPMIDs']} ({r['PMIDs'][:80]}...)")


if __name__ == "__main__":
    main()
