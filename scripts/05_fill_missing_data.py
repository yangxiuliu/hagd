"""
Step 5: Fill missing Ensembl_ID / chromosome / location data using Ensembl + UniProt batch APIs.

Problem: In step 2 (mygene.info batch query), some genes return chromosome coordinates but
no Ensembl gene ID, and a small set of UniProt TrEMBL accessions get neither. This script
fills those gaps by querying the original databases directly:

Strategy 1 (Ensembl batch POST /lookup/symbol/human):
    For genes that have an HGNC symbol but no Ensembl_ID, query Ensembl directly.
    Works in batches of 500 symbols per request.

Strategy 2 (UniProt REST search by accession):
    For genes that have only a UniProt accession (TrEMBL, e.g. A0A0G2JRQ6) and no Ensembl_ID,
    query UniProt for the cross-reference to Ensembl transcript/gene ID, plus disease info
    (acts as a supplementary disease source for these under-annotated genes).

Inputs:
    results/02_gene_locations/gene_locations_raw.csv (from step 2)
Outputs:
    results/05_missing_data_fill/gene_locations_complete.csv
    results/05_missing_data_fill/uniprot_supplement.csv
"""

import os
import re
import json
import time
import requests
import pandas as pd

# 项目根目录默认为本脚本上两级（scripts/ 的父目录）；换机无需修改，
# 也可用环境变量 GENE_DISEASE_HOME 显式覆盖
PROJECT_DIR = os.environ.get(
    "GENE_DISEASE_HOME",
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
)
RESULTS_DIR = os.path.join(PROJECT_DIR, "results")
IN_DIR = os.path.join(RESULTS_DIR, "02_gene_locations")
OUT_DIR = os.path.join(RESULTS_DIR, "05_missing_data_fill")
os.makedirs(OUT_DIR, exist_ok=True)
ENSEMBL_API = "https://rest.ensembl.org"
UNIPROT_API = "https://rest.uniprot.org"

VALID_CHROMS = {str(i) for i in range(1, 23)} | {"X", "Y", "MT"}


def normalize_chrom(chrom):
    c = str(chrom or "").strip()
    if c in VALID_CHROMS:
        return c
    if c.lower().startswith("chr") and c[3:] in VALID_CHROMS:
        return c[3:]
    return c

# Regex for valid HGNC symbols (uppercase letter + 1-9 alphanumerics, not all-uppercase-6+)
HGNC_RE = re.compile(r'^[A-Z][A-Za-z0-9]{1,9}$')
ALLCAPS_6PLUS_RE = re.compile(r'^[A-Z0-9]{6,}$')

# Regex for strict UniProt accession validation:
#   Swiss-Prot (6 chars): [OPQ][0-9][A-Z0-9]{3}[0-9]                e.g. Q9NRG9, P04637
#   TrEMBL (10 chars):    [A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2}  e.g. A0A0G2JRQ6
# Must match the ENTIRE string (^...$) so we don't misclassify gene symbols like "C3orf33".
SWISSPROT_RE = re.compile(r'^[OPQ][0-9][A-Z0-9]{3}[0-9]$')
TREMBL_RE = re.compile(r'^[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2}$')


def is_valid_hgnc(symbol):
    return bool(HGNC_RE.match(symbol)) and not bool(ALLCAPS_6PLUS_RE.match(symbol))


def is_uniprot_accession(s):
    """Strict UniProt accession check; rejects gene symbols like 'C3orf33'."""
    if not s:
        return False
    s = s.strip()
    return bool(SWISSPROT_RE.match(s) or TREMBL_RE.match(s))


# ---------------------------------------------------------------------------
# Strategy 1: Ensembl batch lookup by HGNC symbol
# ---------------------------------------------------------------------------

def fetch_ensembl_batch(symbols, batch_size=500, max_retries=3):
    """Query Ensembl POST /lookup/symbol/human in batches of 500."""
    results = {}
    total = len(symbols)
    n_batches = (total + batch_size - 1) // batch_size

    print(f"  Querying Ensembl for {total} genes in {n_batches} batches (size={batch_size})...")

    for batch_idx in range(n_batches):
        start = batch_idx * batch_size
        end = min(start + batch_size, total)
        batch = symbols[start:end]

        for attempt in range(max_retries):
            try:
                resp = requests.post(
                    f"{ENSEMBL_API}/lookup/symbol/human",
                    headers={"Accept": "application/json", "Content-Type": "application/json"},
                    data=json.dumps({"symbols": batch}),
                    timeout=60
                )
                if resp.status_code == 200:
                    data = resp.json()
                    for sym, info in data.items():
                        if info:
                            results[sym] = {
                                "Ensembl_ID": info.get("id", ""),
                                "Chromosome": normalize_chrom(info.get("seq_region_name", "")),
                                "Start": int(info.get("start", 0) or 0),
                                "End": int(info.get("end", 0) or 0),
                                "Strand": str(info.get("strand", "")),
                                "Gene_Type": info.get("biotype", ""),
                                "Canonical_Transcript": info.get("canonical_transcript", ""),
                                "Assembly": info.get("assembly_name", ""),
                            }
                    break
                elif resp.status_code == 429:
                    time.sleep(2 + attempt * 2)
                else:
                    print(f"    Batch {batch_idx+1}: HTTP {resp.status_code}")
                    break
            except Exception as e:
                if attempt == max_retries - 1:
                    print(f"    Batch {batch_idx+1} error: {e}")
                time.sleep(1 + attempt * 2)

        if (batch_idx + 1) % 5 == 0 or batch_idx + 1 == n_batches:
            print(f"    Batch {batch_idx+1}/{n_batches} done; cumulative hits: {len(results)}")
        time.sleep(0.3)

    return results


# ---------------------------------------------------------------------------
# Strategy 2: UniProt batch search by accession
# ---------------------------------------------------------------------------

def fetch_uniprot_batch(accessions, batch_size=100, max_retries=3):
    """Query UniProt REST search for cross-references and disease info."""
    results = {}
    total = len(accessions)
    n_batches = (total + batch_size - 1) // batch_size

    print(f"  Querying UniProt for {total} accessions in {n_batches} batches (size={batch_size})...")

    fields = "accession,gene_names,xref_ensembl,cc_disease,xref_geneid,xref_mim,protein_name"
    for batch_idx in range(n_batches):
        start = batch_idx * batch_size
        end = min(start + batch_size, total)
        batch = accessions[start:end]

        # Build OR query: (accession:Q9NRG9 OR accession:O95342 OR ...)
        query = " OR ".join(f"accession:{a}" for a in batch)

        for attempt in range(max_retries):
            try:
                # Use GET with URL-encoded query params (UniProt REST accepts long URLs)
                resp = requests.get(
                    f"{UNIPROT_API}/uniprotkb/search",
                    params={"query": query, "fields": fields, "format": "tsv", "size": str(batch_size)},
                    timeout=60
                )
                if resp.status_code != 200:
                    print(f"    Batch {batch_idx+1}: HTTP {resp.status_code}")
                    print(f"    Response: {resp.text[:300]}")
                if resp.status_code == 200:
                    text = resp.text
                    # Parse TSV
                    lines = text.strip().split("\n")
                    if len(lines) < 2:
                        break
                    header = lines[0].split("\t")
                    for line in lines[1:]:
                        parts = line.split("\t")
                        if len(parts) < len(header):
                            parts += [""] * (len(header) - len(parts))
                        row = dict(zip(header, parts))
                        acc = row.get("Entry", "")
                        if not acc:
                            continue
                        # Extract first Ensembl gene ID from xref_ensembl column
                        ensembl_field = row.get("Ensembl", "")
                        ensembl_id = ""
                        ensembl_transcript = ""
                        if ensembl_field:
                            # Format: "ENST00000394384.7 [Q9NRG9-2];ENST00000708963.1 [Q9NRG9-1]"
                            m = re.search(r'(ENSG\d+)', ensembl_field)
                            if m:
                                ensembl_id = m.group(1)
                            m2 = re.search(r'(ENST\d+)', ensembl_field)
                            if m2:
                                ensembl_transcript = m2.group(1)

                        # Parse disease info (text after "DISEASE: ")
                        disease_field = row.get("Involvement in disease", "")
                        diseases = []
                        for dm in re.finditer(r'DISEASE:\s*([^{}]+?)(?:\s*\[MIM:|$)', disease_field):
                            name = dm.group(1).strip().rstrip(";").strip()
                            if name and len(name) < 200 and name not in diseases:
                                diseases.append(name)

                        entry = {
                            "Ensembl_ID": ensembl_id,
                            "Ensembl_Transcript": ensembl_transcript,
                            "GeneID": row.get("GeneID", ""),
                            "MIM": row.get("MIM", ""),
                            "Protein_Name": row.get("Protein names", ""),
                            "Diseases": ";".join(diseases),
                        }
                        results[acc] = entry
                        gene_names = row.get("Gene Names", "").strip().split()
                        if gene_names:
                            results.setdefault(gene_names[0], entry)
                    break
                elif resp.status_code == 429:
                    time.sleep(3 + attempt * 3)
                else:
                    print(f"    Batch {batch_idx+1}: HTTP {resp.status_code}")
                    if resp.text:
                        print(f"    Response: {resp.text[:200]}")
                    break
            except Exception as e:
                if attempt == max_retries - 1:
                    print(f"    Batch {batch_idx+1} error: {e}")
                time.sleep(2 + attempt * 2)

        if (batch_idx + 1) % 2 == 0 or batch_idx + 1 == n_batches:
            print(f"    Batch {batch_idx+1}/{n_batches} done; cumulative hits: {len(results)}")
        time.sleep(0.5)

    return results


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    print("=" * 60)
    print("STEP 5: Filling missing Ensembl_ID / location / disease data")
    print("=" * 60)

    loc_file = os.path.join(IN_DIR, "gene_locations_raw.csv")
    if not os.path.exists(loc_file):
        print(f"ERROR: {loc_file} not found")
        return

    df = pd.read_csv(loc_file, dtype=str).fillna('')

    # --- Identify gaps ---
    missing_ens_has_chr = df[(df['Ensembl_ID'] == '') & (df['Chromosome'] != '')]
    missing_all = df[(df['Ensembl_ID'] == '') & (df['Chromosome'] == '')]
    print(f"\nGenes missing Ensembl_ID but have chromosome: {len(missing_ens_has_chr)}")
    print(f"Genes missing both Ensembl_ID and chromosome: {len(missing_all)}")

    # ---- Strategy 1: Ensembl batch lookup for HGNC symbols ----
    print("\n--- Strategy 1: Ensembl batch lookup ---")
    candidates_ensembl = []
    for _, row in missing_ens_has_chr.iterrows():
        sym = row['Gene_Symbol']
        if is_valid_hgnc(sym):
            candidates_ensembl.append(sym)

    print(f"  Valid HGNC symbols for Ensembl: {len(candidates_ensembl)}")

    ensembl_results = {}
    if candidates_ensembl:
        ensembl_results = fetch_ensembl_batch(candidates_ensembl)
        print(f"  Ensembl returned data for {len(ensembl_results)} genes")

    # ---- Strategy 2: UniProt for accessions ----
    print("\n--- Strategy 2: UniProt batch lookup ---")
    candidates_uniprot = []
    for _, row in missing_all.iterrows():
        sym = row['Gene_Symbol']
        if is_uniprot_accession(sym):
            candidates_uniprot.append(sym)
        elif is_valid_hgnc(sym):
            candidates_uniprot.append(sym)  # also try as HGNC symbol via UniProt

    print(f"  Candidates for UniProt: {len(candidates_uniprot)}")

    uniprot_results = {}
    if candidates_uniprot:
        # For UniProt search, query by both accession and gene name
        # If it's an accession, search by accession; if HGNC symbol, search by gene name
        accession_list = [s for s in candidates_uniprot if is_uniprot_accession(s)]
        symbol_list = [s for s in candidates_uniprot if not is_uniprot_accession(s)]

        if accession_list:
            uniprot_results.update(fetch_uniprot_batch(accession_list))

        # For symbol_list, query UniProt by gene name (slower, fewer at a time)
        if symbol_list:
            # Build gene-name query
            print(f"  Querying UniProt by gene name for {len(symbol_list)} symbols...")
            fields = "accession,gene_names,xref_ensembl,cc_disease,xref_geneid,xref_mim,protein_name"
            for i in range(0, len(symbol_list), 50):
                batch = symbol_list[i:i+50]
                query = " OR ".join(f'gene_exact:"{s}"' for s in batch)
                try:
                    resp = requests.get(
                        f"{UNIPROT_API}/uniprotkb/search",
                        params={"query": query, "fields": fields, "format": "tsv", "size": 100},
                        timeout=60
                    )
                    if resp.status_code == 200:
                        lines = resp.text.strip().split("\n")
                        if len(lines) >= 2:
                            header = lines[0].split("\t")
                            for line in lines[1:]:
                                parts = line.split("\t")
                                if len(parts) < len(header):
                                    parts += [""] * (len(header) - len(parts))
                                row = dict(zip(header, parts))
                                acc = row.get("Entry", "")
                                ensembl_field = row.get("Ensembl", "")
                                ensembl_id = ""
                                ensembl_transcript = ""
                                if ensembl_field:
                                    m = re.search(r'(ENSG\d+)', ensembl_field)
                                    if m:
                                        ensembl_id = m.group(1)
                                    m2 = re.search(r'(ENST\d+)', ensembl_field)
                                    if m2:
                                        ensembl_transcript = m2.group(1)
                                disease_field = row.get("Involvement in disease", "")
                                diseases = []
                                for dm in re.finditer(r'DISEASE:\s*([^{}]+?)(?:\s*\[MIM:|$)', disease_field):
                                    name = dm.group(1).strip().rstrip(";").strip()
                                    if name and len(name) < 200 and name not in diseases:
                                        diseases.append(name)
                                entry = {
                                    "Ensembl_ID": ensembl_id,
                                    "Ensembl_Transcript": ensembl_transcript,
                                    "GeneID": row.get("GeneID", ""),
                                    "MIM": row.get("MIM", ""),
                                    "Protein_Name": row.get("Protein names", ""),
                                    "Diseases": ";".join(diseases),
                                }
                                uniprot_results[acc] = entry
                                gene_names = row.get("Gene Names", "").strip().split()
                                if gene_names:
                                    uniprot_results.setdefault(gene_names[0], entry)
                except Exception as e:
                    print(f"    Batch {i//50+1} error: {e}")
                time.sleep(0.5)

        print(f"  UniProt returned data for {len(uniprot_results)} accessions")

    # ---- Apply results ----
    print("\n--- Applying results ---")
    filled_ensembl = 0
    filled_uniprot_ensg = 0
    filled_uniprot_enst = 0  # via ENST→ENSG lookup

    # Build a list of ENST IDs that need to be resolved to ENSG via Ensembl /lookup/id
    enst_to_resolve = []

    for idx, row in df.iterrows():
        sym = row['Gene_Symbol']

        # If Ensembl_ID is empty, try to fill
        if row['Ensembl_ID'] == '':
            if sym in ensembl_results:
                er = ensembl_results[sym]
                df.at[idx, 'Ensembl_ID'] = er['Ensembl_ID']
                if er['Ensembl_ID']:
                    filled_ensembl += 1
                # Also fill chromosome/start/end if missing
                if not row['Chromosome'] and er['Chromosome']:
                    df.at[idx, 'Chromosome'] = er['Chromosome']
                    df.at[idx, 'Start'] = er['Start']
                    df.at[idx, 'End'] = er['End']
                    df.at[idx, 'Strand'] = er['Strand']
                    df.at[idx, 'Gene_Type'] = er['Gene_Type']
                    df.at[idx, 'Canonical_Transcript'] = er['Canonical_Transcript']
                    df.at[idx, 'Assembly'] = er['Assembly']

            # Try UniProt by accession (if symbol looks like accession)
            elif sym in uniprot_results:
                ur = uniprot_results[sym]
                if ur['Ensembl_ID']:
                    df.at[idx, 'Ensembl_ID'] = ur['Ensembl_ID']
                    filled_uniprot_ensg += 1
                elif ur.get('Ensembl_Transcript'):
                    enst_to_resolve.append((idx, sym, ur['Ensembl_Transcript']))

    # Resolve ENST -> ENSG + chromosome location via Ensembl /lookup/id
    if enst_to_resolve:
        print(f"\n  Resolving {len(enst_to_resolve)} ENST IDs via Ensembl /lookup/id...")
        # Use POST lookup/id with multiple IDs
        enst_ids = [t[2].split('.')[0] for t in enst_to_resolve]  # strip version
        # POST lookup/id accepts {"ids": [...]}
        batch_size = 200
        enst_to_ensg = {}
        for i in range(0, len(enst_ids), batch_size):
            batch = enst_ids[i:i+batch_size]
            try:
                resp = requests.post(
                    f"{ENSEMBL_API}/lookup/id",
                    headers={"Accept": "application/json", "Content-Type": "application/json"},
                    data=json.dumps({"ids": batch}),
                    timeout=60
                )
                if resp.status_code == 200:
                    data = resp.json()
                    for eid, info in data.items():
                        if info:
                            parent = info.get('Parent')
                            enst_to_ensg[eid] = {
                                'Ensembl_ID': parent if parent and parent.startswith('ENSG') else '',
                                'Chromosome': normalize_chrom(info.get('seq_region_name', '')),
                                'Start': int(info.get('start', 0) or 0),
                                'End': int(info.get('end', 0) or 0),
                                'Strand': str(info.get('strand', '')),
                                'Gene_Type': info.get('biotype', ''),
                                'Assembly': info.get('assembly_name', ''),
                            }
            except Exception as e:
                print(f"    Batch {i//batch_size+1} error: {e}")
            time.sleep(0.3)

        # Apply ENST→ENSG results
        for idx, sym, enst in enst_to_resolve:
            enst_base = enst.split('.')[0]
            if enst_base in enst_to_ensg:
                info = enst_to_ensg[enst_base]
                if info['Ensembl_ID']:
                    df.at[idx, 'Ensembl_ID'] = info['Ensembl_ID']
                    filled_uniprot_enst += 1
                if not df.at[idx, 'Chromosome'] and info['Chromosome']:
                    df.at[idx, 'Chromosome'] = info['Chromosome']
                    df.at[idx, 'Start'] = info['Start']
                    df.at[idx, 'End'] = info['End']
                    df.at[idx, 'Strand'] = info['Strand']
                    df.at[idx, 'Gene_Type'] = info['Gene_Type']
                    df.at[idx, 'Assembly'] = info['Assembly']
                    df.at[idx, 'Canonical_Transcript'] = enst_base

    print(f"  Filled Ensembl_ID from Ensembl (direct): {filled_ensembl}")
    print(f"  Filled Ensembl_ID from UniProt (ENSG)  : {filled_uniprot_ensg}")
    print(f"  Filled Ensembl_ID from UniProt (ENST)   : {filled_uniprot_enst}")

    # Save completed locations
    out_file = os.path.join(OUT_DIR, "gene_locations_complete.csv")
    df.to_csv(out_file, index=False)
    print(f"\nSaved completed locations: {out_file}")

    # Save UniProt supplement (disease info)
    if uniprot_results:
        uniprot_df = pd.DataFrame.from_dict(uniprot_results, orient='index')
        uniprot_df.index.name = 'UniProt_Accession'
        uniprot_df.reset_index(inplace=True)
        uniprot_file = os.path.join(OUT_DIR, "uniprot_supplement.csv")
        uniprot_df.to_csv(uniprot_file, index=False)
        print(f"UniProt supplement saved: {uniprot_file}")

    # Final stats
    print("\n--- STEP 5 Summary ---")
    print(f"Original missing Ensembl_ID : {len(missing_ens_has_chr) + len(missing_all)}")
    print(f"Still missing Ensembl_ID    : {(df['Ensembl_ID'] == '').sum()}")
    print(f"Coverage improved            : {(df['Ensembl_ID'] != '').sum()}/{len(df)} = {100*(df['Ensembl_ID'] != '').sum()/len(df):.1f}%")


if __name__ == "__main__":
    main()
