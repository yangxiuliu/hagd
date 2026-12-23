"""
Step 2 (v4): Fetch chromosomal locations for ALL human genes in the GAF-derived gene list.

Robust 3-tier strategy so that even entries recorded only by UniProt accessions
(TrEMBL entries such as A0A0G2JRQ6, which have no HGNC symbol in the GAF) get located:

  Tier 1 - mygene.info batch query (scopes=symbol,uniprot, species=human)
           Handles standard HGNC symbols AND Swiss-Prot accessions in one pass.
  Tier 2 - UniProt batch fetch for the still-unresolved TrEMBL accessions
           -> returns Ensembl transcript IDs (ENST...).
  Tier 3 - Ensembl POST /lookup/id on those transcript IDs -> genomic location.

Input:  results/01_gene_annotations/gene_list.csv     (column: Gene_Symbol)
Output: results/02_gene_locations/gene_locations_raw.csv (keyed by the SAME Gene_Symbol,
                                          plus a Resolved_Symbol column with the
                                          real HGNC symbol when available)
"""

import os
import re
import time
import json
import pandas as pd
import requests

# 项目根目录默认为本脚本上两级（scripts/ 的父目录）；换机无需修改，
# 也可用环境变量 GENE_DISEASE_HOME 显式覆盖
PROJECT_DIR = os.environ.get(
    "GENE_DISEASE_HOME",
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
)
RESULTS_DIR = os.path.join(PROJECT_DIR, "results")
IN_DIR = os.path.join(RESULTS_DIR, "01_gene_annotations")
OUT_DIR = os.path.join(RESULTS_DIR, "02_gene_locations")
os.makedirs(OUT_DIR, exist_ok=True)

MYGENE_URL = "https://mygene.info/v3/query"
UNIPROT_BATCH_URL = "https://rest.uniprot.org/uniprotkb/accessions"
ENSEMBL_LOOKUP_ID = "https://rest.ensembl.org/lookup/id"

# Matches a standard human chromosome (1-22, X, Y) embedded in a contig name
# e.g. "HSCHR2_2_CTG7" -> "2", "HSCHR19KIR_CA01-TB01_CTG3_1" -> "19", "CHR_HS21_1" -> "21"
CONTIG_CHR_RE = re.compile(r'(?:HS?CHR|CHR_HS?|CHR)(\d{1,2}|X|Y)(?:[^0-9]|$)', re.IGNORECASE)
VALID_CHROMS = {str(i) for i in range(1, 23)} | {"X", "Y"}

# ALT contig → standard chromosome mapping (Ensembl PATCH / ALT loci names)
# These are GRCh38 alternate loci that don't match the regex above.
# Source: NCBI Gene annotations cross-referenced with Ensembl assembly info.
# Keys MUST be uppercased for case-insensitive matching.
ALT_CONTIG_MAP = {
    "HG2365_PATCH": "15",  # LOC102724971 → NC_000015.10:21,742,068-21,742,887 (NCBI Gene 102724971)
}


def normalize_chrom(chrom):
    """Normalize Ensembl contig names to standard 1-22 / X / Y / MT."""
    if not chrom:
        return ""
    c = str(chrom).strip()
    # Already standard
    if c in VALID_CHROMS:
        return c
    # MT (mitochondrial) is valid
    if c.upper() in ("MT", "M", "CHRMT"):
        return "MT"
    # "chr1" -> "1"
    if c.lower().startswith("chr") and c[3:] in VALID_CHROMS:
        return c[3:]
    # ALT contig explicit mapping (e.g. HG2365_PATCH -> 15)
    if c.upper() in ALT_CONTIG_MAP:
        return ALT_CONTIG_MAP[c.upper()]
    # Alternate contig: extract embedded chromosome number
    m = CONTIG_CHR_RE.search(c)
    if m:
        cand = m.group(1).upper()
        if cand in VALID_CHROMS:
            return cand
    return c  # leave as-is if we can't normalize (shouldn't happen)


def _mygene_best_hit(records):
    """Pick the human hit on a standard chromosome from a list of mygene records."""
    if not records:
        return None
    # Prefer a record whose chr normalizes to a standard chromosome
    for rec in records:
        gp = rec.get("genomic_pos")
        if isinstance(gp, dict):
            chr_n = normalize_chrom(gp.get("chr", ""))
            if chr_n in VALID_CHROMS:
                return rec, gp
        elif isinstance(gp, list) and gp:
            for g in gp:
                chr_n = normalize_chrom(g.get("chr", ""))
                if chr_n in VALID_CHROMS:
                    return rec, g
    # Fallback: first record's first genomic_pos
    rec = records[0]
    gp = rec.get("genomic_pos")
    if isinstance(gp, list):
        gp = gp[0] if gp else {}
    if isinstance(gp, dict):
        return rec, gp
    return rec, {}


def mygene_batch(gene_ids, batch_size=1000):
    """Tier 1: batch query mygene.info by symbol OR uniprot accession."""
    resolved = {}
    total = len(gene_ids)
    print(f"  [Tier 1] mygene.info: querying {total:,} IDs in batches of {batch_size}...")

    for start in range(0, total, batch_size):
        batch = gene_ids[start:start + batch_size]
        q = ",".join(batch)
        resp = None
        for attempt in range(3):
            try:
                resp = requests.post(
                    MYGENE_URL,
                    json={
                        "q": q,
                        "scopes": "symbol,uniprot",
                        "fields": "symbol,chrom,genomic_pos,strand,type_of_gene,ensembl.gene",
                        "species": "human",
                    },
                    headers={"Content-Type": "application/json"},
                    timeout=120,
                )
                if resp.status_code == 200:
                    break
                print(f"    Batch {start//batch_size+1}: HTTP {resp.status_code} "
                      f"(attempt {attempt + 1}/3)")
                time.sleep(2 + attempt * 2)
            except Exception as e:
                print(f"    Batch {start//batch_size+1} attempt {attempt + 1}/3 error: {e}")
                time.sleep(2 + attempt * 2)
        try:
            if resp is None or resp.status_code != 200:
                continue
            data = resp.json()
            # Group hits per query (mygene may return multiple rows for one query)
            grouped = {}
            for row in data:
                qid = row.get("query")
                if not qid:
                    continue
                if row.get("notfound"):
                    grouped.setdefault(qid, [])
                    continue
                grouped.setdefault(qid, []).append(row)
            for qid in batch:
                hits = grouped.get(qid)
                best = _mygene_best_hit(hits)
                if best:
                    rec, gp = best
                    ens = rec.get("ensembl")
                    if isinstance(ens, dict):
                        ens_id = ens.get("gene", "")
                    elif isinstance(ens, list):
                        ids = [e.get("gene", "") for e in ens
                               if isinstance(e, dict) and e.get("gene")]
                        ens_id = ids[0] if ids else ""
                    else:
                        ens_id = ""
                    resolved[qid] = {
                        "Ensembl_ID": ens_id,
                        "Chromosome": normalize_chrom(gp.get("chr", "")),
                        "Start": int(gp.get("start", 0) or 0),
                        "End": int(gp.get("end", 0) or 0),
                        "Strand": "+" if gp.get("strand", 1) >= 0 else "-",
                        "Gene_Type": rec.get("type_of_gene", ""),
                        "Resolved_Symbol": rec.get("symbol", ""),
                        "Description": "",
                        "Canonical_Transcript": "",
                        "Assembly": "GRCh38",
                        "_source": "mygene",
                    }
        except Exception as e:
            print(f"    Batch {start//batch_size+1} error: {e}")

        done = min(start + batch_size, total)
        print(f"    Batch {start//batch_size+1}/{(total+batch_size-1)//batch_size}: "
              f"{done}/{total} done, {len(resolved):,} resolved")
        time.sleep(0.3)

    print(f"  [Tier 1] resolved {len(resolved):,} / {total:,}")
    return resolved


def uniprot_fetch_ensembl(accessions, batch_size=200):
    """Tier 2: fetch Ensembl transcript cross-refs from UniProt for TrEMBL accessions."""
    mapping = {}  # uniprot_acc -> first Ensembl transcript ID
    total = len(accessions)
    print(f"  [Tier 2] UniProt: fetching Ensembl xrefs for {total:,} accessions...")

    for start in range(0, total, batch_size):
        batch = accessions[start:start + batch_size]
        accs_str = ",".join(batch)
        try:
            resp = requests.get(
                UNIPROT_BATCH_URL,
                params={
                    "accessions": accs_str,
                    "fields": "accession,gene_names,xref_ensembl",
                    "format": "tsv",
                },
                timeout=60,
            )
            if resp.status_code != 200:
                print(f"    Batch {start//batch_size+1}: HTTP {resp.status_code}")
                time.sleep(1)
                continue
            lines = resp.text.strip().split("\n")
            if len(lines) <= 1:
                continue
            # Header: Entry \t Gene Names \t Ensembl
            for line in lines[1:]:
                parts = line.split("\t")
                if len(parts) < 3:
                    continue
                acc = parts[0].strip()
                ensembl_field = parts[2].strip()
                # Ensembl field looks like: "ENST00000626108.1;ENST00000646395.2;"
                enst_ids = re.findall(r"ENST\d{11}", ensembl_field)
                if enst_ids:
                    mapping[acc] = enst_ids[0]
        except Exception as e:
            print(f"    Batch {start//batch_size+1} error: {e}")

        done = min(start + batch_size, total)
        print(f"    Batch {start//batch_size+1}/{(total+batch_size-1)//batch_size}: "
              f"{done}/{total} processed, {len(mapping):,} mapped")
        time.sleep(0.3)

    print(f"  [Tier 2] got Ensembl transcript IDs for {len(mapping):,} / {total:,}")
    return mapping


def ensembl_lookup_ids(transcript_ids, batch_size=500):
    """Tier 3: POST /lookup/id on transcript IDs to get genomic location."""
    resolved = {}  # transcript_id -> location dict
    total = len(transcript_ids)
    print(f"  [Tier 3] Ensembl /lookup/id: locating {total:,} transcripts...")

    for start in range(0, total, batch_size):
        batch = transcript_ids[start:start + batch_size]
        try:
            resp = requests.post(
                ENSEMBL_LOOKUP_ID,
                headers={
                    "Accept": "application/json",
                    "Content-Type": "application/json",
                },
                data=json.dumps({"ids": batch}),
                timeout=120,
            )
            if resp.status_code != 200:
                print(f"    Batch {start//batch_size+1}: HTTP {resp.status_code}")
                time.sleep(1)
                continue
            data = resp.json()
            for tid, info in data.items():
                if not info:
                    continue
                chr_n = normalize_chrom(info.get("seq_region_name", ""))
                resolved[tid] = {
                    "Ensembl_ID": info.get("Parent") or tid,
                    "Chromosome": chr_n,
                    "Start": int(info.get("start", 0) or 0),
                    "End": int(info.get("end", 0) or 0),
                    "Strand": "+" if info.get("strand", 1) >= 0 else "-",
                    "Gene_Type": info.get("biotype", ""),
                    "Resolved_Symbol": info.get("display_name", "") or "",
                    "Description": info.get("description", ""),
                    "Canonical_Transcript": tid,
                    "Assembly": info.get("assembly_name", "GRCh38"),
                    "_source": "uniprot+ensembl",
                }
        except Exception as e:
            print(f"    Batch {start//batch_size+1} error: {e}")

        done = min(start + batch_size, total)
        print(f"    Batch {start//batch_size+1}/{(total+batch_size-1)//batch_size}: "
              f"{done}/{total} done, {len(resolved):,} located")
        time.sleep(0.3)

    print(f"  [Tier 3] located {len(resolved):,} / {total:,}")
    return resolved


def main():
    print("=" * 60)
    print("STEP 2 (v4): Fetching gene chromosomal locations")
    print("            (mygene + UniProt + Ensembl, 3-tier)")
    print("=" * 60)

    gene_list_file = os.path.join(IN_DIR, "gene_list.csv")
    if not os.path.exists(gene_list_file):
        print(f"ERROR: {gene_list_file} not found. Run 01_parse_gaf.py first.")
        return

    genes_df = pd.read_csv(gene_list_file)
    gene_ids = genes_df["Gene_Symbol"].tolist()
    print(f"Loaded {len(gene_ids):,} genes")

    # Pattern: looks like a UniProt accession (TrEMBL A0A... or Swiss-Prot P/O/Q...)
    uniprot_like_re = re.compile(r"^[A-NR-Z][0-9][A-Z0-9]{3,4}$|^[OPQ][0-9][A-Z0-9]{3,4}$")
    uniprot_like = [g for g in gene_ids if uniprot_like_re.match(g)]
    print(f"  UniProt-accession-like IDs: {len(uniprot_like):,}")

    # ---- Tier 1: mygene for all IDs ----
    locations = mygene_batch(gene_ids)

    # ---- Tier 2 + 3: UniProt -> Ensembl transcript -> location for unresolved UniProt IDs ----
    unresolved_uniprot = [g for g in uniprot_like if g not in locations]
    if unresolved_uniprot:
        print(f"\n  {len(uniprot_like) - len(unresolved_uniprot):,} UniProt-like IDs "
              f"already resolved by mygene; {len(unresolved_uniprot):,} remain.")
        uniprot_map = uniprot_fetch_ensembl(unresolved_uniprot)
        if uniprot_map:
            transcript_ids = list(set(uniprot_map.values()))
            ensembl_loc = ensembl_lookup_ids(transcript_ids)
            # Map back: uniprot_acc -> location (via its transcript)
            for acc, tid in uniprot_map.items():
                if tid in ensembl_loc:
                    loc = dict(ensembl_loc[tid])
                    # Keep the accession as the key's resolved symbol placeholder
                    locations[acc] = loc
        else:
            print("  [Tier 2] UniProt returned no Ensembl transcripts.")

    # ---- Build final output keyed by the ORIGINAL Gene_Symbol ----
    rows = []
    found = 0
    for gid in gene_ids:
        loc = locations.get(gid)
        if loc:
            rows.append({
                "Gene_Symbol": gid,
                "Ensembl_ID": loc.get("Ensembl_ID", ""),
                "Chromosome": loc.get("Chromosome", ""),
                "Start": loc.get("Start", 0),
                "End": loc.get("End", 0),
                "Strand": loc.get("Strand", ""),
                "Gene_Type": loc.get("Gene_Type", ""),
                "Description": loc.get("Description", ""),
                "Canonical_Transcript": loc.get("Canonical_Transcript", ""),
                "Assembly": loc.get("Assembly", ""),
                "Resolved_Symbol": loc.get("Resolved_Symbol", ""),
                "Source": loc.get("_source", ""),
            })
            found += 1
        else:
            rows.append({
                "Gene_Symbol": gid, "Ensembl_ID": "", "Chromosome": "",
                "Start": 0, "End": 0, "Strand": "", "Gene_Type": "",
                "Description": "", "Canonical_Transcript": "",
                "Assembly": "", "Resolved_Symbol": "", "Source": "",
            })

    loc_df = pd.DataFrame(rows)
    output_file = os.path.join(OUT_DIR, "gene_locations_raw.csv")
    loc_df.to_csv(output_file, index=False)

    # ---- Summary ----
    print("\n--- STEP 2 Summary ---")
    print(f"Total genes queried      : {len(gene_ids):,}")
    print(f"Located (any tier)        : {found:,} ({100*found/len(gene_ids):.1f}%)")
    print(f"  via mygene (Tier 1)    : {sum(1 for r in rows if r['Source']=='mygene'):,}")
    print(f"  via UniProt+Ensembl    : {sum(1 for r in rows if r['Source']=='uniprot+ensembl'):,}")
    print(f"Unlocated                : {len(gene_ids)-found:,}")

    located = loc_df[loc_df["Chromosome"].astype(str).isin(VALID_CHROMS)]
    print(f"On standard chr (1-22,X,Y): {len(located):,}")
    if len(located) > 0:
        chr_dist = located["Chromosome"].value_counts().sort_index()
        print("\nChromosome distribution (standard):")
        for chr_name, count in chr_dist.items():
            print(f"  chr{chr_name:>2s}: {count:>5}")

    print(f"\nSaved to {output_file}")


if __name__ == "__main__":
    main()
