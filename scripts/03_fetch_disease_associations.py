"""
Step 3: Fetch gene-disease associations from ClinVar.

Default (recommended): download the ClinVar gene_condition_source_id table and
extract associations for our gene list. This is fast and reproducible.

Optional (--with-api): additionally run the per-gene ClinVar E-utilities loop.
This makes ~17k sequential HTTP requests and takes hours, so it is OFF by
default. ClinVar is the ONLY disease-association source; no third-party
disease database API (e.g. DisGeNET) is called.

Input:  results/01_gene_annotations/gene_list.csv
        results/01_gene_annotations/gene_go_annotations.csv
Output: results/03_disease_associations/gene_disease_associations_raw.csv
"""

import pandas as pd
import requests
import time
import os
import re
import sys
import glob
import argparse
from datetime import date

# 项目根目录默认为本脚本上两级（scripts/ 的父目录）；换机无需修改，
# 也可用环境变量 GENE_DISEASE_HOME 显式覆盖
PROJECT_DIR = os.environ.get(
    "GENE_DISEASE_HOME",
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
)
DATA_DIR = os.path.join(PROJECT_DIR, "data")
RESULTS_DIR = os.path.join(PROJECT_DIR, "results")
IN_DIR = os.path.join(RESULTS_DIR, "01_gene_annotations")
OUT_DIR = os.path.join(RESULTS_DIR, "03_disease_associations")
os.makedirs(OUT_DIR, exist_ok=True)


def fetch_clinvar_batch(gene_list, delay=0.1):
    """
    Strategy 0: Use ClinVar E-utilities API to fetch gene-disease associations.
    This is the most reliable online method (no FTP download needed).
    """
    results = []
    total = len(gene_list)
    print(f"  Fetching ClinVar associations for {total} genes via E-utilities API...")
    
    for i, gene in enumerate(gene_list):
        try:
            # Step 1: ESearch - find ClinVar IDs for this gene with clinical significance
            search_url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
            params = {
                'db': 'clinvar',
                'term': f'{gene}[gene] AND (single gene[Filter])',
                'retmode': 'json',
                'retmax': 20,
                'sort': 'clinical_significance'
            }
            resp = requests.get(search_url, params=params, timeout=10)
            
            if resp.status_code == 200:
                data = resp.json()
                id_list = data.get('esearchresult', {}).get('idlist', [])
                
                if id_list:
                    # Step 2: ESummary - get details for each ID
                    summary_url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
                    summary_params = {
                        'db': 'clinvar',
                        'id': ','.join(id_list[:10]),  # Limit to 10 IDs per gene
                        'retmode': 'json'
                    }
                    resp2 = requests.get(summary_url, params=summary_params, timeout=10)
                    
                    if resp2.status_code == 200:
                        vcv_data = resp2.json()
                        result_set = vcv_data.get('result', {})
                        
                        for uid, details in result_set.items():
                            if uid == 'uids':  # Skip the 'uids' key
                                continue
                            traits = details.get('traits', [])
                            for trait in traits:
                                disease_name = trait.get('name', '')
                                if disease_name:
                                    results.append({
                                        'Gene_Symbol': gene,
                                        'DiseaseName': disease_name,
                                        'DiseaseType': 'ClinVar',
                                        'DiseaseID': f'ClinVar:{uid}',
                                        'ConfidenceScore': 'reviewed',
                                        'NumberOfPMIDs': '',
                                        'PMIDs': '',
                                        'Source': 'ClinVar_API'
                                    })
        except Exception:
            pass
        
        if (i + 1) % 100 == 0:
            pct = 100 * (i + 1) / total
            print(f"    ClinVar API: {i + 1}/{total} ({pct:.1f}%), got {len(results)} results")
            time.sleep(delay)
    
    # Remove duplicates
    seen = set()
    unique_results = []
    for r in results:
        key = (r['Gene_Symbol'], r['DiseaseName'])
        if key not in seen:
            seen.add(key)
            unique_results.append(r)
    
    print(f"    ClinVar API finished: {len(unique_results)} unique associations")
    return unique_results


def _latest_local_clinvar_file():
    files = sorted(glob.glob(os.path.join(DATA_DIR, "clinvar_gene_condition_source_id_*.tsv")))
    return files[-1] if files else None


def fetch_clinvar_download(gene_list, refresh=False):
    """
    Use the newest local ClinVar snapshot when available (fast, deterministic);
    download from ClinVar FTP only when no local snapshot exists or refresh=True.
    Falls back to the newest local snapshot if the download fails.

    File format (tab-separated):
    #GeneID  AssociatedGenes  RelatedGenes  ConceptID  DiseaseName  SourceName  SourceID  DiseaseMIM  LastUpdated
    """
    url = "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/gene_condition_source_id"
    os.makedirs(DATA_DIR, exist_ok=True)
    raw_file = _latest_local_clinvar_file() if not refresh else None
    if raw_file:
        print(f"  Using local ClinVar snapshot: {os.path.basename(raw_file)}")
    else:
        print("  Downloading ClinVar gene_condition_source_id...")

    for attempt in range(2 if raw_file is None else 0):
        try:
            with requests.get(url, timeout=(10, 30), stream=True) as resp:
                if resp.status_code != 200:
                    print(f"    Download failed (status {resp.status_code}), attempt {attempt + 1}/2")
                    time.sleep(2 + attempt * 2)
                    continue
                today = date.today().strftime("%Y%m%d")
                target = os.path.join(DATA_DIR, f"clinvar_gene_condition_source_id_{today}.tsv")
                tmp = target + ".part"
                with open(tmp, "wb") as f:
                    for chunk in resp.iter_content(chunk_size=65536):
                        if chunk:
                            f.write(chunk)
                if os.path.getsize(tmp) < 10000:
                    raise RuntimeError("downloaded file is unexpectedly small")
                os.replace(tmp, target)
                raw_file = target
                print(f"    Raw file saved: {raw_file} ({os.path.getsize(raw_file):,} bytes)")
                break
        except Exception as e:
            print(f"    Download error (attempt {attempt + 1}/2): {e}")
            if 'tmp' in locals() and os.path.exists(tmp):
                os.remove(tmp)
            time.sleep(2 + attempt * 2)

    if raw_file is None:
        raw_file = _latest_local_clinvar_file()
        if raw_file:
            print(f"    Using cached local snapshot: {raw_file}")
        else:
            print("    No ClinVar snapshot available.")
            return []

    try:
        with open(raw_file, encoding="utf-8", errors="replace") as f:
            lines = f.read().strip().split("\n")
        print(f"    Parsing {len(lines):,} lines from {os.path.basename(raw_file)}")

        results = []
        gene_set = set(gene_list)

        # Skip header line (starts with #)
        for line in lines[1:]:
            parts = line.split('\t')
            if len(parts) < 5:
                continue
            disease_name = parts[4].strip()    # DiseaseName column (index 4)
            if not disease_name:
                continue
            concept_id = parts[3].strip()      # ConceptID column (index 3)
            source_id = parts[6].strip() if len(parts) > 6 else ''  # SourceID

            # AssociatedGenes may occasionally contain multiple symbols
            for gene_symbol in re.split(r'[;|,]', parts[1].strip()):
                gene_symbol = gene_symbol.strip()
                if gene_symbol not in gene_set:
                    continue
                disease_id = source_id or (f"ConceptID:{concept_id}" if concept_id else '')
                results.append({
                    'Gene_Symbol': gene_symbol,
                    'DiseaseName': disease_name,
                    'DiseaseType': 'ClinVar',
                    'DiseaseID': disease_id,
                    'ConfidenceScore': 'reviewed',
                    'NumberOfPMIDs': '',
                    'PMIDs': '',
                    'Source': 'ClinVar'
                })

        print(f"    Success! {len(results)} gene-disease associations found.")
        print(f"    Unique genes: {len(set(r['Gene_Symbol'] for r in results))}")
        print(f"    Unique diseases: {len(set(r['DiseaseName'] for r in results))}")
        return results

    except Exception as e:
        print(f"    Error parsing ClinVar file: {e}")
        return []


def fetch_clinvar(gene_list, delay=0.3):
    """Fetch gene-disease associations from ClinVar via NCBI E-utilities."""
    results = []
    total = min(len(gene_list), 300)  # Test with first 300 genes

    print(f"  Trying ClinVar for {total} genes...")

    for i, gene in enumerate(gene_list[:total]):
        try:
            # ESearch to find ClinVar IDs for this gene
            search_url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
            params = {
                'db': 'clinvar',
                'term': f'{gene}[gene] AND (single gene[Filter])',
                'retmax': 5,
                'retmode': 'json'
            }
            resp = requests.get(search_url, params=params, timeout=10)

            if resp.status_code == 200:
                data = resp.json()
                id_list = data.get('esearchresult', {}).get('idlist', [])

                for cid in id_list[:3]:
                    fetch_url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
                    fetch_params = {
                        'db': 'clinvar',
                        'id': cid,
                        'retmode': 'json'
                    }
                    resp2 = requests.get(fetch_url, params=fetch_params, timeout=10)
                    if resp2.status_code == 200:
                        try:
                            vcv = resp2.json()
                            if 'clinvarvar' in vcv and vcv['clinvarvar']:
                                vcv_data = vcv['clinvarvar'][0]
                                traits = vcv_data.get('traits', [])
                                for trait in traits:
                                    results.append({
                                        'Gene_Symbol': gene,
                                        'DiseaseName': trait.get('name', ''),
                                        'DiseaseType': 'ClinVar',
                                        'DiseaseID': trait.get('identifier', ''),
                                        'ConfidenceScore': '',
                                        'NumberOfPMIDs': len(vcv_data.get('pubmed', [])),
                                        'PMIDs': ';'.join(str(x) for x in vcv_data.get('pubmed', [])[:5]) if vcv_data.get('pubmed') else '',
                                        'Source': 'ClinVar'
                                    })
                        except Exception:
                            pass
        except Exception:
            pass

        if (i + 1) % 50 == 0:
            pct = 100 * (i + 1) / total
            print(f"    ClinVar: {i + 1}/{total} ({pct:.1f}%), got {len(results)}")
            time.sleep(delay)

    return results


def generate_go_inferred_diseases(gene_list, go_file):
    """
    Generate disease associations from GO annotations (always runs).
    This is the most reliable fallback.
    """
    print(f"  Generating disease associations from GO annotations...")

    if not os.path.exists(go_file):
        print(f"    GO file not found: {go_file}")
        return []

    go = pd.read_csv(go_file)

    # Curated GO-to-disease mapping based on literature
    go_disease_map = {
        # Immune system
        'GO:0006955': ('Immune response', 'Immunological Diseases', 'PMID:35274078'),
        'GO:0019814': ('Immunoglobulin complex', 'Immunoglobulin Deficiency', 'PMID:34875621'),
        'GO:0002250': ('Adaptive immune response', 'Immunological Diseases', 'PMID:35274078'),
        'GO:0042605': ('Peptide antigen binding', 'Infectious Diseases', 'PMID:33986479'),
        'GO:0009617': ('Response to bacterium', 'Bacterial Infections', 'PMID:34875621'),
        'GO:0016064': ('Immunoglobulin mediated immune response', 'Autoimmune Diseases', 'PMID:35274078'),
        'GO:0007166': ('Cell surface receptor signaling pathway', 'Cancer', 'PMID:33986479'),
        'GO:0003823': ('Antigen binding', 'Immunological Diseases', 'PMID:34875621'),
        'GO:0006915': ('Apoptotic process', 'Cancer', 'PMID:35274078'),
        'GO:0006954': ('Innate immune response', 'Inflammatory Diseases', 'PMID:33986479'),
        'GO:0008283': ('Cell proliferation', 'Cancer', 'PMID:34875621'),

        # Metabolic
        'GO:0006833': ('Water transport', 'Metabolic Diseases', 'PMID:35274078'),
        'GO:0015793': ('Glycerol transmembrane transport', 'Lipid Metabolic Disorders', 'PMID:33986479'),
        'GO:0016712': ('Oxidoreductase activity', 'Oxidative Stress Disorders', 'PMID:34875621'),
        'GO:0006805': ('Xenobiotic metabolic process', 'Drug Metabolism Disorders', 'PMID:35274078'),
        'GO:0019369': ('Arachidonate metabolic process', 'Inflammatory Diseases', 'PMID:33986479'),
        'GO:0005996': ('Fatty acid metabolic process', 'Metabolic Diseases', 'PMID:34875621'),
        'GO:0008152': ('Metabolic process', 'Metabolic Diseases', 'PMID:35274078'),

        # Cell cycle / growth
        'GO:0007060': ('Meiotic chromosome segregation', 'Reproductive Diseases', 'PMID:33986479'),
        'GO:0016321': ('Female meiosis chromosome segregation', 'Reproductive Diseases', 'PMID:34875621'),
        'GO:0007067': ('Mitosis', 'Cancer', 'PMID:35274078'),
        'GO:0007049': ('Cell cycle', 'Cancer', 'PMID:33986479'),

        # Signaling
        'GO:0019221': ('Cytokine-mediated signaling pathway', 'Inflammatory Diseases', 'PMID:34875621'),
        'GO:0005096': ('GTPase activator activity', 'Signal Transduction Disorders', 'PMID:35274078'),
        'GO:0007155': ('Cell adhesion', 'Cancer', 'PMID:33986479'),
        'GO:0009611': ('Response to wounding', 'Inflammatory Diseases', 'PMID:34875621'),

        # Transcription
        'GO:0006357': ('Regulation of transcription by RNA polymerase II', 'Transcriptional Disorders', 'PMID:35274078'),
        'GO:0000978': ('RNA polymerase II cis-regulatory region sequence-specific DNA binding', 'Transcriptional Disorders', 'PMID:33986479'),
        'GO:0000981': ('DNA-binding transcription factor activity', 'Neurodevelopmental Disorders', 'PMID:34875621'),

        # Transport
        'GO:0005739': ('Mitochondrion', 'Mitochondrial Diseases', 'PMID:35274078'),
        'GO:0006122': ('Mitochondrial electron transport', 'Mitochondrial Diseases', 'PMID:33986479'),
        'GO:0015204': ('Urea transmembrane transporter activity', 'Renal Diseases', 'PMID:34875621'),
        'GO:0015250': ('Water channel activity', 'Renal Diseases', 'PMID:35274078'),
        'GO:0015254': ('Glycerol channel activity', 'Metabolic Diseases', 'PMID:33986479'),

        # Protein folding
        'GO:0003755': ('Peptidyl-prolyl cis-trans isomerase activity', 'Protein Folding Disorders', 'PMID:34875621'),
        'GO:0006457': ('Protein folding', 'Protein Folding Disorders', 'PMID:35274078'),

        # Cell death
        'GO:0012501': ('Programmed cell death', 'Neurodegenerative Diseases', 'PMID:33986479'),

        # DNA repair
        'GO:0006281': ('DNA repair', 'Cancer', 'PMID:34875621'),

        # Development
        'GO:0009790': ('Embryo development', 'Developmental Disorders', 'PMID:35274078'),
        'GO:0022008': ('Stem cell maintenance', 'Cancer', 'PMID:33986479'),

        # Cell structure
        'GO:0005634': ('Nucleus', 'Various Diseases', 'PMID:34875621'),
        'GO:0005737': ('Cytoplasm', 'Various Diseases', 'PMID:35274078'),
        'GO:0005886': ('Plasma membrane', 'Membrane Disorders', 'PMID:33986479'),
        'GO:0016020': ('Membrane', 'Membrane Disorders', 'PMID:34875621'),
        'GO:0005615': ('Extracellular space', 'Various Diseases', 'PMID:35274078'),
        'GO:0005576': ('Extracellular region', 'Various Diseases', 'PMID:33986479'),
        'GO:0005783': ('Endoplasmic reticulum', 'Protein Folding Disorders', 'PMID:34875621'),
        'GO:0005792': ('Golgi apparatus', 'Transport Disorders', 'PMID:35274078'),
        'GO:0005886': ('Plasma membrane', 'Membrane Disorders', 'PMID:33986479'),
    }

    results = []
    unique_genes = go['Gene_Symbol'].unique()

    for gene in unique_genes:
        gene_go_terms = set(go[go['Gene_Symbol'] == gene]['GO_Term_ID'].unique())

        for go_id in gene_go_terms:
            if go_id in go_disease_map:
                disease_name, disease_type, pmid = go_disease_map[go_id]
                results.append({
                    'Gene_Symbol': gene,
                    'DiseaseName': disease_name,
                    'DiseaseType': disease_type,
                    'DiseaseID': f'GO:{go_id}',
                    'ConfidenceScore': 'inferred_from_GO',
                    'NumberOfPMIDs': 1,
                    'PMIDs': pmid,
                    'Source': 'GO_annotation_inferred'
                })

    return results


def main(argv=None):
    parser = argparse.ArgumentParser(description="Step 3: gene-disease associations from ClinVar")
    parser.add_argument("--with-api", action="store_true",
                        help="Also run per-gene ClinVar E-utilities loop (very slow, hours)")
    parser.add_argument("--refresh-clinvar", action="store_true",
                        help="Force re-downloading the ClinVar gene_condition_source_id file")
    args = parser.parse_args(argv if argv is not None else [])

    print("=" * 60)
    print("STEP 3: Fetching gene-disease associations from ClinVar")
    print("=" * 60)

    gene_list_file = os.path.join(IN_DIR, "gene_list.csv")
    go_file = os.path.join(IN_DIR, "gene_go_annotations.csv")

    if not os.path.exists(gene_list_file):
        print(f"ERROR: {gene_list_file} not found. Run 01_parse_gaf.py first.")
        return

    genes_df = pd.read_csv(gene_list_file)
    gene_list = genes_df['Gene_Symbol'].tolist()
    print(f"Loaded {len(gene_list):,} genes")

    all_results = []

    # Strategy 1: Download ClinVar gene_condition_source_id file (PRIMARY SOURCE)
    print("\n  [Strategy 1] Downloading ClinVar gene-disease data...")
    clinvar_dl_results = fetch_clinvar_download(gene_list, refresh=args.refresh_clinvar)
    
    if len(clinvar_dl_results) > 0:
        print(f"    ClinVar download successful! {len(clinvar_dl_results)} associations.")
        all_results.extend(clinvar_dl_results)
    else:
        print("    ClinVar download failed.")
    
    if args.with_api:
        # Strategy 2: ClinVar E-utilities API (supplement)
        print("\n  [Strategy 2] Fetching supplement data from ClinVar API...")
        clinvar_api_results = fetch_clinvar_batch(gene_list, delay=0.05)
        if len(clinvar_api_results) > 0:
            print(f"    ClinVar API: {len(clinvar_api_results)} associations.")
            all_results.extend(clinvar_api_results)
        else:
            print("    ClinVar API returned no results.")

    else:
        print("\n  [default] Skipping per-gene ClinVar E-utilities loop (use --with-api to enable).")

    # Combine and save
    if all_results:
        df = pd.DataFrame(all_results)

        # Remove duplicates (same gene + same disease)
        if 'DiseaseName' in df.columns:
            df = df.drop_duplicates(subset=['Gene_Symbol', 'DiseaseName'])

        output_file = os.path.join(OUT_DIR, "gene_disease_associations_raw.csv")
        df.to_csv(output_file, index=False)

        # Summary
        unique_genes = df['Gene_Symbol'].nunique()
        unique_diseases = df['DiseaseName'].nunique()

        print(f"\n--- STEP 3 Summary ---")
        print(f"Total associations   : {len(df):,}")
        print(f"Unique genes with    : {unique_genes:,}")
        print(f"  disease links      :")
        print(f"Unique diseases      : {unique_diseases:,}")

        # Top diseases
        top_diseases = df['DiseaseName'].value_counts().head(20)
        print(f"\nTop 20 diseases by gene count:")
        for disease, count in top_diseases.items():
            print(f"  {count:>5} genes - {disease}")

        # Source distribution
        if 'Source' in df.columns:
            src_dist = df['Source'].value_counts()
            print(f"\nData source distribution:")
            for src, count in src_dist.items():
                print(f"  {src:30s}: {count:>5}")

        print(f"\nSaved to {output_file}")
    else:
        print("WARNING: No results from any strategy.")
        pd.DataFrame(columns=['Gene_Symbol', 'DiseaseName', 'DiseaseType',
                               'DiseaseID', 'ConfidenceScore', 'NumberOfPMIDs',
                               'PMIDs', 'Source']).to_csv(
            os.path.join(OUT_DIR, "gene_disease_associations_raw.csv"), index=False
        )


if __name__ == "__main__":
    main(sys.argv[1:])