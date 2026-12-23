"""
Step 4: GO Enrichment Analysis on disease-associated genes.
Performs functional enrichment analysis using gseapy (Enrichr); falls back to a
local hypergeometric test if the Enrichr API is unavailable.
Input:  results/01_gene_annotations/gene_go_annotations.csv
        results/03_disease_associations/gene_disease_associations_raw.csv (defines disease gene foreground)
Output: results/04_go_enrichment/go_enrichment_results.csv
"""

import pandas as pd
import os
import warnings

# 项目根目录默认为本脚本上两级（scripts/ 的父目录）；换机无需修改，
# 也可用环境变量 GENE_DISEASE_HOME 显式覆盖
PROJECT_DIR = os.environ.get(
    "GENE_DISEASE_HOME",
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
)
RESULTS_DIR = os.path.join(PROJECT_DIR, "results")
ANNOTATION_DIR = os.path.join(RESULTS_DIR, "01_gene_annotations")
DISEASE_DIR = os.path.join(RESULTS_DIR, "03_disease_associations")
OUT_DIR = os.path.join(RESULTS_DIR, "04_go_enrichment")
os.makedirs(OUT_DIR, exist_ok=True)
warnings.filterwarnings('ignore')


def _get_disease_gene_list(df):
    """Return disease-associated genes that also have GO annotations."""
    all_genes = set(df['Gene_Symbol'])
    assoc_file = os.path.join(DISEASE_DIR, "gene_disease_associations_raw.csv")
    if os.path.exists(assoc_file):
        dis = pd.read_csv(assoc_file, usecols=['Gene_Symbol'], dtype=str)
        disease_genes = set(dis['Gene_Symbol'].dropna().str.strip())
        foreground = sorted(all_genes & disease_genes)
        print(f"Disease-associated genes with GO annotations: {len(foreground):,} "
              f"(from {len(disease_genes):,} ClinVar genes)")
        return foreground
    print("WARNING: gene_disease_associations_raw.csv not found; using all annotated genes.")
    return sorted(all_genes)


def run_enrichment_analysis():
    """Run GO enrichment analysis on disease-associated genes."""
    print("=" * 60)
    print("STEP 4: GO Enrichment Analysis")
    print("=" * 60)

    anno_file = os.path.join(ANNOTATION_DIR, "gene_go_annotations.csv")
    if not os.path.exists(anno_file):
        print(f"ERROR: {anno_file} not found. Run 01_parse_gaf.py first.")
        return

    df = pd.read_csv(anno_file)
    print(f"Loaded {len(df):,} gene-GO annotations")

    # Foreground: disease-associated genes (NOT the full genome)
    gene_list = _get_disease_gene_list(df)
    if not gene_list:
        print("ERROR: no foreground genes available for enrichment.")
        return

    try:
        import gseapy as gp

        print("\nRunning enrichment analysis via gseapy (Enrichr) ...")

        def enrichr_direct(library, category, retries=4):
            """Fallback direct Enrichr API call with retries for flaky connections."""
            import requests
            import time

            base = "https://maayanlab.cloud/Enrichr"
            user_list_id = None
            for attempt in range(retries):
                try:
                    resp = requests.post(
                        base + "/addList",
                        files={
                            "list": (None, "\n".join(gene_list)),
                            "description": (None, "HAGD"),
                        },
                        timeout=(20, 120),
                    )
                    resp.raise_for_status()
                    user_list_id = resp.json()["userListId"]
                    break
                except Exception as e:
                    print(f"  {category} addList attempt {attempt + 1}/{retries} failed: {e}")
                    time.sleep(2 + attempt * 3)

            if user_list_id is None:
                return pd.DataFrame()

            for attempt in range(retries):
                try:
                    resp = requests.get(
                        base + "/enrich",
                        params={"userListId": user_list_id, "backgroundType": library},
                        timeout=(20, 300),
                    )
                    resp.raise_for_status()
                    rows = []
                    for item in resp.json().get(library, []):
                        term, overlap, pval, adjp, oldp, oldadjp, odds, combined, genes = item[:9]
                        rows.append({
                            "Gene_set": library,
                            "Term": term,
                            "Overlap": overlap,
                            "P-value": pval,
                            "Adjusted P-value": adjp,
                            "Old P-value": oldp,
                            "Old Adjusted P-value": oldadjp,
                            "Odds Ratio": odds,
                            "Combined Score": combined,
                            "Genes": ";".join(genes) if isinstance(genes, list) else genes,
                        })
                    res = pd.DataFrame(rows)
                    res["Category"] = category
                    print(f"  {category} terms found (direct Enrichr): {len(res):,}")
                    return res
                except Exception as e:
                    print(f"  {category} enrich attempt {attempt + 1}/{retries} failed: {e}")
                    time.sleep(3 + attempt * 4)

            return pd.DataFrame()

        def run_enrichr(gene_sets, category):
            try:
                enr = gp.enrichr(
                    gene_list=gene_list,
                    gene_sets=gene_sets,
                    organism='human',
                    outdir=None,
                    cutoff=1.0,
                    no_plot=True,
                )
                res = enr.results.copy()
                res['Category'] = category
                print(f"  {category} terms found: {len(res):,}")
                return res
            except Exception as e:
                print(f"  {category} gseapy enrichment failed: {e}")
                return enrichr_direct(gene_sets, category)

        bp_results = run_enrichr('GO_Biological_Process_2023', 'Biological_Process')
        mf_results = run_enrichr('GO_Molecular_Function_2023', 'Molecular_Function')
        cc_results = run_enrichr('GO_Cellular_Component_2023', 'Cellular_Component')

        all_results = [r for r in [bp_results, mf_results, cc_results] if len(r) > 0]
        if all_results:
            combined = pd.concat(all_results, ignore_index=True)
            output_file = os.path.join(OUT_DIR, "go_enrichment_results.csv")
            combined.to_csv(output_file, index=False)
            print(f"\nSaved enrichment results to {output_file}")

            print("\n--- STEP 4 Summary ---")
            print(f"Total enriched terms: {len(combined):,}")
            if 'Adjusted P-value' in combined.columns:
                top_terms = combined.nsmallest(20, 'Adjusted P-value')
                print("\nTop 20 enriched GO terms (by adjusted p-value):")
                for _, row in top_terms.iterrows():
                    term = row.get('Term', '')
                    adj_p = row.get('Adjusted P-value', '')
                    genes = str(row.get('Genes', ''))
                    category = row.get('Category', '')
                    if isinstance(adj_p, float):
                        print(f"  [{category}] {term} (adj.P={adj_p:.2e}, genes: {genes[:80]})")
                    else:
                        print(f"  [{category}] {term} (adj.P={adj_p}, genes: {genes[:80]})")
            return combined

        print("No enrichment results obtained from Enrichr; trying local fallback.")
        return run_local_enrichment(df, gene_list)

    except ImportError:
        print("gseapy not available. Running local GO enrichment analysis...")
        return run_local_enrichment(df, gene_list)
    except Exception as e:
        print(f"gseapy analysis failed: {e}")
        print("Running local GO enrichment analysis instead...")
        return run_local_enrichment(df, gene_list)


def run_local_enrichment(df, foreground_genes):
    """
    Local GO enrichment using the hypergeometric test.
    Background = all annotated genes; foreground = disease-associated genes.
    """
    from scipy import stats

    print("\nRunning local enrichment analysis (hypergeometric test) ...")

    gene_go_map = df.groupby('GO_Term_ID')['Gene_Symbol'].apply(set).to_dict()
    go_info = df[['GO_Term_ID', 'Aspect', 'Aspect_Name']].drop_duplicates()
    go_info_dict = go_info.set_index('GO_Term_ID')[['Aspect', 'Aspect_Name']].to_dict('index')

    background_genes = set(df['Gene_Symbol'])
    foreground = set(foreground_genes) & background_genes
    N = len(background_genes)
    k = len(foreground)
    print(f"Background genes: {N:,}; foreground genes: {k:,}")

    results = []
    for go_id, go_genes in gene_go_map.items():
        term_genes = go_genes & background_genes
        M = len(term_genes)
        if M == 0 or N == 0 or k == 0:
            continue
        overlap = term_genes & foreground
        n = len(overlap)
        pval = stats.hypergeom.sf(n - 1, N, M, k)
        expected = (M * k) / N
        fold_enrichment = n / expected if expected > 0 else 0

        aspect_info = go_info_dict.get(go_id, {})
        results.append({
            'GO_Term_ID': go_id,
            'Term': go_id,
            'Aspect': aspect_info.get('Aspect', ''),
            'Aspect_Name': aspect_info.get('Aspect_Name', ''),
            'Category': aspect_info.get('Aspect_Name', ''),
            'Genes_Count': n,
            'Total_Genes_in_Term': M,
            'Total_Genes': N,
            'P_Value': pval,
            'P-value': pval,
            'Fold_Enrichment': fold_enrichment,
            'Genes': ';'.join(sorted(overlap)[:50]),
        })

    results_df = pd.DataFrame(results)

    if len(results_df) > 0:
        n_tests = len(results_df)
        results_df['Adjusted_P_Value'] = results_df['P_Value'] * n_tests
        results_df.loc[results_df['Adjusted_P_Value'] > 1, 'Adjusted_P_Value'] = 1
        results_df['Adjusted P-value'] = results_df['Adjusted_P_Value']
        results_df = results_df.sort_values('Adjusted_P_Value')

        output_file = os.path.join(OUT_DIR, "go_enrichment_results.csv")
        results_df.to_csv(output_file, index=False)
        print(f"Saved to {output_file}")

        sig = results_df[results_df['Adjusted_P_Value'] < 0.05]
        print("\n--- STEP 4 Summary ---")
        print(f"GO terms tested     : {len(results_df):,}")
        print(f"Significant (padj<0.05): {len(sig):,}")

        print("\nTop 20 enriched GO terms:")
        for _, row in results_df.head(20).iterrows():
            go_id = row['GO_Term_ID']
            aspect = row.get('Aspect_Name', '')
            p_adj = row['Adjusted_P_Value']
            fold = row['Fold_Enrichment']
            n_genes = row['Genes_Count']
            print(f"  [{aspect}] {go_id} (padj={p_adj:.2e}, fold={fold:.2f}, n={n_genes})")

        return results_df
    print("No enrichment results obtained.")
    return None


if __name__ == "__main__":
    run_enrichment_analysis()
