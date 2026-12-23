"""
Step 7: Integrate all data and generate the integrated gene-disease table.
Combines: gene locations, disease associations, and GO annotations.
Outputs:
  - results/07_integrated_database/gene_disease_integrated_table.csv
  - results/07_integrated_database/analysis_summary.txt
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
OUT_DIR = os.path.join(RESULTS_DIR, "07_integrated_database")
os.makedirs(OUT_DIR, exist_ok=True)
warnings.filterwarnings('ignore')


def load_data():
    """Load all intermediate result files."""
    data = {}

    files = {
        'gene_list': os.path.join('01_gene_annotations', 'gene_list.csv'),
        'gene_go': os.path.join('01_gene_annotations', 'gene_go_annotations.csv'),
        'genes_master': os.path.join('01_gene_annotations', 'gaf_gene_records.csv'),
        'gene_locations': os.path.join('05_missing_data_fill', 'gene_locations_complete.csv'),
        'disease_assoc': os.path.join('06_disease_links', 'gene_disease_associations_complete.csv'),
        'enrichment': os.path.join('04_go_enrichment', 'go_enrichment_results.csv'),
    }

    for key, relpath in files.items():
        filepath = os.path.join(RESULTS_DIR, relpath)
        if os.path.exists(filepath):
            data[key] = pd.read_csv(filepath)
            print(f"  Loaded {relpath}: {len(data[key]):,} rows")
        else:
            data[key] = None
            print(f"  Missing: {relpath}")

    return data


def build_final_database(data):
    """
    Build the comprehensive gene-disease database.
    For each gene: symbol, Ensembl ID, location, GO annotations, diseases.
    """
    print("\n--- Building Final Gene-Disease Database ---")

    # Start with gene list
    if data['gene_list'] is not None:
        final_df = data['gene_list'].copy()
    else:
        print("ERROR: No gene list found.")
        return None

    # Add gene info (genes_master can contain multiple rows per symbol -> aggregate first)
    if data['genes_master'] is not None:
        master = data['genes_master'].copy()
        master = master.rename(columns={
            'DB_Object_Symbol': 'Gene_Symbol',
            'DB_Object_ID': 'UniProt_ID',
            'DB_Object_Name': 'Gene_Name'
        })
        master['Gene_Name'] = master['Gene_Name'].fillna('').astype(str)
        master = (
            master.sort_values('Gene_Name', ascending=False)
            .groupby('Gene_Symbol', as_index=False)
            .agg({
                'UniProt_ID': lambda s: ';'.join(sorted({v for v in s if str(v).strip()})),
                'Gene_Name': 'first',
            })
        )
        final_df = final_df.merge(
            master[['Gene_Symbol', 'UniProt_ID', 'Gene_Name']],
            on='Gene_Symbol', how='left'
        )

    # Add locations
    if data['gene_locations'] is not None:
        loc = data['gene_locations'].copy()
        # Handle column name mismatch
        col_map = {}
        for col in loc.columns:
            cl = col.lower().replace(' ', '_')
            if 'gene' in cl and 'symbol' in cl:
                col_map[col] = 'Gene_Symbol'
                break
        if col_map:
            loc = loc.rename(columns=col_map)

        merge_cols = ['Gene_Symbol']
        extra_cols = [c for c in loc.columns if c not in merge_cols]
        final_df = final_df.merge(
            loc[merge_cols + extra_cols],
            on='Gene_Symbol', how='left'
        )
        if 'Gene_Type' in final_df.columns:
            final_df['Gene_Type'] = (
                final_df['Gene_Type'].fillna('').astype(str)
                .str.replace('protein_coding', 'protein-coding', regex=False)
            )
        print(f"  Added location data: {final_df['Chromosome'].notna().sum():,} genes with locations")

    # Add GO annotations summary
    if data['gene_go'] is not None:
        go = data['gene_go'].copy()

        # Count annotations per gene by aspect
        go_counts = go.groupby('Gene_Symbol').agg(
            GO_Terms_Count=('GO_Term_ID', 'nunique'),
            MF_Count=('Aspect_Name', lambda x: (x == 'Molecular_Function').sum()),
            BP_Count=('Aspect_Name', lambda x: (x == 'Biological_Process').sum()),
            CC_Count=('Aspect_Name', lambda x: (x == 'Cellular_Component').sum())
        ).reset_index()

        # List of GO terms per gene
        go_terms_list = go.groupby('Gene_Symbol')['GO_Term_ID'].apply(
            lambda x: ';'.join(sorted(set(x)))
        ).reset_index()
        go_terms_list.columns = ['Gene_Symbol', 'GO_Terms_List']

        final_df = final_df.merge(go_counts, on='Gene_Symbol', how='left')
        final_df = final_df.merge(go_terms_list, on='Gene_Symbol', how='left')
        print(f"  Added GO annotations: {final_df['GO_Terms_Count'].notna().sum():,} genes with GO terms")

    # Add disease associations
    if data['disease_assoc'] is not None:
        dis = data['disease_assoc'].copy()

        # Aggregate diseases per gene
        dis['NumberOfPMIDs_num'] = pd.to_numeric(
            dis.get('NumberOfPMIDs', pd.Series(index=dis.index, dtype=float)),
            errors='coerce'
        ).fillna(0)
        dis_agg = dis.groupby('Gene_Symbol').agg(
            Disease_Count=('DiseaseName', 'nunique'),
            Diseases_List=('DiseaseName', lambda x: ';'.join(sorted(set(x)))),
            PMID_Count=('NumberOfPMIDs_num', 'sum'),
            Confidence_Max=('ConfidenceScore', 'max')
        ).reset_index()

        final_df = final_df.merge(dis_agg, on='Gene_Symbol', how='left')
        print(f"  Added disease associations: {final_df['Disease_Count'].notna().sum():,} genes with disease links")

    # Fill NA for numeric columns
    for col in ['GO_Terms_Count', 'MF_Count', 'BP_Count', 'CC_Count',
                 'Disease_Count', 'PMID_Count']:
        if col in final_df.columns:
            final_df[col] = final_df[col].fillna(0).astype(int)

    if 'Confidence_Max' in final_df.columns:
        final_df['Confidence_Max'] = final_df['Confidence_Max'].fillna('')

    # Save integrated database
    output_file = os.path.join(OUT_DIR, "gene_disease_integrated_table.csv")
    final_df.to_csv(output_file, index=False)
    print(f"\n  Integrated database saved: {output_file}")
    print(f"  Total entries: {len(final_df):,} genes")

    return final_df


def generate_summary_report(final_df, data):
    """Generate a summary statistics text block."""
    lines = []
    lines.append("=" * 60)
    lines.append("COMPREHENSIVE ANALYSIS SUMMARY")
    lines.append("=" * 60)

    lines.append(f"\n1. GENE STATISTICS")
    lines.append(f"   Total human genes analyzed: {len(final_df):,}")

    if 'Chromosome' in final_df.columns:
        chr_covered = final_df['Chromosome'].notna().sum()
        lines.append(f"   Genes with chromosome location: {chr_covered:,} ({100*chr_covered/len(final_df):.1f}%)")

    if 'Gene_Type' in final_df.columns:
        types = final_df['Gene_Type'].value_counts()
        lines.append(f"\n   Gene type distribution:")
        for gtype, count in types.head(10).items():
            lines.append(f"     {gtype}: {count:,}")

    if 'GO_Terms_Count' in final_df.columns:
        with_go = (final_df['GO_Terms_Count'] > 0).sum()
        lines.append(f"\n2. GO ANNOTATION STATISTICS")
        lines.append(f"   Genes with GO annotations: {with_go:,} ({100*with_go/len(final_df):.1f}%)")
        lines.append(f"   Mean GO terms per gene: {final_df['GO_Terms_Count'].mean():.1f}")
        lines.append(f"   Median GO terms per gene: {final_df['GO_Terms_Count'].median():.0f}")

    if data['gene_go'] is not None:
        go = data['gene_go']
        lines.append(f"   Total unique GO terms used: {go['GO_Term_ID'].nunique():,}")

    if 'Disease_Count' in final_df.columns:
        with_dis = (final_df['Disease_Count'] > 0).sum()
        lines.append(f"\n3. DISEASE ASSOCIATION STATISTICS")
        lines.append(f"   Genes with disease associations: {with_dis:,} ({100*with_dis/len(final_df):.1f}%)")

        if data['disease_assoc'] is not None:
            dis = data['disease_assoc']
            lines.append(f"   Total unique diseases: {dis['DiseaseName'].nunique():,}")
            lines.append(f"   Total gene-disease associations: {len(dis):,}")

    if data['enrichment'] is not None:
        enr = data['enrichment']
        p_col = None
        for col in ['Adjusted_P_Value', 'Adjusted P-value']:
            if col in enr.columns:
                p_col = col
                break

        if p_col:
            sig = enr[enr[p_col] < 0.05]
            lines.append(f"\n4. ENRICHMENT ANALYSIS")
            lines.append(f"   Total GO terms tested: {len(enr):,}")
            lines.append(f"   Significant terms (padj<0.05): {len(sig):,}")

    lines.append(f"\n5. DATA SOURCES")
    lines.append(f"   - GO annotations: functionome_release.gaf (PANTHER v19.0)")
    lines.append(f"   - Gene locations: mygene.info -> UniProt -> Ensembl (GRCh38)")
    lines.append(f"   - Disease associations: ClinVar gene_condition_source_id")
    lines.append(f"   - Enrichment: gseapy (Enrichr) / local hypergeometric test")

    lines.append("\n" + "=" * 60)

    return "\n".join(lines)


def main():
    print("=" * 60)
    print("STEP 7: Integration & Summary")
    print("=" * 60)

    # Load data
    print("\nLoading intermediate results...")
    data = load_data()

    # Build integrated database
    final_df = build_final_database(data)

    if final_df is not None:
        # Generate summary
        summary = generate_summary_report(final_df, data)
        print(summary)

        # Save summary to file
        summary_file = os.path.join(OUT_DIR, "analysis_summary.txt")
        with open(summary_file, 'w') as f:
            f.write(summary)
        print(f"\nSummary saved to {summary_file}")

    print("\n" + "=" * 60)
    print("STEP 7 COMPLETE")
    print("=" * 60)


if __name__ == "__main__":
    main()