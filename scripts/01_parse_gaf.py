"""
Step 1: Parse GAF file and extract gene-GO annotations.
Input:  data/functionome_release.gaf
Output: results/01_gene_annotations/gaf_gene_records.csv
        results/01_gene_annotations/gene_list.csv
        results/01_gene_annotations/gene_go_annotations.csv
"""

import pandas as pd
import os

# Paths
# 项目根目录默认为本脚本上两级（scripts/ 的父目录）；换机无需修改，
# 也可用环境变量 GENE_DISEASE_HOME 显式覆盖
PROJECT_DIR = os.environ.get(
    "GENE_DISEASE_HOME",
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
)
DATA_DIR = os.path.join(PROJECT_DIR, "data")
RESULTS_DIR = os.path.join(PROJECT_DIR, "results")
OUT_DIR = os.path.join(RESULTS_DIR, "01_gene_annotations")
os.makedirs(OUT_DIR, exist_ok=True)

GAF_FILE = os.path.join(DATA_DIR, "functionome_release.gaf")

# GAF 2.2 column names
GAF_COLUMNS = [
    "DB", "DB_Object_ID", "DB_Object_Symbol", "Qualifier",
    "GO_Term_ID", "DB_Reference", "Evidence_Code", "With_From",
    "Aspect", "DB_Object_Name", "DB_Object_Synonym", "DB_Object_Type",
    "Taxon", "Date", "Assigned_By", "Annotation_Extension", "Gene_Product_Form_ID"
]


def parse_gaf():
    print("=" * 60)
    print("STEP 1: Parsing GAF file")
    print("=" * 60)

    print(f"Reading {GAF_FILE} ...")
    df = pd.read_csv(
        GAF_FILE, sep='\t', header=None, comment='!',
        names=GAF_COLUMNS, dtype=str, low_memory=False
    )
    print(f"Total annotations read: {len(df):,}")

    # Filter human
    df_human = df[df['Taxon'] == 'taxon:9606'].copy()
    print(f"Human (taxon:9606) annotations: {len(df_human):,}")

    # Extract unique genes
    genes = df_human[['DB_Object_Symbol', 'DB_Object_ID', 'DB_Object_Name']].drop_duplicates()
    gene_list = sorted(genes['DB_Object_Symbol'].unique().tolist())
    print(f"Unique human genes: {len(gene_list):,}")

    # Build gene-GO annotation table
    gene_go = df_human[['DB_Object_Symbol', 'GO_Term_ID', 'Aspect', 'Qualifier', 'Evidence_Code']].copy()
    gene_go.columns = ['Gene_Symbol', 'GO_Term_ID', 'Aspect', 'Qualifier', 'Evidence_Code']

    aspect_map = {'F': 'Molecular_Function', 'P': 'Biological_Process', 'C': 'Cellular_Component'}
    gene_go['Aspect_Name'] = gene_go['Aspect'].map(aspect_map)

    # Save
    print("Saving outputs ...")
    genes.to_csv(os.path.join(OUT_DIR, 'gaf_gene_records.csv'), index=False)
    pd.DataFrame({'Gene_Symbol': gene_list}).to_csv(os.path.join(OUT_DIR, 'gene_list.csv'), index=False)
    gene_go.to_csv(os.path.join(OUT_DIR, 'gene_go_annotations.csv'), index=False)

    # Statistics
    anno_per_gene = gene_go.groupby('Gene_Symbol').size()
    aspect_counts = gene_go.groupby('Aspect_Name').size()
    ev_counts = df_human['Evidence_Code'].value_counts()

    print("\n--- STEP 1 Summary ---")
    print(f"Total human genes        : {len(gene_list):,}")
    print(f"Annotations per gene      : mean={anno_per_gene.mean():.1f}, median={anno_per_gene.median():.0f}, max={anno_per_gene.max()}")
    print(f"\nAspect distribution:")
    for asp, cnt in aspect_counts.items():
        print(f"  {asp:30s}: {cnt:>7,}")
    print(f"\nTop evidence codes:")
    for ev, cnt in ev_counts.head(5).items():
        print(f"  {ev:10s}: {cnt:>7,}")
    print(f"\nFiles saved in {OUT_DIR}/")

    return gene_list, gene_go, genes


if __name__ == "__main__":
    parse_gaf()