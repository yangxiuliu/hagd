#!/usr/bin/env python3
"""
Step 10: Generate the 7 paper figures from the integrated analysis results.

Outputs (results/11_figures/):
  - fig1_go_aspect_distribution.png
  - fig2_annotation_distribution.png
  - fig3_chromosome_distribution.png
  - fig4_top_diseases.png
  - fig5_disease_category_pie.png
  - fig6_disease_chromosome_heatmap.png
  - fig7_enrichment_top_terms.png
"""

import os
import re
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches

# 项目根目录默认为本脚本上两级（scripts/ 的父目录）；换机无需修改，
# 也可用环境变量 GENE_DISEASE_HOME 显式覆盖
PROJECT_DIR = os.environ.get(
    "GENE_DISEASE_HOME",
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
)
RESULTS_DIR = os.path.join(PROJECT_DIR, "results")
OUT_DIR = os.path.join(RESULTS_DIR, "11_figures")
os.makedirs(OUT_DIR, exist_ok=True)

plt.rcParams['font.sans-serif'] = ['PingFang SC', 'STHeiti', 'Heiti TC', 'Arial Unicode MS', 'DejaVu Sans']
plt.rcParams['axes.unicode_minus'] = False

VALID_CHROMS = [str(i) for i in range(1, 23)] + ['X', 'Y']


# ============================================================================
# Disease category classification (keyword rules, based on disease names)
# ============================================================================

DISEASE_CATEGORY_RULES = [
    ('Cancer', r'cancer|carcinoma|tumor|tumour|leukemia|lymphoma|sarcoma|melanoma|neoplasm|myeloma|glioma|blastoma|myelodysplastic|myelofibrosis|polycythemia|pheochromocytoma|paraganglioma|meningioma|adenoma|polyposis|lynch|wilms|myeloproliferative|histiocytosis|thymoma'),
    ('Immune system disorders', r'immunodeficien|autoimmun|lupus|arthritis|psoriasis|allergy|allergic|asthma|complement|periodic fever|hemophagocytic|lymphoproliferative|inflammatory|colitis|crohn|granulomat|hypersensitiv|mast cell|antibody deficiency|agammaglobulinemia|common variable'),
    ('Cardiovascular disorders', r'cardiomyopath|arrhythm|long qt|hypertension|aortic|aneurysm|heart|cardiac|coronary|vascular|myocardial|tetralogy|conotruncal|valve|brugada|short qt|hypercholesterolemia|atrial fibrillation|pseudohyperkalemia|telangiectasia|moyamoya|heterotaxy'),
    ('Hematological disorders', r'anemia|anaemia|thalassemia|sickle|hemophilia|haemophilia|thrombocytopenia|thrombophilia|coagulation|bleeding|blood group|spherocytosis|neutropenia|platelet|hemoglobin|haemoglobin|methemoglobin|porphyria|hemolytic|haemolytic'),
    ('Metabolic, mitochondrial & endocrine disorders', r'diabetes|metabolic|obesity|lipid|cholesterol|phenylketonuria|tyrosinemia|glycogen|mucopolysaccharidosis|galactosemia|amino acid|fatty acid|organic acid|urea cycle|cobalamin|glycosylation|homocystinuria|hyperammonemia|lysosomal|peroxisomal|hypophosphatasia|rickets|vitamin|hyperlysinemia|tangier|bile acid|adrenoleukodystrophy|mitochondri|leigh|melas|merrf|narp|kearns|oxidative phosphorylation|thyroid|hypothyroid|hyperthyroid|adrenal|pituitary|growth hormone|parathyroid|precocious puberty|cushing|addison|hypoglycemia|hyperinsulinism|glucocorticoid|hypophosphatemic|deficiency'),
    ('Neurological & sensory disorders', r'charcot|neuropath|epilep|seizure|ataxia|retardation|intellectual|microcephal|dyston|parkinson|alzheimer|huntington|autism|schizophren|myasthen|myopathy|muscular dystrophy|amyotrophic|sclerosis|joubert|brain|leukoencephal|white matter|neurodegener|hydrocephalus|migraine|alcohol dependence|addiction|cognitive|encephalopathy|dementia|spastic|hypotonia|movement disorder|apraxia|hearing|deaf|retinitis|retinopathy|macular|cataract|glaucoma|aniridia|anophthalm|microphthalm|optic atrophy|achromatopsia|cone-rod|corneal|coloboma|usher|stargardt|leber|choroideremia|nyctalopia|night blindness|otitis|eye|visual|blindness|albinism|retinal|dystrophy|atrophy|cerebellar|palsy|tremor|chorea'),
    ('Renal & genitourinary disorders', r'nephronophthis|nephropathy|renal|kidney|glomerul|polycystic kidney|nephrotic|tubular dysgenesis|hypogonadotropic|hypogonadism|spermatogenic|infertility|gonadal|ambiguous genitalia|cryptorchidism|prostate|testicular|ovarian dysgenesis|mullerian|uterus|vagina'),
    ('Skeletal & connective tissue disorders', r'achondroplasia|dysplasia|osteogenesis|skeletal|bone|craniosynostosis|craniofacial|cleft|marfan|ehlers|collagen|arthrogryposis|scoliosis|dwarfism|spondylo|chondro|intervertebral|holoprosencephaly|neural tube|spina bifida|pseudoxanthoma|fibromatosis|contracture|osteopetrosis|osteolysis|brachydactyly|syndactyly|polydactyly'),
    ('Digestive & respiratory disorders', r'lung|pulmonary|surfactant|cystic fibrosis|ciliary dyskinesia|bronchiectasis|emphysema|obstructive|apnea|respiratory|liver|hepatic|cholestasis|jaundice|pancreat|biliary|bile|alpha-1-antitrypsin|wilson|intestinal|esophag|malabsorption|celiac|gingival|dental|tooth'),
    ('Skin & developmental disorders', r'ichthyosis|epidermolysis|skin|ectodermal|hair|nail|pigmentation|dyschromatosis|trichothiodystrophy|hypertrichosis|monosomy|duplication|deletion|microdeletion|dysmorph|malformation syndrome|congenital anomaly'),
    ('Infectious diseases', r'infection|hiv|malaria|tuberculosis|mycobacterium|viral|bacterial|fungal|sepsis|hepatitis|leprosy|influenza|pneumonia'),
]


def categorize_disease(name):
    s = str(name).lower()
    for cat, pattern in DISEASE_CATEGORY_RULES:
        if re.search(pattern, s):
            return cat
    return 'Other'


def chrom_str(series):
    """Normalize a chromosome column to plain strings ('1', 'X', ...)."""
    return series.astype(str).str.strip().str.replace(r'\.0$', '', regex=True)


# ============================================================================
# Data loading
# ============================================================================

def load_data():
    data = {}
    files = {
        'gene_list': os.path.join('01_gene_annotations', 'gene_list.csv'),
        'gene_go': os.path.join('01_gene_annotations', 'gene_go_annotations.csv'),
        'gene_locations': os.path.join('05_missing_data_fill', 'gene_locations_complete.csv'),
        'disease_assoc': os.path.join('06_disease_links', 'gene_disease_associations_complete.csv'),
        'enrichment': os.path.join('04_go_enrichment', 'go_enrichment_results.csv'),
        'final_db': os.path.join('07_integrated_database', 'gene_disease_integrated_table.csv'),
    }
    for key, relpath in files.items():
        filepath = os.path.join(RESULTS_DIR, relpath)
        data[key] = pd.read_csv(filepath) if os.path.exists(filepath) else None
    if data.get('final_db') is not None:
        data['final_db'] = data['final_db'].drop_duplicates(subset=['Gene_Symbol'], keep='first')
    return data



# ============================================================================
# Figure helpers
# ============================================================================

def _plot_pie(ax, values, labels, colors, title,
              group_pct=1.0, show_pct_min=5.0, pct_fontsize=10, legend_fontsize=9):
    """Pie chart: percentages inside large sectors only (black text), legend on the right."""
    values = np.asarray(values, dtype=float)
    total = values.sum()
    if total <= 0:
        return
    keep = (values / total * 100) >= group_pct
    if keep.all():
        kept_labels = list(labels)
        kept_values = values.tolist()
    else:
        kept_labels = [l for l, k in zip(labels, keep) if k]
        kept_values = values[keep].tolist()
        others = values[~keep].sum()
        if others > 0:
            kept_labels.append('Minor categories (<1%)')
            kept_values.append(others)

    n = len(kept_values)
    if colors is None or len(colors) < n:
        colors = plt.cm.Set3(np.linspace(0, 1, max(n, 1)))
    colors = list(colors)[:n]

    wedges, _ = ax.pie(
        kept_values, labels=None, colors=colors, startangle=90, radius=1.0,
        wedgeprops=dict(edgecolor='white', linewidth=1.0)
    )
    total = sum(kept_values)
    for w, val in zip(wedges, kept_values):
        pct = val / total * 100
        width_deg = w.theta2 - w.theta1
        if width_deg >= show_pct_min * 3.6:
            mid = np.radians((w.theta1 + w.theta2) / 2)
            ax.text(0.6 * np.cos(mid), 0.6 * np.sin(mid), f'{pct:.1f}%',
                    ha='center', va='center', fontsize=pct_fontsize,
                    fontweight='bold', color='black')
    ax.figure.suptitle(title, x=0.5, ha='center', fontsize=15, fontweight='bold')
    ax.set_aspect('equal')
    patches = [mpatches.Patch(color=colors[i], label=kept_labels[i]) for i in range(n)]
    ax.legend(handles=patches, loc='center left', bbox_to_anchor=(1.02, 0.5),
              ncol=1, fontsize=legend_fontsize, frameon=True)


def _enrichment_padj_col(enr):
    for col in ['Adjusted P-value', 'Adjusted_P_Value', 'P_Value', 'P-value']:
        if col in enr.columns:
            return col
    return None


def _enrichment_term_labels(top, go_names):
    labels = []
    for _, row in top.iterrows():
        if 'Term' in top.columns:
            tf = str(row['Term'])
            desc = tf.rsplit(' (GO:', 1)[0] if ' (GO:' in tf else tf
            if '(GO:' in tf:
                go_id = 'GO:' + tf.split('(GO:')[-1].rstrip(')')
                if not desc or desc == go_id:
                    desc = go_names.get(go_id, go_id)
            elif tf.startswith('GO:') and tf in go_names:
                desc = go_names[tf]
            labels.append(desc[:55])
        else:
            go_id = str(row.get('GO_Term_ID', ''))
            labels.append(go_names.get(go_id, go_id))
    return labels


# ============================================================================
# Figures
# ============================================================================

def generate_figures(data):
    print("\n--- Generating figures (English labels) ---")
    final = data.get('final_db')
    go = data.get('gene_go')
    dis = data.get('disease_assoc')
    enr = data.get('enrichment')

    # Figure 1: GO aspect distribution
    if go is not None and 'Aspect' in go.columns:
        aspect_map = {'P': 'Biological Process (BP)',
                      'C': 'Cellular Component (CC)',
                      'F': 'Molecular Function (MF)'}
        order = ['Biological Process (BP)', 'Cellular Component (CC)', 'Molecular Function (MF)']
        counts = go['Aspect'].map(aspect_map).value_counts()
        values = [counts.get(k, 0) for k in order]
        fig, ax = plt.subplots(figsize=(10, 7))
        _plot_pie(ax, values, order, ['#FF6B6B', '#4ECDC4', '#45B7D1'],
                  'Figure 1. Distribution of GO Annotations by Aspect',
                  group_pct=0.0, show_pct_min=5, pct_fontsize=12, legend_fontsize=10)
        fig.subplots_adjust(left=0.03, right=0.74, top=0.88, bottom=0.03)
        fig.savefig(os.path.join(OUT_DIR, 'fig1_go_aspect_distribution.png'), dpi=150)
        plt.close(fig)
        print("  Saved fig1_go_aspect_distribution.png")

    # Figure 2: GO annotations per gene
    if final is not None and 'GO_Terms_Count' in final.columns:
        anno_counts = pd.to_numeric(final['GO_Terms_Count'], errors='coerce').dropna()
        anno_counts = anno_counts[anno_counts > 0]
        if len(anno_counts) > 0:
            fig, ax = plt.subplots(figsize=(11, 6))
            ax.hist(anno_counts, bins=50, color='#9B59B6', edgecolor='white', alpha=0.85)
            ax.axvline(anno_counts.mean(), color='red', linestyle='--', linewidth=2,
                       label=f'Mean: {anno_counts.mean():.1f}')
            ax.axvline(anno_counts.median(), color='orange', linestyle='--', linewidth=2,
                       label=f'Median: {anno_counts.median():.0f}')
            ax.set_xlabel('Number of GO Annotations per Gene', fontsize=13)
            ax.set_ylabel('Number of Genes', fontsize=13)
            fig.suptitle('Figure 2. Distribution of GO Annotations per Gene',
                         x=0.5, ha='center', fontsize=15, fontweight='bold')
            ax.legend(fontsize=11)
            fig.tight_layout(rect=[0, 0, 1, 0.94])
            fig.savefig(os.path.join(OUT_DIR, 'fig2_annotation_distribution.png'), dpi=150)
            plt.close(fig)
            print("  Saved fig2_annotation_distribution.png")

    # Figure 3: chromosome distribution
    if final is not None and 'Chromosome' in final.columns:
        chr_counts = chrom_str(final['Chromosome']).value_counts()
        counts = [int(chr_counts.get(c, 0)) for c in VALID_CHROMS]
        fig, ax = plt.subplots(figsize=(14, 6))
        colors = plt.cm.viridis(np.linspace(0.2, 0.9, len(VALID_CHROMS)))
        bars = ax.bar(['chr' + c for c in VALID_CHROMS], counts, color=colors)
        for bar, count in zip(bars, counts):
            ax.text(bar.get_x() + bar.get_width() / 2, bar.get_height() + 8,
                    str(count), ha='center', va='bottom', fontsize=8)
        ax.set_xlabel('Chromosome', fontsize=13)
        ax.set_ylabel('Number of Genes', fontsize=13)
        fig.suptitle('Figure 3. Chromosomal Distribution of Human Genes',
                     x=0.5, ha='center', fontsize=15, fontweight='bold')
        plt.xticks(rotation=45)
        fig.tight_layout(rect=[0, 0, 1, 0.94])
        fig.savefig(os.path.join(OUT_DIR, 'fig3_chromosome_distribution.png'), dpi=150)
        plt.close(fig)
        print("  Saved fig3_chromosome_distribution.png")

    # Figure 4: top 20 diseases by associated gene count
    if dis is not None and 'DiseaseName' in dis.columns:
        top_diseases = dis['DiseaseName'].value_counts().head(20)
        fig, ax = plt.subplots(figsize=(12, 9))
        colors = plt.cm.magma(np.linspace(0.3, 0.85, len(top_diseases)))
        bars = ax.barh(range(len(top_diseases)), top_diseases.values, color=colors)
        ax.set_yticks(range(len(top_diseases)))
        ax.set_yticklabels([str(d)[:60] for d in top_diseases.index], fontsize=10)
        ax.set_xlabel('Number of Associated Genes', fontsize=13)
        fig.suptitle('Figure 4. Top 20 Diseases by Associated Gene Count (ClinVar)',
                     x=0.5, ha='center', fontsize=15, fontweight='bold')
        ax.invert_yaxis()
        for bar, val in zip(bars, top_diseases.values):
            ax.text(val + max(top_diseases.values) * 0.005,
                    bar.get_y() + bar.get_height() / 2,
                    str(val), ha='left', va='center', fontsize=9)
        fig.tight_layout(rect=[0, 0, 1, 0.94])
        fig.savefig(os.path.join(OUT_DIR, 'fig4_top_diseases.png'), dpi=150)
        plt.close(fig)
        print("  Saved fig4_top_diseases.png")

    # Figure 5: disease category pie
    cat_counts = None
    if dis is not None and 'DiseaseName' in dis.columns:
        cats = dis['DiseaseName'].map(categorize_disease)
        cat_counts = cats.value_counts()
        fig, ax = plt.subplots(figsize=(13, 8))
        colors = plt.cm.tab20(np.linspace(0, 1, max(len(cat_counts), 1)))
        _plot_pie(ax, cat_counts.values, cat_counts.index.tolist(), colors,
                  'Figure 5. Disease Category Composition of Gene-Disease Associations',
                  group_pct=1.0, show_pct_min=5, pct_fontsize=10, legend_fontsize=9)
        fig.subplots_adjust(left=0.02, right=0.68, top=0.89, bottom=0.03)
        fig.savefig(os.path.join(OUT_DIR, 'fig5_disease_category_pie.png'), dpi=150)
        plt.close(fig)
        print("  Saved fig5_disease_category_pie.png")

    # Figure 6: disease category x chromosome heatmap (unique genes)
    if dis is not None and final is not None:
        merged = dis.merge(final[['Gene_Symbol', 'Chromosome']], on='Gene_Symbol', how='left')
        merged['chr'] = chrom_str(merged['Chromosome'])
        merged = merged[merged['chr'].isin(VALID_CHROMS)].copy()
        merged['Category'] = merged['DiseaseName'].map(categorize_disease)
        dedup = merged.drop_duplicates(subset=['Category', 'Gene_Symbol', 'chr'])
        pivot = dedup.groupby(['Category', 'chr']).size().unstack(fill_value=0)
        pivot = pivot.reindex(columns=VALID_CHROMS, fill_value=0)
        pivot['Total'] = pivot.sum(axis=1)
        pivot = pivot.sort_values('Total', ascending=False).drop(columns=['Total'])
        pivot = pivot.head(12)

        fig, ax = plt.subplots(figsize=(15, 8))
        im = ax.imshow(pivot.values, cmap='YlOrRd', aspect='auto')
        ax.set_xticks(range(len(VALID_CHROMS)))
        ax.set_xticklabels(['chr' + c for c in VALID_CHROMS], fontsize=10)
        ax.set_yticks(range(len(pivot.index)))
        ax.set_yticklabels(pivot.index, fontsize=9)
        ax.set_xlabel('Chromosome', fontsize=13)
        ax.set_ylabel('Disease Category', fontsize=13)
        fig.suptitle('Figure 6. Heatmap: Disease Category × Chromosome (Gene Counts)',
                     x=0.5, ha='center', fontsize=15, fontweight='bold')
        plt.colorbar(im, ax=ax, label='Number of Genes')
        fig.tight_layout(rect=[0, 0, 1, 0.94])
        fig.savefig(os.path.join(OUT_DIR, 'fig6_disease_chromosome_heatmap.png'), dpi=150)
        plt.close(fig)
        print("  Saved fig6_disease_chromosome_heatmap.png")

    # Figure 7: top 15 enriched GO terms
    if enr is not None and len(enr) > 0:
        padj_col = _enrichment_padj_col(enr)
        if padj_col:
            top = enr.nsmallest(15, padj_col).copy()
            labels = _enrichment_term_labels(top, {})
            padj = pd.to_numeric(top[padj_col], errors='coerce').clip(lower=1e-300)
            neg_log_p = -np.log10(padj)

            fig, ax = plt.subplots(figsize=(13, 9))
            colors = plt.cm.coolwarm(np.linspace(0.15, 0.85, len(top)))
            ax.barh(range(len(top)), neg_log_p.values, color=colors)
            ax.set_yticks(range(len(top)))
            ax.set_yticklabels(labels, fontsize=9)
            ax.set_xlabel('-log10(adjusted P-value)', fontsize=13)
            fig.suptitle('Figure 7. Top 15 Significantly Enriched GO Terms',
                         x=0.5, ha='center', fontsize=15, fontweight='bold')
            ax.invert_yaxis()
            fig.tight_layout(rect=[0, 0, 1, 0.94])
            fig.savefig(os.path.join(OUT_DIR, 'fig7_enrichment_top_terms.png'), dpi=150)
            plt.close(fig)
            print("  Saved fig7_enrichment_top_terms.png")

    print(f"  All figures saved to {OUT_DIR}/")


def main():
    print("=" * 60)
    print("STEP 10: Generating figures")
    print("=" * 60)
    data = load_data()
    generate_figures(data)
    print("\n" + "=" * 60)
    print("Done.")
    print("=" * 60)


if __name__ == "__main__":
    main()
