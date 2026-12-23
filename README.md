# HAGD: Human Gene-Disease Knowledge Base

**Paper:** HAGD: A Genome-Wide Human Gene-Disease Association Study Based on Functionome  
**Author:** Yangxiu Liu  
**Affiliation:** Beijing Zfayvivy Information Technology Company Limited  
**Email:** liuyangxiu@alu.cau.edu.cn

## Overview

HAGD is a queryable human gene–disease knowledge base that integrates:

- gene function annotations from the Functionome resource (PANTHER v19.0),
- chromosomal localization from mygene.info / UniProt / Ensembl,
- experimentally validated gene–disease associations from ClinVar.

The final resource contains 17,206 human genes, 66,884 GO annotations, and 8,963 gene–disease association records covering 7,104 diseases and 4,913 genes.

## Local Viewer

The HTML viewer (`gene_disease_database.html`) is a large self-contained file (~5.8 MB). To use it:

1. Download `gene_disease_database.html` from this repository to your computer.
2. Open the downloaded file locally in Chrome, Safari, Firefox, or Edge.
3. No internet connection or server is required.

It supports:

- global search,
- per-column exact filtering with confirmed apply,
- sorting, pagination, and row selection,
- CSV/Excel export of selected rows,
- charting of selected rows (bar chart and pie chart),
- Chinese–English interface switching.

## Repository Contents

```text
hagd.pdf                          Final paper (PDF)
gene_disease_final_table.csv      Final Chinese–English gene–disease table
gene_disease_database.html        Interactive offline HTML viewer (HAGD)
figures/
  fig1_go_aspect_distribution.png   GO annotation category distribution
  fig2_annotation_distribution.png  GO annotation count per gene
  fig3_chromosome_distribution.png  Gene distribution across chromosomes
  fig4_top_diseases.png             Top 20 diseases by associated gene count
  fig5_disease_category_pie.png     Disease category composition
  fig6_disease_chromosome_heatmap.png  Disease category × chromosome heatmap
  fig7_enrichment_top_terms.png     Top enriched GO terms
scripts/
  01_parse_gaf.py                   Parse Functionome GO annotations
  02_fetch_gene_locations.py        Fetch chromosomal locations
  03_fetch_disease_associations.py  Extract ClinVar gene-disease associations
  04_go_enrichment.py               GO enrichment analysis
  05_fill_missing_data.py           Fill missing gene annotation fields
  06_add_disease_links.py           Add disease links and ClinVar IDs
  07_integrate_database.py          Integrate all intermediate results
  08_translate_diseases.py          Translate disease names
  09_build_bilingual_table.py       Build final bilingual table
  10_build_html_viewer.py           Build standalone HAGD HTML viewer
  11_generate_figures.py            Generate paper figures
  12_generate_paper.py              Generate the Markdown manuscript
  vendor/                           Offline jQuery/DataTables assets
```

## Scripts

The scripts use paths relative to the repository root (the parent of `scripts/`), or the environment variable `GENE_DISEASE_HOME` if explicitly set. They contain no machine-specific absolute paths or personal credentials.

Run order: `01` → `02` → `03` → `04` → `05` → `06` → `07` → `08` → `09` → `10` → `11` → `12`, creating intermediate outputs under `results/`.

## Input Data

The large raw input datasets are not stored in this repository. To reproduce the pipeline, download the following files and place them in a local `data/` directory next to `scripts/`:

- `functionome_release.gaf` from https://functionome.geneontology.org/
- `clinvar_gene_condition_source_id_YYYYMMDD.tsv` from https://ftp.ncbi.nlm.nih.gov/pub/clinvar/gene_condition_source_id
- `clinvar_variant_summary.txt.gz` from https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz

## Final Data Table

`gene_disease_final_table.csv` contains 17,206 gene entries and 23 columns (same column order and English headers as the HTML viewer), including gene symbol, chromosome, disease status (`Has_Disease`), disease count, English and Chinese disease names (`Diseases_List_EN` / `Diseases_List_CN`), gene name, UniProt/Ensembl IDs, coordinates, strand, gene type, GO annotation counts and terms, transcript, assembly, resolved symbol, source, and confidence.

## Paper

`hagd.pdf` presents the methods, results, figures, tables, and references for the HAGD study.
