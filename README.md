# HAGD: Human Gene–Disease Knowledge Base

**Paper:** HAGD: A Genome-Wide Human Gene–Disease Association Study Based on Functionome  
**Author:** Yangxiu Liu  
**Affiliation:** Beijing Zfayvivy Information Technology Company Limited  
**Email:** liuyangxiu@alu.cau.edu.cn

## Overview

HAGD is a queryable human gene–disease knowledge base that integrates:

- gene function annotations from the Functionome resource (PANTHER v19.0),
- chromosomal localization from mygene.info / UniProt / Ensembl,
- experimentally validated gene–disease associations from ClinVar.

The final resource contains 17,206 human genes, 66,884 GO annotations, and 7,937 gene–disease association records covering 6,855 diseases and 4,872 genes.

## Repository Contents

```text
paper/
  gene_disease_paper.pdf            Final paper (PDF)
figures/
  fig1_go_aspect_distribution.png   GO annotation category distribution
  fig2_annotation_distribution.png  GO annotation count per gene
  fig3_chromosome_distribution.png  Gene distribution across chromosomes
  fig4_top_diseases.png             Top 20 diseases by associated gene count
  fig5_disease_category_pie.png     Disease category composition
  fig6_disease_chromosome_heatmap.png  Disease category × chromosome heatmap
  fig7_enrichment_top_terms.png     Top enriched GO terms
data/
  gene_disease_final_table.csv      Final Chinese–English gene–disease table
  disease_name_translations.csv     Disease name English–Chinese mapping
  disease_names_en.csv              Unique English disease name list
web/
  gene_disease_database.html        Interactive offline HTML viewer (HAGD)
```

## Interactive Viewer

Open `web/gene_disease_database.html` directly in a browser (Chrome, Safari, Firefox, or Edge). The HTML file is fully self-contained and works offline.

It supports:

- global search,
- per-column exact filtering with confirmed apply,
- sorting, pagination, and row selection,
- CSV/Excel export of selected rows,
- charting of selected rows (bar chart and pie chart),
- Chinese–English interface switching.

## Final Data Table

`data/gene_disease_final_table.csv` contains 17,206 gene entries, including gene symbol, gene name, UniProt/Ensembl IDs, chromosome, coordinates, strand, gene type, GO annotation counts and terms, disease count, English and Chinese disease names, transcript, assembly, source, and confidence.

## Paper

`paper/gene_disease_paper.pdf` presents the methods, results, figures, tables, and references for the HAGD study.
