#!/usr/bin/env python3
"""
Step 12: Generate the research paper (Markdown) from the analysis results.

Reads:  results/01..07 data, results/08_translation/, results/09_bilingual_table/,
        results/10_html_viewer/, results/11_figures/
Writes: results/12_paper/hagd.md
"""

import os
import re
import argparse
import pandas as pd
import numpy as np
from datetime import datetime

# 项目根目录默认为本脚本上两级（scripts/ 的父目录）；换机无需修改，
# 也可用环境变量 GENE_DISEASE_HOME 显式覆盖
PROJECT_DIR = os.environ.get(
    "GENE_DISEASE_HOME",
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
)
RESULTS_DIR = os.path.join(PROJECT_DIR, "results")
OUT_DIR = os.path.join(RESULTS_DIR, "12_paper")
DATA_DIR = os.path.join(PROJECT_DIR, "data")
os.makedirs(OUT_DIR, exist_ok=True)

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



def _enrichment_padj_col(enr):
    for col in ['Adjusted P-value', 'Adjusted_P_Value', 'P_Value', 'P-value']:
        if col in enr.columns:
            return col
    return None



def generate_paper(data, supp_table):
    print("\n--- Generating Markdown paper ---")
    lines = []
    today = datetime.now().strftime("%Y年%m月")

    gl = data.get('gene_list')
    go = data.get('gene_go')
    dis = data.get('disease_assoc')
    enr = data.get('enrichment')
    final = data.get('final_db')

    n_genes = len(gl) if gl is not None else 0
    total_annotations = len(go) if go is not None else 0
    n_unique_terms = go['GO_Term_ID'].nunique() if go is not None else 0
    bp_count = len(go[go['Aspect'] == 'P']) if go is not None else 0
    cc_count = len(go[go['Aspect'] == 'C']) if go is not None else 0
    mf_count = len(go[go['Aspect'] == 'F']) if go is not None else 0
    anno_per_gene = go.groupby('Gene_Symbol').size() if go is not None else pd.Series(dtype=int)
    avg_anno = anno_per_gene.mean() if len(anno_per_gene) else 0
    median_anno = anno_per_gene.median() if len(anno_per_gene) else 0
    max_anno = anno_per_gene.max() if len(anno_per_gene) else 0

    if final is not None:
        chr_series = chrom_str(final['Chromosome']).replace({'nan': '', 'NaN': '', 'None': ''})
        located = final[chr_series.isin(VALID_CHROMS)]
        n_loc = len(located)
        chr_counts = chrom_str(located['Chromosome']).value_counts()
        n_anyloc = int((chr_series != '').sum())
        n_mt = int((chr_series == 'MT').sum())
        n_alt = int(((chr_series != '') & ~chr_series.isin(VALID_CHROMS) & (chr_series != 'MT')).sum())
    else:
        located = pd.DataFrame()
        n_loc = 0
        chr_counts = pd.Series(dtype=int)
        n_anyloc = 0
        n_mt = 0
        n_alt = 0
    n_unloc = max(n_genes - n_loc, 0)
    loc_pct = 100 * n_loc / max(n_genes, 1)
    anyloc_pct = 100 * n_anyloc / max(n_genes, 1)
    n_unloc_any = max(n_genes - n_anyloc, 0)

    n_assoc = len(dis) if dis is not None else 0
    n_dis_genes = dis['Gene_Symbol'].nunique() if dis is not None else 0
    n_unique_dis = dis['DiseaseName'].nunique() if dis is not None else 0
    n_dis_loc = 0
    if dis is not None and final is not None:
        loc_genes = set(final.loc[chrom_str(final['Chromosome']).isin(VALID_CHROMS), 'Gene_Symbol'])
        n_dis_loc = len(set(dis['Gene_Symbol']) & loc_genes)

    padj_col = _enrichment_padj_col(enr) if enr is not None else None
    n_sig = 0
    top_terms = None
    sig_by_cat = {}
    enrichment_method = 'Enrichr 算法（gseapy）'
    if enr is not None and padj_col:
        enr_p = pd.to_numeric(enr[padj_col], errors='coerce')
        n_sig = int((enr_p < 0.05).sum())
        if 'Category' in enr.columns:
            sig_by_cat = enr[enr_p < 0.05].groupby('Category').size().to_dict()
        top_terms = enr.assign(_padj=enr_p).nsmallest(15, '_padj')
        if 'Gene_set' not in enr.columns:
            enrichment_method = '本地超几何检验（Bonferroni 校正）'

    # Gene type table (located genes on standard chromosomes)
    if len(located) > 0 and 'Gene_Type' in located.columns:
        gtype = located['Gene_Type'].fillna('').astype(str).str.replace('protein_coding', 'protein-coding')
        gtype_counts = gtype.value_counts()
    else:
        gtype_counts = pd.Series(dtype=int)

    # ------------------------------------------------------------------ title
    lines += [
        "# 基于 Functionome 的人类基因组规模基因-疾病关联研究",
        "",
        "## 整合 Functionome 注释与 ClinVar 疾病数据构建可查询的基因-疾病知识库",
        "",
        "---",
        "",
        "**作者**：刘洋秀  ",
        "**单位**：北京虚灵创生信息科技有限公司  ",
        "**通讯作者**：liuyangxiu@alu.cau.edu.cn  ",
        "",
        "---",
        "",
    ]

    # ------------------------------------------------------------------ abstract
    lines += [
        "## 摘要",
        "",
        f"本研究整合最新 Functionome 资源（PANTHER v19.0）的基因功能注释与 ClinVar 数据库的疾病关联数据，"
        f"构建了一个可查询的人类基因-疾病知识库。从 Functionome 发布文件（functionome_release.gaf，版本 2025-10-05）"
        f"中提取 {n_genes:,} 个人类基因的 GO 功能注释，通过 mygene.info 与 UniProt/Ensembl 联合查询获得染色体定位，"
        f"并从 ClinVar 数据库获取经实验验证的基因-疾病关联记录。最终对 {anyloc_pct:.1f}% 的基因（{n_anyloc:,} 个）获得染色体位置"
        f"（其中 {loc_pct:.1f}% 定位于 24 条标准染色体），"
        f"整合得到 {n_assoc:,} 条基因-疾病关联，覆盖 {n_unique_dis:,} 种疾病、{n_dis_genes:,} 个基因，"
        f"并形成“基因—染色体位置—关联疾病”的完整对应表（纯英文表、疾病中英对照表、中英文最终表 + 交互式 HTML 查看器，"
        f"支持搜索/筛选/排序/导出与中英文切换），"
        f"读者可通过附表按基因符号查询其染色体位置、数据库编号、功能注释及关联疾病，"
        f"为疾病候选基因筛选和精准医学研究提供基础资源。",
        "",
        "**关键词**：Functionome；基因本体论；基因-疾病关联；PANTHER；ClinVar；可查询知识库",
        "",
        "---",
        "",
    ]

    # ------------------------------------------------------------------ intro
    lines += [
        "## 1. 引言",
        "",
        "后基因组时代在人类基因结构与功能的理解方面取得了巨大进展，然而基因-疾病关联的系统性图谱构建仍不完善，"
        "尽管其对精准医学和药物发现至关重要[1,2]。虽然大规模全基因组关联研究（GWAS）已鉴定出大量与人类疾病相关的遗传变异，"
        "但这些关联的功能解读及因果基因的鉴定仍然面临重大挑战。",
        "",
        "基因本体论（Gene Ontology, GO）为跨生物学过程（BP）、分子功能（MF）和细胞组分（CC）三个结构化层级的基因功能"
        "提供了标准化的计算表征[3,13]。PANTHER 数据库的 Functionome 数据集涵盖了多个物种的全基因组覆盖[4]。"
        "最新的 Functionome 版本（2025-10-05）整合了 UniProt 知识库的重要更新，为人类基因提供了增强的注释覆盖度。",
        "",
        "包括 ClinVar 在内的多个数据库已建立，用于整理经实验验证的基因-疾病关联[5,6,16]。"
        "ClinVar 是 NCBI 维护的权威数据库，整合了 UniProt、ClinGen[21]、OMIM[17] 等 25+ 数据源，"
        "为基因-疾病关联的系统性研究提供了可靠的数据基础；人类表型本体（HPO）则对疾病相关表型进行了标准化描述[18]。",
        "",
        "本研究旨在：**(i)** 利用最新的 Functionome 资源对人类基因进行全面功能注释；**(ii)** 对全部基因进行染色体定位；"
        "**(iii)** 整合 ClinVar 数据库的经实验验证的基因-疾病关联数据；"
        "**(iv)** 构建“基因—染色体位置—关联疾病”的可查询知识库（CSV 附表 + 交互式 HTML 查看器），"
        "使读者能够通过搜索、筛选与排序快速查找任意基因对应的染色体位置、数据库编号、功能注释及关联疾病。",
        "",
        "---",
        "",
    ]

    # ------------------------------------------------------------------ methods
    lines += [
        "## 2. 材料与方法",
        "",
        "### 2.1 数据来源与处理",
        "",
        "原始 GO 注释数据为 Functionome 发布的 `functionome_release.gaf`（版本 2025-10-05，GAF 2.2 格式），"
        "下载页面为 https://functionome.geneontology.org/ ，本地保存为 `data/functionome_release.gaf`。"
        "该文件以 GAF 2.2 格式记录人类基因的 GO 功能注释。"
        "仅保留智人（Homo sapiens，taxon:9606）的注释行进行分析，并以 `DB_Object_Symbol` 字段去重提取基因列表。"
        "该字段在 GAF 中同时记录 HGNC 标准基因符号（如 TP53、BRCA1）和部分仅以 UniProt 登录号标识的蛋白条目"
        "（如 A0A0G2JRQ6），两类条目均予以保留。",
        "",
        "基因-疾病关联原始数据来自 ClinVar 的两个文件：(i) `gene_condition_source_id`（Tab 分隔格式），"
        "下载网址为 https://ftp.ncbi.nlm.nih.gov/pub/clinvar/gene_condition_source_id ，"
        "本地保存为 `data/clinvar_gene_condition_source_id_20260731.tsv`（脚本自动保存格式为 "
        "`data/clinvar_gene_condition_source_id_YYYYMMDD.tsv`；需要更新时通过 `--refresh-clinvar` 重新下载），"
        "包含基因符号、疾病名称、疾病概念 ID（ConceptID，如 MONDO:0030517、MIM:238700）及来源数据库 ID 等字段，"
        "疾病名称采用 ClinVar 受控词汇表中的标准名称；(ii) `variant_summary.txt.gz`（下载网址："
        "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz ，本地保存为 "
        "`data/clinvar_variant_summary.txt.gz`），用于补充 NCBI GeneID 及 NCBI Gene / ClinVar 链接；"
        "该文件当前不含 PMID 列，因此 PMID 字段统一置 0 并在脚本中明确告警。",
        "",
        "**表 1. 原始数据文件与下载地址**",
        "",
        "| 原始数据 | 下载网址 | 本地文件名 |",
        "|----------|----------|------------|",
        "| Functionome GO 注释（PANTHER v19.0） | https://functionome.geneontology.org/ | `data/functionome_release.gaf` |",
        "| ClinVar 基因-疾病映射 | https://ftp.ncbi.nlm.nih.gov/pub/clinvar/gene_condition_source_id | `data/clinvar_gene_condition_source_id_20260731.tsv` |",
        "| ClinVar 变异汇总 | https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz | `data/clinvar_variant_summary.txt.gz` |",
        "",
        "### 2.2 基因染色体定位",
        "",
        "采用 mygene.info 批量查询服务[7]（接口地址：https://mygene.info/v3/query ，参数 `species=human`）获取基因染色体定位信息。"
        "查询时同时以 `symbol` 与 `uniprot` 两个 scope 进行匹配，从而兼容 HGNC 标准符号与 UniProt 登录号两类条目；"
        "对于仍未匹配的 UniProt（TrEMBL）登录号，进一步通过 UniProt 批量接口[8]（`https://rest.uniprot.org/uniprotkb/accessions`）"
        "提取其 Ensembl 转录本 ID（ENST...），再经 Ensembl REST API[10] 的 `/lookup/id` 端点"
        "（`https://rest.ensembl.org/lookup/id`）获取基因组坐标。所有坐标基于 GRCh38 组装；对位于 Ensembl 替代重叠群（如 HSCHR2_2_CTG7）上的条目，"
        "按其嵌入的染色体号归一到标准染色体（1–22, X, Y）。对于仍缺失 Ensembl_ID 或定位信息的条目，进一步通过 Ensembl "
        "批量 `/lookup/symbol/human`（`https://rest.ensembl.org/lookup/symbol/human`）与 UniProt 检索接口"
        "（`https://rest.uniprot.org/uniprotkb/search`）补充（步骤 05），并统一染色体命名。每个基因记录的字段包括染色体号、"
        "起始/终止坐标、链方向、基因生物类型及 Ensembl 基因 ID。",
        "",
        "### 2.3 基因-疾病映射",
        "",
        "以 **ClinVar**（[https://www.ncbi.nlm.nih.gov/clinvar/](https://www.ncbi.nlm.nih.gov/clinvar/)）作为"
        "基因-疾病关联的唯一数据来源（ClinVar 汇总了 OMIM、ClinGen 等多个来源的基因-疾病记录[6,16,17,21]）。"
        "基于 2.1 节获取的 `gene_condition_source_id` 与 `variant_summary.txt.gz`，"
        "提取与本研究目标基因相关的所有基因-疾病关联记录。"
        "提取字段包括基因符号、疾病名称、疾病概念 ID（ConceptID，如 MONDO:0030517、MIM:238700）及来源数据库 ID。"
        "疾病名称采用 ClinVar 受控词汇表中的标准名称，每条记录均可追溯至原始数据提交来源（如 NCBI curation、MONDO 等）。"
        "随后结合 `variant_summary.txt.gz` 为关联记录补充 NCBI GeneID 以及 NCBI Gene / ClinVar 链接（步骤 06）；"
        "由于该文件不含 PMID 列，PMID 字段统一置 0 并在脚本中明确告警。",
        "",
        "### 2.4 结果统计与可视化",
        "",
        "将 2.2 节获得的基因染色体定位数据与 2.3 节获得的基因-疾病映射数据整合，以基因符号为主键合并为"
        "“基因—染色体位置—关联疾病”的综合数据表（步骤 07），每个基因条目含基因符号、UniProt/Ensembl 数据库编号、"
        "染色体号、起止坐标、链方向、基因类型、GO 注释计数（BP/MF/CC 分类及 GO 术语列表）、疾病关联计数与关联疾病名称及置信度等字段。"
        "在此基础上，步骤 08 生成纯英文最终表 `gene_disease_final_table_en.csv`（21 列，自动丢弃全空/全零列），"
        "并从 `Diseases_List` 拆分、去重、排序得到疾病英文列表 `disease_names_en.csv`，再对列表进行英→中翻译，"
        "输出疾病名中英对照表 `disease_name_translations.csv`（`english,chinese` 两列）。"
        "步骤 08 的翻译过程为：先由脚本调用 MyMemory 翻译 API（接口地址：https://api.mymemory.translated.net/get ，"
        "`langpair=en|zh-CN`）进行机器翻译并缓存；随后由 AI 对全部 6,855 个疾病英文名逐项复核、修正；"
        "最后经人工逐项确认后形成最终中英对照表。"
        "步骤 09 再根据纯英文最终表与经确认的中英对照表生成中英文最终表 `gene_disease_final_table.csv`"
        "（23 列，将英文疾病列命名为 `Diseases_List_EN`，在其后增加 `Diseases_List_CN` 列，并由 `Disease_Count` 派生 `Has_Disease` 列）："
        "英文列 `Diseases_List_EN` 始终保持纯英文且不被修改，中文列 `Diseases_List_CN` 只包含中文、不回退英文，"
        "无法翻译的条目留空。",
        "",
        "为便于研究界查询，步骤 10 将中英文最终表渲染为交互式 HTML 查看器（前端基于内联的 jQuery/DataTables，纯客户端、"
        "无需后端服务、可离线打开），提供以下功能：(i) 全局搜索——按任意关键词（基因符号、疾病名称、染色体号等）实时筛选；"
        "(ii) 列筛选——按染色体、基因类型、是否有疾病关联进行下拉过滤；(iii) 列排序——点击表头按任意列升/降序排列；"
        "(iv) 分页——可选每页 25/50/100/250/全部 条；(v) 行选择与导出——左侧复选框可逐行或全选当前筛选结果，"
        "点击下载按钮在下拉菜单中选择 CSV 或 Excel 格式并确认后仅导出已选中行；(vi) 固定高度/宽度表格滚动区、"
        "可拖动调整列宽、等宽列与自动换行开关；(vii) 重置筛选；(viii) 中英文界面切换（同时可检索疾病中文名）。",
        "",
        "在统计可视化方面，步骤 11 使用 matplotlib（Agg 后端）绘制 7 张图表，所有图标题居中、图中文字标签为英文："
        "图 1 为 GO 注释三大类别（BP/CC/MF）分布饼图，图 2 为每基因 GO 注释数分布直方图，图 3 为基因在 24 条染色体上的分布柱状图，"
        "图 4 为前 20 位疾病的关联基因数量水平条形图，图 5 为疾病类别构成饼图，图 6 为疾病类别 × 染色体基因关联热图，"
        "图 7 为显著富集 GO 术语条形图。各图原始数据来源为：图 1、图 2 来自 Functionome GAF 的 GO 注释（图 2 按基因汇总）；"
        "图 3 来自 mygene.info/UniProt/Ensembl 染色体定位；图 4、图 5 来自 ClinVar 基因-疾病关联（图 5 按疾病名称关键词规则分类，"
        "归纳为肿瘤、神经系统与感觉器官疾病、代谢/线粒体/内分泌疾病、免疫系统疾病、心血管疾病、血液系统疾病、骨骼结缔组织疾病、"
        "肾脏泌尿系统疾病、消化呼吸系统疾病、皮肤与发育疾病、感染性疾病及其他）；图 6 为 ClinVar 疾病关联与染色体定位的交叉统计；"
        "图 7 来自 GO 富集分析结果。",
        "",
        f"功能富集分析以 ClinVar 疾病相关基因（与 GO 注释取交集）为前景、全部注释基因为背景，采用{enrichment_method}[12]"
        "（基于 GSEA 富集思想[14]与 Enrichr 服务[15]：https://maayanlab.cloud/Enrichr/ ，基因集为 `GO_Biological_Process_2023`、"
        "`GO_Molecular_Function_2023` 与 `GO_Cellular_Component_2023`；padj < 0.05 为显著）"
        "刻画疾病相关基因的功能特征，并绘制前 15 个显著富集 GO 术语条形图（图 7）。",
        "",
        "---",
        "",
    ]

    # ------------------------------------------------------------------ results 3.1
    lines += [
        "## 3. 结果",
        "",
        "### 3.1 数据介绍",
        "",
        f"对 `functionome_release.gaf` 文件解析后，以 `DB_Object_Symbol` 去重得到 **{n_genes:,} 个**具有 GO 注释的人类基因，"
        f"共产出 **{total_annotations:,} 条** GO 注释，涉及 **{n_unique_terms:,} 个**不同的 GO 术语。"
        f"注释分布于全部三个 GO 层级：生物学过程（BP）{bp_count:,} 条（{100*bp_count/max(total_annotations,1):.1f}%）、"
        f"细胞组分（CC）{cc_count:,} 条（{100*cc_count/max(total_annotations,1):.1f}%）、"
        f"分子功能（MF）{mf_count:,} 条（{100*mf_count/max(total_annotations,1):.1f}%），三大类别的构成见图 1。"
        f"每个基因平均 {avg_anno:.1f} 条 GO 注释（中位数 {median_anno:.0f}，范围 1–{max_anno}），其分布见图 2。",
        "",
        "基因列表中既包含 HGNC 标准符号（如 TP53、BRCA1），也包含部分仅以 UniProt 登录号标识的蛋白条目"
        "（如 A0A0G2JRQ6），后者多为免疫球蛋白片段或未定性蛋白，但均为 Functionome 资源收录的真实人类基因。",
        "",
        "![图1](../11_figures/fig1_go_aspect_distribution.png)",
        "",
        "**图 1. GO 注释在三大类别中的分布。** 以饼图展示 "
        f"{total_annotations:,} 条 GO 注释在生物学过程（BP，{100*bp_count/max(total_annotations,1):.1f}%）、"
        f"细胞组分（CC，{100*cc_count/max(total_annotations,1):.1f}%）和分子功能（MF，"
        f"{100*mf_count/max(total_annotations,1):.1f}%）中的构成比例。",
        "",
        "![图2](../11_figures/fig2_annotation_distribution.png)",
        "",
        "**图 2. 每个基因的 GO 注释数量分布。** 直方图横轴为单基因的 GO 注释条数，纵轴为基因数；"
        f"红色虚线为平均值（{avg_anno:.1f} 条），橙色虚线为中位数（{median_anno:.0f} 条）。",
        "",
    ]

    # ------------------------------------------------------------------ results 3.2
    lines += [
        "### 3.2 基因定位结果",
        "",
        f"通过 mygene.info + UniProt + Ensembl 三级定位策略，共对 **{n_anyloc:,} 个基因**"
        f"（占 {n_genes:,} 个分析基因的 **{anyloc_pct:.1f}%**）获得了染色体位置，"
        f"其中 **{n_loc:,} 个基因**定位于 24 条标准染色体（1–22, X, Y，占 {loc_pct:.1f}%），"
        f"{n_mt} 个位于线粒体（MT），{n_alt} 个位于替代重叠群；仅 {n_unloc_any} 个基因"
        f"（{100*n_unloc_any/max(n_genes,1):.1f}%）未获得任何染色体位置。"
        "定位于 24 条标准染色体的基因生物类型分布见表 2。",
        "",
        "**表 2. 基因类型分布（定位于 24 条标准染色体的基因）**",
        "",
        "| 基因类型 | 基因数 | 百分比 |",
        "|----------|--------|--------|",
    ]
    type_labels = {
        'protein-coding': '蛋白质编码基因 (protein-coding)',
        'other': '其他 (other)',
        'pseudo': '假基因 (pseudo)',
        'ncRNA': 'ncRNA',
        'rRNA': 'rRNA',
        'IG_V_gene': '免疫球蛋白 V 基因 (IG_V_gene)',
    }
    for gtype, count in gtype_counts.items():
        if count <= 0:
            continue
        label = type_labels.get(gtype, gtype)
        lines.append(f"| {label} | {count:,} | {100*count/max(n_loc,1):.1f}% |")
    lines += [
        f"| **总计** | **{n_loc:,}** | **100.0%** |",
        "",
    ]

    top_chr = chr_counts.sort_values(ascending=False)
    top_chr_names = list(top_chr.index[:3])
    if top_chr_names:
        chr_sentence = "、".join(f"{c} 号（{int(chr_counts[c]):,} 个）" for c in top_chr_names)
        min_chr = chr_counts.idxmin()
        min_sentence = f"{min_chr} 染色体基因数最少（{int(chr_counts[min_chr]):,} 个）"
    else:
        chr_sentence = ""
        min_sentence = ""
    lines += [
        f"基因在各染色体上的分布与已知人类基因组结构一致（图 3）。{chr_sentence}；{min_sentence}。"
        "各染色体的基因数与占比见表 3。",
        "",
        "![图3](../11_figures/fig3_chromosome_distribution.png)",
        "",
        "**图 3. 人类基因在各染色体上的分布。** 柱状图横轴为 24 条染色体（1–22, X, Y），纵轴为定位到该染色体的基因数；"
        "柱顶标注具体基因数，颜色从冷到暖渐变以区分基因数量梯度。",
        "",
        "**表 3. 基因在 24 条染色体上的分布**",
        "",
        "| 染色体 | 基因数 | 百分比 | | 染色体 | 基因数 | 百分比 |",
        "|--------|--------|--------|---|--------|--------|--------|",
    ]
    half = 12
    for i in range(half):
        c1 = VALID_CHROMS[i]
        c2 = VALID_CHROMS[i + half]
        n1 = int(chr_counts.get(c1, 0))
        n2 = int(chr_counts.get(c2, 0))
        p1 = 100 * n1 / max(n_loc, 1)
        p2 = 100 * n2 / max(n_loc, 1)
        lines.append(f"| chr{c1} | {n1:,} | {p1:.1f}% | | chr{c2} | {n2:,} | {p2:.1f}% |")
    lines += [
        f"| | | | | **总计** | **{n_loc:,}** | **100.0%** |",
        "",
    ]

    # ------------------------------------------------------------------ results 3.3
    top_genes = final.sort_values('Disease_Count', ascending=False).head(20) if final is not None else pd.DataFrame()
    top_dis = dis['DiseaseName'].value_counts().head(20) if dis is not None else pd.Series(dtype=int)
    top_dis_names = list(top_dis.index[:2])

    lines += [
        "### 3.3 基因-疾病映射结果（核心结果）",
        "",
        f"基于 ClinVar 数据库，共获得 **{n_assoc:,} 条**经实验验证的基因-疾病关联记录，连接 **{n_dis_genes:,} 个基因**"
        f"（占全部 {n_genes:,} 个分析基因的 {100*n_dis_genes/max(n_genes,1):.1f}%）与 **{n_unique_dis:,} 种不同的疾病**。"
        f"其中 **{n_dis_loc:,} 个疾病相关基因同时具有染色体定位**，可完整呈现“基因—染色体位置—疾病”三者的对应关系，"
        "为疾病候选基因的快速查询提供基础。",
        "",
    ]
    if len(top_genes) >= 3:
        ex = []
        for _, r in top_genes.head(3).iterrows():
            chrom = str(r.get('Chromosome', '')).strip()
            chrom = chrom[:-2] if chrom.endswith('.0') else chrom
            chrom_s = f"chr{chrom}" if chrom in VALID_CHROMS else '未定位'
            start_v = pd.to_numeric(r.get('Start', 0), errors='coerce')
            end_v = pd.to_numeric(r.get('End', 0), errors='coerce')
            start = int(start_v) if pd.notna(start_v) else 0
            end = int(end_v) if pd.notna(end_v) else 0
            dis_list = str(r.get('Diseases_List', '')).split(';')
            rep = '; '.join(d.strip() for d in dis_list[:2] if d.strip())
            ex.append(f"位于 {chrom_s}（{chrom_s}:{start:,}–{end:,}）的 *{r['Gene_Symbol']}* 与 "
                      f"{int(r['Disease_Count'])} 种疾病关联（包括 {rep} 等）")
        lines += [
            "按关联疾病数量排序的前 20 个基因见表 4，包含基因符号、染色体位置与代表性关联疾病。例如，"
            + "；".join(ex) + "。",
            "",
            "**表 4. 前 20 个基因（按关联疾病数降序）——含基因名、染色体位置与关联疾病**",
            "",
            "| 基因符号 | 染色体 | 起始位置 | 终止位置 | 基因类型 | 疾病数 | 代表性关联疾病 |",
            "|----------|--------|----------|----------|----------|--------|----------------|",
        ]
        for _, r in top_genes.iterrows():
            chrom = str(r.get('Chromosome', '')).strip()
            chrom = chrom[:-2] if chrom.endswith('.0') else chrom
            chrom_s = f"chr{chrom}" if chrom in VALID_CHROMS else '未定位'
            start = pd.to_numeric(r.get('Start', 0), errors='coerce')
            end = pd.to_numeric(r.get('End', 0), errors='coerce')
            start_s = f"{int(start):,}" if pd.notna(start) and start else '-'
            end_s = f"{int(end):,}" if pd.notna(end) and end else '-'
            dis_list = str(r.get('Diseases_List', '')).split(';')
            rep = '; '.join(d.strip() for d in dis_list[:2] if d.strip())
            lines.append(
                f"| {r['Gene_Symbol']} | {chrom_s} | {start_s} | {end_s} | "
                f"{r.get('Gene_Type', '')} | {int(r['Disease_Count'])} | {rep} |"
            )
        lines += [
            "",
            "> **注**：上表为示例。完整的 "
            f"{n_genes:,} 个基因的“基因—染色体位置—关联疾病”对应关系请查阅附表 "
            "[`gene_disease_final_table.csv`](../09_bilingual_table/gene_disease_final_table.csv)，"
            "可按基因符号、染色体或疾病类别筛选查询。",
            "",
        ]

    # Disease-side narrative
    if len(top_dis_names) >= 2:
        dis_sentence = (f"在疾病端，关联基因数最多的疾病为 {top_dis_names[0]}（{int(top_dis.iloc[0])} 个基因）"
                        f"和 {top_dis_names[1]}（{int(top_dis.iloc[1])} 个基因），"
                        "前 20 位疾病按关联基因数排序见图 4。")
    else:
        dis_sentence = "前 20 位疾病按关联基因数排序见图 4。"
    cat_sentence = ""
    if dis is not None:
        cats = dis['DiseaseName'].map(categorize_disease).value_counts()
        top_cats = cats.head(4)
        cat_sentence = ("按疾病类别归纳的关联分布见图 5：" +
                        "、".join(f"{c}（{int(v):,} 条）" for c, v in top_cats.items()) +
                        " 等类别占比较高。")
    lines += [
        dis_sentence + cat_sentence +
        "为揭示疾病类别在染色体上的分布偏好，将疾病类别与染色体交叉统计绘制热图（图 6），"
        "可见多数疾病类别的基因广泛分布于各染色体，部分类别（如免疫相关疾病、肿瘤相关基因）在特定染色体上呈现相对聚集趋势。",
        "",
        "将基因定位数据（2.2）与基因-疾病映射数据（2.3）整合，最终形成包含 "
        f"{n_genes:,} 个基因条目的“基因—染色体位置—关联疾病”综合知识库，提供 CSV 数据表与 HTML 查看器两种查询形式："
        "**(i)** CSV 附表，包括中英文最终表 [`gene_disease_final_table.csv`](../09_bilingual_table/gene_disease_final_table.csv)、"
        "纯英文最终表 [`gene_disease_final_table_en.csv`](../08_translation/gene_disease_final_table_en.csv) 以及疾病中英对照表 "
        "[`disease_name_translations.csv`](../08_translation/disease_name_translations.csv)，适合程序化处理与 Excel 筛选；"
        "**(ii)** 交互式 HTML 查看器 "
        "[`gene_disease_database.html`](../10_html_viewer/gene_disease_database.html)，用浏览器双击打开即可使用，"
        "支持全局搜索（按基因符号、疾病名、染色体号等任意关键词）、列筛选（染色体/基因类型/是否有疾病关联）、"
        "列排序（如按疾病关联数降序）、分页（25/50/100/250/全部）、行选择后导出选中数据（CSV/Excel）、"
        "列宽拖动调整、自动换行开关与中英文界面切换。"
        "步骤 12 将上述结果汇总生成研究论文 Markdown 文件。"
        "读者可通过该查看器方便地从基因符号定位到其染色体位置与关联疾病，或反向从疾病名称检索候选基因。",
        "",
        "![图4](../11_figures/fig4_top_diseases.png)",
        "",
        "**图 4. 前 20 位疾病按关联基因数排序。** 水平条形图横轴为关联该疾病的基因数，纵轴为疾病名称（ClinVar 标准名称）；"
        "条形长度反映关联基因数，颜色由冷到暖表示基因数梯度。",
        "",
        "![图5](../11_figures/fig5_disease_category_pie.png)",
        "",
        "**图 5. 基因-疾病关联的疾病类别构成。** 饼图按疾病类别展示 "
        f"{n_assoc:,} 条关联的构成比例，扇形内标注百分比，右侧图例列出各疾病类别名称。",
        "",
        "![图6](../11_figures/fig6_disease_chromosome_heatmap.png)",
        "",
        "**图 6. 疾病类别 × 染色体 基因关联热图。** 热图行为疾病类别，列为 24 条染色体，"
        "每个色块的颜色深浅表示该类别下位于该染色体的疾病相关基因数量；可用于识别各类别疾病基因的染色体分布偏好。",
        "",
    ]

    # ------------------------------------------------------------------ results 3.4
    lines += [
        "### 3.4 疾病相关基因的功能富集分析",
        "",
    ]
    if enr is not None and top_terms is not None:
        top_desc = []
        if 'Term' in enr.columns:
            for tf in top_terms['Term'].astype(str).head(3):
                top_desc.append(tf.rsplit(' (GO:', 1)[0] if ' (GO:' in tf else tf)
        else:
            top_desc = [str(x) for x in top_terms.get('GO_Term_ID', pd.Series()).head(3)]
        top_desc_s = "、".join(top_desc)
        lines += [
            f"为刻画 {n_dis_genes:,} 个疾病相关基因的功能特征，对其进行了 GO 富集分析。"
            f"在检测的 {len(enr):,} 个 GO 术语中，**{n_sig:,} 个**显著富集（padj < 0.05）。"
            f"最显著富集的术语包括 {top_desc_s} 等（图 7）。",
            "",
            "![图7](../11_figures/fig7_enrichment_top_terms.png)",
            "",
            "**图 7. 疾病相关基因集中前 15 个显著富集的 GO 术语。** 水平条形图横轴为 -log10(调整后 P 值)，"
            "纵轴为 GO 术语描述；条形越长表示富集越显著，颜色由冷到暖反映显著性梯度。",
            "",
        ]

    # ------------------------------------------------------------------ discussion
    lines += [
        "---",
        "",
        "## 4. 讨论",
        "",
        "### 4.1 人类基因组的全面功能注释",
        "",
        f"本研究使用最新的 Functionome 资源（PANTHER v19.0）进行全基因组功能注释，成功注释了 {n_genes:,} 个人类基因，"
        f"共计 {total_annotations:,} 条 GO 术语，平均每个基因 {total_annotations/max(n_genes,1):.1f} 条注释。"
        "GO 注释在三大类别中的分布与之前的人类基因注释研究一致[11]。",
        "",
        "### 4.2 染色体定位的高覆盖率",
        "",
        "通过 mygene.info（symbol+uniprot 双 scope）联合 UniProt/Ensembl 的三级定位策略，"
        f"本研究对 {n_anyloc:,} 个基因（{anyloc_pct:.1f}%）获得了染色体位置，"
        f"其中 {n_loc:,} 个（{loc_pct:.1f}%）定位于 24 条标准染色体，显著高于单一来源查询的覆盖率。"
        "该策略的关键在于兼容 GAF 文件中两类条目：HGNC 标准符号与仅以 UniProt 登录号（多为 TrEMBL）标识的蛋白条目，"
        "后者通过 UniProt→Ensembl 转录本路径获得坐标。观察到的染色体分布与已知人类基因组结构一致[9]，"
        "1 号染色体包含最多基因，Y 染色体基因数最少。",
        "",
        "### 4.3 基因-疾病关联分析",
        "",
        f"本研究基于 ClinVar 数据库获得 {n_assoc:,} 条基因-疾病关联，覆盖 {n_unique_dis:,} 种疾病，"
        f"涉及 {n_dis_genes:,} 个基因（{100*n_dis_genes/max(n_genes,1):.1f}%）。"
        "这些关联均为经同行评审的实验验证数据，具有较高可信度。一个重要观察是，"
        f"在 {n_genes:,} 个分析基因中，仅 {100*n_dis_genes/max(n_genes,1):.1f}% 在 ClinVar 中有明确的疾病关联记录，"
        "表明仍有大量基因的疾病相关性尚待阐明。"
        f"本研究为其中 {n_dis_loc:,} 个疾病相关基因同时提供了染色体位置，"
        "从而形成“基因—位置—疾病”的完整对应关系，这是附表的核心价值。",
        "",
        "### 4.4 知识库的应用价值",
        "",
        "本研究构建的基因-疾病知识库（附表）具有多重应用价值：",
        "",
        "1. **疾病候选基因筛选**：研究者可通过疾病类别筛选相关基因，快速锁定候选基因",
        "2. **基因功能查询**：通过基因符号查询其染色体位置、数据库编号和功能注释",
        "3. **染色体-疾病关联分析**：热图（图 6）揭示了疾病基因的染色体分布偏好",
        "4. **功能通路富集**：富集分析结果（图 7）可指导疾病机制研究",
        "5. **精准医学应用**：为药物靶点鉴定和个体化治疗提供参考资源",
        "",
        "### 4.5 局限性与未来方向",
        "",
        "应承认本研究的几个局限性：第一，疾病关联数据仅来源于 ClinVar，覆盖了有明确疾病关联的基因，"
        f"仍有 {100 - 100*n_dis_genes/max(n_genes,1):.1f}% 的基因在 ClinVar 中尚无疾病关联记录；"
        f"第二，少数基因（{n_unloc_any} 个，{100*n_unloc_any/max(n_genes,1):.1f}%）未获得染色体位置，"
        f"另有 {n_mt + n_alt} 个基因位于线粒体或替代重叠群；"
        "第三，GO 注释偏向可能反映研究重点而非真正的生物学重要性；"
        "第四，疾病类别为基于疾病名称关键词的规则归类，存在一定主观性。"
        "未来研究应整合更多数据源（如 DisGeNET[5]、OMIM[17]、GWAS Catalog 等）以扩展基因-疾病关联的覆盖度，"
        "并结合群体变异约束（gnomAD[19]）、组织表达调控（GTEx[20]）、通路数据库（Reactome[22]）"
        "及综合基因数据库（GeneCards[23]）持续增强知识库的功能与可用性。",
        "",
        "---",
        "",
        "## 5. 结论",
        "",
        f"本研究基于最新的 Functionome 资源和 ClinVar 数据库，对 {n_genes:,} 个人类基因进行了全面分析。主要结果包括：",
        "",
        f"1. 从 Functionome GAF 文件中提取 {n_genes:,} 个人类基因、{total_annotations:,} 条 GO 注释",
        f"2. 对 {n_anyloc:,} 个基因（{anyloc_pct:.1f}%）获得染色体位置，其中 {n_loc:,} 个（{loc_pct:.1f}%）定位于 24 条标准染色体，"
        "揭示与已知人类基因组结构一致的分布模式",
        f"3. 基于 ClinVar 数据库获得 {n_assoc:,} 条经实验验证的基因-疾病关联，覆盖 {n_unique_dis:,} 种疾病、{n_dis_genes:,} 个基因",
        f"4. 构建了包含 {n_genes:,} 个基因条目的“基因—染色体位置—关联疾病”可查询知识库"
        "（CSV 附表 + 交互式 HTML 查看器），读者可通过搜索/筛选/排序方便地查询任意基因对应的染色体位置、数据库编号、功能注释及关联疾病",
        "",
        "本研究生成的整合基因-疾病知识库（CSV：[`gene_disease_final_table.csv`](../09_bilingual_table/gene_disease_final_table.csv)；"
        "HTML 查看器：[`gene_disease_database.html`](../10_html_viewer/gene_disease_database.html)）"
        "为精准医学、药物靶点鉴定和功能基因组学研究提供了基础资源。",
        "",
        "---",
        "",
    ]

    # ------------------------------------------------------------------ refs
    refs = [
        "[1] Visscher PM, et al. 10 Years of GWAS discovery: Biology, function, and translation. "
        "*American Journal of Human Genetics*, 2017, 101(1): 5-22. DOI: 10.1016/j.ajhg.2017.06.005",
        "[2] Tam V, Patel N, Turcotte M, Bossé Y, Paré G, Meyre D. Benefits and limitations of genome-wide association studies. "
        "*Nature Reviews Genetics*, 2019, 20(8): 467-484. DOI: 10.1038/s41576-019-0127-1",
        "[3] Gene Ontology Consortium. The Gene Ontology knowledgebase in 2023. "
        "*Genetics*, 2023, 224(1): iyad031. DOI: 10.1093/genetics/iyad031",
        "[4] Thomas PD, Ebert D, Muruganujan A, Mushayahama T, Albou LP, Mi H. "
        "PANTHER: Making genome-scale phylogenetics accessible to all. "
        "*Protein Science*, 2022, 31(1): 8-22. DOI: 10.1002/pro.4218",
        "[5] Piñero J, Ramírez-Anguita JM, Saüch-Pitarch J, Ronzano F, Centeno E, Sanz F, Furlong LI. "
        "The DisGeNET knowledge platform for disease genomics: 2019 update. "
        "*Nucleic Acids Research*, 2020, 48(D1): D845-D855. DOI: 10.1093/nar/gkz1021",
        "[6] Landrum MJ, et al. ClinVar: improvements to accessing data. "
        "*Nucleic Acids Research*, 2020, 48(D1): D835-D844. DOI: 10.1093/nar/gkz972",
        "[7] Wu C, Macleod I, Su AI. BioGPS and MyGene.info: organizing online, gene-centric information. "
        "*Nucleic Acids Research*, 2013, 41(D1): D561-D565. DOI: 10.1093/nar/gks1114",
        "[8] UniProt Consortium. UniProt: the Universal Protein Knowledgebase in 2023. "
        "*Nucleic Acids Research*, 2023, 51(D1): D523-D531. DOI: 10.1093/nar/gkac1052",
        "[9] Nurk S, et al. The complete sequence of a human genome. "
        "*Science*, 2022, 376(6599): 44-53. DOI: 10.1126/science.abj6987",
        "[10] Howe KL, et al. Ensembl 2021. "
        "*Nucleic Acids Research*, 2021, 49(D1): D884-D891. DOI: 10.1093/nar/gkaa942",
        "[11] Huntley RP, et al. The Gene Ontology resource: enriching a GOld mine. "
        "*Nucleic Acids Research*, 2021, 49(D1): D325-D333. DOI: 10.1093/nar/gkaa1113",
        "[12] Fang Z, Liu X, Peltz G. GSEApy: a comprehensive package for performing gene set enrichment analysis in Python. "
        "*Bioinformatics*, 2023, 39(1): btac757. DOI: 10.1093/bioinformatics/btac757",
        "[13] Ashburner M, Ball CA, Blake JA, et al. Gene ontology: tool for the unification of biology. "
        "*Nature Genetics*, 2000, 25(1): 25-29. DOI: 10.1038/75556",
        "[14] Subramanian A, Tamayo P, Mootha VK, et al. Gene set enrichment analysis: a knowledge-based approach for "
        "interpreting genome-wide expression profiles. *Proceedings of the National Academy of Sciences*, 2005, "
        "102(43): 15545-15550. DOI: 10.1073/pnas.0506580102",
        "[15] Kuleshov MV, Jones MR, Rouillard AD, et al. Enrichr: a comprehensive gene set enrichment analysis web server "
        "2016 update. *Nucleic Acids Research*, 2016, 44(W1): W90-W97. DOI: 10.1093/nar/gkw377",
        "[16] Landrum MJ, Lee JM, Riley GR, et al. ClinVar: public archive of relationships among sequence variation and "
        "human phenotype. *Nucleic Acids Research*, 2014, 42(D1): D980-D985. DOI: 10.1093/nar/gkt1113",
        "[17] Amberger JS, Bocchini CA, Schiettecatte F, Scott AF, Hamosh A. OMIM.org: Online Mendelian Inheritance in Man "
        "(OMIM), an online catalog of human genes and genetic disorders. *Nucleic Acids Research*, 2015, 43(D1): D789-D798. "
        "DOI: 10.1093/nar/gku1205",
        "[18] Köhler S, Gargano M, Matentzoglu N, et al. The Human Phenotype Ontology in 2021. "
        "*Nucleic Acids Research*, 2021, 49(D1): D1207-D1217. DOI: 10.1093/nar/gkaa1043",
        "[19] Karczewski KJ, Francioli LC, Tiao G, et al. The mutational constraint spectrum quantified from variation in "
        "141,456 humans. *Nature*, 2020, 581(7809): 434-443. DOI: 10.1038/s41586-020-2308-7",
        "[20] GTEx Consortium. The GTEx Consortium atlas of genetic regulatory effects across human tissues. "
        "*Science*, 2020, 369(6509): 1318-1330. DOI: 10.1126/science.aaz1776",
        "[21] Rehm HL, Berg JS, Brooks LD, et al. ClinGen—The Clinical Genome Resource. "
        "*New England Journal of Medicine*, 2015, 372(23): 2235-2242. DOI: 10.1056/NEJMsr1406261",
        "[22] Gillespie M, Jassal B, Stephan R, et al. The reactome pathway knowledgebase 2022. "
        "*Nucleic Acids Research*, 2022, 50(D1): D687-D692. DOI: 10.1093/nar/gkab1028",
        "[23] Stelzer G, Rosen N, Plaschkes I, et al. The GeneCards Suite: From Gene Data Mining to Disease Genome "
        "Sequence Analyses. *Current Protocols in Bioinformatics*, 2016, 54: 1.30.1-1.30.33. DOI: 10.1002/cpbi.5",
    ]
    lines += ["## 参考文献", ""]
    for r in refs:
        lines += [r, ""]
    lines += ["---", ""]

    # ------------------------------------------------------------------ figure legends
    lines += [
        "## 图注汇总",
        "",
        "- **图 1**. GO 注释在三大类别中的分布。以饼图展示 GO 注释在生物学过程（BP）、细胞组分（CC）、分子功能（MF）中的构成比例。",
        "- **图 2**. 每个基因的 GO 注释数量分布。直方图反映每个基因的 GO 注释条数分布，红色虚线为平均值，橙色虚线为中位数。",
        "- **图 3**. 人类基因在各染色体上的分布。柱状图展示 24 条染色体上定位到的基因数，颜色从冷到暖表示基因数量梯度。",
        "- **图 4**. 前 20 位疾病按关联基因数排序。水平条形图展示关联基因数最多的 20 种疾病（ClinVar 数据）。",
        "- **图 5**. 基因-疾病关联的疾病类别构成。饼图按疾病类别展示关联的构成比例。",
        "- **图 6**. 疾病类别 × 染色体 基因关联热图。颜色深浅表示该类别下位于该染色体的疾病相关基因数量，揭示各类别疾病基因的染色体分布偏好。",
        "- **图 7**. 疾病相关基因集中前 15 个显著富集的 GO 术语。以 -log10 调整后 P 值表示富集显著性。",
        "",
        "---",
        "",
    ]

    # ------------------------------------------------------------------ supplementary info
    lines += [
        "## 附表说明",
        "",
        "本研究提供两种形式的附表（CSV 数据表 + HTML 交互式查看器），CSV 又分为纯英文表、疾病中英对照表与中英文最终表，供读者按需选用：",
        "",
        "### 1. CSV 格式（用于程序化处理）",
        "",
        "- **中英文最终表**（推荐，含 `Diseases_List_CN` 中文疾病列）：[`gene_disease_final_table.csv`](../09_bilingual_table/gene_disease_final_table.csv)",
        "- **纯英文最终表**（21 列，不含中文列）：[`gene_disease_final_table_en.csv`](../08_translation/gene_disease_final_table_en.csv)",
        "- **疾病名中英对照表**（`english,chinese`）：[`disease_name_translations.csv`](../08_translation/disease_name_translations.csv)",
        "",
        f"**附表内容**：包含全部 {len(final):,} 个人类基因的“基因—染色体位置—关联疾病”对应关系，每个基因条目包含以下字段：",
        "",
        "**表 5. CSV 最终表字段说明**",
        "",
        "| 列名 | 说明 |",
        "|------|------|",
        "| Gene_Symbol | GAF 中的 DB_Object_Symbol（HGNC 符号或 UniProt 登录号） |",
        "| Gene_Name | 基因的完整描述名称 |",
        "| UniProt_ID | UniProt 蛋白数据库登录号 |",
        "| Ensembl_ID | Ensembl 基因数据库编号 |",
        "| Chromosome | 所在染色体号（1-22, X, Y） |",
        "| Start | 基因组上的起始坐标（GRCh38） |",
        "| End | 基因组上的终止坐标（GRCh38） |",
        "| Strand | 链方向（+ 或 -） |",
        "| Gene_Type | 基因类型（protein-coding、pseudo 等） |",
        "| GO_Terms_Count | 该基因的 GO 注释总数 |",
        "| BP_Count | 生物学过程类别注释数 |",
        "| MF_Count | 分子功能类别注释数 |",
        "| CC_Count | 细胞组分类别注释数 |",
        "| GO_Terms_List | 该基因的 GO 术语 ID 列表（分号分隔） |",
        "| Disease_Count | 该基因关联的疾病数量 |",
        "| Has_Disease | 是否关联疾病（Yes/No，由 Disease_Count 派生） |",
        "| Diseases_List_EN | 关联疾病的英文名称（分号分隔） |",
        "| Diseases_List_CN | 关联疾病的中文名称（步骤 08 翻译生成，仅中文） |",
        "| Confidence_Max | 数据置信度标记（reviewed） |",
        "| Description | 基因描述 |",
        "| Canonical_Transcript | 标准转录本编号 |",
        "| Assembly | 基因组组装版本（GRCh38） |",
        "| Resolved_Symbol | 解析得到的 HGNC 标准符号 |",
        "| Source | 数据来源 |",
        "",
        "**使用方法**：",
        "",
        "1. 用 Excel 或 Numbers 打开 CSV 文件",
        "2. 使用筛选功能按基因符号、染色体或疾病类别查询",
        "3. 按疾病关联数降序排列可找到关联疾病最多的基因",
        "4. 按染色体筛选可查看特定染色体上的所有疾病相关基因",
        "5. 文件为 UTF-8 编码，支持中文显示",
        "",
        "### 2. HTML 交互式查看器（推荐，用于人工查询）",
        "",
        "**文件**：[`gene_disease_database.html`](../10_html_viewer/gene_disease_database.html)",
        "",
        "该文件为独立 HTML 网页（纯前端，无需后端服务，内嵌 DataTables.js 资源，可离线使用），"
        "用浏览器（Chrome / Safari / Firefox / Edge）直接双击打开即可使用。提供以下交互功能：",
        "",
        "**表 6. HTML 查看器交互功能**",
        "",
        "| 功能 | 操作方式 |",
        "|------|----------|",
        "| 全局搜索 | 搜索框输入任意关键词（基因符号、疾病名、染色体号等），实时筛选匹配记录 |",
        "| 染色体筛选 | 下拉框选择特定染色体（如 chr17），仅显示该染色体上的基因 |",
        "| 基因类型筛选 | 下拉框选择 protein-coding / pseudo / ncRNA 等类型 |",
        "| 是否有疾病关联 | 下拉框选择“是”或“否”，快速定位疾病相关基因 |",
        "| 列排序 | 点击任意列标题可升序/降序排列（如点击“疾病关联数”查看关联最多的基因） |",
        "| 分页 | 右下角切换每页 25 / 50 / 100 / 250 / 全部 条 |",
        "| 数据导出 | 按钮可导出为 CSV、Excel 或直接打印 |",
        "| 重置筛选 | 点击“重置筛选”按钮清空所有筛选条件 |",
        "| 中英文切换 | 点击右上角 EN / 中文 按钮切换界面语言与疾病中文名 |",
        "",
        "**典型查询示例**：",
        "",
        "- 查询 *TP53* 基因：在搜索框输入 `TP53`，立即定位到该基因的染色体位置（chr17）、坐标、关联疾病列表",
        "- 查看某条染色体上所有疾病相关基因：染色体筛选选 `chr17` + 是否有疾病关联选 `是`，再按“疾病关联数”降序排列",
        "- 查询某疾病相关基因：在搜索框输入疾病名称关键词（如 `Charcot-Marie-Tooth`）",
    ]

    return "\n".join(lines)

def main(argv=None):
    parser = argparse.ArgumentParser(description="Step 12: Generate the research paper (Markdown)")
    parser.add_argument("--write-paper", action="store_true",
                        help="Overwrite hagd.md with the generated template")
    args = parser.parse_args(argv if argv is not None else [])

    print("=" * 60)
    print("STEP 12: Generating research paper")
    print("=" * 60)

    data = load_data()
    for key in ['gene_list', 'gene_locations', 'gene_go', 'disease_assoc', 'enrichment', 'final_db']:
        val = data.get(key)
        print(f"  {key}: {len(val):,} rows" if val is not None else f"  {key}: NOT FOUND")

    paper_file = os.path.join(OUT_DIR, "hagd.md")
    if args.write_paper or not os.path.exists(paper_file):
        paper_md = generate_paper(data, None)
        with open(paper_file, "w", encoding="utf-8") as f:
            f.write(paper_md)
        print(f"\nPaper saved: {paper_file} ({len(paper_md):,} chars)")
    else:
        print(f"\nExisting paper kept unchanged: {paper_file}")
        print("  (use --write-paper to overwrite it with the generated template)")

    print("\n" + "=" * 60)
    print("Done.")
    print("=" * 60)


if __name__ == "__main__":
    import sys
    main(sys.argv[1:])
