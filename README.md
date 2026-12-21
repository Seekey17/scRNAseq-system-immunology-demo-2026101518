# 单细胞转录组系统免疫学分析示例（2026101518）

## 项目简介

本项目使用 R 语言和 Seurat 工具包，演示基础的单细胞 RNA 测序（scRNA-seq）分析流程。主要用于医学生命组学与系统免疫学研究，包括免疫细胞异质性分析、质量控制、细胞聚类和 marker 基因可视化。

## 研究方向

医学生命组学与系统免疫学。

## 分析流程

本项目包含两个 R 脚本：

1. `01_create_seurat_object.R`
   读取 10X Genomics 单细胞数据并创建 Seurat 对象。

2. `02_qc_cluster_marker.R`
   进行质量控制、标准化、降维、聚类、UMAP 可视化、marker 基因分析和免疫细胞 marker 可视化。

## 目录结构

```text
scRNAseq-system-immunology-demo-2026101518/
│
├── README.md
├── .gitignore
│
├── scripts/
│   ├── 01_create_seurat_object.R
│   └── 02_qc_cluster_marker.R
│
├── data/
│   ├── raw/
│   └── metadata/
│
├── results/
│   ├── objects/
│   └── tables/
│
├── figures/
│   └── figure1/
│
└── docs/
    └── analysis_notes.md
```
## 输入数据

本项目使用的输入数据为 10X Genomics 格式的单细胞测序数据，存放在本地：

data/raw/filtered_feature_bc_matrix/

这个文件夹通常包含以下三个文件：

- barcodes.tsv.gz：细胞条形码文件
- features.tsv.gz：基因信息文件
- matrix.mtx.gz：基因表达矩阵文件

## 运行顺序

首先运行第一个 R 文件，创建 Seurat 对象：

Rscript scripts/01_create_seurat_object.R

然后运行第二个 R 文件，进行质控、聚类和基因分析：

Rscript scripts/02_qc_cluster_marker.R

## 输出文件

分析完成后，主要生成以下文件：

- results/objects/01_raw_seurat_object.rds：初始 Seurat 对象
- results/objects/02_processed_seurat_object.rds：处理后的 Seurat 对象
- results/tables/cluster_markers.csv：各细胞群的标志基因表
- figures/figure1/QC_violin_before_filtering.pdf：质控小提琴图
- figures/figure1/UMAP_clusters.pdf：细胞聚类图
- figures/figure1/marker_dotplot.pdf：标志基因点图
- figures/figure1/featureplot_marker_genes.pdf：标志基因特征图

## 注意事项

大型测序数据和大型 Seurat 对象不上传到 GitHub。

本项目主要用于保存分析代码、项目说明文档和较小的分析结果文件。