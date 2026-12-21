# 分析记录

## 项目

scRNAseq-system-immunology-demo-2026101518

## 研究方向

医学生命组学与系统免疫学

## 数据类型

单细胞 RNA 测序（scRNA-seq）

## 主要软件

- R
- Seurat
- dplyr
- ggplot2
- patchwork

## 输入数据位置

data/raw/filtered_feature_bc_matrix/

## 质控参数

min.cells = 3
min.features = 200
nFeature_RNA > 200
nFeature_RNA < 6000
percent.mt < 15

## 降维与聚类参数

高变基因数 = 3000
PCA 维度 = 1:30
聚类分辨率 = 0.5
UMAP 维度 = 1:30

## Marker 基因分析参数

only.pos = TRUE
min.pct = 0.25
logfc.threshold = 0.25

## 说明

以上参数需要根据物种、组织来源、测序深度和生物学问题调整。

人类数据线粒体基因通常以 MT- 开头。

小鼠数据线粒体基因通常以 mt- 开头。