# 02_qc_cluster_marker.R
# 作用：质控、标准化、降维、聚类、UMAP、marker 基因分析和绘图
# 输入：results/objects/01_raw_seurat_object.rds
# 输出：处理后的 Seurat 对象、marker 表格和 PDF 图

library(Seurat)
library(dplyr)
library(ggplot2)
library(patchwork)

# 1. 读取原始 Seurat 对象
seu <- readRDS("results/objects/01_raw_seurat_object.rds")

# 2. 过滤前绘制质控小提琴图
pdf(
  file = "figures/figure1/QC_violin_before_filtering.pdf",
  width = 10,
  height = 5
)

print(
  VlnPlot(
    seu,
    features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
    ncol = 3
  )
)

dev.off()

# 3. 过滤低质量细胞
seu <- subset(
  seu,
  subset =
    nFeature_RNA > 200 &
    nFeature_RNA < 6000 &
    percent.mt < 15
)

# 4. 标准化
seu <- NormalizeData(seu)

# 5. 筛选高变基因
seu <- FindVariableFeatures(
  seu,
  selection.method = "vst",
  nfeatures = 3000
)

# 6. 数据缩放
seu <- ScaleData(seu)

# 7. PCA 降维
seu <- RunPCA(
  seu,
  npcs = 50
)

# 8. 构建邻居图和聚类
seu <- FindNeighbors(
  seu,
  dims = 1:30
)

seu <- FindClusters(
  seu,
  resolution = 0.5
)

# 9. UMAP 降维
seu <- RunUMAP(
  seu,
  dims = 1:30
)

# 10. 绘制 UMAP 聚类图
pdf(
  file = "figures/figure1/UMAP_clusters.pdf",
  width = 6,
  height = 5
)

print(
  DimPlot(
    seu,
    reduction = "umap",
    label = TRUE
  )
)

dev.off()

# 11. 寻找每个 cluster 的 marker 基因
markers <- FindAllMarkers(
  seu,
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25
)

write.csv(
  markers,
  file = "results/tables/cluster_markers.csv",
  row.names = FALSE
)

# 12. 常用免疫细胞 marker 基因
marker_genes <- c(
  "CD3D", "CD3E", "TRAC",
  "MS4A1", "CD79A",
  "NKG7", "GNLY",
  "LYZ", "LST1",
  "S100A8", "S100A9",
  "FCGR3A", "MS4A7",
  "MKI67", "TOP2A"
)

# 13. 绘制 marker 基因点图
pdf(
  file = "figures/figure1/marker_dotplot.pdf",
  width = 12,
  height = 6
)

print(
  DotPlot(
    seu,
    features = marker_genes
  ) + RotatedAxis()
)

dev.off()

# 14. 绘制 marker 基因 FeaturePlot
pdf(
  file = "figures/figure1/featureplot_marker_genes.pdf",
  width = 10,
  height = 8
)

print(
  FeaturePlot(
    seu,
    features = c("CD3D", "MS4A1", "LYZ", "NKG7"),
    ncol = 2
  )
)

dev.off()

# 15. 保存处理后的 Seurat 对象
saveRDS(
  seu,
  file = "results/objects/02_processed_seurat_object.rds"
)