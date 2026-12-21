# 01_create_seurat_object.R
# 作用：读取 10X 单细胞数据并创建 Seurat 对象
# 输入：data/raw/filtered_feature_bc_matrix/
# 输出：results/objects/01_raw_seurat_object.rds

library(Seurat)
library(dplyr)

# 1. 设置输入数据路径
data_dir <- "data/raw/filtered_feature_bc_matrix"

# 2. 读取 10X 表达矩阵
counts <- Read10X(data.dir = data_dir)

# 3. 创建 Seurat 对象
seu <- CreateSeuratObject(
  counts = counts,
  project = "scRNAseq_system_immunology_demo",
  min.cells = 3,
  min.features = 200
)

# 4. 计算线粒体基因比例
seu[["percent.mt"]] <- PercentageFeatureSet(
  seu,
  pattern = "^MT-"
)

# 5. 保存原始 Seurat 对象
saveRDS(
  seu,
  file = "results/objects/01_raw_seurat_object.rds"
)