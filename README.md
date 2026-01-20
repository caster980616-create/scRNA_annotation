library(Seurat)
library(dplyr)
library(ggplot2)

# 1. 读取原始数据
sc_obj <- readRDS("Fatload28_20251203.rds")
# 使用正确的列名 GroupMouseID 进行剔除
# 注意：这里用了 ! (非) 和 %in% 组合，表示“不在这个列表里的都保留”
sc_obj <- subset(sc_obj, subset = !GroupMouseID %in% c("Control-F-2315", "Control-F-2346"))

# 运行完后，检查一下是否剔除成功
# 查看剩余的 GroupMouseID 分布，确认那两个ID已经消失
table(sc_obj$GroupMouseID)
# 1. 找到 ASPC 细胞 ID
cells_to_keep <- rownames(sc_obj@meta.data)[sc_obj@meta.data$Celltype0.1 == "ASPC"]
print(paste("找到 ASPC 细胞数量:", length(cells_to_keep)))

# 2. 提取原始表达矩阵 (关键修改：用 layer 代替 slot)
raw_counts <- LayerData(sc_obj, assay = "RNA", layer = "counts")

# 确保只保留 ASPC 的列
sub_counts <- raw_counts[, cells_to_keep]

# 3. 提取对应的元数据
sub_meta <- sc_obj@meta.data[cells_to_keep, ]

# 4. 创建全新的 Seurat 对象
aspc_obj <- CreateSeuratObject(counts = sub_counts, meta.data = sub_meta, project = "ASPC_Sub")
print("新对象 aspc_obj 创建成功！")

# ==============================================================================
# 分析流程
# ==============================================================================

# 标准化、找高变基因、归一化
aspc_obj <- NormalizeData(aspc_obj)
aspc_obj <- FindVariableFeatures(aspc_obj, selection.method = "vst", nfeatures = 2000)
aspc_obj <- ScaleData(aspc_obj) 
aspc_obj <- RunPCA(aspc_obj, npcs = 30, verbose = FALSE)

# 聚类 (尝试 Res = 0.2 和 0.3)
aspc_obj <- FindNeighbors(aspc_obj, dims = 1:15)
aspc_obj <- FindClusters(aspc_obj, resolution = c(0.2, 0.3))

# 自动统计结果
print("------------------------------------------------")
print("不同 Resolution 下的聚类数量统计：")
print(table(aspc_obj$RNA_snn_res.0.2)) # 打印 Res 0.2 的每个群有多少细胞
print(paste("Res 0.2 总群数:", length(unique(aspc_obj$RNA_snn_res.0.2))))
print("------------------------------------------------")

# 画图 (默认展示 0.3，您可以根据上面打印的结果改成 0.2)
Idents(aspc_obj) <- "RNA_snn_res.0.3"
aspc_obj <- RunUMAP(aspc_obj, dims = 1:15)

p <- DimPlot(aspc_obj, reduction = "umap", label = TRUE, pt.size = 1.0) +
  ggtitle("ASPC Sub-clustering (Seurat v5 Fixed)")

print(p)
ggsave("ASPC_Subcluster_UMAP.png", plot = p, width = 8, height = 6)

library(Seurat)
library(dplyr)
library(ggplot2)

# ==============================================================================
# 第二步：手动提取 ASPC 细胞并重建对象
# ==============================================================================
print("正在提取 ASPC 细胞...")

# 1. 找到 ASPC 细胞的 ID (根据您之前确认的 Celltype0.1 列)
aspc_cells <- colnames(sc_obj)[sc_obj@meta.data$Celltype0.1 == "ASPC"]

if (length(aspc_cells) == 0) {
  stop("错误：未找到 ASPC 细胞，请检查 'Celltype0.1' 列名是否正确！")
}

print(paste("找到 ASPC 细胞数量:", length(aspc_cells)))

# 2. 提取计数矩阵 (兼容 Seurat v5 的写法)
# 使用 $counts 是一种通用的快捷方式，通常能避开 slot/layer 的参数纠结
raw_counts <- sc_obj[["RNA"]]$counts[, aspc_cells]

# 3. 提取对应的元数据
aspc_meta <- sc_obj@meta.data[aspc_cells, ]

# 4. 创建全新的 Seurat 对象 (彻底解决结构报错)
aspc_obj <- CreateSeuratObject(counts = raw_counts, meta.data = aspc_meta, project = "ASPC_Sub")
print("ASPC 子集对象创建成功！已清洗所有结构问题。")

# ==============================================================================
# 第三步：标准化与降维
# ==============================================================================
print("正在进行标准化和降维...")
aspc_obj <- NormalizeData(aspc_obj)
aspc_obj <- FindVariableFeatures(aspc_obj, nfeatures = 2000)
aspc_obj <- ScaleData(aspc_obj)
aspc_obj <- RunPCA(aspc_obj, verbose = FALSE)

# ==============================================================================
# 第四步：寻找能分出 4-5 个 Cluster 的最佳 Resolution
# ==============================================================================
print("正在测试不同的 Resolution...")

# 1. 建立邻接图
aspc_obj <- FindNeighbors(aspc_obj, dims = 1:15)

# 2. 批量测试 Resolution (从 0.1 到 0.6)
res_test <- seq(0.1, 0.6, by = 0.1)
aspc_obj <- FindClusters(aspc_obj, resolution = res_test, verbose = FALSE)

# 3. 统计结果
print("--------------------------------------------------")
print("【聚类结果预览】请根据下表选择 Cluster 数量为 4 或 5 的 resolution：")
print("--------------------------------------------------")

for (r in res_test) {
  col_name <- paste0("RNA_snn_res.", r)
  n_clusters <- length(unique(aspc_obj@meta.data[[col_name]]))
  print(paste0("Resolution = ", r, "  --->  分出了 ", n_clusters, " 个 Cluster"))
}
print("--------------------------------------------------")

# ==============================================================================
# 第五步：选定最终参数并画图
# ==============================================================================
# 【手动调整区域】
# 假设上面的结果显示 0.2 或 0.3 是 4-5 个群，请在这里修改数字
final_res <- 0.2  # <--- 如果群太多就改小(0.1)，如果群太少就改大(0.4)

# 应用选择
Idents(aspc_obj) <- paste0("RNA_snn_res.", final_res)

# 运行 UMAP
aspc_obj <- RunUMAP(aspc_obj, dims = 1:15)

# 绘图
p <- DimPlot(aspc_obj, reduction = "umap", label = TRUE, pt.size = 1.0, label.size = 5) +
  ggtitle(paste0("ASPC Sub-clusters (Resolution ", final_res, ")")) +
  theme(plot.title = element_text(hjust = 0.5))

print(p)

# 保存文件
ggsave("ASPC_Final_UMAP.png", plot = p, width = 7, height = 6)
saveRDS(aspc_obj, "ASPC_Subclustered_Final.rds")
print("分析完成！结果已保存。")

print("成功！")

# ==============================================================================
# 4. 绘图 (Split by Group)
# ==============================================================================
p_label_split <- DimPlot(aspc_obj, 
                         reduction = "umap", 
                         split.by = "Group", 
                         label = FALSE, 
                         pt.size = 1.2,
                         ncol = 2) + 
  ggtitle("ASPC Remodeling by Group") +
  theme(legend.text = element_text(size = 12))

print(p_label_split)
ggsave("ASPC_Annotated_Split_UMAP.png", plot = p_label_split, width = 12, height = 8)


#senmayo
# 定义 SenMayo 基因集 (Mouse Symbols)
senmayo_genes <- c(
  "Acvr1b", "Ang", "Angptl4", "Arhgap29", "Aseb2", "Atp13a3", "Bcl2l1", "Bhlhe40", 
  "Bmp2", "Bmp6", "C1orf54", "C3", "Casp4", "Casp7", "Ccl3", "Ccl4", "Ccl5", 
  "Ccl8", "Ccl20", "Cd36", "Cd44", "Cd55", "Cd9", "Cdkn1a", "Ckap4", "Col1a1", 
  "Col5a1", "Cstb", "Ctsb", "Ctsd", "Ctsl", "Ctsz", "Cxcl1", "Cxcl14", "Cxcl16", 
  "Cxcl2", "Cxcl3", "Cyb5r2", "Dnajb4", "Edn1", "Efemp1", "Emp3", "Ereg", 
  "Ets2", "Etv4", "Fam102a", "Fgf2", "Fn1", "Fndc4", "Fzd2", "Gadd45a", "Gadd45b", 
  "Gdf15", "Gem", "Gmnn", "Gpnmb", "Grem1", "Grem2", "Hhip", "Hmga2", "Hmox1", 
  "Hsp90aa1", "Icam1", "Igfbp2", "Igfbp3", "Igfbp4", "Igfbp6", "Igfbp7", "Il1a", 
  "Il1b", "Il6", "Il6st", "Il7r", "Inha", "Itga2", "Itgav", "Itgb3", "Itpka", 
  "Jun", "Kdm5b", "Klf4", "Lamp2", "Ldha", "Lmna", "Lox", "Lrp10", "Lrp1", 
  "Map2k3", "Mdk", "Mmp10", "Mmp12", "Mmp13", "Mmp14", "Mmp2", "Mmp3", "Nampt", 
  "Nbl1", "Noct", "Nptx1", "Nrg1", "Pappa", "Pdgfa", "Plaur", "Plk2", "Plk3", 
  "Plod2", "Pld3", "Pmp22", "Ppp1ca", "Prkcd", "Pros1", "Ptgds", "Ptges", "Rasa1", 
  "Rnf145", "Rnase4", "Saa1", "Saa2", "Sema3f", "Serpinb2", "Serpine1", "Serpine2", 
  "Slc16a3", "Snx9", "Spp1", "Stc1", "Sulf1", "Tagln", "Tfpi2", "Tgfb1", "Thbd", 
  "Timp2", "Tnfaip2", "Tnfaip3", "Tnfrsf10b", "Tnfrsf1a", "Tnc", "Tspan13", 
  "Tubb3", "Uchl1", "Vegfa", "Vgf", "Vim", "Wnt16", "Wnt2"
)
# ==============================================================================
# 2. 检查基因交集 (针对 aspc_obj)
# ==============================================================================
# 这一步能防止报错，并且告诉你多少基因真的被用上了
valid_genes <- intersect(senmayo_genes, rownames(aspc_obj))
message("SenMayo 基因集匹配情况：")
message("原始列表：", length(senmayo_genes), " 个")
message("在 ASPC 数据中找到：", length(valid_genes), " 个")

# ==============================================================================
# 3. 计算分数 (针对 aspc_obj)
# ==============================================================================
# 注意：我们这里输入的是 aspc_obj
aspc_obj <- AddModuleScore(
  object = aspc_obj,
  features = list(valid_genes),
  name = "SenMayo_Score", # 系统通常会生成 SenMayo_Score1 或 SenMayo.Score1
  ctrl = 100
)

# ==============================================================================
# 4. 确认生成的列名 (非常关键！)
# ==============================================================================
# 查看 metadata 的最后几列，找到刚才生成的列名
last_col <- colnames(aspc_obj@meta.data)[ncol(aspc_obj@meta.data)]
message("生成的评分列名为: ", last_col)

# ==============================================================================
# 5. 可视化：看看哪一个 Cluster 的分数最高
# ==============================================================================

# 1. 关键步骤：先把“当前身份”切换回 7 个群的那一列 (Resolution 0.2)
Idents(aspc_obj) <- "RNA_snn_res.0.2"

# 2. 再次画图 (注意：删掉了 group.by 参数)
# 请确保 feature 名字正确，通常是 "SenMayo.Score1"
p_vln_fixed <- VlnPlot(aspc_obj, 
                       features = "SenMayo.Score1",  # 如果你的列名是 SenMayo_Score1 请自行修改
                       pt.size = 0) +                # 删掉 group.by，默认就是按 RNA_snn_res.0.2 画
  geom_boxplot(width = 0.1, fill = "white", outlier.shape = NA) +
  ggtitle("SenMayo Score (7 Clusters)")

print(p_vln_fixed)

# 图 B: UMAP 特征图 (看衰老细胞在空间上的分布)
p_feat <- FeaturePlot(aspc_obj, 
                      features = last_col,
                      pt.size = 1.0,
                      order = TRUE) + # order=TRUE 让高分细胞浮在最上面
  scale_color_viridis_c(option = "magma") + # 颜色越亮越衰老
  ggtitle("SenMayo Score Distribution")

print(p_feat)

# 保存图片
ggsave("ASPC_SenMayo_Violin.png", plot = p_vln, width = 8, height = 6)
ggsave("ASPC_SenMayo_FeaturePlot.png", plot = p_feat, width = 7, height = 6)

library(dplyr)
library(scales)

# 1. 提取数据
meta <- real_aspc@meta.data
# 确保 Group 列存在 (Sex_Treatment)
if(!"Group" %in% colnames(meta)) {
  meta$Group <- paste(meta$Sex, meta$Treatment, sep = "_")
}

# 2. 统计比例 (这时 Idents 已经是英文名字了)
cell_stats <- meta %>%
  group_by(Group, Idents(real_aspc)) %>%
  summarise(Count = n()) %>%
  mutate(Proportion = Count / sum(Count))
colnames(cell_stats) <- c("Group", "CellType", "Count", "Proportion")

# 3. 定义颜色 (必须与您 UMAP 的默认颜色或自定义颜色一致)
# Seurat 默认颜色顺序通常如下，您可以根据实际情况调整颜色代码
my_colors <- c(
  "High-Metabolic ASPC" = "#F8766D", 
  "Adipose Progenitors" = "#7CAE00", 
  "Secretory/FAP-like" = "#00BFC4", 
  "Proliferating ASPC" = "#C77CFF"
)

# 4. 绘图
p_bar <- ggplot(cell_stats, aes(x = Group, y = Proportion, fill = CellType)) +
  geom_bar(stat = "identity", position = "fill", width = 0.75, color = "black", size = 0.2) +
  scale_fill_manual(values = my_colors) +
  scale_y_continuous(labels = scales::percent_format()) +
  theme_classic(base_size = 14) +
  labs(title = "Cellular Composition by Group", x = "", y = "Proportion", fill = "Subpopulation") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "bold", color = "black"))

print(p_bar)
ggsave("ASPC_Composition_Barplot.png", plot = p_bar, width = 6, height = 6)


library(Seurat)
library(ggplot2)

# 1. 计算评分
# name 参数后面会自动加上 "1"，所以最终列名是 "SenMayo1"
real_aspc <- AddModuleScore(real_aspc, 
                            features = list(valid_senmayo), 
                            name = "SenMayo")

# 2. 可视化：SenMayo 分数在 UMAP 上的分布
FeaturePlot(real_aspc, 
            features = "SenMayo1", 
            pt.size = 0.8, 
            order = TRUE) + # order=TRUE 让高分细胞浮在上面
  scale_color_viridis_c(option = "magma") + 
  ggtitle("SenMayo Senescence Score")

# 3. 统计：比较不同组别/Cluster 的衰老分数
VlnPlot(real_aspc, 
        features = "SenMayo1", 
        group.by = "cell_type_label", # 或者用 group.by = "Group"
        pt.size = 0, # 不显示点，只看小提琴
        sort = TRUE) + 
  geom_boxplot(width = 0.2, fill = "white") + # 加个箱线图看中位数
  ggtitle("Senescence Score by Cell Type")

cellage_genes <- c(
  "Cdkn2a", "Cdkn1a", "Trp53", "Chek1", "Chek2", "Atm", "Atr", "H2ax", # 核心阻滞/损伤
  "E2f1", "Rb1", "Sirt1", "Terf2", "Myc", "Foxo3", "Akt1", "Pten", 
  "Mapk14", "Mapk1", "Stat3", "Nfkb1", "Rel", "Jun", "Fos", 
  "Glb1", "Lmnb1", "Hmgb1", "Fus", "Bmi1", "Gata4", "Zfp36l1"
)

arrest_genes <- c(
  "Cdkn2a", "Cdkn2b", "Cdkn1a", "Cdkn1b", "Cdkn1c", # p16, p15, p21, p27, p57
  "Trp53", "Rb1", "Gadd45a", "Gadd45b", "Gadd45g",  # p53, Rb, Stress response
  "Smad3", "Smad4" # TGF-beta pathway arrest
)

inflam_sasp_genes <- c(
  "Il6", "Il1a", "Il1b", "Tnf", "Ccl2", "Ccl5", "Ccl8", "Cxcl1", "Cxcl2", 
  "Cxcl10", "Csf1", "Csf2", "Icam1", "Vcam1", "Nfkb1", "Rela"
)

library(Seurat)
library(ggplot2)

# 1. 确保基因存在
check_genes <- function(genes, obj) intersect(genes, rownames(obj))

valid_cellage <- check_genes(cellage_genes, real_aspc)
valid_arrest <- check_genes(arrest_genes, real_aspc)
valid_inflam <- check_genes(inflam_sasp_genes, real_aspc)

# 2. 计算分数
real_aspc <- AddModuleScore(real_aspc, features = list(valid_cellage), name = "CellAge")
real_aspc <- AddModuleScore(real_aspc, features = list(valid_arrest), name = "CycleArrest")
real_aspc <- AddModuleScore(real_aspc, features = list(valid_inflam), name = "InflamSASP")

# 3. 绘图：三张小提琴图并排对比
# 定义颜色
my_colors <- c(
  "High-Metabolic ASPC" = "#F8766D", 
  "Adipose Progenitors" = "#7CAE00", 
  "Secretory/FAP-like" = "#00BFC4", 
  "Proliferating ASPC" = "#C77CFF"
)

# =======================================================
# 图 1: Cell Cycle Arrest (细胞周期阻滞 - 核心证据)
# 目的: 验证雄性 Progenitors 是否被“锁死”了
# =======================================================
p_arrest <- VlnPlot(real_aspc, 
                    features = "CycleArrest1", 
                    group.by = "cell_type_label", 
                    pt.size = 0, 
                    sort = TRUE) + # 分数高的在左边
  geom_boxplot(width = 0.2, fill = "white", outlier.shape = NA) +
  scale_fill_manual(values = my_colors) +
  ggtitle("Cell Cycle Arrest Score (p16/p21/p53)") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "bold", size=10),
        legend.position = "none",
        plot.title = element_text(hjust = 0.5, face = "bold"))

print(p_arrest)
ggsave("Score_CycleArrest.png", plot = p_arrest, width = 5, height = 6)


# =======================================================
# 图 2: Inflammatory SASP (促炎分泌 - "坏"分泌)
# 目的: 验证 Progenitors 是否在分泌毒性因子
# =======================================================
p_inflam <- VlnPlot(real_aspc, 
                    features = "InflamSASP1", 
                    group.by = "cell_type_label", 
                    pt.size = 0, 
                    sort = TRUE) +
  geom_boxplot(width = 0.2, fill = "white", outlier.shape = NA) +
  scale_fill_manual(values = my_colors) +
  ggtitle("Pro-Inflammatory SASP Score (IL6/TNF/CCL)") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "bold", size=10),
        legend.position = "none",
        plot.title = element_text(hjust = 0.5, face = "bold"))

print(p_inflam)
ggsave("Score_InflamSASP.png", plot = p_inflam, width = 5, height = 6)


# =======================================================
# 图 3: CellAge Core (核心衰老驱动子)
# 目的: 综合评估衰老转录网络
# =======================================================
p_cellage <- VlnPlot(real_aspc, 
                     features = "CellAge1", 
                     group.by = "cell_type_label", 
                     pt.size = 0, 
                     sort = TRUE) +
  geom_boxplot(width = 0.2, fill = "white", outlier.shape = NA) +
  scale_fill_manual(values = my_colors) +
  ggtitle("CellAge Drivers (Core Senescence Network)") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "bold", size=10),
        legend.position = "none",
        plot.title = element_text(hjust = 0.5, face = "bold"))

print(p_cellage)
ggsave("Score_CellAge.png", plot = p_cellage, width = 5, height = 6)

library(ggplot2)
library(ggrepel)

p_volcano_fixed <- ggplot(deg_prog, aes(x = avg_log2FC, y = -log10(p_val_adj), color = diff)) +
  geom_point(alpha = 0.6, size = 1.5) +
  
  scale_color_manual(values = c("UP (Male HFD)" = "#F8766D", 
                                "DOWN (Female HFD)" = "#00BFC4", 
                                "NO" = "grey85")) +
  
  geom_vline(xintercept = c(-0.25, 0.25), linetype = "dashed", color = "black", alpha=0.5) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "black", alpha=0.5) +
  
  # 【关键修改】 max.overlaps = Inf (强制显示所有标签)
  geom_text_repel(aes(label = label), 
                  size = 3.5, 
                  box.padding = 0.5, 
                  max.overlaps = Inf,  # <--- 修改了这里
                  segment.color = "grey50",
                  fontface = "italic") +
  
  theme_classic(base_size = 14) +
  labs(title = "Progenitors: HFD-M (Right) vs HFD-F (Left)",
       x = "log2 Fold Change", 
       y = "-log10 Adjusted P-value") +
  theme(legend.position = "top")

print(p_volcano)
ggsave("Volcano_Progenitors.png", width = 8, height = 7)

library(Seurat)
library(ggplot2)

# ==============================================================================
# 0.确保当前身份是 7 个 Cluster (Resolution 0.2)
# ==============================================================================
Idents(aspc_obj) <- "RNA_snn_res.0.2"

# 定义目标基因
target_genes <- c("Cdkn2a", "Gpnmb", "Cdkn1a")

# 检查基因是否存在
valid_genes <- intersect(target_genes, rownames(aspc_obj))

# ==============================================================================
# 1. 小提琴图 (修正版)
# ==============================================================================
# 注意：这里删掉了 group.by = "ident"，让它自动按当前的 Cluster 分组
p_vln <- VlnPlot(aspc_obj, 
                 features = valid_genes, 
                 pt.size = 0, 
                 ncol = 3) 

print(p_vln)
ggsave("Markers_Violin.png", plot = p_vln, width = 12, height = 5)

# ==============================================================================
# 2. 特征图 (FeaturePlot)
# ==============================================================================
p_feat <- FeaturePlot(aspc_obj, 
                      features = valid_genes, 
                      order = TRUE, 
                      ncol = 3,
                      pt.size = 1.0) + 
  scale_color_viridis_c(option = "magma")

print(p_feat)
ggsave("Markers_FeaturePlot.png", plot = p_feat, width = 15, height = 5)

# ==============================================================================
# 3. 气泡图 (DotPlot)
# ==============================================================================
p_dot <- DotPlot(aspc_obj, features = valid_genes) + 
  geom_point(aes(size = pct.exp), shape = 21, colour="black", stroke=0.5) +
  scale_color_viridis_c(option = "plasma") +
  RotatedAxis()

print(p_dot)
ggsave("Markers_DotPlot.png", plot = p_dot, width = 6, height = 5)    
    for (sample_id in sample_folders) {
        full_sample_id <- paste(group_folder, sample_id, sep = "_")
        sample_dir <- file.path(group_path, sample_id)
        sample_bp_path <- file.path(bp_storage_dir, full_sample_id)
        
        message(paste(" -> Processing sample:", full_sample_id))
        
        # Smart file search (recursive)
        all_files <- list.files(sample_dir, recursive = TRUE, full.names = TRUE)
        mtx_path <- grep("matrix\\.mtx|\\.mtx$", all_files, value = TRUE, ignore.case = TRUE)[1]
        genes_path <- grep("genes|features", all_files, value = TRUE, ignore.case = TRUE)
        # Prefer CSV if multiple gene files found
        if(length(genes_path)>1) genes_path <- grep("csv", genes_path, value=TRUE)[1] else genes_path <- genes_path[1]
        meta_path <- grep("metadata", all_files, value = TRUE, ignore.case = TRUE)[1]
        
        if (is.na(mtx_path) || is.na(genes_path) || is.na(meta_path)) { 
            message("    ⚠️ Missing files, skipping."); next 
        }
        
        tryCatch({
            # A. Process Metadata
            meta <- data.table::fread(meta_path, header = TRUE, data.table = FALSE)
            new_cell_names <- paste0(full_sample_id, "_", meta[,1])
            meta$CellID <- new_cell_names
            meta <- meta[,-1, drop=FALSE]
            meta$condition <- group_name
            meta$sample_id <- full_sample_id
            meta[] <- lapply(meta, as.character)
            
            is_first <- !file.exists(master_metadata_file)
            data.table::fwrite(meta, file = master_metadata_file, append = !is_first, col.names = is_first)
            
            # B. Process Matrix (Convert to BPCells on disk)
            if (!dir.exists(sample_bp_path)) {
                con <- if(grepl("\\.gz$", mtx_path)) gzfile(mtx_path) else file(mtx_path)
                head_lines <- readLines(con, n = 3); close(con)
                dims <- as.numeric(strsplit(trimws(head_lines[length(head_lines)]), "\\s+")[[1]])
                
                genes <- data.table::fread(genes_path, header = FALSE, data.table = FALSE)
                if(nrow(genes) == dims[1]+1 || nrow(genes) == dims[2]+1) genes <- genes[-1,,drop=FALSE]
                gene_names <- make.unique(as.character(if(ncol(genes)>1) genes[,2] else genes[,1]))
                
                dt <- data.table::fread(mtx_path, skip = 3, header = FALSE)
                raw_counts <- Matrix::sparseMatrix(i=dt[[1]], j=dt[[2]], x=dt[[3]], dims=c(dims[1], dims[2]))
                rm(dt); gc()
                
                if (length(gene_names) == dims[1]) {
                    rownames(raw_counts) <- gene_names
                    colnames(raw_counts) <- new_cell_names
                } else {
                    raw_counts <- t(raw_counts)
                    rownames(raw_counts) <- gene_names
                    colnames(raw_counts) <- new_cell_names
                }
                
                raw_counts <- as(raw_counts, "dgCMatrix")
                write_matrix_dir(mat = raw_counts, dir = sample_bp_path)
                rm(raw_counts, genes); gc()
            }
        }, error = function(e) message(paste("❌ Error:", e$message)))
    }
}

# ==============================================================================
# 2. Analysis Pipeline (Improved Parameters)
# ==============================================================================
message("\n✅ Data processing complete. Starting analysis...")
valid_bp_dirs <- list.dirs(bp_storage_dir, full.names = TRUE, recursive = FALSE)
if (length(valid_bp_dirs) == 0) stop("❌ Data conversion failed! Check input paths.")

matrix_list <- lapply(valid_bp_dirs, open_matrix_dir)
combined_counts <- do.call(cbind, matrix_list)

all_metadata <- data.table::fread(master_metadata_file, data.table = FALSE)
rownames(all_metadata) <- all_metadata$CellID
all_metadata$CellID <- NULL
common_cells <- intersect(colnames(combined_counts), rownames(all_metadata))
all_metadata <- all_metadata[common_cells, , drop=FALSE]

message(" -> Creating Seurat Object...")
sc_obj <- CreateSeuratObject(counts = combined_counts, meta.data = all_metadata)

message(" -> Filtering and Normalizing...")
sc_obj[["percent.mt"]] <- PercentageFeatureSet(sc_obj, pattern = "^mt-")
sc_obj <- subset(sc_obj, subset = nFeature_RNA > 200 & nFeature_RNA < 5000 & percent.mt < 10)

sc_obj <- NormalizeData(sc_obj)

# ✨ Improvement 1: Increase Features to 3000 for better separation
message(" -> Finding Variable Features (n=3000)...")
sc_obj <- FindVariableFeatures(sc_obj, nfeatures = 3000)

sc_obj <- ScaleData(sc_obj)
sc_obj <- RunPCA(sc_obj, verbose = FALSE)
sc_obj <- FindNeighbors(sc_obj, dims = 1:20)
sc_obj <- FindClusters(sc_obj, resolution = 0.5)

# ✨ Improvement 2: Adjust UMAP parameters (n.neighbors=50, min.dist=0.3)
message(" -> Running UMAP (Optimized for separation)...")
sc_obj <- RunUMAP(sc_obj, dims = 1:20, n.neighbors = 50, min.dist = 0.3)

# ==============================================================================
# 3. Annotation (scMayoMap) & Name Mapping
# ==============================================================================
message(" -> Calculating Markers and Annotating...")
all.markers <- FindAllMarkers(sc_obj, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
obj_scmm <- scMayoMap(data = all.markers, tissue = "adipose tissue")

message(" -> Applying Name Mapping...")
name_mapping <- c(
    "Adipose-derived stem cell" = "ASPC", "Stromal cell" = "ASPC",
    "Mesothelial cell" = "Mesothelial", "Endothelial cell" = "Endothelial",
    "Macrophage" = "Macrophage", "Monocyte" = "Macrophage",
    "Luminal epithelial cell" = "Male_Epithelial", "Epithelial cell" = "Male_Epithelial",
    "B cell" = "B", "T cell" = "T/NK", "NK cell" = "T/NK", "Dendritic cell" = "DC"
)
anno_df <- obj_scmm$res
anno_df$clean_name <- gsub(";.*", "", anno_df$celltype)
anno_df$final_identity <- sapply(anno_df$clean_name, function(x) {
    if (x %in% names(name_mapping)) return(name_mapping[[x]]) else return(x)
})
cluster_to_type <- setNames(anno_df$final_identity, as.character(anno_df$cluster))
sc_obj <- RenameIdents(sc_obj, cluster_to_type)

target_levels <- c("ASPC", "Mesothelial", "Endothelial", "Macrophage", "Male_Epithelial", "B", "T/NK", "DC")
existing_levels <- target_levels[target_levels %in% unique(Idents(sc_obj))]
if(length(existing_levels) > 0) Idents(sc_obj) <- factor(Idents(sc_obj), levels = existing_levels)

# ==============================================================================
# 4. Final Plotting (Vivid Colors & Error-Free)
# ==============================================================================
message("🚀 Generating final plots...")

# A. Data Preparation
features_list <- list(
    "ASPC" = c("Pdgfra", "Dlk1", "Ly6a", "Cd34", "Col1a1"),
    "Mesothelial" = c("Msln", "Wt1", "Upk3b", "Cdh11"),
    "Endothelial" = c("Pecam1", "Cdh5", "Flt1", "Eng"),
    "Macrophage" = c("Adgre1", "Cd68", "C1qa", "Lyz2"),
    "Male_Epithelial" = c("Epcam", "Krt19", "Krt8"),
    "B" = c("Cd79a", "Ms4a1", "Cd19"),
    "T/NK" = c("Cd3e", "Nkg7", "Gnly"),
    "DC" = c("H2-Aa", "Cd74", "Cst3")
)
flat_features <- unique(unlist(features_list))
valid_features <- flat_features[flat_features %in% rownames(sc_obj)]

# Vivid Colors
my_cols <- c("ASPC"="#F8766D", "Mesothelial"="#D39200", "Endothelial"="#93AA00", 
             "Macrophage"="#00BA38", "Male_Epithelial"="#00C19F", "B"="#00B9E3", 
             "T/NK"="#619CFF", "DC"="#DB72FB")

# B. Plot UMAP (Improvement 3: Larger Point Size)
message(" -> Plotting UMAP...")
# Force rename cells to ensure unique IDs for plotting
sc_obj <- RenameCells(sc_obj, new.names = paste0("Cell_", 1:ncol(sc_obj)))

# pt.size increased to 0.8 for vividness
p1 <- DimPlot(sc_obj, reduction = "umap", label = TRUE, label.size = 5, pt.size = 0.8, cols = my_cols) + 
      ggtitle("Annotated UMAP (Vivid & Separated)") + theme(plot.title = element_text(hjust=0.5))

p2 <- DimPlot(sc_obj, reduction = "umap", split.by = "sample_id", ncol = 3, pt.size = 0.5, cols = my_cols) + 
      ggtitle("Split by Sample") + NoLegend() + theme(plot.title = element_text(hjust=0.5))

# C. Manual DotPlot Calculation (To avoid Seurat internal errors)
message(" -> Calculating DotPlot data manually...")
mat <- as.matrix(GetAssayData(sc_obj, layer = "data")[valid_features, ])
clusters <- Idents(sc_obj)
df <- as.data.frame(t(mat))
df$Cluster <- clusters

plot_data <- df %>%
  tidyr::pivot_longer(cols = -Cluster, names_to = "Gene", values_to = "Expression") %>%
  group_by(Cluster, Gene) %>%
  summarise(
    AvgExp = mean(expm1(Expression)), 
    PctExp = sum(Expression > 0) / n() * 100, 
    .groups = 'drop'
  ) %>%
  group_by(Gene) %>%
  mutate(AvgExpScaled = scale(AvgExp)) %>%
  ungroup()

plot_data$Cluster <- factor(plot_data$Cluster, levels = rev(existing_levels))
plot_data$Gene <- factor(plot_data$Gene, levels = valid_features)

# D. Draw DotPlot
message(" -> Generating DotPlot...")
p3 <- ggplot(plot_data, aes(x = Gene, y = Cluster)) +
  geom_point(aes(size = PctExp, color = AvgExpScaled)) +
  # Using Blue-White-Red gradient for high contrast
  scale_color_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0) +
  scale_size(range = c(0, 7)) + 
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, color = "black"),
    axis.text.y = element_text(color = "black")
  ) +
  labs(x = "Features", y = "Identity", size = "% Expressed", color = "Scaled Avg Exp")

# E. Save Results
message(" -> Saving PDF...")
pdf("/kaggle/working/Final_Vivid_English_Results.pdf", width = 16, height = 20)
print(p1)
print(p2)
print(p3)
dev.off()

message("🎉🎉🎉 All tasks completed! Please download 'Final_Vivid_English_Results.pdf'.")
