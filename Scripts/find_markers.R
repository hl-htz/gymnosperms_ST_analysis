library(dplyr)
library(Seurat)
library(patchwork)
library(harmony)
library(RColorBrewer)
library(colorRamps)
library(pheatmap)

setwd('/Users/hl/Documents/Bioinformatics/Qi_Lab/gymnosperms_ST/')

PZH_data = Read10X(data.dir = "./Report_Data/Cycas_panzhihuaensis/s1/subdata/L7_heAuto")
PZH_annotation = read.csv("./scanpy_output_v2/annotations/PZH_annotation.csv", row.names = 1)
PZH = CreateSeuratObject(counts =PZH_data, project = "PZH",min.cells = 1, min.features = 1) #min.cells(features至少在这些cell中表达)；min.features（cell中至少有这么多featuers表达）
PZH = NormalizeData(PZH)
Idents(PZH) <- PZH_annotation$clusters
GBB15_markers_0 = subset(FindMarkers(GBB15, ident.1 = 0), p_val_adj < 0.5)
GBB15_markers_1 = subset(FindMarkers(GBB15, ident.1 = 1), p_val_adj < 0.5)
GBB15_markers_2 = subset(FindMarkers(GBB15, ident.1 = 2), p_val_adj < 0.5)
GBB15_ovule_markers = row.names(GBB15_markers_2)
length(GBB15_ovule_markers)
PZH_markers = subset(FindAllMarkers(PZH), p_val_adj == 0)
write.csv(PZH_markers, './R_output/PZH_markers.csv')


GBE40_data = Read10X(data.dir = "./Report_Data/Ginkgo_biloba/GBE40/manually_filtered/subdata/L7_mf")
GBE40_annotation = read.csv("./scanpy_output_v2/GBE40_annotation_reclustered.csv", row.names = 1)
GBE40 = CreateSeuratObject(counts = GBE40_data, project = "GBE40",min.cells = 1, min.features = 1) #min.cells(features至少在这些cell中表达)；min.features（cell中至少有这么多featuers表达）
Idents(GBE40) <- GBE40_annotation$clusters
# GBE40 <- subset(GBE40, nFeature_RNA >= 1000)
GBE40 = NormalizeData(GBE40)
GBE40_markers_0 = FindMarkers(GBE40, ident.1 = 0, min.pct = 0.2)
GBE40_markers_1 = FindMarkers(GBE40, ident.1 = 1, min.pct = 0.2)
GBE40_markers_2 = FindMarkers(GBE40, ident.1 = 2, min.pct = 0.2)
GBE40_markers_3 = FindMarkers(GBE40, ident.1 = 3, min.pct = 0.2)
GBE40_ovule_markers = union(row.names(GBE40_markers_0), row.names(GBE40_markers_1)) %>%
  union(row.names(GBE40_markers_2)) %>%
  union(row.names(GBE40_markers_3))
length(GBE40_ovule_markers)
GBE40_markers = subset(FindAllMarkers(GBE40), p_val_adj < 0.5)


GBG6_data = Read10X(data.dir = "./Report_Data/Ginkgo_biloba/GBG6/manually_filtered/subdata/L7_mf")
GBG6_annotation = read.csv("./scanpy_output_v2/GBG6_annotation_reclustered.csv", row.names = 1)
GBG6 = CreateSeuratObject(counts = GBG6_data, project = "GBG6",min.cells = 1, min.features = 1) #min.cells(features至少在这些cell中表达)；min.features（cell中至少有这么多featuers表达）
GBG6 = NormalizeData(GBG6)
Idents(GBG6) <- GBG6_annotation$clusters
GBG6_markers_0 = FindMarkers(GBG6, ident.1 = 0, min.pct = 0.2)
GBG6_markers_1 = FindMarkers(GBG6, ident.1 = 1, min.pct = 0.2)
GBG6_markers_2 = FindMarkers(GBG6, ident.1 = 2, min.pct = 0.2)
GBG6_markers_3 = FindMarkers(GBG6, ident.1 = 3, min.pct = 0.2)
GBG6_markers_4 = FindMarkers(GBG6, ident.1 = 4, min.pct = 0.2)
GBG6_markers_5 = FindMarkers(GBG6, ident.1 = 5, min.pct = 0.2)
GBG6_markers_6 = FindMarkers(GBG6, ident.1 = 6, min.pct = 0.2)
GBG6_markers_7 = FindMarkers(GBG6, ident.1 = 7, min.pct = 0.2)
GBG6_markers_8 = FindMarkers(GBG6, ident.1 = 8, min.pct = 0.2)
GBG6_markers_9 = FindMarkers(GBG6, ident.1 = 9, min.pct = 0.2)
GBG6_ovule_markers = union(row.names(GBG6_markers_0), row.names(GBG6_markers_1)) %>%
  union(row.names(GBG6_markers_2)) %>%
  union(row.names(GBG6_markers_3)) %>%
  union(row.names(GBG6_markers_4)) %>%
  union(row.names(GBG6_markers_5)) %>%
  union(row.names(GBG6_markers_6)) %>%
  union(row.names(GBG6_markers_7)) %>%
  union(row.names(GBG6_markers_8)) %>%
  union(row.names(GBG6_markers_9))
length(GBG6_ovule_markers)

GB_ovule_markers <- union(GBB15_ovule_markers, GBE40_ovule_markers) %>%
  union(GBG6_ovule_markers)
length(GB_ovule_markers)
GBG6_markers = subset(FindAllMarkers(GBG6), p_val_adj < 0.5)


GMB3_data = Read10X(data.dir = "./Report_Data/Gnetum_montanum/GMB3/manually_filtered/subdata/L7_mf")
GMB3_annotation = read.csv("./scanpy_output_v2/GMB3_annotation.csv", row.names = 1)
GMB3 = CreateSeuratObject(counts = GMB3_data, project = "GMB3",min.cells = 1, min.features = 1) #min.cells(features至少在这些cell中表达)；min.features（cell中至少有这么多featuers表达）
GMB3 = NormalizeData(GMB3)
Idents(GMB3) <- GMB3_annotation$clusters
GMB3_markers_0 = FindMarkers(GMB3, ident.1 = 0, min.pct = 0.2)
GMB3_markers_1 = FindMarkers(GMB3, ident.1 = 1, min.pct = 0.2)
GMB3_markers_2 = FindMarkers(GMB3, ident.1 = 2, min.pct = 0.2)
GMB3_markers_3 = FindMarkers(GMB3, ident.1 = 3, min.pct = 0.2)
GMB3_markers_4 = FindMarkers(GMB3, ident.1 = 4, min.pct = 0.2)
GMB3_markers_5 = FindMarkers(GMB3, ident.1 = 5, min.pct = 0.2)
GMB3_markers_6 = FindMarkers(GMB3, ident.1 = 6, min.pct = 0.2)
GMB3_markers_8 = FindMarkers(GMB3, ident.1 = 8, min.pct = 0.2)
GMB3_ovule_markers = union(row.names(GMB3_markers_0), row.names(GMB3_markers_1)) %>%
  union(row.names(GMB3_markers_2)) %>%
  union(row.names(GMB3_markers_3)) %>%
  union(row.names(GMB3_markers_4)) %>%
  union(row.names(GMB3_markers_5)) %>%
  union(row.names(GMB3_markers_6)) %>%
  union(row.names(GMB3_markers_8))
length(GMB3_ovule_markers)
GMB3_markers = subset(FindAllMarkers(GMB3), p_val_adj < 0.05)
all.genes <- rownames(GMB3)
GMB3 <- ScaleData(GMB3, features = all.genes)
GMB3_markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 1) %>%
  slice_head(n = 50) %>%
  ungroup() -> top50
DoHeatmap(GMB3, features = top50$gene) + NoLegend()

GMD26_data = Read10X(data.dir = "./Report_Data/Gnetum_montanum/GMD26/manually_filtered/subdata/L7_mf")
GMD26_annotation = read.csv("./scanpy_output_v2/GMD26_annotation.csv", row.names = 1)
GMD26 = CreateSeuratObject(counts = GMD26_data, project = "GMD26",min.cells = 1, min.features = 1) #min.cells(features至少在这些cell中表达)；min.features（cell中至少有这么多featuers表达）
GMD26 = NormalizeData(GMD26)
Idents(GMD26) <- GMD26_annotation$merged_clusters
GMD26_markers_0 = FindMarkers(GMD26, ident.1 = 0, min.pct = 0.2)
GMD26_markers_1 = FindMarkers(GMD26, ident.1 = 1, min.pct = 0.2)
GMD26_markers_2 = FindMarkers(GMD26, ident.1 = 2, min.pct = 0.2)
GMD26_markers_3 = FindMarkers(GMD26, ident.1 = 3, min.pct = 0.2)
GMD26_markers_4 = FindMarkers(GMD26, ident.1 = 4, min.pct = 0.2)
GMD26_markers_7 = FindMarkers(GMD26, ident.1 = 7, min.pct = 0.2)
GMD26_ovule_markers = union(row.names(GMD26_markers_0), row.names(GMD26_markers_1)) %>%
  union(row.names(GMD26_markers_2)) %>%
  union(row.names(GMD26_markers_3)) %>%
  union(row.names(GMD26_markers_4)) %>%
  union(row.names(GMD26_markers_7))
length(GMD26_ovule_markers)
GMD26_markers = subset(FindAllMarkers(GMD26), p_val_adj < 0.00001)
all.genes <- rownames(GMD26)
GMD26 <- ScaleData(GMD26, features = all.genes)
GMD26_markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 1) %>%
  slice_head(n = 50) %>%
  ungroup() -> top50
DoHeatmap(GMD26, features = top50$gene) + NoLegend()


GME37_data = Read10X(data.dir = "./Report_Data/Gnetum_montanum/GME37/manually_filtered/subdata/L7_s11")
GME37_annotation = read.csv("./scanpy_output_v2/GME37_annotation_L7.csv", row.names = 1)
GME37 = CreateSeuratObject(counts = GME37_data, project = "GME37",min.cells = 1, min.features = 1) #min.cells(features至少在这些cell中表达)；min.features（cell中至少有这么多featuers表达）
GME37 = NormalizeData(GME37)
Idents(GME37) <- GME37_annotation$X0.1
GME37_markers_0 = FindMarkers(GME37, ident.1 = 0, min.pct = 0.2)
GME37_markers_1 = FindMarkers(GME37, ident.1 = 1, min.pct = 0.2)
GME37_markers_2 = FindMarkers(GME37, ident.1 = 2, min.pct = 0.2)
GME37_markers_3 = FindMarkers(GME37, ident.1 = 3, min.pct = 0.2)
GME37_markers_4 = FindMarkers(GME37, ident.1 = 4, min.pct = 0.2)
GME37_markers_5 = FindMarkers(GME37, ident.1 = 5, min.pct = 0.2)
GME37_markers_6 = FindMarkers(GME37, ident.1 = 6, min.pct = 0.2)
GME37_markers_7 = FindMarkers(GME37, ident.1 = 7, min.pct = 0.2)
GME37_markers_8 = FindMarkers(GME37, ident.1 = 8, min.pct = 0.2)
GME37_markers_9 = FindMarkers(GME37, ident.1 = 9, min.pct = 0.2)
GME37_markers_10 = FindMarkers(GME37, ident.1 = 10, min.pct = 0.2)
GME37_markers_11 = FindMarkers(GME37, ident.1 = 11, min.pct = 0.2)
GME37_ovule_markers = union(row.names(GME37_markers_0), row.names(GME37_markers_1)) %>%
  union(row.names(GME37_markers_2)) %>%
  union(row.names(GME37_markers_3)) %>%
  union(row.names(GME37_markers_4)) %>%
  union(row.names(GME37_markers_5)) %>%
  union(row.names(GME37_markers_6)) %>%
  union(row.names(GME37_markers_7)) %>%
  union(row.names(GME37_markers_8)) %>%
  union(row.names(GME37_markers_9)) %>%
  union(row.names(GME37_markers_10)) %>%
  union(row.names(GME37_markers_11))
length(GME37_ovule_markers)
GME37_markers = subset(FindAllMarkers(GME37), p_val_adj < 0.01)
all.genes <- rownames(GME37)
GME37 <- ScaleData(GME37, features = all.genes)
GME37_markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 1) %>%
  slice_head(n = 50) %>%
  ungroup() -> top50
DoHeatmap(GME37, features = top50$gene) + NoLegend()




GM_ovule_markers <- union(GMB3_ovule_markers, GMD26_ovule_markers) %>%
  union(GME37_ovule_markers)
length(GM_ovule_markers)


YSC2_data = Read10X(data.dir = "./Report_Data/Pinus_tabuliformis/YSC2/manually_filtered/subdata/L7_mf")
YSC2_annotation = read.csv("./scanpy_output_v2/YSC2_annotation.csv", row.names = 1)
YSC2 = CreateSeuratObject(counts = YSC2_data, project = "YSC2",min.cells = 1, min.features = 1) #min.cells(features至少在这些cell中表达)；min.features（cell中至少有这么多featuers表达）
YSC2 = NormalizeData(YSC2)
Idents(YSC2) <- YSC2_annotation$clusters
YSC2_markers_0 = FindMarkers(YSC2, ident.1 = 0, min.pct = 0.5)
YSC2_markers_1 = FindMarkers(YSC2, ident.1 = 1, min.pct = 0.5)
YSC2_markers_2 = FindMarkers(YSC2, ident.1 = 2, min.pct = 0.5)
YSC2_ovule_markers = union(row.names(YSC2_markers_0), row.names(YSC2_markers_1)) %>%
  union(row.names(YSC2_markers_2))
length(YSC2_ovule_markers)
YSC2_markers = subset(FindAllMarkers(YSC2), p_val_adj < 0.05)


YSC28_data = Read10X(data.dir = "./Report_Data/Pinus_tabuliformis/YSC28/manually_filtered/subdata/L7_mf")
YSC28_annotation = read.csv("./scanpy_output_v2/YSC28_annotation.csv", row.names = 1)
YSC28 = CreateSeuratObject(counts = YSC28_data, project = "YSC28",min.cells = 1, min.features = 1) #min.cells(features至少在这些cell中表达)；min.features（cell中至少有这么多featuers表达）
YSC28 = NormalizeData(YSC28)
Idents(YSC28) <- YSC28_annotation$clusters
YSC28_markers_0 = FindMarkers(YSC28, ident.1 = 0, min.pct = 0.5)
YSC28_markers_1 = FindMarkers(YSC28, ident.1 = 1, min.pct = 0.5)
YSC28_markers_2 = FindMarkers(YSC28, ident.1 = 2, min.pct = 0.5)
YSC28_markers_3 = FindMarkers(YSC28, ident.1 = 3, min.pct = 0.5)
YSC28_ovule_markers = union(row.names(YSC28_markers_0), row.names(YSC28_markers_1)) %>%
  union(row.names(YSC28_markers_2)) %>%
  union(row.names(YSC28_markers_3))
length(YSC28_ovule_markers)
YSC28_markers = subset(FindAllMarkers(YSC28), p_val_adj < 0.05)


YSG26_data = Read10X(data.dir = "./Report_Data/Pinus_tabuliformis/YSG26/manually_filtered/subdata/L7_mf")
YSG26_annotation = read.csv("./scanpy_output_v2/YSG26_annotation.csv", row.names = 1)
YSG26 = CreateSeuratObject(counts = YSG26_data, project = "YSG26",min.cells = 1, min.features = 1) #min.cells(features至少在这些cell中表达)；min.features（cell中至少有这么多featuers表达）
YSG26 = NormalizeData(YSG26)
Idents(YSG26) <- YSG26_annotation$clusters
YSG26_markers_1 = FindMarkers(GME37, ident.1 = 1, min.pct = 0.2)
YSG26_markers_2 = FindMarkers(GME37, ident.1 = 2, min.pct = 0.2)
YSG26_markers_3 = FindMarkers(GME37, ident.1 = 3, min.pct = 0.2)
YSG26_markers_4 = FindMarkers(GME37, ident.1 = 4, min.pct = 0.2)
YSG26_markers_5 = FindMarkers(GME37, ident.1 = 5, min.pct = 0.2)
YSG26_ovule_markers = union(row.names(YSG26_markers_1), row.names(YSG26_markers_2)) %>%
  union(row.names(YSG26_markers_3)) %>%
  union(row.names(YSG26_markers_4)) %>%
  union(row.names(YSG26_markers_5))
length(YSG26_ovule_markers)
YSG26_markers = subset(FindAllMarkers(YSG26), p_val < 0.005)



YSH4_data = Read10X(data.dir = "./Report_Data/Pinus_tabuliformis/YSH4/manually_filtered/subdata/L7_mf")
YSH4_annotation = read.csv("./scanpy_output_v2/YSH4_annotation.csv", row.names = 1)
YSH4 = CreateSeuratObject(counts = YSH4_data, project = "YSH4",min.cells = 1, min.features = 1) #min.cells(features至少在这些cell中表达)；min.features（cell中至少有这么多featuers表达）
YSH4 = NormalizeData(YSH4)
Idents(YSH4) <- YSH4_annotation$clusters
YSH4_total_markers = FindAllMarkers(YSH4, min.pct = 0.01)
YSH4_total_markers = subset(YSH4_total_markers, p_val_adj < 0.05)
length(YSH4_total_markers$gene)
write.csv(YSH4_total_markers, './R_output/YSH4_total_markers.csv')

PT_ovule_markers <- union(YSC2_ovule_markers, YSC28_ovule_markers) %>%
  union(YSG26_ovule_markers)
length(PT_ovule_markers)
YSH4_markers = subset(FindAllMarkers(YSH4), p_val_adj < 0.005)

