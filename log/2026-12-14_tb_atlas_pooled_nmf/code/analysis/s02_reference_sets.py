"""
s02_reference_sets.py —— 解读 T/B 程序用的参照基因集（12-13，Claude 根据文献整理，未经用户逐条确认）

用途：给每个 NMF 程序贴"像什么"的标签，属于"文献参照"级真值（G4），只能说明程序与已知签名相像，
不能证明程序正确；与本图谱有来源重叠的文献签名还有循环论证的问题（见 docs/真值与结果解读方案.md）。

每个集合 = (类别, 依据, 基因列表)。类别：
  identity   细胞身份 / 亚群（CD4、CD8、NK、Treg、naive B、浆细胞……）
  state      分化 / 功能状态（耗竭、组织驻留、GC、非典型 B……）
  activity   与身份正交的活动程序（干扰素、增殖、热休克、即早基因、TCR 激活……）
  technical  技术来源（高丰度管家基因、解离应激的一部分已放进 activity 的 IEG，单独标注）
  contamination 其他细胞类型的基因（双细胞 / 环境 RNA / 注释错误的迹象）
  isotype    抗体同种型（只在 g30 场景有 IG 恒定区基因时可用）
标记基因主要依据：Zheng 2021 Science（泛癌 T）、Chu 2023 Nat Med（TSTR 热休克）、Kotliar 2025 Nat Methods（TCAT）、
Ma 2024 Science / Yang 2024 Cell（泛癌 B：GC、EF、AtM/TAAB）、O'Flanagan 2019 Genome Biol（解离应激）、
Lowery 2022 Science / Liu 2022 Nat Cancer（肿瘤反应性 CXCL13+）。基因的取舍是 Claude 的选择。
"""

SETS = {
    # ---------------- T / NK ----------------
    "T_naive_CM":        ("identity", "Zheng2021 naive/Tcm", "CCR7 SELL TCF7 LEF1 IL7R CD27 CD28 LTB MAL NOSIP"),
    "CD4_lineage":       ("identity", "经典标记", "CD4 CD40LG IL7R ANXA1 TNFRSF25"),
    "CD8_lineage":       ("identity", "经典标记", "CD8A CD8B"),
    "CD8_effector_cyto": ("state", "Zheng2021 Temra/Tem", "GZMB GZMH GZMA PRF1 NKG7 GNLY CST7 FGFBP2 CX3CR1 KLRG1 ADGRG1 ASSL1"),
    "CD8_GZMK_Tem":      ("state", "Zheng2021 GZMK+ Tem", "GZMK CXCR4 CXCR3 EOMES CD74 DUSP2 ITM2C CCL4 CCL3 PIK3R1"),
    "Tex_tumor_reactive":("state", "Zheng2021 Tex; Lowery2022; Liu2022", "PDCD1 HAVCR2 LAG3 TIGIT TOX ENTPD1 LAYN CXCL13 CD38 PHLDA1 SNX9 RBPJ"),
    "TRM":               ("state", "Zheng2021 Trm", "ITGAE CXCR6 ZNF683 CD69 RGS1 ITGA1 CD101 XCL1"),
    "Treg":              ("identity", "Zheng2021 Treg", "FOXP3 IL2RA CTLA4 TNFRSF4 TNFRSF18 IKZF2 BATF CCR8 IL1R2 TNFRSF9"),
    "Tfh_CXCL13_CD4":    ("state", "Zheng2021 Tfh/Th1-like", "CXCL13 CXCR5 TOX2 ICOS MAF IL21 BTLA CD200 SH2D1A PDCD1"),
    "Type17_MAIT":       ("identity", "Zheng2021 Th17 / MAIT", "RORC KLRB1 CCR6 IL23R IL17A IL17F SLC4A10 ZBTB16 CEBPD IL4I1"),
    "NK":                ("identity", "经典标记", "NCAM1 KLRD1 KLRF1 FCGR3A NCR1 TYROBP FCER1G SH2D1B KIR2DL1 KIR3DL1"),
    "gdT":               ("identity", "经典标记（g30 才有 TRDC/TRGC）", "TRDC TRGC1 TRGC2 KLRC1 KLRC2"),
    "TCR_activation":    ("activity", "TCAT 激活类 GEP；经典早期激活基因", "NR4A1 NR4A2 NR4A3 EGR2 EGR3 TNF IFNG CRTAM TNFRSF9 IRF4 CD69"),
    # ---------------- B / 浆细胞 ----------------
    "B_lineage":         ("identity", "经典标记", "MS4A1 CD79A CD79B CD19 BANK1 CD22 PAX5"),
    "B_naive":           ("state", "Ma2024 / Yang2024 naive B", "TCL1A FCER2 IL4R YBX3 BACH2 PLPP5 IGHD"),
    "B_memory":          ("state", "Ma2024 / Yang2024 memory B", "CD27 TNFRSF13B AIM2 ITGB1 GPR183 SCIMP"),
    "B_atypical_TAAB":   ("state", "Ma2024 AtM; Yang2024 TAAB", "FCRL4 FCRL5 ITGAX TBX21 ZEB2 FGR SOX5 CD86 CIB1 HCK"),
    "B_GC":              ("state", "Ma2024 GC-like", "RGS13 LMO2 MME AICDA BCL6 SERPINA9 ELL3 GCSAM S1PR2 MYBL1 MEF2B"),
    "B_activated":       ("activity", "Ma2024 激活 B", "CD83 NFKBID MYC CCL3 CCL4 CD69 NR4A1"),
    "Plasma_ASC":        ("identity", "Ma2024 / Fitzsimons2024 ASC", "JCHAIN MZB1 XBP1 PRDM1 SDC1 TNFRSF17 DERL3 FKBP11 SSR4 TXNDC5"),
    "Isotype_IgA":       ("isotype", "g30：IG 恒定区", "IGHA1 IGHA2"),
    "Isotype_IgG":       ("isotype", "g30：IG 恒定区", "IGHG1 IGHG2 IGHG3 IGHG4"),
    "Isotype_IgM_IgD":   ("isotype", "g30：IG 恒定区", "IGHM IGHD"),
    # ---------------- 两种细胞共有的活动程序 ----------------
    "IFN_ISG":           ("activity", "I 型干扰素刺激基因", "ISG15 IFI6 IFI44L IFIT1 IFIT2 IFIT3 MX1 OAS1 RSAD2 STAT1 IFI27 XAF1"),
    "Proliferation":     ("activity", "Tirosh2016 S/G2M", "MKI67 TOP2A CENPF NUSAP1 TYMS UBE2C BIRC5 CDK1 STMN1 HMGB2 PCLAF TUBB"),
    "Heat_shock_TSTR":   ("activity", "Chu2023 TSTR", "HSPA1A HSPA1B HSPA6 DNAJB1 HSPH1 HSP90AA1 HSPD1 HSPE1 BAG3 DNAJA1 HSPA8"),
    "IEG_dissociation":  ("activity", "O'Flanagan2019 解离应激核心", "FOS FOSB JUN JUNB JUND EGR1 ATF3 IER2 IER3 DUSP1 ZFP36 KLF6"),
    "MHC_II":            ("activity", "活化 T / B 的抗原呈递", "HLA-DRA HLA-DRB1 HLA-DQA1 HLA-DQB1 HLA-DPA1 HLA-DPB1 CD74 HLA-DMA HLA-DMB"),
    # ---------------- 技术与污染 ----------------
    "High_abundance":    ("technical", "高丰度管家基因（未加权 Frobenius 常见）", "EEF1A1 TPT1 FTH1 FTL ACTB B2M TMSB4X TMSB10 MALAT1 NEAT1 EEF1G GAPDH PTMA MYL6"),
    "Myeloid_contam":    ("contamination", "髓系标记", "LYZ CST3 S100A8 S100A9 AIF1 CD68 C1QA C1QB FCN1 CD14 APOE LST1"),
    "T_contam_in_B":     ("contamination", "T 细胞标记（在 B 场景里算污染）", "CD3D CD3E CD3G CD2 IL7R TRAC TRBC2 CD247"),
    "B_contam_in_T":     ("contamination", "B 细胞标记（在 T 场景里算污染）", "MS4A1 CD79A CD79B BANK1 CD19 IGKC IGHM"),
    "Plasma_contam_in_T":("contamination", "浆细胞标记（在 T 场景里算污染）", "JCHAIN MZB1 IGKC IGHG1 IGHA1 XBP1"),
    "Epithelial_contam": ("contamination", "上皮 / 肿瘤", "KRT8 KRT18 KRT19 EPCAM TFF3 KRT7 CLDN4"),
    "Stromal_contam":    ("contamination", "成纤维 / 内皮", "COL1A1 COL1A2 COL3A1 DCN LUM PECAM1 VWF SPARC"),
    "Platelet_RBC":      ("contamination", "血小板 / 红细胞", "PPBP PF4 HBB HBA1 HBA2 GP9"),
}
# 在某场景里"不该出现"的集合按场景改成 contamination 看待：T 场景中的 B/浆细胞身份集合、B 场景中的 T/NK 身份集合
ONLY_IN = {
    "tnk": {"B_lineage", "B_naive", "B_memory", "B_atypical_TAAB", "B_GC", "B_activated", "Plasma_ASC",
            "Isotype_IgA", "Isotype_IgG", "Isotype_IgM_IgD", "T_contam_in_B"},
    "b": {"T_naive_CM", "CD4_lineage", "CD8_lineage", "CD8_effector_cyto", "CD8_GZMK_Tem", "Tex_tumor_reactive", "TRM",
          "Treg", "Tfh_CXCL13_CD4", "Type17_MAIT", "NK", "gdT", "TCR_activation", "B_contam_in_T", "Plasma_contam_in_T"},
}


def sets_for(compartment):
    """compartment = 'tnk' 或 'b'。返回 {名字: (类别, 依据, [基因])}，去掉对该区室不适用的集合。"""
    skip = ONLY_IN[compartment]
    return {k: (c, src, g.split()) for k, (c, src, g) in SETS.items() if k not in skip}
