# 项目需求整理：肥胖中脂肪细胞分化关键基因及调控机制

- 项目编号：单细胞+转录组诊断
- 研究主题：基于转录组、单细胞数据以及 hdWGCNA 分析，探究肥胖中与脂肪细胞分化相关的关键基因及潜在调控机制
- 数据来源：GEO（https://www.ncbi.nlm.nih.gov/geo/）

## 1. 项目目标

1. 基于单细胞数据 hdWGCNA 与 bulk 转录组差异分析筛选候选基因（与肥胖 + 脂肪细胞分化相关）。
2. 通过机器学习、ROC 与表达差异进一步筛选关键基因（建议 2–5 个）。
3. 通过 GSEA 与免疫浸润分析理解关键基因相关通路与免疫微环境。
4. 通过染色体定位、亚细胞定位、GeneMANIA、转录因子预测、ceRNA 网络、药物预测与分子对接等解析潜在调控机制并提出治疗策略线索。
5. 在单细胞层面分析关键基因表达分布，并结合拟时序、转录调控（SCENIC）与细胞周期分析探索动态轨迹与调控网络。

## 2. 数据集与分组（按方案说明）

| 类别 | 数据集 | 样本/对比 | 平台 | 用途 | 备注 |
|---|---|---:|---|---|---|
| 单细胞 | GSE155960 | 3 肥胖 vs 3 正常（脂肪组织） | GPL24676 | 单细胞处理、注释、关键细胞、hdWGCNA、通讯、关键基因单细胞验证等 | 方案备注：剔除 CD45+ 样本（数量以实际下载为准） |
| 训练集 1 | GSE25401 | 30 肥胖 vs 26 正常（脂肪组织） | GPL6244 | DEGs1、机器学习、ROC、GSEA、免疫浸润等 | 样本数量以实际下载为准 |
| 训练集 2 | GSE249195 | Day14 成熟脂肪细胞 4 vs Day0 前脂肪细胞 4 | GPL24676 | DEGs2、与 hub/DEGs 交集得到候选基因 | 方案备注：剔除 Day1/2/4/7（数量以实际下载为准） |
| 验证集 | GSE110729 | 13 肥胖 vs 15 正常（脂肪组织） | GPL11154 | 关键基因表达与 ROC 外部验证 | 样本数量以实际下载为准 |

## 3. 分析范围与产出要求（按步骤）

> 说明：方案中未要求展示的图表需放入补充材料；各阈值/参数若“结果不好”允许按方案提示在合理范围内调整。

### 3.1 单细胞测序数据处理（GSE155960）

- 工具/方法：Seurat（Read10X、CreateSeuratObject、NormalizeData 等）
- 质控建议：
  - 保留在 >3 个细胞中表达的基因
  - 细胞基因数：200–4000
  - 线粒体比例：<15%
  - 总表达量（counts）：<10000
- 高变基因：FindVariableFeatures（vst），默认取 Top 3000（可调）
- 降维/聚类：
  - ScaleData → PCA（JackStraw/ElbowPlot 选 Top PC，P<0.05）
  - FindNeighbors/FindClusters（resolution=1，可在 0.1–1 调整）
  - RunUMAP（必要时可替换 t-SNE）
- 主要输出：Fig.1a（质控前后）、Fig.1b（高变基因）、Fig.1c（PCA+碎石图）、Fig.1d（UMAP 聚类）

### 3.2 细胞注释（GSE155960）

- FindAllMarkers 参数建议：min.pct=0.25，logfc.threshold=0.25，test.use="auc"（可调）
- 注释依据：marker 基因 + 文献（PMID:33907320）为主，SingleR 为辅；参考 HumanPrimaryCellAtlasData、BlueprintEncodeData、ImmuneCellExpressionData、CellMarker
- 主要输出：Fig.2（细胞类型 UMAP + 代表性 marker 表达）

### 3.3 筛选关键细胞（GSE155960）

- 差异细胞：Wilcoxon 检验（肥胖 vs 正常，P<0.05）
- 关键细胞选择：从差异细胞中选择 1–3 个（方案备注：重点关注脂肪细胞/相关细胞）
- 功能富集：ReactomeGSA `analyze_sc_clusters`（P<0.05，展示 Top10 可调）
- 主要输出：Fig.3a（差异细胞比较）、Fig.3b（组间差异细胞）、Fig.3c（关键细胞富集）

### 3.4 hdWGCNA（GSE155960，基于关键细胞）

- 构建对象：`setupForWGCNA`（fraction=0.05；至少 5% 细胞表达的基因）
- Metacells：`MetacellsByGroups`（默认 k=25，max_shared=10）
- 软阈值：`TestSoftPowers`/`PlotSoftPowers`（R²≈0.8 且曲线趋稳原则）
- 构网与模块：`ConstructNetwork`/`PlotDendrogram`
- hub 基因：
  - 计算 ME：`ModuleEigengenes`（并做 UMAP 可视化）
  - 计算 kME：`ModuleConnectivity`；每模块按 kME 取 Top25 为 hub（可调）
  - hub 表达与模块得分：`pheatmap`
- 模块相关与组间模式：`ModuleCorrelogram` + `corrplot`（|cor|>0.3 且 P<0.05）
- 主要输出：Fig.4a–4f（软阈值、树状图、ME/hub、hub 表达、模块得分、模块相关与组间表达模式）

### 3.5 脂肪细胞模块 hub 基因富集（GSE155960）

- GO/KEGG：clusterProfiler（adj.P<0.05；必要时可放宽至 P<0.05）
- 展示：circlize；一般 GO Top10、KEGG Top10（可调）
- 主要输出：Fig.5（hub 基因 GO/KEGG）

### 3.6 细胞通讯（GSE155960）

- 方法：CellChat（identifOverExpressedInteractions、computeCommunProb、computeCommunProbPathway）
- 筛选阈值：P<0.05，log2mean(分子1&2) ≥ 0.1
- 展示：RCircos（通讯网络）、组间成对互作数量、配体-受体气泡图（肥胖/正常分别出图）
- 主要输出：通讯网络与差异图（Fig.6a–6c）、Table 1（通讯统计）
- 关注点：以脂肪细胞为重点，追溯“哪些细胞信号通路激活脂肪细胞”

### 3.7 DEGs 获取（GSE25401、GSE249195）

- GSE25401：limma（肥胖 vs 正常），阈值 |log2FC|>1 且 adj.P.Value<0.05（最低可放宽至 P<0.05 且 |log2FC|>0.5）
- GSE249195：DESeq2（成熟脂肪细胞 vs 前脂肪细胞），阈值同上（可按方案调整）
- 展示：火山图 + 热图圈图（circos.heatmap）
- 主要输出：Fig.7A–D（DEGs1/DEGs2 展示）

### 3.8 候选基因获取（hub ∩ DEGs1 ∩ DEGs2）

- Venn 交集得到候选基因（若无交集，按方案提示调整 DEGs 阈值；仍无则需回到方案重新评估）
- 候选基因相关性展示：psych（|cor|>0.3 且 P<0.05），corrplot
- 主要输出：Fig.8a（Venn）、Fig.8b（相关性）

### 3.9 候选基因功能与通路富集（GO/KEGG/Reactome）

- GO/KEGG：clusterProfiler；Reactome：https://reactome.org/
- 显著性：adj.P.Value<0.05（必要时可放宽至 P<0.05）
- 展示：GO/KEGG 点图、条形图/热图圈图；Reactome 通路图（Top10 可调）
- 主要输出：Fig.9A–E

### 3.10 PPI 蛋白互作网络（候选基因）

- STRING：www.string-db.org（interaction score>0.4；阈值可在 0.15–0.9 调整）
- Cytoscape 可视化；该步骤不做基因筛选（以展示互作为主）
- 主要输出：Fig.10

### 3.11 机器学习筛选候选关键基因（GSE25401）

- Random Forest：randomForest（树=500；mtry=√基因数），importance+varImpPlot；rfcv 10-fold 递归特征消除（错误率最小）
- SVM-RFE：e1071（RBF，10-fold），按最小错误率保留特征基因
- LASSO：glmnet `cv.glmnet`（10-fold，lambda=lambda.min；保留系数≠0）
- XGBoost：xgboost（max_depth=6，eta=0.1，nrounds=20；取重要性 Top10）
- 四模型取交集得到候选关键基因；若取不到交集，可按方案提示改用其中三种算法；Venn 图需包含百分比
- 主要输出：Fig.11a–11e

### 3.12 ROC + 表达分析筛选关键基因（GSE25401、GSE110729）

- ROC：pROC；AUC>0.7（阈值可调但不低于 0.7，避免 AUC=1 的过拟合）
- 表达：Wilcoxon 秩和检验（P<0.05），ggplot2；选择训练集+验证集均显著且趋势一致的基因作为关键基因（建议 2–5 个；少于 2 个需考虑调整数据集）
- 主要输出：Fig.12A（ROC）、Fig.12B（表达差异）
- ✅ 本项目最终关键基因（Fig12 输出，`results/data/Fig12_final_key_genes.csv`）：CCN2、CD248、ASPN

### 3.13 单基因 GSEA（GSE25401）

- 基因集：MsigDB `c2.cp.kegg.v2022.1.Hs.symbols.gmt`
- 排序：关键基因 vs 其余基因 Spearman 相关（psych）
- 富集：clusterProfiler（|NES|>1，FDR<0.25，P<0.05）；按 |NES| 展示 Top10（可调）
- 主要输出：Fig.13
- ✅ 已完成（脚本与结果文件）
  - 脚本：`scripts/12_single_gene_gsea_fig13.R`
  - 图：
    - `results/figures/Fig13_single_gene_GSEA.png`
    - `results/figures/Fig13_single_gene_GSEA.pdf`
  - 全量结果表：
    - `results/data/Fig13_CCN2_GSEA_full.csv`
    - `results/data/Fig13_CD248_GSEA_full.csv`
    - `results/data/Fig13_ASPN_GSEA_full.csv`

### 3.14 免疫浸润（GSE25401）

- 浸润评估：GSVA 的 ssGSEA（28 种免疫细胞），展示肥胖 vs 正常（Fig.14A）
- 差异免疫细胞：Wilcoxon（P<0.05）（Fig.14B）
- 相关性：
  - 差异免疫细胞之间：Spearman（|cor|>0.3 且 P<0.05），pheatmap（Fig.14C）
  - 关键基因 vs 差异免疫细胞：Spearman（同阈值），ggplot（Fig.14D）
- 备选算法：若 ssGSEA 表现不佳，可替换 CIBERSORT、ImmuCellAI 等（按实际情况选）
- ✅ 已完成（脚本与结果文件）
  - 脚本：`scripts/13_immune_infiltration_fig14.R`
  - 图：
    - `results/figures/Fig14A_ssGSEA_heatmap.png`
    - `results/figures/Fig14A_ssGSEA_heatmap.pdf`
    - `results/figures/Fig14B_differential_immune_cells.png`
    - `results/figures/Fig14B_differential_immune_cells.pdf`
    - `results/figures/Fig14C_immune_cell_correlation.png`
    - `results/figures/Fig14C_immune_cell_correlation.pdf`
    - `results/figures/Fig14D_keygene_immune_correlation.png`
    - `results/figures/Fig14D_keygene_immune_correlation.pdf`
  - 数据：
    - `results/data/Fig14_ssGSEA_scores.csv`
    - `results/data/Fig14_differential_immune_cells.csv`
    - `results/data/Fig14_keygene_immune_correlations.csv`

### 3.15 染色体定位（关键基因）

- RCircos 可视化关键基因在染色体分布
- 主要输出：Fig.15

### 3.16 转录因子预测（关键基因）

- NetworkAnalyst + JASPAR（https://www.networkanalyst.ca），构建 mRNA–TF 网络；Cytoscape 可视化
- 可选：节点过多时筛 degree≥5；备选数据库 ChIPBase（https://rnasysu.com/chipbase3/index.php）
- 主要输出：Fig.16
- ✅ 已完成（可复现替代方案）
  - 脚本：`scripts/14_tf_network_fig16.R`
  - 方法：使用 Enrichr 的 JASPAR 系列 TF 库（自动优先 JASPAR2024/2022/2020/2016；若不可用则回退到 ChEA_2022）构建 TF–mRNA 网络
  - 图：
    - `results/figures/Fig16_TF_network.png`
    - `results/figures/Fig16_TF_network.pdf`
  - 表：
    - `results/data/Fig16_TF_enrichment_raw.csv`
  - Cytoscape：
    - `results/data/Fig16_TF_gene_edges.csv`
    - `results/data/Fig16_TF_nodes.csv`
  - 说明：原方案 NetworkAnalyst+JASPAR 为网页手工流程；此处提供自动化实现用于复现实验与交付

### 3.17 lncRNA–miRNA–mRNA 调控网络（关键基因）

- miRNA 预测：miRTarBase + miRDB + TargetScan（三库交集；备选 CoGeMiR）
- lncRNA 预测：StarBase（备选 LncACTdb 或 miRcode）
- Cytoscape 构建/可视化 ceRNA 网络
- 主要输出：Fig.17
- ✅ 已完成（ceRNA 网络）
  - 脚本：`scripts/15_ceRNA_network_fig17.R`
  - miRNA：multiMiR（miRTarBase validated + miRDB/TargetScan predicted），优先三库交集；为空则降级到 miRDB∩TargetScan；仍为空则 miRTarBase-only
  - lncRNA：ENCORI/StarBase API（geneType=lncRNA，assembly=hg38；hg19 在接口端返回错误）
  - 图：
    - `results/figures/Fig17_ceRNA_network.png`
    - `results/figures/Fig17_ceRNA_network.pdf`
  - Cytoscape：
    - `results/data/Fig17_ceRNA_edges.csv`
    - `results/data/Fig17_ceRNA_nodes.csv`
  - 中间边表：
    - `results/data/Fig17_miRNA_mRNA_edges.csv`
    - `results/data/Fig17_lncRNA_miRNA_edges.csv`
  - miRNA 选择摘要：
    - `results/data/Fig17_miRNA_selection_summary.csv`（CD248 由于 predicted 缺失，使用 miRTarBase-only fallback）
  - 复现性：multiMiR cutoffs 缓存于 `results/data/multiMiR_cache/multimir_cutoffs_2.4.rda`，避免远程获取不稳定

### 3.18 亚细胞定位 + GeneMANIA（关键基因）

- 亚细胞定位：mRNALocator（http://bio-bigdata.cn/mRNALocator）；并从 NCBI 下载关键基因蛋白序列
- 互作关系：GeneMANIA（https://genemania.org/）
- 主要输出：Fig.18A（定位）、Fig.18B（关系网络）
- ✅ 已完成（含替代方案）
  - 脚本：`scripts/16_subcellular_genemania_fig18.R`
  - 亚细胞定位：mRNALocator 网站不可用时，改用 UniProt REST `cc_subcellular_location`
    - 输出：`results/data/Fig18A_uniprot_subcellular_location.csv`
  - 蛋白序列：UniProt FASTA 导出至 `results/data/Fig18_protein_sequences/`
    - 示例：`results/data/Fig18_protein_sequences/CCN2_P29279.fasta`
    - 示例：`results/data/Fig18_protein_sequences/CD248_Q9HCU0.fasta`
    - 示例：`results/data/Fig18_protein_sequences/ASPN_Q9BXN1.fasta`
  - 互作网络：GeneMANIA 无稳定 API 时，改用 STRING expanded network（add_nodes=10）作为替代
    - 输出：`results/data/Fig18B_STRING_edges.csv`
    - 输出：`results/data/Fig18B_STRING_nodes.csv`
  - 图：
    - `results/figures/Fig18A_subcellular_localization.png`
    - `results/figures/Fig18A_subcellular_localization.pdf`
    - `results/figures/Fig18B_interaction_network.png`
    - `results/figures/Fig18B_interaction_network.pdf`
  - 关键定位结果（UniProt）：CCN2/ASPN 为 Extracellular/Secreted；CD248 为 Membrane

### 3.19 药物预测 + 分子对接（关键基因）

- 药物预测：DSigDB（https://dsigdb.tanlab.org/DSigDBv1.0/；备选 DrugBank），Cytoscape 绘制 mRNA–药物网络（Fig.19A）
- 分子对接：AutoDock（每个关键基因选 Top1 药物进入对接；小分子来自 PubChem；蛋白结构来自 UniProt/PDB）
- 对接判定：结合能 < -5 kcal/mol 一般认为对接结果良好；PyMol 可视化（Fig.19B）
- 主要输出：Fig.19A、Fig.19B、Table 2（对接评分表）
- ✅ 已完成（药物预测 + 分子对接）
  - 药物预测脚本：`scripts/17_drug_prediction_fig19.R`（Enrichr/DSigDB）
  - 结果：
    - 图：`results/figures/Fig19A_gene_drug_network.png`
    - 图：`results/figures/Fig19A_gene_drug_network.pdf`
    - 原始富集表：`results/data/Fig19_DSigDB_enrichment_raw.csv`
    - Cytoscape：`results/data/Fig19_gene_drug_edges.csv`
    - Cytoscape：`results/data/Fig19_gene_drug_nodes.csv`
    - 每基因 Top1 药物（用于对接）：`results/data/Fig19_selected_drugs_per_gene.csv`
      - CCN2 → ursodiol（因 DSigDB 无该基因 overlap，采用全局 Top term fallback）
      - CD248 → ursodiol
      - ASPN → testosterone enanthate
  - 对接脚本：`scripts/18_docking_fig19B_table2.R`
    - 蛋白结构：AlphaFold DB API（按 UniProt accession 获取 `pdbUrl`），小分子：PubChem（CID→3D SDF）
    - 工具：AutoDock Vina（apt 版 autodock-vina，v1.2.3）+ OpenBabel（受体以 rigid PDBQT 生成：`obabel -xr`）
    - 图：
      - `results/figures/Fig19B_docking_scores.png`
      - `results/figures/Fig19B_docking_scores.pdf`
    - 对接输出目录：`results/data/Fig19_docking/<GENE>/`
    - Table 2：`results/data/Table2_docking_scores.csv`（结合能均 < -5 kcal/mol）
      - CCN2–ursodiol（CID 31401）：-6.329 kcal/mol
      - CD248–ursodiol（CID 31401）：-7.408 kcal/mol
      - ASPN–testosterone enanthate（CID 9416）：-7.007 kcal/mol

### 3.20 关键基因在单细胞中表达分布（GSE155960）

- UMAP 展示关键基因表达（整体 + 各细胞类型表达水平）
- 主要输出：Fig.20

### 3.21 拟时序分析（GSE155960，脂肪细胞相关亚群）

- 对脂肪细胞二次降维聚类并重新注释亚群
- Monocle2 构建分化轨迹（关注前脂肪细胞 → 成熟脂肪细胞）
- 主要输出：Fig.21a（轨迹）、Fig.21b（关键基因沿轨迹表达变化）

### 3.22 细胞周期分析（GSE155960）

- Seurat `CellCycleScoring`（G1/S/G2M），以 UMAP+柱状图展示比例
- 主要输出：Fig.22

### 3.23 转录调控分析（SCENIC，GSE155960）

- 共表达网络：GENIE3（随机森林；IM<0.005 删除；模块基因数 <50 删除；IM 最低阈值可到 0.001）
- motif/靶基因：RcisTarget 验证并得到 regulons
- regulon 活性：`runSCENIC_3_scoreCells`；关键 TF 判定 P<0.01（最低可放宽至 P<0.05）
- 可视化：TF 富集、热图、Top5 TF 评分、TF 网络（Cytoscape）、motif 碱基分布（JASPAR）
- 主要输出：Fig.23A–E

## 4. 交付物与验收口径（从方案输出反推）

- 必交图表：Fig.1–Fig.23；Table 1（细胞通讯统计）；Table 2（分子对接评分）
- 建议交付清单（结果文件级）：
  - 单细胞：质控/聚类/注释结果、关键细胞清单、hdWGCNA 模块与 hub 基因列表、通讯结果（含差异通讯）、拟时序/细胞周期/SCENIC 结果
  - bulk：DEGs1/DEGs2 列表、候选基因列表、富集结果表（GO/KEGG/Reactome）、PPI 网络结果
  - 模型：各算法特征基因、交集候选关键基因、ROC/AUC 指标、最终关键基因（2–5 个）
  - 机制：TF 网络、ceRNA 网络、亚细胞定位与 GeneMANIA 网络、药物网络与对接结果（含 Table 2）
- 补充材料：方案中未要求展示但分析产生的中间图表（例如更多 QC/参数对比/完整富集列表等）

## 5. 可选延伸（方案“后续研究延伸”）

- 临床样本验证：RT-PCR + Western blot（肥胖 vs 对照）验证关键基因 mRNA/蛋白表达趋势
- 动物实验验证（示例方案）：26 周龄雄性 C57BL/6，高脂饲料 20 周建立肥胖模型（体重约 41.1–41.7 g）；取腹股沟皮下脂肪，液氮速冻后提取 RNA/蛋白，RT-PCR/WB 检测

## 6. 待确认项（影响执行与验收）

1. 关键细胞最终选取的细胞类型与数量（1–3 个），是否以脂肪细胞为唯一重点。
2. 各数据集最终纳入样本数（含“剔除样本”后的实际数量）与临床信息可用性（尤其 GSE25401）。
3. 关键基因数量目标（默认建议 2–5 个）与是否允许按阈值调整策略进行补救。
