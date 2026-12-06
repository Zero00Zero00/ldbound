# U3 数据与模型身份核查

2026-12-05 · V2.2 U3a/b

| 可核对象 | 已核结论 | 匹配条件或证据范围 |
|---|---|---|
| OneK1K GSE196829 阵列记录 | 1,104 条，1,085 条含正式的 `individual id`，19 条仅有标题标签。SOFT 两种标签合计 1,104 个不同文本标识。 | 记录数、标签数和独立供体数有不同含义。 |
| OneK1K RNA/图谱发布 | 75 个池的条形码分配得到 981 个供体标签。与 CELLxGENE H5AD 的 981 个标签全部一致。经 GEO SOFT 的共同研究 ID，981 个标签均能连接阵列记录。 | CELLxGENE 当前图谱有 1,248,980 个细胞，本体标记 naive B 的供体为 980。公开版本与原模型的分析样本仍有一条记录差，B IN 原始聚类需要模型级核对。 |
| OneK1K 发布统计 | 20 个目标基因共 4,023 行满足原归档的基本 genotyped round 1 筛选，Spearman S 与 ρ 一致指向 982 个观测。 | 公开关联表给出检验行数及统计量，缺模型所用原始样本表、最终剂量、残差和协变量。 |
| OneK1K 归档分析输入 | 同样本数 982 被用作 SuSiE 中的 n。参照 LD 来自 BAF 派生剂量、编定质量阈值、均值填补和普通 Pearson 相关。2,222 条变异输入中 2,204 条仅依赖公开 Z、EAF 与顺序即有唯一原标签。 | 归档给出 cohort-derived genotype reference comparison。目标有效矩须另行构建及验证。 |
| MDD 原始发布 | iPSYCH 2023 欧洲祖源版，源文件 MD5 `43a855b2d997a375a76c0da82351a70a` 与官方一致。 | 发布是排除 23andMe 且替换 Howard 汇总相关组成部分的 MDD meta-analysis。iPSYCH 要求不得公开转存原始结果文件。 |
| MDD 模型输入 | 20×200 个 SNP 按 GRCh38 位置、等位基因、方向和顺序逐一重放。归档 R 对 503 人 EUR 重建最大差 2.98×10⁻⁸。 | N 采用每窗 `2×Neff_half` 中位数，20 窗均 783,651。meta 逐祖源/队列标记相关及加权协方差未提供。 |

OneK1K 复原请求可以限定为 B IN round 1 的三个预选基因。获取发表分析的供体/样本映射、实际变异剂量编码、每 SNP 缺失、表达残差或 pseudobulk 矩阵和回归协变量，按作者代码复算发布 ρ、P 和 S，再明确该秩相关模型适用的 LD 或得分协方差。若用可得数据建立新线性模型，模型标签应随该新分析单列。

HPC 中间文件以项目标签连接，不含向其他来源追查真实身份的步骤。本地保留聚合核验、派生区段结果和可复现脚本。参考 [OneK1K 作者代码](https://github.com/powellgenomicslab/onek1k_phase1) · [OneK1K 条款](https://onek1k.org/terms/) · [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE196830) · [CELLxGENE](https://cellxgene.cziscience.com/collections/dde06e0f-ab3b-46be-96a2-a8082383c4a1) · [iPSYCH](https://ipsych.dk/en/research/downloads)。

## 阵列实证核查

1,104 条阵列样本 ID 与 GEO 标题及记录顺序逐条对应。981 个公开 RNA 供体全部能链接到具体阵列记录。2,957 个指纹标记按每对至少 2,300 个可比调用筛查，99%、99.5%、99.9%、100% 一致率分别得到 23、22、17、13 对，不足以确认一份固定的重复剔除名单。10 个变异身份完全可追的基因精确重放归档阵列 R。981 个可链接供体重建的普通基因型 LD 只用于参考敏感性。详见 [阵列指纹](../Source_Data/onek1k_array_audit.json) · [供体连接总计](../Source_Data/onek1k_crosswalk_checks.json) · [参考矩阵比较](../Source_Data/onek1k_candidate_reference_sensitivity.json)。

