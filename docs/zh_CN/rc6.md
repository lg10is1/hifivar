# HiFiVar 0.1.0rc6 发行与升级指南

[English](../rc6.md) · [安装](installation.md) · [快速入门](quickstart.md) · [发布文件](https://github.com/lg10is1/hifivar/releases/tag/v0.1.0-rc6)

## 选择并核验安装包

标签为 v0.1.0-rc6，wheel 为 hifivar-0.1.0rc6-py3-none-any.whl，源码包为 hifivar-0.1.0rc6.tar.gz。请从同一预发布页下载两份安装包和 SHA256SUMS，在新目录按安装指南执行。版本命令应显示 **hifivar 0.1.0rc6**。保存安装包校验值、实际配置和各调用器版本。

基础安装支持配置检查。实际调用变异时请安装 workflow 扩展依赖。建议使用 Linux、Python 3.12 和 Snakemake 8 或 9。各分支的外部工具与数据单独部署。可选的断点检查依赖 pysam，可直接读取已有 VCF，无需更改默认合并流程或重新调用变异。

## 从 RC5 升级

1. 保留旧环境、输出目录、样本表、配置及运行记录。复核旧研究时请查看 [RC5 标签](https://github.com/lg10is1/hifivar/releases/tag/v0.1.0-rc5)与 [RC5 软件包身份](rc5_candidate.md)。
2. 在独立环境安装 RC6。检查版本、执行 pip check 并验证分析配置，使用新运行目录。如需重现历史结果，请使用当时的版本及依赖。
3. 确认真实参考文件是未压缩的 FASTA，FASTQ 目标文件具有支持的后缀。若使用参考序列链接，链接名旁的索引和真实 FASTA 旁的索引须指向同一文件。直接使用已建索引的真实路径可避免索引歧义。
4. 先运行一个小样本。检查样本身份和索引读取，在相同区间比较输出记录。不同环境中的耗时和压缩文件字节可能有差异。

## 如何判断检查结果

| 阶段 | 核查内容 | 遇到问题时 |
| --- | --- | --- |
| 工作流启动 | 当前 Python 解释器能运行 Snakemake | 在该环境重新安装带 workflow 扩展的同版 wheel |
| FASTA 链接 | 两个相邻索引路径指向同一文件 | 核实参考版本，改用真实且有索引的路径 |
| 原始输入预演 | RAW_INPUT_PLAN_ONLY 只覆盖比对计划 | 执行实际工作流以核验交接及调用器输出 |
| 可选 BND 检查 | 先核对记录摘要与本地索引命中，再审查配对分类 | 保留原始 VCF，核实摘要、参考及记录标识 |

[复现检查与 BND 示例](reproduction_t4.md)给出了操作步骤。本地命中按 CHROM 和 POS 定位记录。根据来源前缀推断的候选仍需复核。原生 VCF 可能继续出现警告，本地检索成功不能证明事件配对完整。

## 使用范围

RC6 沿用配置指定的支持门槛与调用器组合。已有研究指标仍对应各自执行时的软件和分母。默认流程未启用针对 Sawfish 的选择性增补。另见[功能说明](capabilities.md)、[已知局限](known_limitations.md)和[部署说明](deployment.md)。
