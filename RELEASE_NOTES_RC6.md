# HiFiVar 0.1.0rc6

[English installation](https://github.com/lg10is1/hifivar/blob/v0.1.0-rc6/docs/installation.md) · [中文安装](https://github.com/lg10is1/hifivar/blob/v0.1.0-rc6/docs/zh_CN/installation.md) · [English documentation](https://github.com/lg10is1/hifivar/blob/v0.1.0-rc6/docs/index.md) · [中文文档](https://github.com/lg10is1/hifivar/blob/v0.1.0-rc6/docs/zh_CN/index.md)

## What changed

* Real runs check Snakemake with the active interpreter before starting alignment. Raw-input planning remains available without the engine.
* The launcher resolves FASTA and FASTQ aliases consistently. The FASTA link and target must share the same adjacent .fai file.
* An optional module checks the local index and reversible representation of Jasmine BND records. It keeps native IDs and reports candidate links separately. The default calling and merging rules are unchanged.
* Windows tests read UTF-8 explicitly. Git preserves the exact archived CMRG benchmark bytes.

Verify both archives with SHA256SUMS and install the wheel with the workflow extra in a new Linux environment. External callers, containers, references and indexes are provisioned separately. Use a fresh run directory after upgrading. For BND checks see the [RC6 guide](https://github.com/lg10is1/hifivar/blob/v0.1.0-rc6/docs/rc6.md).

## 本次更新

* 正式运行时先用当前解释器检查 Snakemake，再启动比对。仅生成原始输入计划时无需工作流引擎。
* 统一参考 FASTA 和 FASTQ 链接与真实路径。FASTA 链接和目标旁的 .fai 须指向同一文件。
* 新增独立的 Jasmine BND 本地索引与记录还原检查。保留原生标识，配对候选单列。默认变异检测和合并规则保持不变。
* 修正 Windows 测试读取中文路径的编码问题，保留历史 CMRG 表的原始字节。

请用 SHA256SUMS 核验 wheel 和源码包，在新的 Linux 环境安装带 workflow 依赖的 wheel。调用器、镜像、参考与索引需另行准备。升级后请新建运行目录。[RC6 使用说明](https://github.com/lg10is1/hifivar/blob/v0.1.0-rc6/docs/zh_CN/rc6.md)列出升级方法及断点检查步骤。

Research prerelease · 科研预发布版
