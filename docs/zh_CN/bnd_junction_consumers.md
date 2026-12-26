# 双端断点的注释与复核

RC6 可在独立目录核查 BND 本地索引与还原结果。分析时保留原生 VCF，配对候选另行复核。[操作示例](reproduction_t4.md)

[English](../bnd_junction_consumers.md)

显式选择原生 VCF 或 BND 派生表示。消费者按断点两端读取已核对的参考区域及候选身份，标明可处理和未处理的记录。准备好的候选仅用于对应注释或复核，每个后端仍须部署并测试。

[完整参数、配置和边界](../bnd_junction_consumers.md)

---

[RC6 发行与升级](rc6.md) · [中文文档目录](index.md)
