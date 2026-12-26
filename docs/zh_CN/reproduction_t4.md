# RC6 复现检查与 BND 本地索引

[English](../reproduction_t4.md)

请先按[安装说明](installation.md)下载并核验 RC6 的全部文件。以下命令在下载目录中执行，CONFIG 应指向已修改的配置文件。请在新环境中操作。

~~~bash
WHEEL="$PWD/hifivar-0.1.0rc6-py3-none-any.whl"
python3.12 -m venv .venv-rc6
. .venv-rc6/bin/activate
python -m pip install "${WHEEL}[workflow]"
python -m pip check
python -I -B -m snakemake --version
hifivar --version
hifivar --config "$CONFIG" config validate
hifivar --config "$CONFIG" doctor
hifivar --config "$CONFIG" run --run-dir "$PWD/run-rc6"
~~~

按[安装指南](installation.md)另行准备外部工具和参考资源。实际运行前，启动器在同一解释器中检查工作流引擎，检查通过后开始比对。原始输入的试运行只生成比对计划。发行前在一台 Linux 主机上核查修订时采用 Snakemake 9.25.2 和与该主机兼容的 greenlet 3.5.5 缓存轮包。在其他环境需要重新核对二进制兼容性。

参考 FASTA 必须已建索引。若使用符号链接，链接名和真实路径旁的 .fai 必须指向**同一个文件**。若有两份独立索引，可直接填写真实 FASTA 路径。启动器在核对命令前统一路径。请保留命令校验，用新目录复现，避免沿用中断目录。

## 可选的 Jasmine 断点本地坐标检查

从独立回执取得原生 VCF 的 SHA256。在已有父目录下指定一个尚不存在的输出目录，使用装有 pysam 的解释器。此工具单独调用，不参与默认工作流的结果发布。

NATIVE 为原始 VCF 路径，EXPECTED_SHA256 为其已知摘要，FASTA 为参考路径，SAMPLE 为样本标识。按实际值设置这四个变量。

~~~bash
python -m pip install pysam==0.23.3
python -I -m hifivar.bnd_index_view --vcf "$NATIVE" --sha256 "$EXPECTED_SHA256" --reference "$FASTA" --sample "$SAMPLE" --out "$PWD/new-view"
~~~

成功退出后查看 summary.json，核对记录还原校验和本地索引命中数。派生 VCF 只对 BND 省去 END 与 SVLEN，并保存可恢复原始记录的对照表。原始记录、ID 和 MATEID 均保留。本地检查使用 CHROM 与 POS，虚拟坐标另行标记。PREFIX_CANDIDATE 表示补入来源编号前缀后找到唯一、互指且坐标和方向均相符的候选。mates.jsonl 以记录为单位，不能直接计为事件、改写原生配对或替代基准评估输入。原生 VCF 仍可能触发 END 警告。
