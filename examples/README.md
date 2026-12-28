# Run the example datasets

From the directory containing `cli/`, choose a script. No network access or Python is needed. Bash, `find`, `cmp` and `mktemp` must be available. Install miniprot 0.18-r281 separately for the last example.

| Run | Read first | Expected result |
|---|---|---|
| `bash examples/01_UCE/run.sh` | [Flank lengths](01_UCE/expected/uce/uce_flanks.tsv) | One 662 bp contig with a 330 bp target and 171 bp and 161 bp flanks |
| `bash examples/02_Gene/run.sh` | [Family calls](02_Gene/expected/gene/gene/samples/1_Demo/family_calls.tsv) | One candidate for `gene1` |
| `bash examples/03_Exon_SCO/run.sh` | [Segments](03_Exon_SCO/expected/exon/exon/models/gene_segments.tsv) | Two 450 bp coding exons separated by a 100 bp intron. Both SCO modes recover 900 nt |

Each script prints its new output directory and compares the files under `expected/` against the corresponding run outputs. A mismatch returns a nonzero status and leaves the results available for inspection. Runtime logs and absolute paths are excluded. To choose a destination, pass a new directory name. Its parent must exist.

```bash
bash examples/01_UCE/run.sh my-uce
MINIPROT=/path/to/miniprot bash examples/03_Exon_SCO/run.sh my-exons
```

These small synthetic fixtures were generated from random DNA or coding sequences, with reverse-complement mates and uniform quality scores. They use one sample and one target per workflow. The UCE dataset contains 240 pairs of 125 bp reads. Gene and Exon each contain 500 pairs of 150 bp reads. Expected files come from the v1.8.3 Linux package with miniprot 0.18-r281. The examples check installation and output interpretation. They cannot estimate biological accuracy on real samples.

See [UCE](../docs/en/workflows/uce.md), [Gene](../docs/en/workflows/gene.md), [Exon](../docs/en/workflows/exon.md) and [SCO](../docs/en/workflows/sco.md) to use your own data.

<a id="zh"></a>
## 运行示例

在包含 `cli/` 的目录运行下列任一命令。示例需要 Bash、`find`、`cmp` 和 `mktemp`，无需联网或安装 Python。第三套还需 miniprot 0.18-r281，可通过 `MINIPROT` 指定可执行文件。

| 命令 | 核对内容 |
|---|---|
| `bash examples/01_UCE/run.sh` | 240 对 125 bp 读段。回收 662 bp 序列，其中靶标 330 bp，左右侧翼分别为 171 和 161 bp |
| `bash examples/02_Gene/run.sh` | 500 对 150 bp 读段。`gene1` 回收 1 条候选序列 |
| `bash examples/03_Exon_SCO/run.sh` | 500 对 150 bp 读段。两个 450 bp 编码外显子之间有一个 100 bp 内含子，两种 SCO 模式均回收 900 nt |

每套数据含一个样本和一个靶标，使用随机合成序列、反向互补的配对读段和统一质量值。预期文件来自 v1.8.3 Linux 正式包。脚本打印输出路径，逐字节比较 `expected/` 中的文件。失败时保留结果并返回非零状态。可在命令末尾指定新的输出目录，父目录需已存在。示例用于验证安装和学习结果解读，不能据此评估真实样本的回收准确性。

使用自己的数据时，参阅 [UCE](../docs/zh/workflows/uce.md)、[Gene](../docs/zh/workflows/gene.md)、[Exon](../docs/zh/workflows/exon.md) 和 [SCO](../docs/zh/workflows/sco.md)。
