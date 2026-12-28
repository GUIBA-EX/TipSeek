# 安装 TipSeek

[English](../en/installation.md) · [工作流](index.md) · [常见问题](troubleshooting.md)

## Linux x86_64

从 [Releases](https://github.com/GUIBA-EX/TipSeek/releases) 下载与文档版本对应的 Linux 压缩包。解压后保持 `cli/` 和 `optional/` 并列。三套自动核对示例从 v1.8.4 系列开始随包提供。使用早期版本时，可在当前源码目录构建并运行随附的示例。

预编译包需要 glibc 2.39 或更高版本、libgcc 和 zlib。较旧的系统建议从源码编译。随包提供的 ISA-L 可在支持时加速 gzip 读取，设置 `TIPSEEK_DISABLE_ISAL=1` 可切换到回退实现。

## 从源码构建

安装 Git、[rustup](https://rustup.rs/)、C/C++ 编译器及 zlib 开发文件。Ubuntu 可安装 `build-essential` 和 `zlib1g-dev`。如需 ISA-L，先安装 `libisal-dev`。rustup 会选择 `rust-toolchain.toml` 指定的工具链。

```bash
git clone https://github.com/GUIBA-EX/TipSeek.git
cd TipSeek
cargo run --locked -p xtask -- build
cli/tipseek --version --verbose
bash examples/01_UCE/run.sh
```

复现实验时请在构建前切换到对应的发布标签。源码版支持逐条调用 miniprot，也可[构建可选批处理组件](../exon_ZH.md#可选的-miniprot-批处理)。

## 额外软件

| 任务 | 所需工具 |
|---|---|
| UCE 提取、Gene、Mito、RAD 和 TE | 使用 TipSeek 自带程序。参考文件要求见各工作流 |
| Exon 及 Exon/SCO 示例 | 批处理和示例逐字节核对使用 miniprot 0.18-r281。Exon 还支持[其他后端](../exon_ZH.md) |
| SCO 重建 | 保留 Exon 工程和读段存储。Sensitive 另需双端文库 |
| Profile 和 ITS2 | PATH 中需有 Themisto |
| Population | minibwa、samtools、bcftools 和 PLINK 1.9。ADMIXTURE 可选 |
| 比对及系统树 | 见[分阶段软件依赖](../../manual/ZH_CN/command_line.md) |

运行 TipSeek 无需 Python。[示例](../../examples/README.md#zh)使用 Bash，可选批处理组件的构建和发行包检查使用 Python。
