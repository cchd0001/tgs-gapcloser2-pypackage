# TGS-GapCloser2 Python Package

[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](LICENSE)

**用长读长填补 scaffold 的 N-gap。** 本项目基于 [BGI-Qingdao/TGS-GapCloser2](https://github.com/BGI-Qingdao/TGS-GapCloser2) 的 [`710b310`](https://github.com/BGI-Qingdao/TGS-GapCloser2/commit/710b310)，将原本由 Shell 调用多个程序的工作流封装为可安装、可导入的 `tgsgapcloser2` Python 包。它不是把补洞算法改写成纯 Python，也不是另一个上游项目 `TGS-GapCloser` 的替代发行版。

**English summary:** An installable Python interface to the original TGS-GapCloser2 long-read gap-closing workflow, with a native C++ core. In both main minimap2 passes, **contigs are the reference and reads are the query**. The API exposes individual stages and lets callers repeat gap filling with the same prepared alignment. The first wheel is a Windows x64 development pre-release.

## 和原版 TGS-GapCloser2 有什么异同？

| 项目 | 原版 TGS-GapCloser2（`710b310`） | 本项目（`2.0.0.dev1`） |
| --- | --- | --- |
| 主比对方向 | contig 作 reference/target，长 reads 作 query | **不变**。候选和最终补洞两次主比对都用这个方向；最终比对使用原始或纠错后的 reads。 |
| 补洞方法 | 根据跨 gap 的读段比对挑选候选，处理方向、填充与重叠 | 沿用原 C++ 的候选排序、评分、链方向投影和补洞策略；Windows 包通过共享库调用核心。 |
| 输入和结果 | scaffold FASTA、长读长 FASTA；按模式选配纠错 | 核心输入和输出约定保留：`<prefix>.scaff_seqs` 与 `<prefix>.gap_fill_detail`。继续提供 ONT、PB、HiFi 预设。 |
| 安装与调用 | Shell 脚本组织多个阶段二进制 | Windows wheel 用 `pip` 安装，支持 `import tgsgapcloser2`、`python -m tgsgapcloser2` 和 CLI；Linux 暂走源码构建的兼容 CLI。 |
| 纠错默认行为 | 不指定 `--ne` 时走纠错；提供 NGS 输入则选择 Pilon | 安装后的 CLI 保留此选法。**Python API 默认不纠错**，须明确选择 Racon 或 Pilon；这些外部工具不随包附带。 |
| 中间产物 | Shell 约定的文件名和阶段完成标记 | 每次运行有独立工作目录和日志；API 返回阶段产物路径。可保留 prepared PAF，单独修改补洞阈值，不必重做比对或纠错。 |
| minimap2 | 源码子模块锁定在 2.17 系列 | Windows wheel 的 mapper 和 C++ 重叠验证库均来自固定的 v2.31；Linux 默认子模块仍是原 pin，可显式切换到 v2.31。 |
| 并发与内存 | 由原脚本调度 | 可选纠错分块并发，按块号合并；默认串行。默认流式处理 raw PAF，C++ 按需保留 reads；还没有整流程提速或峰值内存下降的实测结论。 |

运行的主比对顺序是 `minimap2 [options] contigs reads.fasta`。原始 PAF 是 **read-query / contig-target**。内部的 *prepared PAF* 为兼容旧 C++ 消费格式重排必选列，并沿用原端部过滤；这不是重新做一次反向比对，也不是对 CIGAR、`cs` 或 `MD` 做语义反转。Racon/Pilon 各自的纠错比对仍使用各自的参照对象。

这不是所有边界条件下逐字节兼容的承诺。重构加强了 FASTA/PAF 和输出校验，并修正了无末尾换行、全 N scaffold 等边界；不同 minimap2 版本也可能生成不同的比对。对拍应使用相同输入、纠错模式、参数和 minimap2 版本（包括补洞时链接的重叠验证库）。

## 安装与快速开始（Windows x64）

需要 **64 位 Python 3.11+**；系统若缺 `vcruntime140.dll`，请安装 Microsoft Visual C++ v14 Redistributable（x64）。从 [GitHub Releases](https://github.com/cchd0001/tgs-gapcloser2-pypackage/releases) 下载 `tgsgapcloser2-2.0.0.dev1-py3-none-win_amd64.whl`，在下载目录执行：

```powershell
python -m pip install .\tgsgapcloser2-2.0.0.dev1-py3-none-win_amd64.whl
python -m tgsgapcloser2 --help
```

wheel 内含 `tgs_core.dll`、`minimap2.exe` v2.31 和 `zlib.dll`，不需要单独安装项目的阶段程序。它不是跨平台 wheel。若本机路径含 Windows 当前 ANSI 代码页无法表示的字符，请把输入和工作目录放到可表示的路径。

在源码仓库根目录可以用附带的小样例查看用法：

```powershell
python -m tgsgapcloser2 --scaff example/input.scaff.fasta --reads example/ont.reads.fasta --output results/first --ne
```

## Python API：运行一次，迭代补洞参数

```python
from tgsgapcloser2 import FillOptions, MappingOptions, PipelineOptions, rerun_fill, run

first = run(
    "example/input.scaff.fasta",
    "example/ont.reads.fasta",
    "results/first",
    options=PipelineOptions(mapping=MappingOptions(read_type="ont", threads=8)),
)
print(first.fasta, first.gap_detail, first.log)

alignment = first.final_alignment
if alignment is None:
    raise RuntimeError("Keep the prepared alignment to reuse it")
second = rerun_fill(
    alignment,
    "results/stricter",
    options=FillOptions(min_identity=0.45, min_match=500),
)
print(second.fasta, second.gap_detail)
```

`run()` 返回 `RunResult`，API 默认保留 prepared PAF。`rerun_fill()` 只重新补洞、生成并校验结果，无需重新拆分、比对或纠错，不修改被复用的文件。若改变 scaffold、reads、纠错模式或 minimap2 参数，应重新比对；只有改变最终 `FillOptions` 才能直接复用已有比对。`min_identity` 是 `0–1` 的比例，`min_match` 是最终筛选的最小 PAF 比对块长度；默认阈值为 ONT `0.3 / 300`、PB/HiFi `0.2 / 200`。

| 阶段 API | 作用 |
| --- | --- |
| `split_scaffolds()` | 生成 contig FASTA、原始 scaffold 布局和名称映射。 |
| `align_reads()` / `prepare_alignment()` | 运行 minimap2 或导入同一组输入对应的 raw PAF，返回 `PreparedAlignment`。 |
| `select_candidates()` / `correct_candidates()` | 挑选候选序列，按配置送入 Racon 或 Pilon；最终补洞前需对实际使用的 reads 做最终比对。 |
| `fill_gaps()` / `generate_scaffolds()` | 使用 prepared PAF 更新布局，再生成并校验 FASTA 和补洞明细。 |

阶段对象保存的是**文件路径**，不是把序列读进 Python 内存。跨进程复用时保存 assembly 前缀、reads、prepared PAF 路径和 `read_type` 即可重建 `PreparedAlignment`；请保留对应文件且不要在下游运行时修改它们。`MappingOptions(keep_raw_paf=True)` 可额外保留原始 PAF；`PipelineOptions(keep_alignments=False)` 可在成功消费后删除该运行生成的 prepared PAF。需要 Racon 时使用 `CorrectionOptions(mode="racon", racon=...)`；Pilon 用 `CorrectionOptions(mode="pilon", ngs=..., pilon=..., java=..., samtools=...)`，再传给 `PipelineOptions(correction=...)`。独立运行仍各自占用内存，不建议无上限并发。

## 输出、日志和旧版对照

- `.scaff_seqs`：补洞后的 scaffold FASTA。
- `.gap_fill_detail`：按 scaffold ID 分组，使用 **1-based 闭区间**；`S` 来自输入（另有两列原序列坐标），`N` 是未填充区段，`F` 是读段填充。按 ID 对应两个文件，不要依赖它们的 scaffold 行序相同。
- `<output>.work/run-*/`：阶段产物、`pipeline.log` 和 `logs/`。最终文件校验通过后才替换已发布结果；失败可以从日志定位，不会自动续跑或重用失败运行。
- `tgsgapcloser2-legacy` 保留原版 Shell。**完整对照**还须用 `710b310` 编出的原版二进制，并在新目录中运行，避免原版完成标记使阶段被跳过。

## 从源码构建

**Linux 兼容 CLI**：需要 Python 3.11+、GNU Make、C/C++ 编译器与 zlib 开发头文件。子模块默认是上游原 pin；要使用原版 HiFi 预设中的 `-U`，应先切换到支持该参数的 v2.31 等版本。本例让 mapper 与链接库使用同一个明确版本：

```sh
git clone --recurse-submodules https://github.com/cchd0001/tgs-gapcloser2-pypackage.git
cd tgs-gapcloser2-pypackage
git -C minimap2 fetch origin tag v2.31
git -C minimap2 checkout --detach v2.31
make
./tgsgapcloser2 --scaff example/input.scaff.fasta --reads example/ont.reads.fasta --output results/first --ne
```

**Windows x64 wheel**：初始化源码子模块，并将 minimap2 `v2.31`（`3c28777e7e2dcc90f825de1b9f17a89cca7d4452`）取到本地子模块仓库。准备 Zig 0.14.1 和包含 `include/`、`lib/`、`bin/` 的 x64 zlib 1.2.13 开发目录，在源码根目录运行（将示例路径换成本机路径）：

```powershell
python tools/build_python_wheel.py --zig C:/tools/zig/zig.exe --zlib-root C:/tools/zlib --output .
```

构建脚本不从网络安装 Python 构建依赖。显式覆盖 `minimap2` 只会切换外部 mapper，不会替换已经链接进 C++ 的重叠验证库。

## 验证状态与许可

`2.0.0.dev1` 是供验收的**预发行版**。已完成 Windows 编译链接、wheel 内容及 DLL 导入/导出检查、pip 安装预检。尚未实际安装并导入该 wheel，也未用它运行端到端样例或真实 Racon/Pilon 对照；不将早期源码阶段对拍计入本 wheel 的验收结果。Linux 和 macOS wheel 本版未提供。

本项目保留上游 [GPL v3 许可文本](LICENSE)及作者历史。第三方许可随 wheel 提供；构建所需 minimap2 和 zlib 版本见上文。引用算法时请引用原论文：Xu et al., *TGS-GapCloser: A fast and accurate gap closer for large genomes with low coverage of error-prone long reads*, GigaScience (2020), [doi:10.1093/gigascience/giaa094](https://doi.org/10.1093/gigascience/giaa094)。
