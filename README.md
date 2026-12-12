# PileScope 3.0 · 基于两级推理与读段注意力池化的二倍体小变异检测

PileScope 是一个可在普通电脑上重新训练的生物信息学课程项目。它从已比对的读段中寻找候选，判断每个候选属于纯合参考、杂合还是纯合变异，输出 VCF，并在离线网页中展示逐条读段证据。

**直接查看**　[NA12878 真实数据报告](validation/NA12878/report.html) ｜ [长 INDEL 与复杂区域](demo/complex/report.html) ｜ [常规模拟报告](demo/test/report.html) ｜ [压力测试报告](demo/stress/report.html) ｜ [实验分析和答辩路线](docs/实验分析.md) ｜ [实现说明](docs/技术设计.md)

下载或解压后，在浏览器中打开上面任一 report.html 文件即可。报告已内嵌数据，无需启动服务。Windows 下也可双击 `replay.cmd` 用现有权重重新推理，结果写入 `runs/replay`。

![位点证据浏览器](docs/viewer.png)

### 深色科研仪表盘

左侧可按类型、结果、模型和分流原因筛选候选。选中位点后，顶栏展示等位变化、覆盖深度与质量，右侧的概率环显示最终分型对应的模型概率。堆叠图支持切换碱基、质量、链向与同聚物视图，点击右上角放大，按 `Esc` 返回。实验评估页可以从错误记录跳回对应的候选位点。

![实验评估与分流分析](docs/evaluation.png)

## 3.0 的主要变化

- 插入、缺失长度上限由 5 bp 扩大至 50 bp，候选提取、读段编码、模拟数据和模型训练同步更新。可在 `make` 或 `run` 中指定 `--max-indel`。
- 在 11 通道图像之外，统计特征从 14 维扩为 27 维。新增两端覆盖、重复序列、邻近变化、其他等位支持、软剪切等证据。超过 5 bp 的候选全部交给卷积模型复核。
- 统计模型与卷积模型分别进行温度校准。按变异类型选择小模型接受门槛，另外用独立的模拟数据选择最终 QUAL 门槛。报告可以点击复核原因查看相应位点。
- 本版将张量与权重格式更新至 schema 3。已有 2.x 数据需从原始输入重新生成 NPZ。相邻的 2.1 压缩包保留旧模型和报告。

## NA12878 验证

在随附的 8,999 bp 置信区间内，检出 49 条真值中的 48 条，46 条分型正确。检出 F1 为 98.97%，严格 F1 为 94.85%。chr20:10004769 的 10 bp 缺失已正确检出。仍有 1 条 SNP 漏报和 2 条 INDEL 分型错误。该样本在开发过程中已经查看过，结果只用于小范围回归检查。

打开 [验证分析与四个位点复查](docs/NA12878验证.md) 或 [逐条核对表](validation/NA12878/review.tsv)。Windows 双击 `validate_real.cmd`，或在项目根目录执行 `python validate_na12878.py`。验证脚本先运行盲推理，再加入真值计分并独立核算结果。新结果写入 `runs/NA12878/`，随包报告保存在 `validation/NA12878/`。

## 研究问题

如果 20 条读段中有 8 条支持某个变异，单看比例很容易判断为杂合。但如果这 8 条都来自同一条链，或碱基质量都很低，判断会不会改变？项目先用统计网络快速判断。对于把握不足的候选，再用卷积网络分析每条读段。报告提供频率规则和单独使用统计网络的对照结果。

| 模拟测试条件 | 真变异 | 频率规则 F1 | 统计模型 F1 | 两级推理 F1 | 两级推理严格 F1 |
|---|---:|---:|---:|---:|---:|
| 常规 | 371 | 83.43% | 97.83% | 97.44% | 91.23% |
| 低覆盖、高噪声 | 348 | 73.18% | 88.48% | 88.86% | 80.00% |
| 复杂区域 | 488 | 79.17% | 94.58% | 95.45% | 91.85% |

检出 F1 按序列名、位置、参考和变异等位精确匹配，严格 F1 还要求基因型一致。对照组和两级模型的优劣随数据而异。见 [五组种子的 2.1 与 3.0 对照](docs/comparison_v3.csv)。

## 运行

在项目根目录打开终端。已在 Windows、Python 3.13.13、NumPy 2.4.4、PyTorch 2.10.0 的 CPU 模式下验证。已有 NumPy 和 PyTorch 可直接运行。新环境建议使用 Python 3.11 至 3.13。

```powershell
python -m pip install -r requirements.txt
python -m pilescope --help
```

### 使用已有权重

```powershell
python -m pilescope run --ref demo/test/reference.fa --reads demo/test/reads.sam --truth demo/test/truth.vcf --model demo/fusion.pt --small-model demo/stats.pt --compare demo/stats.pt --out runs/replay
```

省略 `--truth` 执行盲推理。省略 `--small-model` 让主模型处理全部候选。省略 `--compare` 跳过统计模型对照评估。随包模型组合自动使用 QUAL 3。可用 `--min-qual 5` 复查旧阈值。未匹配到策略文件或手动覆盖 GQ 时，未指定的 QUAL 回退为 5。重复运行会更新指定输出目录的同名文件，请为不同实验指定独立目录。

| 可选参数 | 默认值 | 生效阶段 |
|---|---|---|
| `--snp-count`、`--indel-count` | 各 2 | make、run 提取候选的最少支持数 |
| `--snp-fraction`、`--indel-fraction` | 各 0.08 | make、run 提取候选的最低支持比例 |
| `--confident-bed` | 全部区域 | make、run 配合真值使用，限制标注和计分范围，仍输出全部候选预测 |
| `--snp-gq`、`--indel-gq` | 12、15 | 随附两级模型的校准门槛，复杂证据仍强制复核 |
| `--max-indel` | 50 | 提取时接受的最大净插入或缺失长度，整数 1–50 bp |

### 完整复现

```powershell
python -m pilescope demo --out runs/full
```

该命令按固定随机种子创建 15 份模拟数据，分别训练融合模型和统计模型 15 轮，选择混合验证集损失最低的权重，完成校准与策略选择，在三个测试集上生成报告。默认使用 CPU。可用 `--device auto` 自动选择可用的 CUDA 设备。不同硬件和库版本的结果可能有小幅差异。

只验证流程可运行 `python -m pilescope demo --quick --epochs 2 --out runs/smoke`。快速版缩减了数据量和训练轮数，不应用于复现表中数字。

### 分阶段运行

```powershell
python -m pilescope simulate --seed 971 --loci 500 --complex --out runs/new
python -m pilescope make --ref runs/new/reference.fa --reads runs/new/reads.sam --truth runs/new/truth.vcf --out runs/new/examples.npz
python -m pilescope train --train demo/train/examples.npz --augment demo/train_noise/examples.npz --valid demo/valid/examples.npz --valid-extra demo/valid_noise/examples.npz --train-complex demo/train_complex/examples.npz --valid-complex demo/valid_complex/examples.npz --calibrate demo/calibrate/examples.npz demo/calibrate_noise/examples.npz demo/calibrate_complex/examples.npz --epochs 15 --mode fusion --out runs/new/net.pt
python -m pilescope call --examples runs/new/examples.npz --model runs/new/net.pt --small-model demo/stats.pt --out runs/new/results
```

### 文件导航

| 路径 | 用途 |
|---|---|
| `pilescope/simulate.py` | 生成随机参考、对齐读段、真值和模拟参数 |
| `pilescope/formats.py` | 读取 FASTA、SAM 和单样本真值 VCF，按 CIGAR 投影 |
| `pilescope/examples.py`、`pilescope/regions.py` | 扫描候选，生成 11 通道张量、27 维统计量并应用 BED 标注 |
| `pilescope/cascade.py`、`pilescope/overlap.py` | 两级分流与重叠区间联合判定 |
| `pilescope/context.py`、`pilescope/calibration.py`、`pilescope/policy.py` | 复杂区域特征、模型校准和最终门槛选择 |
| `pilescope/model.py` | 残差卷积、注意力池化、模型训练和批量推理 |
| `pilescope/calling.py` | 质量过滤、冲突处理、VCF 输出、阈值分析和评估 |
| `pilescope/report.py`、`pilescope/web/` | 生成自包含的离线交互报告 |
| `demo/train`、`demo/valid` 及对应的 `_noise`、`_complex` 目录 | 训练和验证数据，含原始输入与 NPZ 张量 |
| `demo/fusion.pt`、`demo/stats.pt` | 两个最佳检查点，旁边的 JSON 包含逐轮日志 |
| `demo/test`、`demo/stress`、`demo/complex` | 三份独立模拟测试集，含输入、预测及报告 |
| `tests/` | Python 自动化测试和可选浏览器测试 |

每个结果目录有四个主要文件。`calls.vcf` 保留预测为非参考型的记录，统计时仅采纳 FILTER 为 PASS 的行。`candidates.tsv` 还保留预测为参考型的候选。`metrics.json` 包含阈值扫描、分类型结果及漏检清单。`report.html` 用于交互查看。

## 输入边界与测试

- 适用于教学用的单样本小区间。输入为 FASTA 与按序列、坐标排序的 SAM 或 BAM，支持 gzip 文本。已安装 pysam 时优先通过它读取 BAM。无 pysam 时采用内置顺序读取器，本次实测的是该路径。它读取普通短读段所需字段，不支持超长 CG CIGAR 或随机索引访问。项目从已比对读段开始，不包含 FASTQ 比对步骤。
- 只处理双等位 SNP 与简单短插入、缺失。演示训练含 1 至 50 bp 的插入和缺失。项目没有实现多等位联合分型、结构变异检测或复杂单倍型重建。真值应覆盖整个评估区域，使用相同坐标和等位表示，详见设计说明。
- demo 中的训练、验证和测试数据为模拟数据。validation 中是公开 NA12878 子集的验证材料。HTML 和 NPZ 内含局部读段信息，请仅加载可信的本地文件。本项目不用于临床判断。
- `python -m unittest discover -s tests -v` 运行 Python 测试。可选的 `node tests/browser.cjs` 还需安装 Playwright 和 Chromium，可通过环境变量 `CHROME_PATH` 指定浏览器可执行文件。

## 参考工程

参考同级目录 `参考项目：DeepVariant/deepvariant-r1.10` 的 C++、Python 源码，具体对应关系见 [源码对照](docs/源码对照.md)。PileScope 使用自行训练的 PyTorch 权重。参考工程保持原样。
