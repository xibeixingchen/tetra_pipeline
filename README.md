# TetraPhase：同源四倍体苜蓿基因组分相组装 Pipeline

> 基于 HiFi 长读长测序数据，将同源四倍体苜蓿（*Medicago sativa*）基因组分相组装为 4 套独立单倍型（H1–H4）。

---

## 目录

1. [项目背景](#1-项目背景)
2. [流程总览](#2-流程总览)
3. [依赖软件与环境](#3-依赖软件与环境)
4. [项目结构](#4-项目结构)
5. [快速开始](#5-快速开始)
6. [各步骤详解](#6-各步骤详解)
7. [断点续跑系统](#7-断点续跑系统)
8. [输出目录结构](#8-输出目录结构)
9. [关键参数说明](#9-关键参数说明)
10. [常见问题与注意事项](#10-常见问题与注意事项)
11. [Bug 修复记录](#11-bug-修复记录)

---

## 1. 项目背景

苜蓿（*Medicago sativa*）是同源四倍体（2n=4x=32），包含 4 套亚基因组（H1–H4）。传统组装方法无法区分四套单倍型，本流程通过以下策略实现分相：

- **HiFiCCL**：基于参考基因组将 HiFi reads 按染色体分组，逐条染色体进行 hifiasm 组装
- **WhatsHap 分相**：利用 FreeBayes 检测变异并用 WhatsHap 进行单体型分相，生成带相位标记的 VCF
- **k-mer 差异化分类**：从分相 VCF 提取 H1–H4 特异性 k-mer，对 unitigs 进行归属分类
- **assign_best 策略**：共享 unitig 通过 k-mer 相似度打分，每条 unitig 只分配给最匹配的单倍型（避免重复膨胀）

---

## 2. 流程总览

```
HiFi reads + 参考基因组
        │
        ▼
[Step 1] HiFiCCL 染色体分组 → hifiasm 组装
        │  输出：chr1–chr8 各自的 unitigs.fasta
        ▼
[Step 2] minimap2 比对 → FreeBayes 变异检测 → WhatsHap 分相
        │  输出：phased_variants.vcf.gz（含 H1/H2/H3/H4 相位标记）
        ▼
[Step 3] bcftools consensus → KMC k-mer 建库 → specific k-mer 提取
        │  输出：H1–H4 各自的 specific k-mer 列表（dumps/H*_specific.txt）
        ▼
[Step 4] classify_unitigs_tetra.py（多线程）
        │  输出：unitig_classification.tsv（每条 unitig 的归属标签）
        ▼
[Step 5] assign_shared_unitigs.py（assign_best）→ seqkit 提取序列
        │  输出：H1–H4 各自的 H*_unitigs.fasta（~800 Mb/单倍型）
        ▼
[Step 6] RagTag scaffold（比对参考基因组挂载）
        │  输出：ragtag.scaffold.fasta × 4
        ▼
[Step 7] BUSCO + 自比对 + 跨单倍型比对 → Purge 去冗余
        │  输出：去冗余后的 genome_H*_purged.fasta
        ▼
[Step 8] 分相质量评估 + BUSCO 最终评估 + 组装统计报告
           输出：H*.final.fasta + final_report.txt
```

---

## 3. 依赖软件与环境

| 软件 | 用途 | 推荐版本 |
|------|------|----------|
| hifiasm | HiFi 组装 | ≥ 0.19 |
| HiFiCCL | 染色体分组 | 最新版 |
| minimap2 | reads 比对 | ≥ 2.24 |
| samtools | BAM 处理 | ≥ 1.17 |
| bcftools | VCF 处理 + consensus | ≥ 1.17 |
| freebayes | 多倍体变异检测 | ≥ 1.3.6 |
| GNU parallel | FreeBayes 并行 | 任意版本 |
| whatshap | 单体型分相 | ≥ 1.7（conda: whatshap-dev）|
| kmc / kmc_tools / kmc_dump | k-mer 数据库 | ≥ 3.2 |
| seqkit | 序列处理 | ≥ 2.5 |
| ragtag.py | 参考引导挂载 | ≥ 2.1 |
| busco | 基因组完整性评估 | ≥ 5.4 |
| Python | 分类脚本 | ≥ 3.8 |

**推荐环境：**

```bash
conda activate whatshap-dev   # 包含 whatshap 及大部分工具
```

---

## 4. 项目结构

```
tetra_pipeline/
├── config/
│   └── config.sh                      # 全局配置（路径、参数、日志函数、checkpoint 系统）
├── scripts/
│   ├── step_01_hificcl.sh             # HiFiCCL 分组 + hifiasm 组装
│   ├── step_02_phasing.sh             # 比对 + 变异检测 + 分相
│   ├── step_03_kmer_extraction.sh     # Consensus + KMC k-mer 提取
│   ├── step_04_classification.sh      # Unitig 分类（调用 Python 脚本）
│   ├── step_05_extract_haplotypes.sh  # 提取 H1–H4 单倍型序列
│   ├── step_06_scaffolding.sh         # RagTag 挂载到参考基因组
│   ├── step_07_purge_redundancy.sh    # 三重证据去冗余
│   └── step_08_final_assembly.sh      # 最终 QC 与报告
├── python/
│   ├── classify_unitigs_tetra.py      # k-mer 分类核心脚本（多线程）
│   ├── assign_shared_unitigs.py       # Shared unitig 分配策略
│   ├── phasing_qc.py                  # 分相质量评估
│   └── assembly_qc.py                 # 组装质量统计
└── run_all.sh                         # 一键运行入口
```

---

## 5. 快速开始

### 第一步：修改配置文件

```bash
nano config/config.sh
```

**必须修改的路径：**

```bash
export WORKDIR="/your/work/dir"              # 所有输出的根目录
export HIFI_READS="/path/to/reads.fastq.gz"  # HiFi 测序数据
export REFERENCE="/path/to/reference.fasta"  # 参考基因组（单倍型即可）
export HIFICCL="/path/to/hificcl.py"         # HiFiCCL 脚本路径
```

**按需调整的参数：**

```bash
export THREADS=58          # 并行线程数（按服务器核心数设置）
export CHROMOSOMES="chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8"  # 染色体列表
export BUSCO_LINEAGE="eudicots_odb10"   # BUSCO 数据库（苜蓿用此值）
```

### 第二步：激活环境

```bash
conda activate whatshap-dev
```

### 第三步：运行 Pipeline

```bash
# 全流程一键运行
bash run_all.sh

# 从指定步骤开始（断点续跑）
bash run_all.sh --from 3

# 只运行某一步
bash run_all.sh --only 4

# 查看所有已完成的 checkpoint
bash run_all.sh --list

# 清除某步骤的 checkpoint（强制重跑该步）
bash run_all.sh --reset 2

# 清除全部，从头重跑
bash run_all.sh --reset all
```

---

## 6. 各步骤详解

### Step 1 — HiFiCCL 染色体分组 + hifiasm 组装

| 项目 | 说明 |
|------|------|
| **输入** | HiFi reads（.fastq.gz）+ 参考基因组 |
| **输出** | `01_hificcl/unitigs/chrX_1_unitigs.fasta` × 8条染色体 |
| **耗时** | ~24–48h |
| **关键参数** | `HIFICCL_MODE="n"` （线性参考模式）|

> ⚠️ **重要**：合并 unitigs 时必须加染色体前缀，避免 unitig 命名冲突（每条染色体的 unitig 均从 `utg000001l` 开始）：
> ```bash
> for f in 01_hificcl/unitigs/chr*_unitigs.fasta; do
>     CHR=$(basename $f _unitigs.fasta)
>     seqkit replace -p "^" -r "${CHR}_" $f
> done > 01_hificcl/unitigs/all_unitigs.fasta
> ```

---

### Step 2 — 比对 + 变异检测 + WhatsHap 分相

| 项目 | 说明 |
|------|------|
| **输入** | `all_unitigs.fasta` + HiFi reads + 参考基因组 |
| **输出** | `02_phasing/phased/phased_variants.vcf.gz` |
| **耗时** | ~8–16h |

**流程细节：**
- minimap2 将 HiFi reads 比对到参考基因组，生成 BAM
- FreeBayes（多倍体模式 `--ploidy 4`）并行分窗口检测变异，按 10 Mb 切块
- 过滤保留多态位点（`GT!="0/0/0/0" && GT!="1/1/1/1"`，QUAL≥20，DP≥10）
- WhatsHap 逐染色体分相，加 `--reference` 参数提升分相质量

**关键参数：**

```bash
export MIN_QUAL=20            # 最低变异质量分
export MIN_DP=10              # 最低覆盖深度
export FB_CHUNK_SIZE=10000000 # FreeBayes 并行分块大小（10 Mb）
```

---

### Step 3 — k-mer 提取

| 项目 | 说明 |
|------|------|
| **输入** | `phased_variants.vcf.gz` + 参考基因组 |
| **输出** | `03_kmers/dumps/H1–H4_specific.txt` |
| **耗时** | ~2–4h |

**流程细节：**
- bcftools consensus 为 H1–H4 各生成一条 consensus 序列
- KMC 对每条 consensus 建 k-mer 数据库（k=21）
- kmc_tools 做集合运算：`H1_specific = H1 - (H2 ∪ H3 ∪ H4)`，以此类推
- kmc_dump 将特异 k-mer 导出为文本格式

**关键参数：**

```bash
export KMER_SIZE=21          # k-mer 长度
export KMER_MIN_DEPTH=2      # KMC 最小深度过滤（去测序错误）
export KMER_MAX_DEPTH=200    # KMC 最大深度过滤（去重复区域）
```

---

### Step 4 — Unitig 分类

| 项目 | 说明 |
|------|------|
| **输入** | `all_unitigs.fasta` + H1–H4 specific k-mer 列表 |
| **输出** | `04_classification/unitig_classification.tsv` |
| **耗时** | ~1–2h |

**分类规则（`classify_unitigs_tetra.py`）：**
- 统计每条 unitig 在 H1–H4 k-mer 库中的命中数
- 计算得分：`score_i = hits_i / sqrt(length)`
- 若最高分 / 次高分 ≥ `RATIO_THRESHOLD`，则归属该单倍型（`H1/H2/H3/H4`）
- 否则标记为 `shared_H1_H2`（双共享）或 `shared_all`（四共享）

**关键参数：**

```bash
export MIN_KMER_HITS=10       # 最少命中数（防止噪音误分类）
export RATIO_THRESHOLD=0.8    # 归属判定阈值（越高越严格）
```

**输出 TSV 格式：**

```
#name           length   bin     H1_count  H2_count  H3_count  H4_count  ...
chr1_1_utg001l  83360    H4      225       359       262       1524      ...
chr1_1_utg002l  233754   H2      1123      3214      354       532       ...
```

---

### Step 5 — 提取单倍型序列

| 项目 | 说明 |
|------|------|
| **输入** | `unitig_classification.tsv` + `all_unitigs.fasta` |
| **输出** | `05_haplotypes/H*/H*_unitigs.fasta` × 4（各 ~800 Mb）|
| **耗时** | ~10min |

**assign_best 策略（核心改进）：**

旧方法将 `shared_all` 的 unitig 同时塞入所有 4 个单倍型，导致 BUSCO Duplicated 值虚高（D~49%）。新策略对每条 shared unitig，比较其在 H1–H4 中的 k-mer 得分，**只分配给得分最高的单倍型**，其余不纳入。

| 指标 | 旧方法（shared 全复制）| 新方法（assign_best）|
|------|----------------------|---------------------|
| 每单倍型大小 | ~1.3–1.45 Gb | ~800 Mb |
| BUSCO Complete | ~85% | ~85%+ |
| BUSCO Duplicated | ~49% | ~25% 以下 |

---

### Step 6 — RagTag 挂载

| 项目 | 说明 |
|------|------|
| **输入** | `H*_unitigs.fasta` + 参考基因组 |
| **输出** | `06_scaffolded/H*/ragtag.scaffold.fasta` |
| **耗时** | ~1h |

RagTag 将未挂载的 unitig contig 按参考基因组坐标排列，生成染色体级别的 scaffold。未能挂载的序列保留在 `*_RagTag_unlocalized.fasta` 中。

---

### Step 7 — 三重证据去冗余

| 项目 | 说明 |
|------|------|
| **输入** | 4个 scaffold FASTA |
| **输出** | `07_purge/purged/genome_H*_purged.fasta` |
| **耗时** | ~2–4h |

三重证据来源：
1. **BUSCO** 基因重复检测（D 值过高的 scaffold 优先审查）
2. **自比对**（self-alignment coverage > `PURGE_ALIGN_COV`=70%）
3. **跨单倍型比对**（6 对两两比对，识别跨单倍型冗余序列）

**关键参数：**

```bash
export PURGE_ALIGN_COV="0.70"      # 自比对覆盖率阈值
export PURGE_MIN_UNIQUE="300000"   # 保留的最小独特区域长度（300 Kb）
```

---

### Step 8 — 最终 QC 与报告

| 项目 | 说明 |
|------|------|
| **输入** | purged FASTA（或 scaffold FASTA 作为备用）|
| **输出** | `08_final/genomes/H*.final.fasta` + 报告 |
| **耗时** | ~4h |

输出内容：
- `H*.final.fasta`：4套最终基因组
- `qc/phasing_qc_report.txt`：WhatsHap 分相统计（N50 phase block、分相率）
- `busco/busco_H*/`：BUSCO 最终评估结果
- `qc/assembly_stats.tsv`：Contig N50、总长、最大 contig 等统计
- `final_report.txt`：汇总报告

---

## 7. 断点续跑系统

Pipeline 使用 `.done` 文件记录每个子任务的完成状态，保存在 `$WORKDIR/logs/checkpoints/` 下。只有命令成功完成后才写入 `.done` 标记，中途崩溃不会误判为已完成。

```bash
# 查看所有已完成的 checkpoint
bash run_all.sh --list

# 从第3步开始续跑（1-2步已完成）
bash run_all.sh --from 3

# 强制重跑 Step 4（清除该步所有 checkpoint）
bash run_all.sh --reset 4

# 手动清除单个子任务（例如重跑 chr6 的分相）
rm $WORKDIR/logs/checkpoints/step2_whatshap_chr6_1.done

# 清除全部，从头重跑
bash run_all.sh --reset all
```

**手动标记已完成步骤（跳过已有结果）：**

```bash
CKPT="$WORKDIR/logs/checkpoints"
mkdir -p $CKPT

# 例：跳过 Step 2（已有 phased VCF）
touch $CKPT/step2_ref_index.done
touch $CKPT/step2_alignment.done
touch $CKPT/step2_freebayes.done
touch $CKPT/step2_merge_phased.done
for chr in chr1_1 chr2_1 chr3_1 chr4_1 chr5_1 chr6_1 chr7_1 chr8_1; do
    touch $CKPT/step2_whatshap_${chr}.done
done
```

---

## 8. 输出目录结构

```
$WORKDIR/
├── 01_hificcl/
│   └── unitigs/
│       ├── chr1_1_unitigs.fasta    # 各染色体 unitigs（含 .fai 索引）
│       ├── ...
│       └── all_unitigs.fasta       # 合并文件（含染色体前缀，如 chr1_1_utg000001l）
├── 02_phasing/
│   ├── reference/                  # 参考基因组索引
│   ├── alignment/                  # hifi_aligned.bam
│   ├── variants/                   # FreeBayes 原始及过滤后 VCF
│   └── phased/
│       ├── phased_variants.vcf.gz  # 最终合并 phased VCF ⭐
│       ├── per_chr/                # 各染色体分相 VCF
│       ├── phase_blocks.gtf        # 相位块坐标
│       └── phasing_stats.tsv       # WhatsHap 统计
├── 03_kmers/
│   ├── hap_consensus/              # H1–H4 consensus FASTA
│   ├── kmc_db/                     # KMC k-mer 数据库
│   ├── specific/                   # H1–H4 特异 k-mer 数据库
│   └── dumps/                      # H1–H4 特异 k-mer 文本（Step 4 输入）⭐
├── 04_classification/
│   ├── unitig_classification.tsv   # 分类结果（Step 5 输入）⭐
│   ├── unitig_assignment_final.tsv # assign_best 最终分配结果
│   └── H*_unitig_ids.txt           # 各单倍型 unitig ID 列表
├── 05_haplotypes/
│   ├── H1/H1_unitigs.fasta         # ~800 Mb 单倍型序列 ⭐
│   ├── H2/H2_unitigs.fasta
│   ├── H3/H3_unitigs.fasta
│   └── H4/H4_unitigs.fasta
├── 06_scaffolded/
│   ├── H1/ragtag.scaffold.fasta    # 染色体级 scaffold ⭐
│   ├── H2/...
│   ├── H3/...
│   └── H4/...
├── 07_purge/
│   ├── busco/                      # Step 7 BUSCO 结果
│   ├── alignment/                  # 自比对及跨单倍型比对 PAF
│   ├── analysis/                   # 冗余分析决策文件
│   └── purged/                     # 去冗余后的 FASTA ⭐
├── 08_final/
│   ├── genomes/H*.final.fasta      # 最终 4 套基因组 ⭐⭐⭐
│   ├── busco/                      # 最终 BUSCO 评估
│   ├── qc/                         # 分相质量报告、组装统计
│   └── final_report.txt            # 汇总报告
└── logs/
    ├── checkpoints/                # 断点续跑标记文件
    └── *.log                       # 各步骤日志
```

---

## 9. 关键参数说明

所有参数均在 `config/config.sh` 中集中管理：

| 参数 | 默认值 | 说明 |
|------|--------|------|
| `THREADS` | 58 | 全局线程数 |
| `PLOIDY` | 4 | 倍性（四倍体） |
| `KMER_SIZE` | 21 | k-mer 长度 |
| `MIN_KMER_HITS` | 10 | 分类最少 k-mer 命中数 |
| `RATIO_THRESHOLD` | 0.8 | 单倍型归属判定阈值 |
| `MIN_QUAL` | 20 | 变异最低质量分 |
| `MIN_DP` | 10 | 最低覆盖深度 |
| `FB_CHUNK_SIZE` | 10000000 | FreeBayes 并行分块（10 Mb） |
| `KMER_MIN_DEPTH` | 2 | KMC 最小 k-mer 深度 |
| `KMER_MAX_DEPTH` | 200 | KMC 最大 k-mer 深度 |
| `PURGE_ALIGN_COV` | 0.70 | Purge 自比对覆盖率阈值 |
| `PURGE_MIN_UNIQUE` | 300000 | Purge 最小独特区域（300 Kb） |
| `BUSCO_LINEAGE` | eudicots_odb10 | BUSCO 数据库 |
| `LOW_DIV_CHR` | chr6_1 | 低分化染色体（特殊标记） |

---

## 10. 常见问题与注意事项

### chr6 低分化是正常生物学现象

chr6 存在约 34.5% 的完全纯合位点（各亚基因组间高度保守），这是苜蓿 chr6 的生物学特征，而非技术问题。表现为：
- 分相时 WhatsHap 相位块较短
- 分类时 unitig 较多落入 `shared_all` 类

Pipeline 不对 chr6 进行特殊处理，`assign_best` 策略会将其 shared unitigs 按 k-mer 相似度均匀分配到4个单倍型。

### all_unitigs.fasta 必须包含染色体前缀

各染色体的 unitig 命名均从 `utg000001l` 开始，直接合并会有大量重名，导致 Python 字典覆盖、序列提取数量减半。正确做法：

```bash
for f in 01_hificcl/unitigs/chr*_unitigs.fasta; do
    CHR=$(basename $f _unitigs.fasta)
    seqkit replace -p "^" -r "${CHR}_" $f
done > 01_hificcl/unitigs/all_unitigs.fasta
```

### BUSCO v6 内存不足

BUSCO v6 的 bbtools 默认 Java 堆内存不足时会报 OutOfMemoryError：

```bash
export _JAVA_OPTIONS="-Xmx8g"
busco -i genome.fasta -l eudicots_odb10 -o output -m genome --cpu 32 --offline -f
```

### 已有结果续跑

如果之前已用其他脚本跑完部分步骤，可手动创建对应的 `.done` 文件跳过，无需重新计算。详见[断点续跑系统](#7-断点续跑系统)。

---

## 11. Bug 修复记录

| 步骤 | 问题 | 修复方案 |
|------|------|----------|
| Step 2 | Heredoc 子脚本不继承 conda 环境，whatshap 找不到 | 显式 `source conda.sh && conda activate whatshap-dev` |
| Step 2 | FreeBayes 路径未验证导致静默失败 | 启动前 `command -v` 检查可执行性 |
| Step 2 | 四倍体 GT 过滤逻辑不明确 | 改为 `GT!="0/0/0/0" && GT!="1/1/1/1"` |
| Step 2 | WhatsHap 缺少 `--reference` 参数 | 添加 `--reference` 显著提升相位质量 |
| Step 5 | shared_all 被复制到所有 4 个单倍型，导致 D 值虚高（~49%）| 改用 `assign_best` 策略，每条 shared unitig 只分给得分最高的单倍型 |
| Step 5 | all_unitigs.fasta 中 unitig 命名冲突，序列提取数量减半 | 合并时加染色体前缀（`chrX_1_utg000001l`）|
| Step 4/5 | awk 字段解析受不可见字符影响导致分类错误 | 改用 Python `split('\t')` + `strip()` 解析 |