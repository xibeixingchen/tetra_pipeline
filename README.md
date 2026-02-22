# TetraPhase: 同源四倍体苜蓿基因组分相组装 Pipeline

## 项目结构

```
tetra_pipeline/
├── config/
│   └── config.sh              # 全局配置（路径、参数）
├── scripts/
│   ├── step_01_hificcl.sh      # HiFiCCL 染色体分组 + hifiasm 组装
│   ├── step_02_phasing.sh      # minimap2 + FreeBayes + WhatsHap
│   ├── step_03_kmer_extraction.sh  # KMC k-mer提取
│   ├── step_04_classification.sh   # Unitig 分类
│   ├── step_05_extract_haplotypes.sh  # 提取4套单倍型序列
│   ├── step_06_scaffolding.sh   # RagTag 挂载
│   └── step_07_final_assembly.sh # BUSCO + 质量统计
├── python/
│   ├── classify_unitigs_tetra.py  # Unitig k-mer分类（多线程）
│   └── assign_shared_unitigs.py   # Shared unitig 分配策略
└── run_all.sh                 # 一键运行入口
```

## 快速开始

### 1. 修改配置

编辑 `config/config.sh`，至少修改以下路径：

```bash
export WORKDIR="/your/work/dir"
export HIFI_READS="/path/to/reads.fastq.gz"
export REFERENCE="/path/to/reference.fasta"
export HIFICCL="/path/to/hificcl.py"
```

### 2. 激活环境

```bash
conda activate whatshap-dev
```

### 3. 运行 Pipeline

```bash
# 全部步骤
bash run_all.sh

# 从指定步骤开始（断点续跑）
bash run_all.sh --from 3

# 只运行某一步
bash run_all.sh --only 2
```

---

## 各步骤说明

| Step | 脚本 | 输入 | 输出 | 时间估计 |
|------|------|------|------|----------|
| 1 | step_01_hificcl.sh | HiFi reads + reference | unitigs per chromosome | ~24-48h |
| 2 | step_02_phasing.sh | unitigs + reads + ref | phased VCF | ~8-16h |
| 3 | step_03_kmer_extraction.sh | phased VCF | H1-H4 specific k-mers | ~2-4h |
| 4 | step_04_classification.sh | unitigs + k-mers | unitig_classification.tsv | ~1-2h |
| 5 | step_05_extract_haplotypes.sh | classification + unitigs | H1-H4 FASTA | ~10min |
| 6 | step_06_scaffolding.sh | H1-H4 FASTA + ref | scaffolded assemblies | ~1h |
| 7 | step_07_final_assembly.sh | scaffolded FASTA | BUSCO + stats report | ~4h |

---

## 输出目录结构

```
$WORKDIR/
├── 01_hificcl/unitigs/         # 每条染色体的unitigs
├── 02_phasing/
│   ├── alignment/              # BAM文件
│   ├── variants/               # FreeBayes原始VCF
│   └── phased/                 # WhatsHap分相结果
├── 03_kmers/
│   ├── hap_consensus/          # bcftools consensus序列
│   ├── kmc_db/                 # KMC数据库
│   └── dumps/                  # H1-H4 specific k-mers文本格式
├── 04_classification/          # unitig分类结果
├── 05_haplotypes/{H1,H2,H3,H4}/  # 各单倍型unitigs
├── 06_scaffolded/{H1,H2,H3,H4}/  # RagTag结果
└── 07_final/
    ├── H*.final.fasta           # 最终组装
    ├── assembly_stats.tsv       # 统计报告
    ├── busco_H*/                # BUSCO结果
    └── final_report.txt         # 汇总报告
```

---

## chr6 低分化说明

chr6 存在高达 34.5% 的完全纯合位点（每 32bp 一个纯合位点），
这是苜蓿 chr6 的生物学特征（各亚基因组低分化），而非技术问题。
Pipeline 不单独处理 chr6，其 unitigs 在分类时会较多落入 `shared_all` 类，
经 assign_best 策略后均匀分配到4个单倍型。

---

## 关键 Bug 修复记录（Step 2）

| 问题 | 修复 |
|------|------|
| Heredoc子脚本不继承conda环境 | 显式 `source conda.sh && conda activate` |
| FreeBayes路径未验证 | 启动前检查 `command -v` + 可执行性 |
| 四倍体GT过滤逻辑不明确 | 改为 `GT!="0/0/0/0" && GT!="1/1/1/1"` |
| WhatsHap缺少 `--reference` | 添加参数提升相位质量 |

---

## 依赖软件

- hifiasm, HiFiCCL
- minimap2, samtools, bcftools
- freebayes, parallel (GNU)
- whatshap (conda: whatshap-dev)
- kmc, kmc_tools, kmc_dump
- seqkit, ragtag.py
- busco
- Python 3.8+
