# K-mer Analyzer - FASTA序列分析工具

一个高性能的Rust命令行工具，用于分析大型FASTA格式的DNA序列文件，计算K-mer频率。

## 功能特性

- **多线程并行处理**：使用Rayon库充分利用多核CPU
- **内存优化**：使用2位编码压缩DNA序列，大幅降低内存占用
- **高性能**：支持人类全基因组级别的数据处理
- **灵活配置**：支持自定义K值、线程数和输出结果数量
- **容错处理**：正确处理含简并碱基（N/Y/R/W/S/M/K/B/D/H/V）的序列
- **可视化支持**：生成K-mer频率分布直方图（对数尺度）

## 安装

### 前置要求
- Rust 1.70+ (https://www.rust-lang.org/tools/install)
- gnuplot (可选，用于生成PNG图表)

### 编译
```bash
cargo build --release
```

编译后的可执行文件位于: `target/release/kmer_analyzer`

## 使用方法

### 子命令说明

程序支持两个子命令：

#### 1. `analyze` - 分析K-mer频率并输出Top结果

```bash
kmer_analyzer analyze --input input.fasta --k 11 --threads 8
```

| 参数 | 短选项 | 默认值 | 说明 |
|------|--------|--------|------|
| `--input` | `-i` | 必填 | FASTA文件路径 |
| `--k` | `-k` | 11 | K-mer长度 |
| `--top` | `-t` | 10 | 输出前N个最频繁的K-mer |
| `--threads` | `-T` | 4 | 使用的线程数 |

#### 2. `plot` - 生成K-mer频率分布可视化

```bash
kmer_analyzer plot --input input.fasta --k 11 --output kmer_dist
```

| 参数 | 短选项 | 默认值 | 说明 |
|------|--------|--------|------|
| `--input` | `-i` | 必填 | FASTA文件路径 |
| `--k` | `-k` | 11 | K-mer长度 |
| `--threads` | `-T` | 4 | 使用的线程数 |
| `--output` | `-o` | kmer_distribution | 输出文件基名 |
| `--csv-only` | - | false | 仅生成CSV文件，跳过gnuplot |
| `--bins` | - | 50 | 直方图分箱数量 |

### 示例

```bash
# 使用8线程分析11-mer，输出Top 20
kmer_analyzer analyze -i genome.fasta -k 11 -t 20 -T 8

# 生成15-mer频率分布图，输出到my_kmer_plot.*
kmer_analyzer plot -i genome.fasta -k 15 -o my_kmer_plot -T 16

# 仅生成CSV文件，不调用gnuplot
kmer_analyzer plot -i genome.fasta -k 11 --csv-only

# 使用100个分箱生成更精细的分布图
kmer_analyzer plot -i genome.fasta -k 11 --bins 100
```

## 输出文件说明

使用`plot`子命令会生成以下文件：

| 文件 | 说明 |
|------|------|
| `*.csv` | 直方图数据，包含bin_start, bin_end, count, density四列 |
| `*.gp` | gnuplot脚本文件 |
| `*.png` | 生成的PNG图表（需安装gnuplot） |

## 核心实现

### 1. 内存优化 - 2位编码
每个DNA碱基用2位表示：
- A = 00
- T = 01  
- G = 10
- C = 11

这样11-mer只需要22位，存储在u64中，相比Vec<u8>节省约70%内存。

### 2. 多线程策略
- 序列均匀分割为N个块（N=线程数）
- 每个线程独立处理一个块，生成局部HashMap
- 使用Rayon的reduce操作合并所有结果

### 3. FASTA解析
- 支持多行序列
- 自动跳过头部注释行（以>开头）
- 自动过滤空白字符和换行符
- 标准化碱基大小写（统一转为大写）
- 跳过含N的K-mer

### 4. 容错处理
- **简并碱基支持**：识别所有IUPAC简并碱基（N/Y/R/W/S/M/K/B/D/H/V）
- **安全编码**：含非标准碱基的K-mer会被安全跳过，不会导致Panic
- **统计信息**：显示标准碱基数和简并碱基数
- **进度报告**：显示处理/跳过的K-mer数量
- **边界保护**：K=0时给出友好错误提示
- **空结果处理**：无有效K-mer时给出提示而非崩溃
- **未知字符**：任何未知字符都被当作N处理

### 5. 可视化实现
- 自动计算频率分布直方图
- 对数尺度Y轴，适合基因组数据的长尾分布
- 生成带密度曲线的彩色柱状图
- 即使没有gnuplot也能生成CSV供其他工具使用

## 性能特点

| K值 | 理论唯一K-mer数 | 内存估算 (HashMap<u64, u32>) |
|-----|----------------|---------------------------|
| 11 | 4^11 = 4,194,304 | ~64MB |
| 15 | 4^15 = 1,073,741,824 | ~16GB (最坏情况) |

对于人类基因组（约30亿碱基），11-mer分析通常需要4-8GB内存，取决于序列多样性。

## 项目结构

```
kmer_analyzer/
├── Cargo.toml          # 项目配置和依赖
├── src/
│   └── main.rs         # 主程序入口
├── test.fasta          # 标准序列测试文件
└── test_degenerate.fasta # 含简并碱基的测试文件
```

## 依赖库

- `rayon`: 数据并行处理
- `clap`: 命令行参数解析（支持子命令）

## 测试

使用提供的test.fasta进行测试：
```bash
cargo run --release -- analyze -i test.fasta -k 4 -T 2
```

生成分布图：
```bash
cargo run --release -- plot -i test.fasta -k 4 -o test_plot
```

预期输出将显示AAAA、TTTT、CCCC、GGGG等高重复K-mer排在前列。

## 使用Python可视化CSV

如果没有gnuplot，可以使用Python+matplotlib生成图表：

```python
import pandas as pd
import matplotlib.pyplot as plt

df = pd.read_csv('kmer_distribution.csv')
x = (df['bin_start'] + df['bin_end']) / 2

fig, ax1 = plt.subplots(figsize=(10, 6))
ax1.bar(x, df['count'], width=(df['bin_end'] - df['bin_start']), alpha=0.7, label='Frequency')
ax1.set_yscale('log')
ax1.set_xlabel('K-mer Count')
ax1.set_ylabel('Number of K-mers (log10)')
ax1.set_title('K-mer Frequency Distribution (Log Scale)')
ax1.grid(True, alpha=0.3)
ax1.legend()

plt.tight_layout()
plt.savefig('kmer_distribution.png', dpi=150)
```
