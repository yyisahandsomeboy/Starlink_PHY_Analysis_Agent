# Starlink 下行 AR4JA 校验矩阵候选库

这个库用于从发送码长 $N$ 查找候选 LDPC 码。已知信息长度 $K$ 时可以进一步筛选，已知已经验证过的 MCS 时可以直接定位有效码。选中一条候选后，可以离线导出发送域校验矩阵、稀疏母码校验矩阵和两者之间的位位置映射，用于录波校验和软译码。

库覆盖 **9,757 种有效码**、**25,030 套派生参数**。UT 和西电的 **25 个实测 MCS** 对应其中 **20 张已验证的发送域矩阵**。专利图 4 提供额外的尺寸证据，未验证的派生码可用于后续录波比对。候选查询和矩阵导出以已经提取的码字为使用场景，帧同步、调制解映射和码字切分由接收链完成。

## 快速开始

需要 Python 3.10 或更新版本。`summary`、`query`、`show` 使用 Python 标准库，导出矩阵另需 NumPy 与 SciPy。下面的命令在仓库根目录执行。

```bash
python -m pip install -r requirements.txt
python catalog.py summary
python catalog.py query --n 8192
python catalog.py query --n 8192 --k 6144
python catalog.py query --mcs 68
python catalog.py show 8192-6144-1024
python catalog.py export 8192-6144-1024 mcs68.mat
```

`query --n 8192 --k 6144` 返回四条候选，母码子阵尺寸分别为 $M=1024,2048,4096,8192$。其中 `8192-6144-1024` 关联西电实测 MCS68。索引编号按 `N-K-M` 表示。`show` 返回该条目的全部派生别名、实测关联、专利关联和证据状态。批量处理可以使用 `query --json`。默认读取仓库根目录的 `catalog.sqlite3`，切换数据文件时把 `--db 路径` 放在子命令前。

也可以从专利图 4 的档位反查尺寸。例如 `query --patent-mcs 40` 用 $N=576,\ K=360$ 查出七个候选。MCS40 的编号关联来自图 4，每条候选的实际编码关系还要通过录波确认。图中 MCS0 明确标为 BCC–BPSK，作为来源记录保留。 [SpaceX 专利图 4](https://patentimages.storage.googleapis.com/2e/62/5b/a6a6a593992f87/US11792832.pdf#page=5)

## 生成原理

### 1. 展开母码

库以 CCSDS AR4JA 的三种原型图为构造起点，信息子块数 $K_B$ 分别为 $2,4,8$，每个原型图有三个奇偶子块。置换表提供七种子阵尺寸 $M=128,256,512,1024,2048,4096,8192$。三种原型图与七个尺寸全配对给出 21 种母码组合。CCSDS 表 7-2 规定的九种配对是其中一个子集。例如 $(K_B,M)=(8,1024)$ 属于全配对范围，录波中的 MCS68 支持这一构造。 [CCSDS 131.0-B-5 `7.4.2，表 7-2 至 7-4](https://ccsds.org/Pubs/131x0b5.pdf#page=54)

按置换参数展开后，母码校验矩阵 $H_\mathrm{mother}$ 有 $3M$ 行、$(K_B+3)M$ 列。列顺序采用实测模型的构造约定，先放 $K_BM$ 个系统信息位，再放三个连续奇偶子块。

### 2. 在母码上做固定前缀缩短和删余

信息段的前 $S$ 位在编码前固定为零，发送时省略。奇偶段的前 $D$ 位参与完整母码的编码，但不发送。保留的后缀按原顺序拼接成发送码字。记发送奇偶位数为 $P=N-K$，则

$$
K=K_BM-S,\qquad P=3M-D,\qquad N=K+P.
$$

给定 $N,K,K_B,M$，就可以反算 $S=K_BM-K$ 与 $D=3M-(N-K)$。库枚举 $N\in\{512,576,2048,8192,16384\}$，取 $K,P\ge 8$，并要求 $S,D$ 是非负的 8 位倍数。这允许保留不足一个子块的位数。

8 位是兼容已知尺寸的建库步进。实测构造的缩短与删余量都按 128 位对齐，而专利 MCS40 的 $N=576,K=360$ 给出 $P=216$。$\gcd(128,360,216)=8$，因此 128 位步进会漏掉这个尺寸。MCS125 的 $K=1696,P=352$ 也需要更细的网格。图 4 的编码符号数以调制符号为单位，库使用表中的编码位数 $N$。 [SpaceX 专利图 4](https://patentimages.storage.googleapis.com/2e/62/5b/a6a6a593992f87/US11792832.pdf#page=5)

### 3. 合并相同的有效码

在相同 $M$ 下，较小的原型图可以通过移除较大原型图的信息列前缀得到。继续做前缀缩短时，只要最终 $N,K$ 相同，所保留的信息位到发送奇偶位的映射就相同。因此一条有效码下保留所有可行的 $K_B$ 别名，查询时还原每个别名的 $S,D$。

不同 $M$ 用固定发送位序下的奇偶响应区分。所有候选都保留最后 8 个信息位和最后 8 个奇偶位。逐个激励这 8 个信息位得到的 $8\times8$ 响应，在七种 $M$ 之间两两不同。因此给定 $N,K$ 时，不同的 $M$ 对应不同的有效码。索引以 $(N,K,M)$ 为键。

| 发送码长 $N$ | 有效码 | 派生参数组 |
|---:|---:|---:|
| 512 | 426 | 1,247 |
| 576 | 474 | 1,369 |
| 2048 | 1,308 | 3,605 |
| 8192 | 3,198 | 8,315 |
| 16384 | 4,351 | 10,494 |
| **合计** | **9,757** | **25,030** |

## SQLite 索引与证据

SQLite 文件保存全部候选、MCS 关联和 20 张实测矩阵。实测矩阵按 CSR 存储，每行的非零列位置使用 16 位整数，行指针使用 32 位整数。原型图和置换表以紧凑参数保存在代码中，派生矩阵在选中候选后展开，可以在离线环境使用。

可以同时查看三类证据。

- **录波已验证。** 候选与已有实测矩阵关联。实测 MCS、矩阵 SHA-256 和来源随条目返回。同一个有效码可能关联多个 MCS。
- **专利给出尺寸。** 候选与图 4 的一个或多个 $(N,K)$ 示例兼容。一个专利示例可以关联多条候选。
- **规则派生。** 条目来自约定的母图、位序和派生规则。缺少录波验证的派生条目仍可导出矩阵，用于后续实验。

数据库可以用随库发布的证据重新构建，生成到另一个路径。

```bash
python catalog_index.py rebuilt.sqlite3 --source-db catalog.sqlite3
python catalog.py --db rebuilt.sqlite3 summary
```

也可以用生成本库时的 `ar4ja_observed_mcs.json` 与 `ar4ja_effective_rows.json` 重建。构建器会校验实测矩阵的 SHA-256、尺寸、索引关系和 SQLite 完整性。

```bash
python catalog_index.py rebuilt.sqlite3 --inventory ar4ja_observed_mcs.json --matrices ar4ja_effective_rows.json
```

## 从索引获得校验和译码矩阵

导出一个候选得到一个 `.mat` 文件。实测条目的 `H_tx` 使用归档的有效矩阵；规则派生条目从母码奇偶方程消去未发送的奇偶位，求得保留奇偶与保留信息之间的映射 $p=A u$，导出 $H_\mathrm{tx}=[A\mid I_P]$。这两种表示都可以在发送位序下计算综合征。母码矩阵保留了适合迭代译码的稀疏结构。

| MAT 变量 | 内容 |
|---|---|
| `H_tx` | $P\times N$ 的发送域校验矩阵，列与发送码字位置一一对应 |
| `H_mother` | $3M\times(K_B+3)M$ 的稀疏母码校验矩阵 |
| `tx_positions` | 按发送顺序排列的母码列号 |
| `shortened_positions` | 母码中固定为零并省略发送的列号 |
| `punctured_positions` | 母码中参与编码但没有接收观测的列号 |
| `N`、`K`、`P`、`M`、`K_B`、`S`、`D` | 该次导出采用的尺寸和参数 |
| `candidate_id`、`metadata_json` | 索引编号、证据及等价派生参数 |

位置向量使用 **MATLAB 的 1 基列号**。实际发送位、缩短位和删余位恰好覆盖母码的全部列。实测条目默认使用归档对应的母码别名，派生条目默认使用最小的可行 $K_B$。可用 `--k-b 4` 等参数选择另一套可行别名。例如 MCS68 的默认导出得到 $2048\times8192$ 的 `H_tx` 和 $3072\times11264$ 的 `H_mother`。

### MATLAB 校验

`rx_hard` 是按码字位序排列的 $N$ 个 0/1 位，已经去掉码字外的调制填充。校验使用 GF(2) 运算。

```matlab
d = load('mcs68.mat');
c = double(rx_hard(:));
assert(numel(c) == double(d.N) && all(c == 0 | c == 1));
syndrome = mod(double(d.H_tx) * c, 2);
passes = all(syndrome == 0);
```

### MATLAB 软译码

`rx_llr` 是同一位序的 $N$ 个软判决，正值偏向 0。把它们放回母码位置，缩短位使用强零先验，删余位使用中性 LLR 0。下面需要 Communications Toolbox。自定义译码器可用相同的矩阵和位置映射，并将缩短位设为硬约束。 [MathWorks `ldpcDecode` 文档](https://www.mathworks.com/help/comm/ref/ldpcdecode.html)

```matlab
d = load('mcs68.mat');
rx = double(rx_llr(:));
assert(numel(rx) == double(d.N) && all(isfinite(rx)));
mother_llr = zeros(size(d.H_mother, 2), 1);
mother_llr(d.tx_positions) = rx;
mother_llr(d.shortened_positions) = max(100, 1 + max(abs(rx)));
cfg = ldpcDecoderConfig(logical(d.H_mother));
decoded = ldpcDecode(mother_llr, cfg, 90, 'OutputFormat', 'whole');
decoded_tx = decoded(d.tx_positions);
assert(all(decoded(d.shortened_positions) == 0));
assert(all(mod(double(d.H_mother) * double(decoded), 2) == 0));
assert(all(mod(double(d.H_tx) * double(decoded_tx), 2) == 0));
decoded_info = decoded_tx(1:double(d.K));
```

发送域矩阵的系数在消去删余位后可能变密，导出的文件体积和生成时间取决于候选。库本体只随已保存的实测矩阵和索引变化。译码是否收敛取决于候选、观测质量和译码算法。对未知档位做识别时，可以用这些导出包在同一批软观测上比较候选，并用独立录波验证预测的奇偶位。

## 发布前验证

- 自带数据库为 2,437,120 字节，约 2.32 MiB。用随库数据库重建后，当前环境的输出与原文件逐字节一致。
- 对全部 20 张实测矩阵，在每个系统信息基向量上核对母码投影和归档矩阵。87,936 条归档校验关系均通过。
- 分别导出西电 MCS68（四帧七个码字）和 UT MCS5（一帧六个码字）。两个导出包的发送域矩阵均通过参考码字校验。各码字翻转第一位后，综合征均为非零。把真实录波的 LLR 按导出的位位置放回母码，使用稀疏最小和译码器后，13 个码字的 **69,632 个发送位逐位匹配参考**。
- 用非零合成码字核对派生候选的两种矩阵，包括专利的 $576/360$、$K=8$、$P=8$ 以及较长码字。合成结果验证构造和位映射，录波证据仍按条目单独记录。
- 在原生 MATLAB 中读入 MCS68 导出包，通过 Communications Toolbox 纠正了合成软输入中的一个错误位，并验证了母码和发送域综合征。
