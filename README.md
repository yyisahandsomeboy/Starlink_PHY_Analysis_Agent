# Starlink 下行 AR4JA 校验矩阵候选库

**只有发送码长，码族也未知时，可以用本仓库的[宽带无线 LDPC 候选库](broadband_ldpc/README.md)。** 它覆盖 DVB-S2/S2X、5G NR、Wi-Fi、WiMAX、AR4JA，以及 CMMB、ISDB-S3、CCSDS 高码率遥测等卫星 LDPC 配置。每项可查发送位序和验证依据。在仓库根目录运行 `python broadband_ldpc/ldpc_catalog.py query --n 9216` 即可看到同一码长有哪些候选。以下命令用于单独分析 AR4JA。

输入发送码长 $N$ 即可查询，用已知的信息长度 $K$ 或实测 MCS 可继续筛选。查询按 **星链录波实测 → CCSDS 标准 → 其余规则派生** 排序。每条记录均可导出用于码字校验的发送域矩阵、用于软译码的稀疏母码矩阵，以及两者之间的位位置映射。

本库覆盖 **12 种发送码长、30,343 种码**。候选库对全部 12 种码长按 8 位步进枚举前缀缩短与删余，共有 72,915 套派生参数，去重后为 **30,334 种前缀码**。其中 20 张矩阵对应 UT 和西电录波中已有证据的 25 个 MCS。另收录 **9 张 CCSDS 标准矩阵**，带录波或标准依据的优先条目共 **29 条**。录波中的帧同步、解映射和码字切分需在查询前完成。

## 查询与导出

索引查询使用 Python 3.10 或更高版本的标准库。导出 MATLAB 文件需要 NumPy 和 SciPy。从仓库根目录执行以下命令。

```bash
python -m pip install -r requirements.txt
python catalog.py summary
python catalog.py query --n 6144
python catalog.py query --n 2048 --k 1024 --m 512
python catalog.py query --mcs 5
python catalog.py show ccsds-2048-1024-512
python catalog.py export ccsds-2048-1024-512 ccsds2048.mat
python catalog.py export 2048-1024-512 mcs5.mat
```

只知道 `N=6144` 时，查询返回 2,686 条记录。首条 `ccsds-6144-4096-1024` 是标准矩阵，其后是 2,685 个前缀候选。若同时指定 `--k 4096 --m 1024`，查询只返回这个标准 ID 和前缀 ID `6144-4096-1024`。对于同时存在实测和标准矩阵的尺寸，必须保留完整 ID。下面两对条目在相同 $N,K,M$ 下发送不同的奇偶位。`query --mcs` 只返回对应的实测条目。

| $N,K,M$ | 星链实测 ID | 已验证 MCS | CCSDS 标准 ID |
|---|---|---|---|
| 2048, 1024, 512 | `2048-1024-512` | 5 | `ccsds-2048-1024-512` |
| 8192, 4096, 2048 | `8192-4096-2048` | 3、12、27 | `ccsds-8192-4096-2048` |

原有 `N-K-M` 编号均保留。`query --n 8192 --k 6144` 返回四条前缀候选，其中 `8192-6144-1024` 对应西电实测 MCS68。`show` 和 `query --json` 提供编码布局、参数、来源及矩阵摘要等详细信息。通过 `--db 路径` 可在子命令前指定其他数据库。

也可按专利编号检索尺寸。例如 `query --patent-mcs 40` 根据图 4 给出的 $N=576,K=360$ 返回七种候选。专利给出的是尺寸证据，实际矩阵仍需录波识别。图中的 MCS0 是 BCC 控制头，仅作为来源记录保存。[SpaceX 专利图 4](https://patentimages.storage.googleapis.com/2e/62/5b/a6a6a593992f87/US11792832.pdf#page=5)

## 各码长的收录范围

在 **1280、1536、5120、6144、20480、24576、32768** 位这七种码长上，库中各有一张 CCSDS 标准矩阵，并新增了合计 **20,577 个前缀候选**。这些码长出现在标准中，新增前缀候选的编码关系仍待星链录波验证。表中“已实测”计入同一行的前缀候选数。标准行的 $K$ 是信息位数，$M$ 是子阵尺寸，均以位计。[CCSDS 131.0-B-6，第 8.4 节及表 8-5](https://ccsds.org/wp-content/uploads/gravity_forms/5-448e85c647331d9cbaf66c096458bdd5/2026/06/131x0b6ec1.pdf#page=64)

| 发送码长 $N$ | 前缀候选 | 其中已实测 | 标准矩阵 $(K,M)$ | 查询结果数 |
|---:|---:|---:|---|---:|
| 512 | 426 | 0 | — | 426 |
| 576 | 474 | 0 | — | 474 |
| 1,280 | 908 | 0 | (1024, 128) | 909 |
| 1,536 | 1,051 | 0 | (1024, 256) | 1,052 |
| 2,048 | 1,308 | 2 | (1024, 512) | 1,309 |
| 5,120 | 2,366 | 0 | (4096, 512) | 2,367 |
| 6,144 | 2,685 | 0 | (4096, 1024) | 2,686 |
| 8,192 | 3,198 | 5 | (4096, 2048) | 3,199 |
| 16,384 | 4,351 | 13 | — | 4,351 |
| 20,480 | 4,352 | 0 | (16384, 2048) | 4,353 |
| 24,576 | 4,607 | 0 | (16384, 4096) | 4,608 |
| 32,768 | 4,608 | 0 | (16384, 8192) | 4,609 |
| **合计** | **30,334** | **20** | **9 张** | **30,343** |

## 生成原理

**母码。** 三种 AR4JA 原型图分别有 $K_B=2,4,8$ 个信息子块和 3 个奇偶子块。按 CCSDS 置换表展开后，每块大小为 $M$，母码矩阵 $H_\mathrm{mother}$ 为 $3M$ 行、$(K_B+3)M$ 列。两种发送布局使用相同的母码列序，先放信息段，再放三个奇偶块 $p_0,p_1,p_2$。[CCSDS 131.0-B-6，第 8.4.2 节](https://ccsds.org/wp-content/uploads/gravity_forms/5-448e85c647331d9cbaf66c096458bdd5/2026/06/131x0b6ec1.pdf#page=61)

**前缀候选布局（`prefix`）。** 三种原型图与 $M\in\{128,256,512,1024,2048,4096,8192\}$ 全配对，给出 21 个派生起点。信息段前 $S$ 位固定为零并省略发送，奇偶段前 $D$ 位参与编码并省略发送。保留的两段按原位序拼接。对表中全部 12 种 $N$ 按 8 位步进枚举 $S,D$，信息和奇偶各至少保留 8 位。8 位是候选库采用的枚举间隔。具体档位的实际缩短和删余仍需样本支持。

$$
K=K_BM-S,\qquad P=3M-D,\qquad N=K+P.
$$

同一 $M$ 下，三个原型的信息列按前缀嵌套，同一 $(N,K,M)$ 的可行 $K_B$ 产生相同发送码，索引保存全部派生别名。七种 $M$ 在该布局下末端 $8\times8$ 的信息到奇偶响应两两不同。由此合并出表中的 30,334 个前缀条目。

**CCSDS 标准布局（`ccsds`）。** 标准规定九个 $(K_B,M)$ 配对。每档直接取 $K=K_BM$、$P=2M$、$N=K+2M$，完整发送信息段与 $p_0,p_1$，删去末尾的 $p_2$。由于 $p_2$ 在母矩阵最后 $M$ 条方程中对应单位阵，可用这些方程在 GF(2) 上从前 $2M$ 条方程中消去 $p_2$，得到 $2M\times N$ 的稀疏发送域校验矩阵。例如标准 2048 位码发送 $p_0,p_1$，同尺寸的实测 MCS5 发送 $p_1,p_2$。矩阵 ID 同时标识尺寸与发送布局。[CCSDS 131.0-B-6，第 8.4.2.5 条](https://ccsds.org/wp-content/uploads/gravity_forms/5-448e85c647331d9cbaf66c096458bdd5/2026/06/131x0b6ec1.pdf#page=61)

## SQLite 索引与重建

`catalog.sqlite3` 已保存 **20 张录波验证的矩阵和 9 张标准矩阵**的完整稀疏行。CSR 格式以 32 位行指针和 16 位非零列号保存，每张矩阵附支持集的 SHA-256。其余 30,314 个前缀条目在 SQLite 中保存构造参数，选中后可离线生成。`summary` 的 `aliases` 统计前缀派生参数组，`standard_matrices` 统计实际存储的标准矩阵。

可从随库的 SQLite 重建索引和矩阵。保存实测矩阵的旧版数据库也可作为 `--source-db` 输入，生成新版到另一文件。

```bash
python catalog_index.py rebuilt.sqlite3 --source-db catalog.sqlite3
python catalog.py --db rebuilt.sqlite3 summary
```

也可以下载研究仓库中的原始实测配置清单和行支持集，将它们放在当前目录再执行下面的命令。[实测配置清单](https://github.com/yyisahandsomeboy/starlink_phy/blob/e03a975ef91f2ee4e3149da27a5daede5d6b304f/matlab/protocol_receiver/models/ar4ja_observed_mcs.json) · [有效矩阵行支持集](https://github.com/yyisahandsomeboy/starlink_phy/blob/e03a975ef91f2ee4e3149da27a5daede5d6b304f/matlab/protocol_receiver/models/ar4ja_effective_rows.json)

```bash
python catalog_index.py rebuilt.sqlite3 --inventory ar4ja_observed_mcs.json --matrices ar4ja_effective_rows.json
```

## 从索引获得校验和译码矩阵

一次 `export` 生成一个 `.mat`。实测和标准条目的 `H_tx` 直接从 SQLite 读取。对其余前缀候选，导出器消去未发送奇偶位，求得 $p=A u$，并生成 $H_\mathrm{tx}=[A\mid I_P]$。所有 `H_tx` 均按发送位序计算综合征，`H_mother` 保留适合迭代译码的稀疏结构。

| MAT 变量 | 内容 |
|---|---|
| `H_tx` | $P\times N$ 的发送域校验矩阵，列与发送码字位置一一对应 |
| `H_mother` | $3M\times(K_B+3)M$ 的稀疏母码校验矩阵 |
| `tx_positions` | 按发送顺序排列的母码列号 |
| `shortened_positions` | 母码中固定为零并省略发送的列号 |
| `punctured_positions` | 母码中参与编码但没有接收观测的列号 |
| `N`、`K`、`P`、`M`、`K_B`、`S`、`D` | 该次导出采用的尺寸和参数 |
| `candidate_id`、`layout`、`metadata_json` | 索引编号、发送布局、来源及派生参数 |

位置向量使用 **MATLAB 的 1 基列号**。实际发送位、缩短位和删余位恰好覆盖母码的全部列。实测条目默认使用归档对应的母码别名，派生条目默认使用最小的可行 $K_B$。可用 `--k-b 4` 等参数选择另一套可行别名。例如 MCS68 的默认导出得到 $2048\times8192$ 的 `H_tx` 和 $3072\times11264$ 的 `H_mother`。

### MATLAB 校验

`rx_hard` 是按码字位序排列的 $N$ 个 0/1 位，已经去掉码字外的调制填充。校验使用 GF(2) 运算。

```matlab
d = load('mcs5.mat');
c = double(rx_hard(:));
assert(numel(c) == double(d.N) && all(c == 0 | c == 1));
syndrome = mod(double(d.H_tx) * c, 2);
passes = all(syndrome == 0);
```

### MATLAB 软译码

`rx_llr` 是同一位序的 $N$ 个软判决，正值偏向 0。把它们放回母码位置，缩短位使用强零先验，删余位使用中性 LLR 0。下面需要 Communications Toolbox。自定义译码器可用相同的矩阵和位置映射，并将缩短位设为硬约束。 [MathWorks `ldpcDecode` 文档](https://www.mathworks.com/help/comm/ref/ldpcdecode.html)

```matlab
d = load('mcs5.mat');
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

## 验证

### 随库可复跑的检查

```bash
python -m unittest -v test_catalog
```

回归测试核对全部 12 种码长的索引和排序、单个 6144 位前缀候选的发送位序及翻位负对照，以及九张标准矩阵的导出。它从标准 `H_tx` 反求准循环生成矩阵各块的首行，再与库内保存的 MathWorks 参考摘要比较。使用 Python、NumPy 和 SciPy 即可运行。[回归代码与九档参考摘要](test_catalog.py)

同一组 $(N,K,M)$ 也可以对应不同的码。只把第一个信息位置 1，2048 位标准码的奇偶段前四字节为 `CF A7 94 F4`，星链 MCS5 为 `71 EF 3F DF`。8192 位标准码为 `61 6D B5 83`，星链 MCS3/12/27 为 `32 4A FD 5D`。两个标准参考码字各自通过对应的标准矩阵校验，输入同尺寸的星链实测矩阵时均产生非零综合征。[RCC IRIG 106-24，第 2 章附录 2-D](https://www.trmc.osd.mil/wiki/download/attachments/335389015/106-24.pdf?api=v2#page=123)

### 研究归档和另行验算

- **星链实测证据。** UT 和西电的研究归档记录了 25 个 MCS 的实际样本、译码条件和通过数量，合并后对应 20 张发送域矩阵。有些档位的样本只有一个码字，MCS75、81 的部分样本使用已知填充辅助。原始记录逐档列出这些条件。[原 23 档的实测记录](https://github.com/yyisahandsomeboy/starlink_phy/blob/e03a975ef91f2ee4e3149da27a5daede5d6b304f/docs/AR4JA_OBSERVED_MCS.zh-CN.md) · [MCS42、93 的后续验证](https://github.com/yyisahandsomeboy/starlink_phy/blob/e03a975ef91f2ee4e3149da27a5daede5d6b304f/docs/UT_ARCHIVE_LDPC_RECOVERY.zh-CN.md)
- **归档矩阵与母码的代数一致性。** 对 20 张归档矩阵，按各自的缩短和删余布局，检查了母码生成的全部 **170,112 个信息基向量**。所得码字满足归档矩阵的全部校验方程。**87,936 是这 20 张矩阵的校验方程总行数。** 这一结果核对的是发送域编码关系。产生相同发送码的母码参数可以作为不同别名。[归档矩阵](https://github.com/yyisahandsomeboy/starlink_phy/blob/e03a975ef91f2ee4e3149da27a5daede5d6b304f/matlab/protocol_receiver/models/ar4ja_effective_rows.json)
- **导出后的录波重放。** 将归档的 UT MCS5 软符号（6 字）和西电 MCS68 软符号（7 字）输入导出的母矩阵。恢复的 **69,632 个发送位**与同一批观测经归档参考接收路径产生的码字逐位一致，均通过 `H_tx` 校验。对每字翻转首位后，MCS5 的综合征各有 2 位非零，MCS68 各有 4 位非零。逐位一致率的基准是参考译码输出，误码率和误帧率需要已知发送真值和更多样本。
- **CCSDS 独立参考。** 采用 MathWorks Satellite Communications Toolbox 的 CCSDS 生成矩阵，对九档合计 **64,512 个信息基向量**编码。所有参考码字通过对应 `H_tx` 的校验。另用 MATLAB R2024b 的原生 CCSDS 编码例程每档生成 3 个非零码字，27 字均通过发送域和母码校验。其中一个标准 2048 位码字的第 17 个软判决故意反号，母码软译码恢复了原码字。[CCSDS 标准编码原理](https://ccsds.org/wp-content/uploads/gravity_forms/5-448e85c647331d9cbaf66c096458bdd5/2026/06/131x0b6ec1.pdf#page=64) · [MathWorks CCSDS 遥测编码](https://www.mathworks.com/help/satcom/ref/ccsdstmwaveformgenerator-system-object.html)
- **派生码和数据库。** 对新增的七种码长各抽一个同时缩短和删余的候选，使用参考编码器产生的非零字复核两个域及位序，逐组翻转一个信息位和一个奇偶位均被检出。索引测试则穷尽检查了枚举范围。从当前 SQLite 及原始实测 JSON 分别重建，数据库字节一致，大小为 **4,898,816 字节（4.67 MiB）**，完整性和外键检查均通过。批量派生项的录波适用性、误帧率和译码复杂度各自待验。
