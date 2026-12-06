# 宽带无线 LDPC 校验矩阵候选库

本库用于从未知录波中辨认**单个 LDPC 码字**的编码配置。完成码字切分、得到发送位数 $N$ 后即可开始查询。$K$ 是可选筛选条件。找到候选后，同一个配置 ID 可以导出发送域校验矩阵、译码用母矩阵和逐位映射。每条记录分别给出标准依据、独立对照和录波证据。

## 第一版收录范围

| 码族 | 直接可导出的配置 | 采用的标准及构造 |
|---|---:|---|
| DVB-S2 / S2X | 64 | ETSI EN 302 307-1/-2 V1.4.1。55 张母矩阵由标准地址表和奇偶累加器生成，另外 9 项使用 VL-SNR 规定的缩短和删余布局。[来源与验证](data/dvb_sources.md) |
| 5G NR | 102 个基准配置 | 3GPP TS 38.212 V19.3.0。BG1、BG2 各覆盖 51 种提升尺寸。给定冗余版本等参数后可另外生成单码块的实际发送布局。[来源与验证](data/nr_sources.md) |
| Wi-Fi | 38 | IEEE 802.11-2020 与 802.11ay-2021。30 张 HT、DMG、CMMG、EDMG 母矩阵，另收 8 种固定发送布局。相同码长和码率的不同矩阵分别保留。[来源与验证](data/wifi_sources.md) |
| WiMAX | 114 个标准配置及 1 个逐项收录的备选 | IEEE 802.16e-2005 WirelessMAN-OFDMA。六张基矩阵各有 19 个提升尺寸，发送码长从 576 至 2304，每档相差 96 位。另存一条可与公开实现对照的 5/6 位移差异。[来源与验证](data/wimax_sources.md) |
| AR4JA | 30,343 | 复用固定版本的原库。包含 20 张经 25 个 MCS 录波验证的矩阵、9 张 CCSDS 标准矩阵、30,314 个其他前缀派生候选。[原库说明](vendor/ar4ja/README.md) · [固定版本](https://github.com/yyisahandsomeboy/Starlink_PHY_Analysis_Agent/tree/56ee29227d52ffddc674faf51b1eab4a65f4b093) |

配置数按可查询 ID 统计。部分 ID 共用母矩阵，发送布局可以不同。NR 和 Wi-Fi 运行时指定的速率匹配参数单独记录在导出 ID 中。新增四组协议的录波证据栏目前均为空。标准收录、矩阵自检通过、找到独立参考、在星链录波中验证是四件可分别核查的事。

## 从码长找到矩阵

在本目录执行以下命令，需要 Python 3.10 或以上、NumPy 和 SciPy。

```shell
python ldpc_catalog.py summary
python ldpc_catalog.py query --n 576
python ldpc_catalog.py query --n 576 --k 360
python ldpc_catalog.py query --n 6144 --family ar4ja --expand
python ldpc_catalog.py show ar4ja-2048-1024-512
python ldpc_catalog.py export ar4ja-2048-1024-512 mcs5.mat
```

- **只知道 $N$。** 先列可导出的实测、标准、逐项推测配置。批量派生候选默认显示数量。使用 `--expand` 展开，或用 `--k` 直接列出相应信息长度的条目。结果最后列出可能符合这个长度的码族、理由和还缺的参数。`--json` 给出结构化结果。
- **以 $N=576$ 为例。** WiMAX 有六个标准配置，因为 2/3 和 3/4 各有两张基矩阵。它们的 $K$ 取 288、384、432 或 480。加入星链专利 MCS40 的尺寸条件 $K=360$ 后，这六项全部排除，AR4JA 还剩七条前缀候选。专利给出的尺寸可以这样用来筛选，选出哪张矩阵仍需要码字证据。[专利图 4](https://patentimages.storage.googleapis.com/2e/62/5b/a6a6a593992f87/US11792832.pdf#page=5)
- **即使 $N,K$ 都已知，也要保留配置 ID。** 查 $N=2048,K=1024$ 时，`ar4ja-2048-1024-512` 是实测 MCS5，`ar4ja-ccsds-2048-1024-512` 是 CCSDS 标准码。对同一个仅首位为 1 的信息词，两者的前四个奇偶字节分别为 `71 EF 3F DF` 和 `CF A7 94 F4`。同样，Wi-Fi 的 `wifi-dmg-672-1_2` 和 `wifi-cmmg-672-1_2` 各自对应不同的矩阵。[AR4JA 参考响应](vendor/ar4ja/README.md) · [Wi-Fi 矩阵说明](data/wifi_sources.md)

条件线索只有在补齐位序所需参数后才能导出。例如下面两条命令依次导出一个固定 WiMAX 标准码和一个有独立参考码字的 NR 速率匹配实例。第二条的实际 $N=1692$，填充前的母码信息区有 $22\times24=528$ 位，去掉 12 个 NULL 后 $K=516$。

```shell
python ldpc_catalog.py export wimax-12-z24 wimax576.mat
python ldpc_catalog.py export nr-bg1-z24 nr1692.mat --set e=1692 --set rv=1 --set qm=4 --set filler=12 --set ncb=1558
```

参数会写进可复用的完整 ID，例如 `nr-bg1-z24@e=1692,filler=12,ncb=1558,qm=4,rv=1`。对这个 ID 执行 `show` 可查看实际 $N,K$、参数、母矩阵形状和发送位序的参考记录。NR 的基准 ID 默认对应编码器输出 $d$，速率匹配实例对应 $f$。Wi-Fi 的 `shorten`、`puncture`、`repeat` 使用分配到**该码字**的位数。将接收数据放在导出记录说明的处理阶段十分重要，解交织、解扰、解扩及跨码字分配取决于协议。

## 导出的矩阵怎样用

| MAT 字段 | 含义与用法 |
|---|---|
| `H_tx` | 列对应已排列的 $N$ 个发送位。计算 $H_{tx}b\bmod 2$ 检验硬判决码字。 |
| `H_mother` | 含全部变量节点的稀疏母矩阵，用于软译码。 |
| `tx_positions` | 第 $j$ 个发送位对应的母矩阵列号。可能跳过某些列，也可能重复。 |
| `shortened_positions`、`punctured_positions` | 分别为已知零的列、未发送且未知的列。所有导出的 MAT 位置向量均从 **1** 开始。 |
| `N`、`K`、`candidate_id`、`metadata_json` | 实际发送位数、扣除缩短或填充后的信息位数、完整配置 ID 和证据元数据。极端删余时，可独立观测的信息维数还会降低。 |

例如在 MATLAB 中，`s = mod(double(H_tx) * double(bits(:)), 2)`，`nnz(s)` 给出违反的校验方程数。用多条不同的非零码字对候选做比较，并将留出的码字用于复验。若 `size(H_tx,1)==0`，当前位序下完全没有可观测的校验方程。只有重复位相等约束时，零综合只能说明重复位置一致。噪声也会使正确矩阵出现非零综合。

软译码时，取正值表示倾向 0 的 LLR，将接收 LLR 累加到 `tx_positions` 指定的母码列。删余位置初始化为 0，已知零的位置使用译码器允许的正饱和值，然后用 `H_mother` 迭代。针对存在删余的码，生成 `H_tx` 时需要在 GF(2) 上消去未知的母码变量。直接截取母矩阵的已发送列会留下本应由未知位参与的方程。投影还会为重复位置添加相等约束。

## 存储、版本和证据

标准移位表和 DVB 的稀疏地址表在 `data/`。配置索引按协议生成，完整矩阵在导出时展开。AR4JA 适配器读取 `vendor/ar4ja/catalog.sqlite3`，其中存有实测及标准矩阵的稀疏原件，其余条目保存派生参数。随库保留上游导出器和每个固定文件的 SHA-256。查询 AR4JA 时自动核对版本和文件摘要，应用无需从 GitHub 下载数据。[AR4JA 版本锁](vendor/ar4ja/LOCK.json)

| 记录字段 | 查什么 |
|---|---|
| `origin` | `observed` 为录波实测，`standard` 为标准配置，`hypothesis` 为有逐项理由的推测，`batch` 为批量规则派生 |
| `standard`、`clause`、`url` | 标准或参考资料的名称、具体条款和出处 |
| `self_check`、`independent`、`capture` | 自检覆盖范围、独立资料或参考实现、实测录波依据。空值表示该项尚无记录 |
| `reason`、`wire_independent` | 推测项入库的具体理由；导出时，若有单列的独立发送位序向量，此字段给出精确实例的参考键 |

新增推测时，先按独立 ID 收录一个具体配置，填写可检验的差异、依据、发送映射及反例。积累到足以支持整组派生的证据后，再增加批量生成规则。这样，同一种码长可以同时保留多个有依据的候选。

## 离线安装与复验

已经安装 NumPy、SciPy 的环境可直接运行。随交付的 Windows x64 离线包附 CPython 3.11 对应的两个 wheel。解压后在本目录执行以下命令即可安装依赖并复验。其他平台可在准备机下载适配该平台的 wheels，用同一个脚本打包。

```shell
python -m pip install --no-index --find-links wheels -r requirements.txt
python -B -m unittest discover -s tests -v
python ldpc_catalog.py query --n 576 --k 360
```

从 Git 工作副本可运行 `python package_offline.py --wheel-dir WHEEL目录 --output 离线库.zip`。包内 `SHA256SUMS` 列出各文件的 SHA-256。协议测试包括非零码字、单比特翻转和位映射。公共投影测试穷举小码的所有码字，核对每个可见发送序列是否恰好满足导出的校验方程。四组协议各自的来源说明列出了逐项独立对照覆盖的范围。
