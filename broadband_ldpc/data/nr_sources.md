# 5G NR 单码块配置与来源

本库收录 3GPP TS 38.212 V19.3.0（Release 19，2026 年 4 月）表 5.3.2-1 的全部 51 种提升尺寸，分别搭配 BG1 和 BG2，共 102 个母码配置。表 5.3.2-2、5.3.2-3 给出非零子块的位置与八组移位值。每项展开为右移的循环置换矩阵，移位值对所选提升尺寸取模。[标准原文，第 5.3.2 节](https://www.etsi.org/deliver/etsi_ts/138200_138299/138212/19.03.00_60/ts_138212v190300p.pdf#page=21)

| 基图 | 母矩阵行 × 列 | 无填充时的信息位 | 编码器输出 $d$ 的位数 |
|---|---|---:|---:|
| BG1 | $46Z_c\times68Z_c$ | $22Z_c$ | $66Z_c$ |
| BG2 | $42Z_c\times52Z_c$ | $10Z_c$ | $50Z_c$ |

**固定配置的入口。** 例如 `nr-bg1-z24` 表示 BG1、提升尺寸 24。其默认映射对应第 5.3.2 节的 $d$ 序列，母码最前面的 $2Z_c$ 个系统位已删余。该入口以零填充位数和编码器输出顺序为基准；实际接收的是速率匹配后的 $f$ 序列时，应使用下面的参数。

**速率匹配的入口。** 输入是已去除物理信道扰码并从多码块分配中切出的一个码块，位序为第 5.4.2.2 节的 $f$。通过 `--set e=...`、`--set rv=...`、`--set qm=...` 明确该码块的发送位数、冗余版本和调制阶数（每符号编码位数）。`filler` 是信息段末尾已知为零的 NULL 位数，缺省 0。`ncb` 是圆形缓冲区长度，缺省为完整 $d$ 长度。有限缓冲区使用 $N_\mathrm{cb}=\min(N,N_\mathrm{ref})$。例如 `nr-bg1-z24` 可附加 `--set e=1692 --set rv=1 --set qm=4 --set filler=12 --set ncb=1558`。发送映射会跳过 NULL 位、处理重复和交织，供硬比特或 LLR 使用。传输块分段、层映射、调度资源与实际许可的 $E$、$Q_m$ 由上游接收链确定。[第 5.2.2 和 5.4.2 节](https://www.etsi.org/deliver/etsi_ts/138200_138299/138212/19.03.00_60/ts_138212v190300p.pdf#page=31)

**离线数据。** 两张 CSV 为 NVIDIA Sionna v0.19.2 转录的规范数表，保留上游字节、版权声明和 Apache-2.0 许可文本。BG1 有 316 个非零子块，BG2 有 197 个，两个表全部八组提升系数已与独立实现逐项对照。[BG1 数据](https://github.com/NVlabs/sionna/blob/v0.19.2/sionna/fec/ldpc/codes/5G_bg1.csv) · [BG2 数据](https://github.com/NVlabs/sionna/blob/v0.19.2/sionna/fec/ldpc/codes/5G_bg2.csv) · [上游许可证](https://github.com/NVlabs/sionna/blob/v0.19.2/LICENSE)

**独立对照。** `nr_reference.npz` 存放本项目用 MathWorks 5G Toolbox 的 `nrLDPCEncode` 和 `nrRateMatchLDPC` 产生的公开可复算测试输出。102 个无填充基准配置各有一条非零参考码字。BG1/$Z_c=24$ 和 BG2/$Z_c=16$ 各有四组附加参考向量，覆盖全部四个冗余版本、长度未按提升尺寸对齐的有限缓冲区、NULL 位、交织以及重复。参考输入比特模式和参数见 `tests/test_nr.py`。数组以发送顺序按字节高位优先打包，末尾不足一字节补零。使用 Python 即可离线重跑母码校验、发送域校验及位序逐位对照。录波验证状态独立记录。[编码器](https://www.mathworks.com/help/5g/ref/nrldpcencode.html) · [速率匹配](https://www.mathworks.com/help/5g/ref/nrratematchldpc.html)
