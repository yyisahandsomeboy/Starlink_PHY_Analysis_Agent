# ISDB-S3 卫星广播的内码和发送位序

采用 ARIB STD-B44 Version 2.1-E1 的主信号和 TMCC 控制信号。内码输入可以含外层 BCH 校验位。表中的 $K$ 指内层 LDPC 的信息区位数。数据依据是第 3.2 节表 3.2-1、第 3.4 节第 (2) 项及其附录 1、第 3.5 节和图 3.2-5。英文版 PDF 的 SHA-256 为 `2915d9842bb00f58686f400a4b1ff5fb253de04f374b5c0ba72d4745043779f6`。[ARIB 标准版次](https://www.arib.or.jp/english/std_tr/broadcasting/desc/std-b44.html) · [主信号格式](https://www.arib.or.jp/english/html/overview/doc/6-STD-B44v2_1-E1.pdf#page=20) · [初始地址与编码算法](https://www.arib.or.jp/english/html/overview/doc/6-STD-B44v2_1-E1.pdf#page=27)

| 主信号标称码率 | 实际 LDPC 码率 | 发送位数 $N$ | 信息位数 $K$ | 校验位数 $P$ |
|---|---|---:|---:|---:|
| 1/3 | 41/120 | 44880 | 15334 | 29546 |
| 2/5 | 49/120 | 44880 | 18326 | 26554 |
| 1/2 | 61/120 | 44880 | 22814 | 22066 |
| 3/5 | 73/120 | 44880 | 27302 | 17578 |
| 2/3 | 81/120 | 44880 | 30294 | 14586 |
| 3/4 | 89/120 | 44880 | 33286 | 11594 |
| 7/9 | 93/120 | 44880 | 34782 | 10098 |
| 4/5 | 97/120 | 44880 | 36278 | 8602 |
| 5/6 | 101/120 | 44880 | 37774 | 7106 |
| 7/8 | 105/120 | 44880 | 39270 | 5610 |
| 9/10 | 109/120 | 44880 | 40766 | 4114 |

## 从地址还原矩阵

给定实际码率 $r/120$，主信号有 $120\times374=44880$ 个发送位。信息区分成 $r$ 组，每组 374 位。第 $g$ 组的每个起始地址 $x$ 决定第 $j$ 位参与的校验方程 $(x+jq)\bmod P$，其中 $q=120-r$，$P=374q$。再加上当前校验位和前一校验位的累加器约束，即得完整矩阵；第一行仅含当前校验位以及该行的信息位。库中 `isdbs3_tables.json` 保存 11 张表的 899 行和 3,729 个起始地址。主信号的参考输入为一个完整时隙的内码码字，接收端按标准第 3.7 节撤销适用的比特交织，信息区保持发送时的能量扩散状态。[编码公式和常数](https://www.arib.or.jp/english/html/overview/doc/6-STD-B44v2_1-E1.pdf#page=28) · [交织规则](https://www.arib.or.jp/english/html/overview/doc/6-STD-B44v2_1-E1.pdf#page=51)

## TMCC 码字的两个固定零区域

`isdbs3-tmcc` 复用 `isdbs3-main-61-120` 的母矩阵。母码信息区按顺序是 **1870 个零、9614 位已扩散的 TMCC 数据（含 BCH）、11330 个零**。发送时保留中间 9614 位和全部 22066 个校验位，得到 $(N,K)=(31680,9614)$。TMCC 信号需要从一帧的各个调制时隙提取并按序拼接。[标准图 3.2-5](https://www.arib.or.jp/english/html/overview/doc/6-STD-B44v2_1-E1.pdf#page=24) · [第 3.5 节和图 3.5-1](https://www.arib.or.jp/english/html/overview/doc/6-STD-B44v2_1-E1.pdf#page=49)

| 字段 | Python 的 0 基半开区间 | MAT 的 1 基闭区间 |
|---|---|---|
| 已知零的位置 | `[0,1870)`、`[11484,22814)` | `1:1870`、`11485:22814` |
| 依次发送的母矩阵列 | `[1870,11484)`、`[22814,44880)` | `1871:11484`、`22815:44880` |

例如查询 `query --n 31680 --family isdbs3` 后可导出 `export isdbs3-tmcc tmcc.mat`。若把所有 13200 个零合并成一个零前缀，会得到相同的 $(N,K)$ 和不同的 $H_{tx}$。这项反例在回归测试中直接比较两个矩阵。

## 数表、矩阵和非零码字核对

- 用 ARIB 英文原文提取的地址表，与固定提交 `26c0e5a26d718c0847c35d31f96bbb44c796bf11` 的 isdb-rs 地址表逐行逐值比对，11 档全部一致。另核对日本 e-Gov 总务省令第 87 号附表 66 的数表。取得的 XML 在 93/120 档含前 47 行，其余十档含完整数表，853 个可比较行均一致。该附表与 ARIB 指定相同的编码规范。[isdb-rs 数表](https://github.com/a1678991/isdb-rs/blob/26c0e5a26d718c0847c35d31f96bbb44c796bf11/crates/isdbs3-core/src/ldpc_tables.rs) · [日本 e-Gov 省令](https://laws.e-gov.go.jp/law/423M60000008087)
- 在库外运行 isdb-rs 独立校验程序的 `build`，使用该项目自己的数表展开完整支持集。对每种配置记录母矩阵与发送域矩阵摘要。摘要依次输入形状、按行排序的 CSR 行指针和列号，均为小端 32 位无符号整数。TMCC 使用上述缩短位置，同时对照该项目的 TMCC 编码和接收端列映射。[独立矩阵构造](https://github.com/a1678991/isdb-rs/blob/26c0e5a26d718c0847c35d31f96bbb44c796bf11/tools/ldpc-vectors-check.py) · [TMCC 编码](https://github.com/a1678991/isdb-rs/blob/26c0e5a26d718c0847c35d31f96bbb44c796bf11/crates/isdbs3-core/src/tmcc.rs) · [TMCC 接收列映射](https://github.com/a1678991/isdb-rs/blob/26c0e5a26d718c0847c35d31f96bbb44c796bf11/crates/isdbs3-phy/src/tmcc.rs)
- `isdbs3_reference.json` 另存 12 条参考码字的非零奇偶段。信息位取配置 ID 的 ASCII 字节经 SHAKE-256 生成的前 $K$ 位，每字节高位优先。参考奇偶段用外部程序的方程逐行求解，并用其综合计算函数验证。离线测试分别检查母码字与发送码字的综合，对首末信息位、首末奇偶位分别翻转，共验证 48 个单比特反例。参考码字是合成内码测试向量。录波证据字段为空。
