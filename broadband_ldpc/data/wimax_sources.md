# WiMAX 矩阵的版本与核验

本模块采用 IEEE Std 802.16e-2005 的 WirelessMAN-OFDMA 可选 LDPC。第 8.4.9.2.5.1 节印刷页 628–629 给出 6 张基矩阵，分别为 1/2、2/3 A、2/3 B、3/4 A、3/4 B 和 5/6。第 8.4.9.2.5.2 节的表 333a 列出 19 种发送码长。对每张基矩阵取 $Z=24,28,\ldots,96$，发送码长 $N=24Z$，合计 114 个该版本的配置。原文 PDF 的 SHA-256 为 `2f34bf319191ba12c35ec50a55c6f11154b1c23a516322e8660ae34b6322acbf`。[IEEE 版本记录](https://standards.ieee.org/ieee/802.16e/3659/) · [标准原文，第 8.4.9.2.5 节](https://ptolemy.berkeley.edu/projects/ofdm/ergen/docs/80216e.pdf#page=670)

## 发送位与矩阵的对应

基矩阵中每个负元素展开为全零子块。对于非负数 $a$，2/3 A 的位移为 $a\bmod Z$，其他码型的位移为 $\lfloor aZ/96\rfloor$。对子块的第 $i$ 行，1 位于第 $(i+\mathrm{shift})\bmod Z$ 列。解交织并按需合并重复，恢复单个 LDPC 码字后，发送位 $j$ 对应母矩阵第 $j$ 列。前 $K$ 位为系统信息位，后 $N-K$ 位为校验位。基矩阵的数据和已展开的二进制矩阵均按此方向核验。

## 5/6 的两个数值

2005 年定版的第 4 个块行、第 1 个块列写 **50**。当 $N=576,Z=24$ 时它展开为右移 12 位。因此二进制矩阵的第 72 行与第 12 列相连（下标从 0 起）。另一份公开实现 YALDPC 在同一位置写 **68**，右移 17 位。同一位置的其他 23 行也会随之变化。两个展开矩阵共有 48 个非零坐标的差异，全部集中在行 72–95、列 0–23。库中以 `wimax-56-z24` 表示按 2005 版生成的配置，`wimax-56-z24-alt68` 用于单独检验另一张公开实现矩阵。Myers 的源代码把 68 归于 2012 版，在此仅记录其作者陈述，当前标准配置的版次认定来自逐表核对的 2005 原文。[标准原文，印刷页 629](https://ptolemy.berkeley.edu/projects/ofdm/ergen/docs/80216e.pdf#page=671) · [YALDPC 对照表](https://github.com/talenik/YALDPC/blob/7ac1cd6261e485b3cd91b2a1da5728c17d2bb50f/lib/IEEE80216_LDPC.m) · [Myers 对两个数值的说明](https://github.com/myersw12/wimax_ldpc_lib/blob/d49477444d62da518ff2c5629bca6abe57e8d06a/python_ldpc/ldpc_utils.py#L71-L87)

## 可重复核验

1. 从定版原文提取 6 张基矩阵，展开每种标准允许的 $Z$，逐个比对 Myers 的 114 个完整 `.alist`。全部矩阵的每个非零坐标和循环移位方向一致。同时又比较了 YALDPC 的六张表及全部 114 次展开。前五种码型的 95 个配置全部一致，5/6 在每个 $Z$ 上仅上述子块有差异。[114 个独立稀疏文件](https://github.com/myersw12/wimax_ldpc_lib/tree/d49477444d62da518ff2c5629bca6abe57e8d06a/alist) · [YALDPC 基矩阵](https://github.com/talenik/YALDPC/blob/7ac1cd6261e485b3cd91b2a1da5728c17d2bb50f/lib/IEEE80216_LDPC.m)
2. `wimax_reference.json` 为每项保存完整参考矩阵的 SHA-256，以及一个非零码字的校验位。将矩阵形状、CSR 行指针和逐行排序的列索引依次编码为小端无符号 32 位整数后计算摘要。以配置 ID 的 ASCII 编码为 SHAKE-256 输入，取前 $K$ 位（每字节先读最高位）作为信息，使用参考矩阵在 GF(2) 上求解校验位，每字节从高位起打包。所有配置的校验位列子矩阵在求解时均为满秩。114 个标准项的参考矩阵来自 Myers 预先展开的文件，68 的单项参考来自 YALDPC 的表和循环位移规则。
3. 执行 `python -m unittest tests.test_wimax -v`，可逐项重建矩阵并比对摘要，用上述参考码字检验零综合，再翻转一个系统位检验非零综合。目录 `wimax_reference/` 保留 Myers 的一份完整示例矩阵及其 MIT 许可证，以便直接逐行复查 5/6 特例。此核验没有使用终端录波。[示例文件与许可所在的上游仓库](https://github.com/myersw12/wimax_ldpc_lib/tree/d49477444d62da518ff2c5629bca6abe57e8d06a)
