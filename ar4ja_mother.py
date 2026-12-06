"""CCSDS AR4JA mother matrices with all parity columns in standard order.

CCSDS 131.0-B-5, section 7.4.2, Tables 7-3 and 7-4 supply the
permutation parameters. The equivalent entries in 131.0-B-6 are Tables
8-3 and 8-4. See https://ccsds.org/Pubs/131x0b5.pdf.

Columns are systematic bits followed by three parity blocks p0, p1, p2.
The CCSDS transmission omits p2 (131.0-B-6 section 8.4.2.5). The
research prefix layout removes a prefix from each of the systematic and
parity sections, in this same mother column order.
"""

M_VALUES = (128, 256, 512, 1024, 2048, 4096, 8192)
BLOCK_COUNTS = (2, 4, 8)

# Each length tuple is indexed in ascending M_VALUES order.
_TABLE_7_3 = {
    1: (3, (1, 59, 16, 160, 108, 226, 1148), (0, 0, 0, 0, 0, 0, 0)),
    2: (0, (22, 18, 103, 241, 126, 618, 2032), (27, 32, 53, 182, 375, 767, 1822)),
    3: (1, (0, 52, 105, 185, 238, 404, 249), (30, 21, 74, 249, 436, 227, 203)),
    4: (2, (26, 23, 0, 251, 481, 32, 1807), (28, 36, 45, 65, 350, 247, 882)),
    5: (2, (0, 11, 50, 209, 96, 912, 485), (7, 30, 47, 70, 260, 284, 1989)),
    6: (3, (10, 7, 29, 103, 28, 950, 1044), (1, 29, 0, 141, 84, 370, 957)),
    7: (0, (5, 22, 115, 90, 59, 534, 717), (8, 44, 59, 237, 318, 482, 1705)),
    8: (1, (18, 25, 30, 184, 225, 63, 873), (20, 29, 102, 77, 382, 273, 1083)),
    9: (0, (3, 27, 92, 248, 323, 971, 364), (26, 39, 25, 55, 169, 886, 1072)),
    10: (1, (22, 30, 78, 12, 28, 304, 1926), (24, 14, 3, 12, 213, 634, 354)),
    11: (2, (3, 43, 70, 111, 386, 409, 1241), (4, 22, 88, 227, 67, 762, 1942)),
    12: (0, (8, 14, 66, 66, 305, 708, 1769), (12, 15, 65, 42, 313, 184, 446)),
    13: (2, (25, 46, 39, 173, 34, 719, 532), (23, 48, 62, 52, 242, 696, 1456)),
    14: (3, (25, 62, 84, 42, 510, 176, 768), (15, 55, 68, 243, 188, 413, 1940)),
    15: (0, (2, 44, 79, 157, 147, 743, 1138), (15, 39, 91, 179, 1, 854, 1660)),
    16: (1, (27, 12, 70, 174, 199, 759, 965), (22, 11, 70, 250, 306, 544, 1661)),
    17: (2, (7, 38, 29, 104, 347, 674, 141), (31, 1, 115, 247, 397, 864, 587)),
    18: (0, (7, 47, 32, 144, 391, 958, 1527), (3, 50, 31, 164, 80, 82, 708)),
    19: (1, (15, 1, 45, 43, 165, 984, 505), (29, 40, 121, 17, 33, 1009, 1466)),
    20: (2, (10, 52, 113, 181, 414, 11, 1312), (21, 62, 45, 31, 7, 437, 433)),
    21: (0, (4, 61, 86, 250, 97, 413, 1840), (2, 27, 56, 149, 447, 36, 1345)),
    22: (1, (19, 10, 1, 202, 158, 925, 709), (5, 38, 54, 105, 336, 562, 867)),
    23: (2, (7, 55, 42, 68, 86, 687, 1427), (11, 40, 108, 183, 424, 816, 1551)),
    24: (1, (9, 7, 118, 177, 168, 752, 989), (26, 15, 14, 153, 134, 452, 2041)),
    25: (2, (26, 12, 33, 170, 506, 867, 1925), (9, 11, 30, 177, 152, 290, 1383)),
    26: (3, (17, 2, 126, 89, 489, 323, 270), (17, 18, 116, 19, 492, 778, 1790)),
}

_TABLE_7_4 = {
    1: ((0, 0, 0, 0, 0, 0, 0), (0, 0, 0, 0, 0, 0, 0)),
    2: ((12, 46, 8, 35, 219, 254, 318), (13, 44, 35, 162, 312, 285, 1189)),
    3: ((30, 45, 119, 167, 16, 790, 494), (19, 51, 97, 7, 503, 554, 458)),
    4: ((18, 27, 89, 214, 263, 642, 1467), (14, 12, 112, 31, 388, 809, 460)),
    5: ((10, 48, 31, 84, 415, 248, 757), (15, 15, 64, 164, 48, 185, 1039)),
    6: ((16, 37, 122, 206, 403, 899, 1085), (20, 12, 93, 11, 7, 49, 1000)),
    7: ((13, 41, 1, 122, 184, 328, 1630), (17, 4, 99, 237, 185, 101, 1265)),
    8: ((9, 13, 69, 67, 279, 518, 64), (4, 7, 94, 125, 328, 82, 1223)),
    9: ((7, 9, 92, 147, 198, 477, 689), (4, 2, 103, 133, 254, 898, 874)),
    10: ((15, 49, 47, 54, 307, 404, 1300), (11, 30, 91, 99, 202, 627, 1292)),
    11: ((16, 36, 11, 23, 432, 698, 148), (17, 53, 3, 105, 285, 154, 1491)),
    12: ((18, 10, 31, 93, 240, 160, 777), (20, 23, 6, 17, 11, 65, 631)),
    13: ((4, 11, 19, 20, 454, 497, 1431), (8, 29, 39, 97, 168, 81, 464)),
    14: ((23, 18, 66, 197, 294, 100, 659), (22, 37, 113, 91, 127, 823, 461)),
    15: ((5, 54, 49, 46, 479, 518, 352), (19, 42, 92, 211, 8, 50, 844)),
    16: ((3, 40, 81, 162, 289, 92, 1177), (15, 48, 119, 128, 437, 413, 392)),
    17: ((29, 27, 96, 101, 373, 464, 836), (5, 4, 74, 82, 475, 462, 922)),
    18: ((11, 35, 38, 76, 104, 592, 1572), (21, 10, 73, 115, 85, 175, 256)),
    19: ((4, 25, 83, 78, 141, 198, 348), (17, 18, 116, 248, 419, 715, 1986)),
    20: ((8, 46, 42, 253, 270, 856, 1040), (9, 56, 31, 62, 459, 537, 19)),
    21: ((2, 24, 58, 124, 439, 235, 779), (20, 9, 127, 26, 468, 722, 266)),
    22: ((11, 33, 24, 143, 333, 134, 476), (18, 11, 98, 140, 209, 37, 471)),
    23: ((11, 18, 25, 63, 399, 542, 191), (31, 23, 23, 121, 311, 488, 1166)),
    24: ((3, 37, 92, 41, 14, 545, 1393), (13, 8, 38, 12, 211, 179, 1300)),
    25: ((15, 35, 38, 214, 277, 777, 1752), (2, 7, 18, 41, 510, 430, 1033)),
    26: ((13, 21, 120, 70, 412, 483, 1627), (18, 24, 62, 249, 320, 264, 1606)),
}


def _permutation(block, m):
    if block == 0:
        return range(m)
    index = M_VALUES.index(m)
    theta, first, second = _TABLE_7_3[block]
    third, fourth = _TABLE_7_4[block]
    shifts = (first[index], second[index], third[index], fourth[index])
    quarter = m // 4
    return (
        quarter * ((theta + group) % 4) + ((offset + shift) % quarter)
        for group, shift in enumerate(shifts)
        for offset in range(quarter)
    )


def full_rows(k_b, m):
    """Build the sparse mother as sorted, zero-based row supports."""
    if k_b not in BLOCK_COUNTS or m not in M_VALUES:
        raise ValueError("unsupported AR4JA protograph or expansion size")

    blocks = [
        (0, k_b, (0,)),
        (0, k_b + 2, (0, 1)),
        (1, k_b - 2, (0,)),
        (1, k_b - 1, (0,)),
        (1, k_b + 1, (0,)),
        (1, k_b + 2, (2, 3, 4)),
        (2, k_b - 2, (0,)),
        (2, k_b - 1, (5, 6)),
        (2, k_b + 1, (7, 8)),
        (2, k_b + 2, (0,)),
    ]
    for pair in range((k_b - 2) // 2):
        left = k_b - 4 - 2 * pair
        first = 9 + 6 * pair
        blocks.extend((
            (1, left, (first, first + 1, first + 2)),
            (1, left + 1, (0,)),
            (2, left, (0,)),
            (2, left + 1, (first + 3, first + 4, first + 5)),
        ))

    rows = [set() for _ in range(3 * m)]
    for row_block, col_block, permutations in blocks:
        for block in permutations:
            for offset, column in enumerate(_permutation(block, m)):
                rows[row_block * m + offset].symmetric_difference_update((col_block * m + column,))
    return [tuple(sorted(row)) for row in rows]


def standard_tx_rows(k_b, m):
    """Eliminate the trailing M punctured columns over GF(2) for CCSDS.

    The bottom M checks have an identity matrix on p2: check 2M+i
    expresses p2[i] in transmitted coordinates. Substituting those
    checks into the first 2M rows gives H_tx in standard wire order.
    """
    mother_rows = full_rows(k_b, m)
    n = (k_b + 2) * m
    result = []
    for row in mother_rows[:2 * m]:
        support = set(row)
        for col in row:
            if col >= n:
                support.symmetric_difference_update(mother_rows[2 * m + col - n])
        result.append(tuple(sorted(support)))
    return result


def _solve_packed(equations, size):
    """Solve GF(2) equations with coefficients in the low bits and packed RHS above."""
    mask = (1 << size) - 1
    pivots = [0] * size
    for row in equations:
        while coefficients := row & mask:
            column = (coefficients & -coefficients).bit_length() - 1
            if not pivots[column]:
                pivots[column] = row
                break
            row ^= pivots[column]
        else:
            raise ValueError("singular AR4JA parity system")

    solution = [0] * size
    for column in reversed(range(size)):
        row = pivots[column]
        value = row >> size
        remaining = (row & mask) ^ (1 << column)
        while remaining:
            bit = remaining & -remaining
            value ^= solution[bit.bit_length() - 1]
            remaining ^= bit
        solution[column] = value
    return solution


def parity_response(m, k, p):
    """Return the projected parity map as uint8 rows of little-endian packed bits.

    For K information bits followed by P parity bits the effective H is
    [A | I], with this function returning the packed rows of A. Retained
    coordinates are the last K information bits and the last P parity
    bits of the mother. Smaller protographs are suffixes of the K_B=8
    graph at the same M, so they give the same projected map.
    """
    import numpy as np

    if m not in M_VALUES or not (0 < k <= 8 * m and k % 8 == 0 and 0 < p <= 3 * m):
        raise ValueError("expected supported M, byte-aligned 0 < K <= 8M and 0 < P <= 3M")

    rows = full_rows(8, m)
    mother_k = 8 * m
    info_start = mother_k - k
    p1_start = mother_k + m
    p2_start = mother_k + 2 * m

    def input_mask(row):
        return sum(1 << (col - info_start) for col in row if info_start <= col < mother_k)

    def p2_mask(row):
        return sum(1 << (col - p2_start) for col in row if col >= p2_start)

    # The middle check block has identity on p1. Substitute those
    # equations in the last check block to solve only for p2.
    middle = [p2_mask(row) | (input_mask(row) << m) for row in rows[m:2 * m]]
    equations = []
    for row in rows[2 * m:]:
        value = p2_mask(row) | (input_mask(row) << m)
        for col in row:
            if p1_start <= col < p2_start:
                value ^= middle[col - p1_start]
        equations.append(value)
    third = _solve_packed(equations, m)

    # Each remaining parity coordinate has an identity equation in the
    # first two check blocks. Form the output only for transmitted rows.
    start = 3 * m - p
    projected = []
    for row in rows[start:2 * m]:
        value = input_mask(row)
        for col in row:
            if col >= p2_start:
                value ^= third[col - p2_start]
        projected.append(value)
    projected.extend(third[max(0, start - 2 * m):])
    packed = b"".join(value.to_bytes(k // 8, "little") for value in projected)
    return np.frombuffer(packed, dtype=np.uint8).reshape(p, k // 8)
