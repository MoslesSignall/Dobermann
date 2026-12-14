"""线性码的 GF(2) 码率分析。输入为已对齐、已解映射的完整硬判码字。"""
from functools import lru_cache
from fractions import Fraction

import numpy as np


def _integer(bits):
    """最左边是最高位，去掉 packbits 在末尾添加的位。"""
    return int.from_bytes(np.packbits(bits).tobytes(), "big") >> (-len(bits) % 8)


def _reduce(row, basis):
    while row and row.bit_length() in basis:
        row ^= basis[row.bit_length()]
    return row


@lru_cache(maxsize=1)
def _code5_dimension():
    from decode import _EDGES
    basis = {}
    for indices in _EDGES:
        check = np.zeros(2048, dtype=np.uint8)
        np.bitwise_xor.at(check, indices, 1)
        row = _reduce(_integer(check), basis)
        if row:
            basis[row.bit_length()] = row
    return 2048 - len(basis)


def analyze_code5_rate(frame, bits):
    """求现有 H 的维数，逐字检查译码前的 syndrome，返回统计值。"""
    from decode import _EDGES
    bits = np.asarray(bits)
    if not np.isin(bits, [0, 1]).all() or not bits.size or bits.size % 2048:
        raise ValueError("需要完整的 Code 5 二进制码字")
    words = bits.astype(np.uint8).reshape(-1, 2048)
    failures = [int(np.count_nonzero(np.bitwise_xor.reduce(w[_EDGES], axis=1))) for w in words]
    k = _code5_dimension()
    print(f"帧 {frame} Code 5: N=2048, rank(H)={2048-k}, K={k}, R={Fraction(k, 2048)}; "
          f"硬判校验通过 {failures.count(0)}/{len(words)}，各码字未满足的校验数 {failures}")
    return {"N": 2048, "K_model": k, "failed_checks": failures}


def estimate_qc_rate(train_words, test_words, block_size):
    """未知线性 QC 码的候选维数。整码字预先划分，首 K 位假设为系统位。
    block_size 为假设的循环子块长 Z，取 1 即普通 GF(2) 行消元。
    适合低误码、已知边界和比特映射的数据；重复负载可能只激励一个子码。
    """
    train, test = np.asarray(train_words), np.asarray(test_words)
    if (train.ndim != 2 or test.ndim != 2 or not train.size or not test.size
            or train.shape[1] != test.shape[1] or not isinstance(block_size, (int, np.integer))
            or block_size < 1 or train.shape[1] % block_size):
        raise ValueError("需要同宽的非空训练和留出码字矩阵，且 Z 必须整除 N")
    if not all(np.isin(x, [0, 1]).all() for x in (train, test)):
        raise ValueError("码字只允许 0 和 1")
    n = train.shape[1]
    basis = {}
    for word in train.astype(np.uint8):
        blocks = word.reshape(-1, block_size)
        for shift in range(block_size):
            row = _reduce(_integer(np.roll(blocks, shift, axis=1).ravel()), basis)
            if row:
                basis[row.bit_length()] = row

    k = len(basis)
    result = {"N": n, "training_rank": k, "K_candidate": None, "rate_candidate": None}
    # 左端 K 列必须能作系统位，否则不能唯一地从它们预测校验位。
    if k == 0 or k == n or set(basis) != set(range(n-k+1, n+1)):
        return dict(result, status="训练秩或系统位布局不支持该假设")
    errors = sum(_reduce(_integer(w.astype(np.uint8)), basis).bit_count() for w in test)
    result.update(parity_bits_tested=len(test)*(n-k), parity_errors=errors)
    if errors:
        return dict(result, status="留出码字未通过")
    return dict(result, K_candidate=k, rate_candidate=str(Fraction(k,n)),
                status="候选码通过留出校验；仍需核对样本多样性")
