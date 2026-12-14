# ldpc_code5.py
import numpy as np


# 每个二元组是（128 位子块编号，循环移位量）。
# 每行种子展开为 128 条校验，共 8 × 128 = 1024 条。
_SEEDS = [
    [(0, 13),  (6, 63),  (7, 42),  (8, 0),    (9, 43),   (12, 13)],
    [(3, 34),  (5, 98),  (6, 127), (8, 0),    (11, 5),   (15, 34)],
    [(1, 69),  (4, 69),  (7, 116), (9, 0),    (10, 43),  (13, 69)],
    [(2, 127), (4, 30),  (5, 121), (10, 0),   (11, 68),  (14, 127)],
    [(0, 0),   (4, 0),   (8, 0),   (12, 103), (13, 105), (14, 0)],
    [(1, 0),   (5, 0),   (9, 0),   (13, 53),  (14, 74),  (15, 45)],
    [(2, 0),   (6, 0),   (10, 0),  (12, 89),  (14, 8),   (15, 119)],
    [(3, 0),   (7, 0),   (11, 0),  (12, 97),  (13, 112), (15, 35)],
]

_t = np.arange(128)
_EDGES = np.concatenate([
    np.column_stack([
        128 * block + (_t + shift) % 128
        for block, shift in row
    ])
    for row in _SEEDS
])


def decode_code5(bits, max_iter=50):
    """
    输入：一维 0/1 序列、单行比特数组，或每行 2048 位的码字矩阵。
    返回：
        info        形状 (码字数, 1024)，每行一个译码后的信息块。
        iterations  每个码字实际使用的迭代次数。
    """
    x = np.asarray(bits)
    valid_shape = (
        x.ndim == 1
        or (x.ndim == 2 and (x.shape[0] == 1 or x.shape[1] == 2048))
    )
    if not valid_shape:
        raise ValueError("输入应为一维序列、单行数组，或每行 2048 位的矩阵")
    if x.size % 2048 or not np.isin(x, [0, 1]).all():
        raise ValueError("输入必须是 0/1，长度必须为 2048 的整数倍")
    if not isinstance(max_iter, (int, np.integer)) or max_iter < 0:
        raise ValueError("max_iter 必须是非负整数")

    words = x.reshape(-1, 2048)
    info = np.empty((len(words), 1024), dtype=np.uint8)
    iterations = np.empty(len(words), dtype=int)

    for i, word in enumerate(words):
        # 硬判位映射为等可靠度输入：正值支持 0，负值支持 1。
        channel = 1.0 - 2.0 * word.astype(float)
        belief = channel.copy()
        messages = np.zeros(_EDGES.shape)

        for it in range(max_iter + 1):
            hard = (belief < 0).astype(np.uint8)

            # _EDGES 的每一行给出一条校验涉及的 6 个码字位。
            syndrome = np.bitwise_xor.reduce(hard[_EDGES], axis=1)
            failed = np.count_nonzero(syndrome)

            if failed == 0:
                info[i] = hard[:1024]
                iterations[i] = it
                break

            if it == max_iter:
                raise ValueError(
                    f"第 {i} 个码字未收敛，仍有 {failed} 条校验失败"
                )

            # 去掉该校验节点上轮发回的消息，得到各条边的外信息。
            q = belief[_EDGES] - messages

            # 发给某一位的消息，使用同一校验中其余五位的最小幅度。
            magnitude = np.abs(q)
            two = np.partition(magnitude, 1, axis=1)[:, :2]
            other_min = np.where(
                magnitude == two[:, :1], two[:, 1:2], two[:, :1]
            )

            signs = np.where(q < 0, -1, 1)
            other_sign = signs.prod(axis=1, keepdims=True) * signs
            messages = 0.8 * other_sign * other_min

            # 同一码字位收到的消息累加后，更新判决。
            belief = channel + np.bincount(
                _EDGES.ravel(), weights=messages.ravel(), minlength=2048
            )

    return info, iterations