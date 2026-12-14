import numpy as np

def Viterbi_decode(
    bits_before_decoding: np.ndarray,
    num_of_tap: int,
    num_of_output_line: int,
    num_of_input_line: int,
    generators: np.ndarray,
    *,
    terminated: bool = False,
) -> np.ndarray:
    """用汉明距离对二进制前馈卷积码做硬判决 Viterbi 译码。"""
    K, n, k = num_of_tap, num_of_output_line, num_of_input_line
    for value in (K, n, k):
        if not isinstance(value, (int, np.integer)) or value < 1:
            raise ValueError("K、n、k 必须是正整数")
    K, n, k = map(int, (K, n, k))

    bits = np.asarray(bits_before_decoding)
    if bits.ndim != 1 or bits.size % n or not np.isin(bits, [0, 1]).all():
        raise ValueError("输入应为一维 0/1 序列，长度必须是输出路数 n 的倍数")

    received = bits.astype(np.uint8).reshape(-1, n)
    steps = len(received)
    memory = K - 1
    if terminated and steps < memory:
        raise ValueError("输入长度不足以包含约定的零尾")

    G = np.asarray(generators)
    if k == 1 and G.shape == (n,):
        G = G.reshape(1, n)
    if G.shape != (k, n) or G.dtype.kind not in "iu":
        raise ValueError("generators 应为形状 (k, n) 的整数掩码矩阵")

    masks = G.tolist()
    if any(g < 0 or g >= (1 << K) for row in masks for g in row):
        raise ValueError("某个生成器掩码超出了 K 位")

    # 1. 建立网格图。每路输入保存最近 K-1 位历史。
    states = 1 << (k * memory)
    inputs = 1 << k
    keep = (1 << memory) - 1

    next_state = np.empty((states, inputs), dtype=np.intp)
    output = np.empty((states, inputs, n), dtype=np.uint8)

    for state in range(states):
        for u in range(inputs):
            dest = 0
            out = [0] * n

            for i in range(k):
                history = (state >> (i * memory)) & keep
                input_bit = (u >> i) & 1
                reg = (history << 1) | input_bit
                dest |= (reg & keep) << (i * memory)

                for j in range(n):
                    out[j] ^= (reg & masks[i][j]).bit_count() & 1

            next_state[state, u] = dest
            output[state, u] = out

    # 2. 前向递推。每个状态只保留累计汉明距离最小的路径。
    metric = np.full(states, np.inf)
    metric[0] = 0
    parent = np.full((steps, states), -1, dtype=np.intp)
    chosen = np.zeros((steps, states), dtype=np.intp)

    for t, obs in enumerate(received):
        distance = np.count_nonzero(output != obs, axis=2)
        updated = np.full(states, np.inf)

        for state in np.flatnonzero(np.isfinite(metric)):
            for u, dest in enumerate(next_state[state]):
                cost = metric[state] + distance[state, u]
                if cost < updated[dest]:
                    updated[dest] = cost
                    parent[t, dest] = state
                    chosen[t, dest] = u

        metric = updated

    # 3. 回溯。已知零尾时选择零状态，否则选择累计距离最小的状态。
    state = 0 if terminated else int(np.argmin(metric))
    decoded = np.empty((steps, k), dtype=np.uint8)

    for t in range(steps - 1, -1, -1):
        u = int(chosen[t, state])
        decoded[t] = [(u >> i) & 1 for i in range(k)]
        state = parent[t, state]

    if terminated and memory:
        decoded = decoded[:-memory]

    # 多输入时，按时间优先、同一时刻按输入路号 0..k-1 排列。
    return decoded.ravel()