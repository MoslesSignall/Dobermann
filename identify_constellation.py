from functools import lru_cache

import numpy as np

@lru_cache(maxsize=1)
def _constellation_models():
    """生成候选星座。多次判断不同时隙时，只生成一次。"""
    def qam_grid(i_levels, q_levels):
        i = np.asarray(i_levels)
        q = np.asarray(q_levels)
        return (i[:, None] + 1j * q[None, :]).ravel()

    def psk(order):
        return np.exp(2j * np.pi * np.arange(order) / order)

    levels4 = [-3, -1, 1, 3]
    levels6 = [-5, -3, -1, 1, 3, 5]
    levels8 = [-7, -5, -3, -1, 1, 3, 5, 7]

    qam16 = qam_grid(levels4, levels4)

    # 交叉 32QAM：6×6 的网格去掉最外面的四个角，剩下 32 点。
    grid36 = qam_grid(levels6, levels6)
    corners = (np.abs(grid36.real) == 5) & (np.abs(grid36.imag) == 5)

    models = {
        "BPSK": np.array([1, -1]),
        "QPSK-轴向": psk(4),
        "QPSK-对角": psk(4) * np.exp(1j * np.pi / 4),
        "8PSK": psk(8),
        "八点子集-16QAM网格": qam16[[0, 2, 5, 7, 8, 10, 13, 15]],
        "16QAM": qam16,
        "16PSK": psk(16),
        "32QAM-交叉": grid36[~corners],
        "32QAM-矩形8I×4Q": qam_grid(levels8, levels4),
        "32QAM-矩形4I×8Q": qam_grid(levels4, levels8),
        "32PSK": psk(32),
        "64QAM": qam_grid(levels8, levels8),
        "64PSK": psk(64),
    }

    return {
        name: points / np.sqrt(np.mean(np.abs(points) ** 2))
        for name, points in models.items()
    }


def identify_constellation(slot: np.ndarray, *, details=False):
    """
    输入一个已经均衡、去 PN 的时隙。
    1020 点：按负频到正频排列，仍包含 16 个导频。
    1004 点：已经去掉导频。

    默认返回星座名称。details=True 时返回 (名称, 候选排名)。
    """
    z = np.asarray(slot)
    if z.ndim != 1 or not np.iscomplexobj(z):
        raise ValueError("输入应为一个时隙的一维复数 IQ 数组")

    if z.size == 1020:
        k = np.r_[-512:-2, 2:512]
        pilot = ((k >= -496) & (k <= -489)) | ((k >= 488) & (k <= 495))
        z = z[~pilot]
    elif z.size != 1004:
        raise ValueError("一个时隙应含 1020 个已加载载波，或 1004 个非导频载波")

    if not np.isfinite(z).all():
        return ("UNKNOWN", []) if details else "UNKNOWN"

    power = np.mean(np.abs(z) ** 2)
    if power == 0:
        return ("UNKNOWN", []) if details else "UNKNOWN"
    z = z / np.sqrt(power)

    # 帧尾参考填充等单簇观测不足以判断完整星座。
    if np.mean(np.abs(z - z.mean()) ** 2) < 0.08:
        return ("UNKNOWN", []) if details else "UNKNOWN"

    train, test = z[::2], z[1::2]
    ranking = []

    for name, points in _constellation_models().items():
        train_dist2 = np.abs(train[:, None] - points) ** 2
        test_dist2 = np.abs(test[:, None] - points) ** 2

        # 高阶星座点密，最近点距离会低估噪声。
        # 从最近点估计开始，再按各候选点的后验权重细化噪声方差。
        variance = max(train_dist2.min(axis=1).mean(), 1e-5)
        for _ in range(8):
            log_w = -train_dist2 / variance
            log_w -= log_w.max(axis=1, keepdims=True)
            weights = np.exp(log_w)
            weights /= weights.sum(axis=1, keepdims=True)
            updated = max(np.sum(weights * train_dist2, axis=1).mean(), 1e-5)
            if abs(updated - variance) <= 1e-3 * variance:
                variance = updated
                break
            variance = updated

        log_density = np.logaddexp.reduce(-test_dist2 / variance, axis=1)
        score = log_density.mean() - np.log(len(points) * variance)
        evm = np.sqrt(test_dist2.min(axis=1).mean())
        ranking.append((name, float(score), float(evm)))

    ranking.sort(key=lambda item: item[1], reverse=True)
    best_name, best_score, best_evm = ranking[0]
    score_gap = best_score - ranking[1][1]

    # 初始经验阈值，可用已知调制的时隙标定。
    result = best_name if best_evm <= 0.35 and score_gap >= 0.045 else "UNKNOWN"
    return (result, ranking) if details else result