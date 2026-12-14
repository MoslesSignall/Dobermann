"""逐单元几何判决，以及用已知二进制校验关系筛选点到比特的候选标签。"""
from itertools import permutations
from pathlib import Path

import numpy as np


def decide_points(z, points):
    """按给定坐标顺序返回最近点编号。输入应已校正增益和相位。"""
    z = np.asarray(z)
    points = np.asarray(points)
    if z.ndim != 1 or points.ndim != 1 or not len(z) or not len(points):
        raise ValueError("需要非空的一维 IQ 和坐标表")
    if not np.isfinite(z).all() or not np.isfinite(points).all() or len(set(points)) != len(points):
        raise ValueError("坐标须有限且互异，IQ 须有限")
    from scipy.spatial import cKDTree
    coords = np.column_stack((points.real, points.imag))
    distance, ids = cKDTree(coords).query(np.column_stack((z.real, z.imag)))
    return ids, float(np.sqrt(np.mean(distance**2)))


def export_decisions(frame, symbol, regions, code_format, directory):
    """每段输出一个 npz；point_id 的每行对应 PDU 声明的一个单元。"""
    from identify_constellation import _constellation_models
    folder = Path(directory) / "星座判决" / f"帧{frame}"
    folder.mkdir(parents=True, exist_ok=True)
    stream = np.asarray(symbol).ravel()
    for index, (name, start, end) in enumerate(regions):
        if not name.startswith("Code "):
            continue
        code = int(name.split()[1])
        width, unit = code_format[code]
        z = stream[start:end]
        scale = np.sqrt(np.mean(abs(z)**2))
        if not np.isfinite(scale) or scale <= 0:
            raise ValueError(f"帧 {frame} Code {code} 的 IQ 功率异常")
        normalized = z / scale
        scores = []
        for model, points in _constellation_models().items():
            if len(points) == 2**width:
                _, evm = decide_points(normalized[::4], points)
                scores.append((evm, model))
        scores.sort()
        model = scores[0][1]
        points = _constellation_models()[model]
        ids, evm = decide_points(normalized, points)
        counts = np.bincount(ids, minlength=len(points))
        means = np.full(len(points), np.nan+1j*np.nan)
        for j in np.flatnonzero(counts):
            means[j] = z[ids == j].mean()
        np.savez_compressed(folder / f"region_{index:02d}_code_{code}.npz",
                            point_id=ids.astype(np.uint8).reshape(-1, unit),
                            centers=points*scale, measured_centers=means, counts=counts,
                            model=model, evm=evm, start=start, end=end,
                            candidate_models=[x[1] for x in scores],
                            candidate_evm=[x[0] for x in scores])
        print(f"Code {code}: {model}, 占用 {np.count_nonzero(counts)}/{len(points)} 点, EVM={evm:.3f}")
    print("星座点判决:", folder)


def bit_order_candidates(base_labels):
    """围绕一张参考标签表枚举位次序及各位取反；16 点有 384 种。"""
    base = tuple(base_labels)
    m = len(base)
    if m < 2 or m & (m-1) or set(base) != set(range(m)):
        raise ValueError("参考标签须为完整的 2 的幂阶双射")
    width = m.bit_length()-1
    for order in permutations(range(width)):
        permuted = [sum(((int(v) >> bit) & 1) << j for j, bit in enumerate(order)) for v in base]
        for mask in range(m):
            yield tuple(v ^ mask for v in permuted)


def rank_labelings(point_words, order, checks, *, candidates=None, bit_positions=None, top=5):
    """checks 每行是一个偶校验涉及的码位索引列表，支持不等行重。
    bit_positions[h] 给出校验码位 h 在串行标签流中的索引，位序 MSB first。
    多个完整训练码字一起计分。大于八点时显式传入候选标签表。
    """
    words = np.asarray(point_words)
    if (words.ndim != 2 or not words.size or words.dtype.kind not in "iu"
            or order < 2 or order & (order-1) or np.any(words < 0) or np.any(words >= order)
            or top < 1):
        raise ValueError("需要合法的二维点编号、2 的幂阶数及正的 top")
    width = int(order).bit_length()-1
    n = words.shape[1]*width
    positions = np.arange(n) if bit_positions is None else np.asarray(bit_positions)
    if (positions.ndim != 1 or positions.dtype.kind not in "iu" or not len(positions)
            or np.any(positions<0) or np.any(positions>=n) or len(np.unique(positions)) != len(positions)):
        raise ValueError("bit_positions 必须为互异且有效的标签流索引")
    checks = [np.asarray(row) for row in checks]
    if not checks or any(row.ndim!=1 or not len(row) or row.dtype.kind not in "iu"
                         or np.any(row<0) or np.any(row>=len(positions)) for row in checks):
        raise ValueError("请提供有效的稀疏校验索引行")
    if candidates is None:
        if order > 8:
            raise ValueError("大于八点请传入有限候选集，例如 Gray 候选和位序变换")
        candidates = permutations(range(order))
    # 预先计算每个“点号、标签位”对 syndrome 的贡献，避免为每张标签表重新解调。
    edges = positions[np.concatenate(checks)]
    rows = np.repeat(np.arange(len(checks)), [len(row) for row in checks])
    point_ids = words[:, edges//width]
    signatures = []
    for point in range(order):
        columns = []
        for bit in range(width):
            selected = edges % width == bit
            parity = np.zeros((len(words),len(checks)),dtype=np.uint8)
            for w, ids in enumerate(point_ids):
                np.bitwise_xor.at(parity[w], rows[selected], (ids[selected]==point).astype(np.uint8))
            columns.append(int.from_bytes(np.packbits(parity).tobytes(),"big"))
        signatures.append(columns)
    best = []
    for labels in candidates:
        labels = tuple(labels)
        if len(labels)!=order or set(labels)!=set(range(order)) or any(not isinstance(v,(int,np.integer)) for v in labels):
            raise ValueError("每张表必须是 0..M-1 的排列")
        syndrome = 0
        for point, value in enumerate(labels):
            for bit, signature in enumerate(signatures[point]):
                if int(value) & (1 << (width-1-bit)):
                    syndrome ^= signature
        best.append((syndrome.bit_count(), labels))
        if len(best)>top:
            best.sort()
            best.pop()
    if not best:
        raise ValueError("候选集为空")
    return sorted(best)
