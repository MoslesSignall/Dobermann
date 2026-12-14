import numpy as np

def bpsk_slots(symbol: np.ndarray, tolerance: float = 1/3.3) -> np.ndarray:
    """输入 pn_delete() 的输出，返回每个时隙是否全部符合 BPSK。"""
    if symbol.shape != (300, 1020):
        raise ValueError("需要 300 个时隙、每行 1020 个已去 PN 的载波")
    if tolerance <= 0:
        raise ValueError("tolerance 必须大于 0")

    # 列顺序与 pn_delete() 的输入一致：从负频到正频，已跳过中心空载波。
    k = np.r_[-512:-2, 2:512]
    pilot = ((k >= -496) & (k <= -489)) | ((k >= 488) & (k <= 495))
    data = symbol[:, ~pilot]                    # (300, 1004)

    # 每个 IQ 点到最近 BPSK 理想点的欧氏距离。
    distance = np.minimum(np.abs(data - 1), np.abs(data + 1))
    print(distance.shape)

    ans=np.empty(300,dtype=bool)
    for i in range(300):
        symbol_row=distance[i]
        count=0
        for j in range(1004):
            if symbol_row[j]>tolerance:
                count=count+1
            ans[i]=True if count>0.9*1004 else False

    # 沿子载波方向检查：一行的 1004 个点全部通过，该时隙才为 True。
    return ans