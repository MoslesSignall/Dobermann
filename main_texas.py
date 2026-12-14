# %%
from pathlib import Path
import csv
import math
from functools import lru_cache
from scipy.special import logsumexp
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import ListedColormap

# ===== 运行入口：平时只改下面四行 =====
to_deal = list(range(1009))
plot_frames = [12]
iq_frames = [12]  # 逐时隙 IQ 图：例如 [13]；每帧保存 301 张，[] 表示关闭
show_plots = True

# 输入和输出路径以脚本所在目录为基准。
repo_dir = Path(__file__).resolve().parent
data_dir = repo_dir / "Texas下行数据-分帧"
out_dir = repo_dir / "Texas下行数据-分析结果"
from identify_constellation import _constellation_models
from constellation_labels import export_decisions
from pn_delete import pn_delete
from pdu_read import pdu_read
from msc_read import msc_read, get_length
from Viterbi_decode import Viterbi_decode
from decode import decode_code5
from code_rate_analysis import analyze_code5_rate
from equalize_starlink import SSS_WORD

def main():
    if not to_deal or not (set(plot_frames) | set(iq_frames)).issubset(to_deal):
        raise ValueError("请选择分析帧，画图的帧必须在 to_deal 里")
    frame_paths = {i: data_dir / f"frame_{i:04d}_freq.npy" for i in to_deal}
    missing = [path for path in frame_paths.values() if not path.is_file()]
    if missing:
        raise FileNotFoundError(
            f"缺少 {len(missing)} 个 Texas 分帧文件，第一个是 {missing[0]}。"
            "请将分帧文件放入 Texas数据-分帧，或按 readme.txt 从原始 .mat 转换。"
        )
    out_dir.mkdir(exist_ok=True)
    print("图和 CSV 保存到", out_dir, flush=True)
    rows, columns, codes = [], [], set()
    # 与逐帧调用 pn_delete(symbol) 等价；1009 帧共用同一张去扰表。
    pn = pn_delete(np.ones((300, 1020), dtype=complex))
    sss_ref = 1j ** np.array([(SSS_WORD >> (2*j)) & 3 for j in range(1020)])

    for i in to_deal:
        print(f"======↓以下内容为帧{i}↓======")
        # 新入口：第一行是 SSS，其后是 300 行频域符号。
        grid = np.load(frame_paths[i], allow_pickle=False)
        k = np.r_[-512:-2, 2:512]
        symbol = grid[1:, k % 1024]
        symbol = symbol * pn
        cols_to_delete = list(range(16, 24)) + list(range(996, 1004))
        symbol = np.delete(symbol, cols_to_delete, axis=1)

        sss = grid[0, 2:1022]
        if i in iq_frames:
            save_slot_iq(i, sss, symbol)
        decision = 1j ** (np.rint(np.angle(sss)*2/np.pi).astype(int) % 4)
        accuracy = 100 * np.mean((abs(sss)>0) & (decision == sss_ref))
        columns.append(slot_orders(symbol))
        headers = []
        try:
            # BPSK的比特判决内容
            bits_code5=np.empty((1,228),dtype=np.uint8)
            for j in range(228):
                bits_code5[0][j]=1 if symbol[0][j].real<0 else 0

            # 维特比译码
            blocks = np.asarray(bits_code5[0,0:228], dtype=np.uint8).reshape(-1, 114)
            Viterbi_generators = np.array([0o155, 0o123, 0o137])

            decoded_blocks = [Viterbi_decode(block ^ 1,num_of_tap=7,num_of_output_line=3,num_of_input_line=1, generators=Viterbi_generators,terminated=True) for block in blocks]
            header_bits = np.concatenate(decoded_blocks)
            header_bytes = np.packbits(header_bits, bitorder="big").tobytes()
            check_header(header_bytes, 1)
            msc1 = pdu_read(header_bytes) # PDU1和PDU2之间内容的存储

            headers.append((header_bytes.hex(" ").upper(), msc1.tolist()))
            if len(msc1) != 1 or msc1[0,0] != 5:
                raise ValueError("现有 msc_read 只支持第一段 Code 5")

            # 第1、2个PDU之间Code-5的译码
            # 解调
            ans=msc_read(symbol,msc1,pdu_l=blocks.size)
            analyze_code5_rate(i, ans)
            # LDPC译码
            try:
                info_code5, iterations = decode_code5(ans)
            except ValueError as err:
                print("Code 5 LDPC:", err)

            # PDU2的处理和解读
            cache=get_length(msc1)
            begin_pdu2=[int((cache[4]+blocks.size)//1004),int((cache[4]+blocks.size)%1004)] # 第几个时隙的第几个子载波开始
            bits_pud2_block1=np.zeros((114),dtype=np.uint8)
            for j in range(begin_pdu2[1],begin_pdu2[1]+114,1):
                i_idx=begin_pdu2[0] if j<1004 else begin_pdu2[0]+1
                j1=j if j<1004 else j-1004
                bits_pud2_block1[j-begin_pdu2[1]]=0 if symbol[i_idx][j1].real>0 else 1
            pdu2_decoded_head=Viterbi_decode(bits_pud2_block1 ^ 1,num_of_tap=7,num_of_output_line=3,num_of_input_line=1, generators=Viterbi_generators,terminated=True)
            pdu2_block_num=pdu2_decoded_head[8]+pdu2_decoded_head[9]*2+pdu2_decoded_head[10]*4
            if pdu2_block_num == 0:
                raise ValueError("PDU2 块数为零")
            bits_pud2_blocks=np.zeros((pdu2_block_num,114),dtype=np.uint8)
            count_row=begin_pdu2[0]
            count_col=begin_pdu2[1]
            count_i=0
            count_j=0
            for count in range(pdu2_block_num*114):
                bits_pud2_blocks[count_i][count_j]=0 if symbol[count_row][count_col].real>0 else 1
                count_j=count_j+1
                if count_j==114:
                    count_j=0
                    count_i=count_i+1
                count_col=count_col+1
                if count_col==1004:
                    count_col=0
                    count_row=count_row+1
            pdu2_cache=[Viterbi_decode(block ^ 1,num_of_tap=7,num_of_output_line=3,num_of_input_line=1, generators=Viterbi_generators,terminated=True) for block in bits_pud2_blocks]
            pdu2_bytes=np.packbits(np.concatenate(pdu2_cache), bitorder="big").tobytes()
            check_header(pdu2_bytes, 2)
            msc2 = pdu_read(pdu2_bytes)


            headers.append((pdu2_bytes.hex(" ").upper(), msc2.tolist()))
        except ValueError as err:
            print(f"帧 {i}: {err}")

        # 记录本帧；只给 plot_frames 里的帧画详细图。
        rows.append((i, accuracy, headers))
        for _, entries in headers:
            codes.update(code for code, quantity in entries)
        if i in plot_frames:
            z = symbol.ravel()
            regions = get_regions(headers, z.size)
            plot_frame(i, z, regions)
            export_decisions(i, symbol, regions, code_format, out_dir)

    # 全部选定帧处理完后，导出 CSV 和总图。
    write_csv(rows)
    print("CSV:", out_dir / "下行信号解调结果-Texas.csv")
    plot_map(columns)
    print("总图:", out_dir / "modulation_map.png")
    print("选定帧出现的 code:", sorted(codes))
    if show_plots:
        plt.show()

# ===== 以下只负责校验和输出，阅读主流程时可以跳过 =====
def check_header(raw, number):
    bits = np.unpackbits(np.frombuffer(raw, dtype=np.uint8))
    count = int(bits[12:16] @ np.array([1, 2, 4, 8]))
    blocks = int(bits[8:11] @ np.array([1, 2, 4]))
    if len(bits) != 32*blocks or bits[5] != number-1 or 16+20*count+8 > len(bits):
        raise ValueError(f"PDU-{number} 声明无效")
    crc = 255
    for bit in bits[:-8]:
        feedback = (crc >> 7) ^ int(bit)
        crc = ((crc << 1) & 255) ^ (77 if feedback else 0)
    if crc != raw[-1]:
        raise ValueError(f"PDU-{number} CRC 未通过")

@lru_cache(maxsize=1)
def iq_score_table():
    # 在 I/Q 平面预先算好各模型的对数似然；所有帧共用一张表。
    axis = (np.arange(96) + 0.5) / 24 - 2
    centers = (axis[:, None] + 1j * axis).ravel()
    models = list(_constellation_models().values())
    models.extend([np.array([1]), np.array([-1]), np.array([1j, -1j])])
    scores, orders = [], []
    for points in models:
        distance = abs(centers[:, None] - points)**2
        for variance in (0.015, 0.04, 0.09, 0.16):
            scores.append(logsumexp(-distance / variance, axis=1)
                          - np.log(len(points) * variance))
            orders.append(len(points))
    return np.asarray(scores, dtype=np.float32).T.copy(), np.asarray(orders)

def slot_orders(symbol):
    # 每行是一个已去 PN、去导频的时隙。比较星座布局，再按点数合并。
    table, model_orders = iq_score_table()
    power = np.mean(abs(symbol)**2, axis=1)
    valid = np.isfinite(power) & (power > 0)
    z = np.zeros_like(symbol)
    z[valid] = symbol[valid] / np.sqrt(power[valid, None])
    def bin_index(values):
        return np.clip(((values + 2)*24).astype(int), 0, 95)
    bins = bin_index(z.real)*96 + bin_index(z.imag)
    # 全部 1004 点参与评分；直方图相乘等价于逐点累加。
    from scipy.sparse import csr_matrix
    counts = csr_matrix((np.ones(bins.size, dtype=np.float32), bins.ravel(),
                         np.arange(len(bins)+1)*bins.shape[1]), shape=(len(bins), 96*96))
    counts.sum_duplicates()
    scores = (counts @ table) / bins.shape[1]
    orders = np.unique(model_orders)
    per_order = np.column_stack([scores[:, model_orders==n].max(axis=1) for n in orders])
    best = np.argmax(per_order, axis=1)
    top_two = np.partition(per_order, -2, axis=1)[:, -2:]
    confident = (top_two[:, 1] - top_two[:, 0] >= 0.05) & (per_order.max(axis=1) > -1)
    return np.where(valid & confident, orders[best], 0)

def get_regions(headers, size):
    pos, regions = 0, []
    for number, (raw, entries) in enumerate(headers, 1):
        end = pos + len(bytes.fromhex(raw)) // 4 * 114
        regions.append((f"PDU header {number}", pos, end))
        pos = end
        for code, qty in entries:
            if code not in code_format or pos + qty * code_format[code][1] > size:
                if pos < size:
                    regions.append(("Unresolved", pos, size))
                return regions
            bits_per_iq, points_per_unit = code_format[code]
            end = pos + qty * points_per_unit
            if end > pos:
                regions.append((f"Code {code} · {2**bits_per_iq} points\n{qty} × {points_per_unit}", pos, end))
            pos = end
    if pos < size:
        regions.append(("Suffix" if len(headers)==2 else "Unresolved", pos, size))
    return regions

# 单帧分区采用实测推定表：code -> (每个复数点的映射比特数, 每单元复数点数)。
# Code 78 沿用先前九帧的结果；表中新列出的 Code 72 单独保留。
code_format = {
    3: (1, 16384), 5: (1, 2048), 6: (1, 16384), 9: (1, 2048),
    10: (2, 8192), 21: (2, 4096),
    27: (3, 2731), 28: (3, 5462), 35: (3, 5462), 37: (3, 2731),
    39: (4, 4096), 42: (4, 4096), 57: (4, 2048), 66: (4, 4096),
    68: (4, 2048), 70: (4, 4096),
    71: (5, 3277), 72: (5, 3277), 75: (5, 3277), 78: (5, 3277),
    81: (5, 3277), 85: (5, 3277), 88: (5, 3277), 92: (5, 3277), 93: (5, 3277),
}

def save_slot_iq(frame, sss, symbol):
    folder = out_dir / "逐时隙IQ图" / f"帧{frame}"
    folder.mkdir(parents=True, exist_ok=True)
    # 与原 main 的编号一致：001 是 SSS，002 到 301 对应 symbol[0] 到 symbol[299]。
    fig, ax = plt.subplots(figsize=(5, 5))
    try:
        for slot in range(1, 302):
            points = sss if slot == 1 else symbol[slot - 2]
            ax.clear()
            ax.scatter(points.real, points.imag, s=10, c="#A65D57",
                       alpha=0.65, edgecolors="white", linewidths=0.25)
            title = f"Frame {frame} | Slot {slot}" + (" (SSS)" if slot == 1 else "")
            ax.set(title=title, xlabel="I", ylabel="Q", aspect="equal")
            fig.savefig(folder / f"frame_{frame}_scatter_{slot:03d}.png",
                        dpi=300, bbox_inches="tight")
    finally:
        plt.close(fig)
    print("301 张逐时隙 IQ 图已保存到", folder, flush=True)


def plot_frame(i, z, regions):
    cols = min(4,len(regions))
    rows = math.ceil(len(regions)/cols)
    fig = plt.figure(figsize=(max(9,3*cols),2+2.7*rows), layout="constrained")
    layout = fig.add_gridspec(rows+1,cols,height_ratios=[.75]+[1]*rows)
    top = fig.add_subplot(layout[0,:])
    labels = np.zeros(z.size,dtype=int)
    colors = plt.get_cmap("tab20").colors
    for j,(name,start,end) in enumerate(regions):
        labels[start:end] = j+1
        ax = fig.add_subplot(layout[1+j//cols,j%cols])
        pts = z[np.linspace(start,end-1,min(end-start,4000),dtype=int)]
        ax.scatter(pts.real,pts.imag,s=2,alpha=.55,color=colors[j%20])
        ax.set(title=f"{name} (N={end-start})",xlabel="I",ylabel="Q",aspect="equal")
        ax.grid(alpha=.25)
    image = np.zeros((300,1024),dtype=int)
    k = np.r_[-512:-2, 2:512]
    keep = ~np.isin(k, np.r_[-496:-488, 488:496])
    image[:,k[keep]+512] = labels.reshape(300,1004)
    cmap = ListedColormap(["white"]+[colors[j%20] for j in range(len(regions))])
    top.imshow(image.T,origin="lower",aspect="auto",interpolation="nearest",cmap=cmap,
               vmin=-.5,vmax=len(regions)+.5,extent=(1.5,301.5,-512.5,511.5))
    top.set(title=f"Frame {i} | Header allocations (inferred unit lengths)",xlabel="Slot s",ylabel="Carrier k")
    fig.savefig(out_dir/f"frame_{i:04d}_regions.png",dpi=150)
    print("单帧图:", out_dir / f"frame_{i:04d}_regions.png")
    if not show_plots:
        plt.close(fig)


def plot_map(columns):
    orders = np.unique(columns)
    colors = {0:"#4D332B",1:"#9CA3AF",2:"#943F28",4:"#C4773C",8:"#DBAD6D",16:"#E8D9BD",32:"#B58F82",64:"#929477"}
    fig,ax = plt.subplots(figsize=(12,5),layout="constrained")
    im = ax.imshow(np.searchsorted(orders,np.asarray(columns).T),origin="lower",aspect="auto",
                   interpolation="nearest",cmap=ListedColormap([colors.get(n,"#54352b") for n in orders]),
                   vmin=-.5,vmax=len(orders)-.5,extent=(-.5,len(columns)-.5,1.5,301.5))
    ax.set(xticks=[],ylabel="OFDM slot s",title=f"After PN removal | {len(columns)} frames")
    bar = fig.colorbar(im,ax=ax,ticks=np.arange(len(orders)))
    bar.ax.set_yticklabels([f"{n} points" if n else "Uncertain" for n in orders])
    fig.savefig(out_dir/"modulation_map.png",dpi=160)
    if not show_plots:
        plt.close(fig)


def write_csv(rows):
    widths = [max([minimum]+[len(h[j][1]) for _,_,h in rows if len(h)>j])
              for j,minimum in enumerate((1,6))]
    fields = ["Frame","CFO[kHz]","Accuracy rate of SSS[%]"]
    for j,width in enumerate(widths,1):
        fields.extend([f"PDU-{j}",f"Nums of MCS group(s) in PDU-{j}"])
        fields.extend(f"MCS-{n} in PDU-{j}" for n in range(1,width+1))
    with (out_dir/"下行信号解调结果-Texas.csv").open("w",newline="",encoding="utf-8-sig") as f:
        writer = csv.writer(f)
        writer.writerow(fields)
        for frame,accuracy,headers in rows:
            row = [frame,"",f"{accuracy:.1f}"]
            for j,width in enumerate(widths):
                if j >= len(headers):
                    row.extend([""]*(2+width))
                    continue
                raw,entries = headers[j]
                row.extend([raw,len(entries)])
                row.extend(f"code{'' if n==0 else ''}{c}-{q}" for n,(c,q) in enumerate(entries))
                row.extend([""]*(width-len(entries)))
            writer.writerow(row)


if __name__ == "__main__":
    main()
