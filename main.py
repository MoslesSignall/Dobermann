#%%
# 标准库文件和函数调用区
import argparse
import csv
import os
import math
from pathlib import Path

import numpy as np
from scipy import ndimage, optimize, signal
from scipy.special import logsumexp
import matplotlib.pyplot as plt
from matplotlib import font_manager

# 自写函数调用区
from generate_sync_iq import generate_sync_iq
from correlate_pearson import correlate_pearson_fft
from resample_complex_poly import resample_complex_poly
from cfo_estimate import estimate_cfo
from equalize_starlink import equalize_starlink, make_equalizer, PILOTS, PILOT_REFERENCE
from classify_and_demap import classify_and_demap
from pn_delete import pn_delete
from bpsk_slots import bpsk_slots
from identify_constellation import identify_constellation
from Viterbi_decode import Viterbi_decode
from pdu_read import pdu_read
from msc_read import msc_read,get_length
from decode import decode_code5

def corr(a, b):
    return abs(np.vdot(a, b)) / (np.linalg.norm(a) * np.linalg.norm(b))

# 清除旧显示
os.system('cls' if os.name == 'nt' else 'clear')

Fs=250e6 #采样频率
Fs_out=240e6 #重采样频率
cfo=-200e3 #预设定载波频偏
repo_dir = Path(__file__).resolve().parent
file_path = repo_dir / "mystery.bin"
iq_plot_dir = repo_dir / "自采数据-PN后IQ图"
iq_frames = [0,1,2,3,4,5,6,7,8]  # 需要逐时隙星座图时填写帧号，例如 [0]
PSS_WORD = 0xC1B5D191024D3DC3F8EC52FAA16F3958
SSS_WORD = 0xBD565D5064E9B3A94958F28624DED560946199F5B40F0E4FB5EFCB473B4C24B2D1E0BD01A6A04D5017DE91A8ECC0DA09EBFE57F9F1B44C532F161C583A42490A5C09F2A117F9A28F9B2FD547A74C44BABB4BE85DA6A62B1235E2AD084C00180142A8F7F357DEC4F31316BC58FA404909A3FCA7F88E421902B6A2580AE8030803F65809DB347F590DBC46F010EBE3A25C060D74429FC46BDF9B63719279798D232C5ABA274122FF66AD7E449F44CB40C49C24A1E2629F5BFE82CE531FDC34F8C64A43A963F40D5B71BDE6FB2F13492D6F2E8544B21D449722C635180342CD0026A1E7F7E80E91B175E852F919767E5AF9B6E909AF362F5218E2B908DC005803

# 读取二进制文件，合计12500000个采样点，采样率为250MHz
raw = np.fromfile(file_path, dtype="<i2")
iq = raw.astype("float32").view("complex64")

# PSS和SSS的期望原始信号
x = generate_sync_iq(sample_rate=Fs, cfo_hz=cfo)
r = np.abs(correlate_pearson_fft(x, iq))
peak=[] # 存储匹配位置和相关系数
for i in range(len(r)):
    if r[i] > 0.5:
        peak.append((i, r[i]))

# 分帧和存盘，存盘已经完成，因此进行注释
samples_per_frame = 4.4e-6 * Fs * 302 # 每帧采样点数
# for i in range(len(peak)): # 存盘
#     start = int(peak[i][0])
#     end = int(peak[i][0] + samples_per_frame)
#     frame = iq[start:end]
#     (repo_dir / "帧数据").mkdir(exist_ok=True)
#     frame_file_path = repo_dir / "帧数据" / f"frame_{i}.npz"
#     np.savez_compressed(frame_file_path, frame=frame)
#     print(f"帧 {i} 已保存到 {frame_file_path}")

#%%
to_deal=list(range(0,9)) # 本轮运转希望处理哪些内容
for i in to_deal:
    print(f"======↓以下内容为帧{i}↓======")
    # 取出帧数据
    arr=iq[int(peak[i][0]):int(peak[i][0]+samples_per_frame)]

    # 重采样
    arr=resample_complex_poly(arr, fs_in=Fs, fs_out=Fs_out) 

    # 使用SSS进行CFO估计，并进行CFO补偿
    cfo_est = estimate_cfo(arr[1056+32:1056+1056])  # 取出第二个符号的SSS进行估计
    print(f"帧 {i} 的估计载波频偏: {cfo_est/1e3:.2f} kHz")
    arr_corrected = arr * np.exp(-2j * np.pi * cfo_est * np.arange(len(arr)) / 240e6)

    # 分符号
    symbol=[]
    for j in range(302):
        symbol.append(arr_corrected[j*1056+32:(j+1)*1056]) # 每个符号1056个采样点，CP占据32点

    # FFT环节
    for j in range(302):
        symbol[j]=np.fft.fft(symbol[j]) # 对每个符号进行FFT

    # 均衡环节
    symbol[1:] = list(equalize_starlink(np.asarray(symbol[1:])))

    # 调整符号的坐标，保留了导频，跳过中心频率
    k = np.r_[-512:-2, 2:512]
    symbol=np.asarray(symbol[2:])[:, k%1024]

    # 解PN
    symbol=pn_delete(symbol)

    # 去除导频
    cols_to_delete = list(range(16, 24)) + list(range(996, 1004))
    symbol = np.delete(symbol, cols_to_delete, axis=1)

    # 为选定的帧画逐时隙 IQ 图。
    if i in iq_frames:
        frame_plot_dir = iq_plot_dir / f"帧{i}"
        frame_plot_dir.mkdir(parents=True, exist_ok=True)
    for j in range(300 if i in iq_frames else 0):
        symbol_code2 = symbol[j]
        x = np.real(symbol_code2)
        y = np.imag(symbol_code2)
        colors = "#A65D57"
        plt.figure()
        plt.scatter(x, y, c=colors, alpha=0.65,edgecolor='white',linewidths=0.25)
        plt.savefig(frame_plot_dir / f"frame_{i}_scatter_{j+2:03d}.png",
                    dpi=300, bbox_inches="tight")
        plt.close()
    
    # 调制方式判决，做完一次保存之后可以注释
    # constellation=np.empty(300, dtype=object)
    # flag_bpsk=0
    # for j in range(300):
    #     constellation[j]=identify_constellation(symbol[j])
    #     if flag_bpsk==0 and constellation[j]=='BPSK':
    #         bpsk_count=j
    #     else:
    #         flag_bpsk=1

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
    msc1 = pdu_read(header_bytes) # PDU1和PDU2之间内容的存储

    # 第1、2个PDU之间Code-5的译码
    # 解调
    ans=msc_read(symbol,msc1,pdu_l=blocks.size)
    # LDPC译码
    info_code5, iterations = decode_code5(ans)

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
    msc2 = pdu_read(pdu2_bytes)

    print(f"======↑帧{i}处理完毕↑======")

print("======Mosles Signall======")
# %%
