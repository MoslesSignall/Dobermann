# v2.0.0 — Till the Waves Become a Bit(直到波形变成一个比特)

This release brings together two Starlink downlink datasets and the tools to explore them. Thanks to the data shared by the University of Texas team and the methods described in the paper by the researchers at the School of Aerospace Science and Technology, we can go from captured signals to decoded headers and start asking what the bits are doing.

## Getting started

Use Python 3.11 and install the dependencies from the repository root:

```bash
python -m pip install -r requirements.txt
```

| Dataset | Input | Entry point |
| --- | --- | --- |
| Our lab capture, with 9 complete frames | `mystery.bin` | `python main.py` |
| University of Texas dataset, with 1,009 frames | Per-frame `.npy` files in `Texas下行数据-分帧/` | `python main_texas.py` |

Both entry points decode the PDU headers and report the MSC entries described in the paper. The Texas entry point also writes a CSV summary and plots to `Texas下行数据-分析结果/`.

If you already have the Texas `.npy` files, place them directly in `Texas下行数据-分帧/`. If you have the original MATLAB dataset, you can generate them from the repository root:

```bash
python convert_exemplar_frame.py decodedExemplarFrames_20251019T2214.mat "Texas下行数据-分帧" --all
```

The repository also includes tools for constellation classification, bit mapping, and code-rate analysis. I used ChatGPT to help implement and explore some of these methods.

## Exploring the decoded Code 5 bits

Open `Texas下行数据-位分析/` as the current folder in MATLAB. The `.bin` files in `每一帧的MSG1译码/` contain the Code 5 information bits recovered from between the two PDU headers after LDPC decoding.

- `easy_code5_read_and_dealt.m` loads the bits into a matrix, with one row per frame, so you can run your own experiments.
- `plot_code5_bits.m` gives you an interactive overview. You can filter frames by bit patterns, compare adjacent records with XOR, and inspect how often individual bits or pairs take the same values.

## A couple of names from Rhodes Island

I call bit indices **2–5** the **Angelina Code**(安洁莉娜信令), after my favorite fox messenger. In this dataset, their value is related to where later structures appear in the decoded block.

I call bit indices **104–131** the **Blaze Code**(煌信令). Because every expedition could use a big cat, not to mention that she could be a great brother.

Bit indices start at zero. These are nicknames for regions observed in this dataset, and their protocol meanings are still open questions.

*Will you travel?*  
*Will you travel with me?*

**Mosles Signall (Y. D. Bai)**  
2026-14Dec2026-Mon

## P.S.:
## Data Sources and References

The 1,009 Starlink exemplar frames used in Dobermann come from the supplementary material released by Wenkai Qin, Mark L. Psiaki, John R. Bowman, and Todd E. Humphreys. The source data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

- **Source dataset.** Qin et al., *Pilots and Other Predictable Elements of the Starlink Ku-Band Downlink: Supplementary Material*. [Zenodo archive](https://doi.org/10.5281/zenodo.21404931) · [Download the original `.mat` from UT Austin](https://rnl-data.ae.utexas.edu/datastore/supplementaryMaterial/qin-starlink-pilots/exemplar-frames-data/decodedExemplarFrames_20251019T2214.mat).
- **Accompanying paper.** W. Qin, M. L. Psiaki, J. R. Bowman, and T. E. Humphreys, “Pilots and other predictable elements of the Starlink Ku-band downlink,” *npj Wireless Technology*, vol. 2, article 69, 2026. [Published article](https://doi.org/10.1038/s44459-026-00075-6).
- **Decoding reference.** H. Liu, Y. Ma, H. Zhao, C. Li, and M. Yang, “Protocol Data Unit Header Decoding and Payload Coding Recovery in the Starlink Ku-Band Downlink,” 2026. [arXiv:2610.29387v2](https://arxiv.org/abs/2610.29387v2).

Dobermann converts the original MATLAB dataset into per-frame NumPy arrays and derives the Code 5 information-bit files through demodulation and LDPC decoding. The original `.mat` can be downloaded from UT Austin using the link above.