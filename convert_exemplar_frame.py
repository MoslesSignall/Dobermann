"""Export exemplar frequency grids or synthesize time IQ for one frame."""
import argparse
from pathlib import Path

import h5py
import numpy as np
from scipy.signal import resample_poly


def soft_dataset(mat):
    dataset = mat["yDataSoft"]
    if dataset.shape[1:] != (301, 1024):
        raise ValueError(f"Unexpected dataset shape {dataset.shape}")
    if not np.array_equal(mat["validIndices"][:].ravel(), np.arange(3, 1023)):
        raise ValueError("Unexpected MATLAB active subcarrier indices")
    return dataset


def complex_grid(pair):
    grid = pair["real"] + 1j * pair["imag"]
    if not np.isfinite(grid).all():
        raise ValueError("Non-finite soft IQ in selected frame")
    return grid


def read_grid(mat_path, frame):
    """Return SSS and 300 data rows, native FFT order, including pilots and nulls."""
    with h5py.File(mat_path, "r") as mat:
        dataset = soft_dataset(mat)
        if not 0 <= frame < dataset.shape[0]:
            raise ValueError(f"Invalid frame {frame} for dataset {dataset.shape}")
        return complex_grid(dataset[frame])


def export_all(mat_path, directory):
    directory.mkdir(parents=True, exist_ok=True)
    with h5py.File(mat_path, "r") as mat:
        dataset = soft_dataset(mat)
        count = dataset.shape[0]
        batch = min(16, dataset.chunks[0]) if dataset.chunks else 1
        for start in range(0, count, batch):
            for frame, pair in enumerate(dataset[start:start + batch], start):
                grid = complex_grid(pair).astype("<c16", copy=False)
                path = directory / f"frame_{frame:04d}_freq.npy"
                if path.exists():
                    saved = np.load(path, mmap_mode="r", allow_pickle=False)
                    if saved.dtype != grid.dtype or not np.array_equal(saved, grid):
                        raise ValueError(f"Existing file differs from source: {path}")
                    continue
                with path.open("xb") as output:
                    np.save(output, grid, allow_pickle=False)
            if start // batch % 8 == 0:
                print(f"{min(start + batch, count)}/{count}", flush=True)
    print(f"{count} frames in {directory}")


def synthesize_iq(grid, cfo_hz):
    # Match generate_sync_iq.py at 240 Msps, including the special PSS prefix.
    word = 0xC1B5D191024D3DC3F8EC52FAA16F3958
    bits = np.array([(word >> i) & 1 for i in range(128)])
    block = np.exp(1j * (-np.pi/4 - np.pi/2 * np.cumsum(2*bits - 1)))
    pss = np.concatenate((-block[-32:], -block, np.tile(block, 7)))
    useful = np.fft.ifft(grid, axis=1) * (1024 / np.sqrt(1020))
    with_cp = np.concatenate((useful[:, -32:], useful), axis=1)
    iq = resample_poly(np.r_[pss, with_cp.ravel()], 25, 24, window=("kaiser", 9.0))
    iq *= np.exp(2j * np.pi * cfo_hz * np.arange(iq.size) / 250e6)
    gain = 30000 / max(abs(iq.real).max(), abs(iq.imag).max())
    return np.rint(np.column_stack((iq.real, iq.imag)) * gain).astype("<i2")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mat", type=Path)
    parser.add_argument("output", type=Path, help=".bin for time IQ, .npy for frequency grid")
    selection = parser.add_mutually_exclusive_group()
    selection.add_argument("--frame", type=int, default=0, help="zero-based frame index")
    selection.add_argument("--all", action="store_true", help="export one .npy per frame into output directory")
    parser.add_argument("--cfo-hz", type=float, default=0.0, help="synthetic offset for .bin")
    args = parser.parse_args()
    if args.all:
        if args.cfo_hz:
            parser.error("--cfo-hz applies only to .bin")
        export_all(args.mat, args.output)
        return
    suffix = args.output.suffix.lower()
    if suffix not in (".bin", ".npy") or (suffix == ".npy" and args.cfo_hz != 0):
        parser.error("Use .bin or .npy; --cfo-hz applies only to .bin")
    grid = read_grid(args.mat, args.frame)
    array = synthesize_iq(grid, args.cfo_hz) if suffix == ".bin" else grid.astype("<c16")
    with args.output.open("xb") as output:
        if suffix == ".bin":
            array.tofile(output)
        else:
            np.save(output, array, allow_pickle=False)
    print(f"{args.output}: {array.shape}, {array.dtype.str}")


if __name__ == "__main__":
    main()
