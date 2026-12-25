"""Extract the two archived TURB-Lagr cohorts from a local HDF5 file.

Use the published file full_traj_tracers.h5. The batches remain local.
This adapter replaces the original byte-range download step only.
"""
import argparse
import hashlib
from pathlib import Path
import h5py
import numpy as np

def extract(filename, folder, batches):
    ids = np.loadtxt(folder / 'track_ids.txt', dtype=np.int64)
    if ids.size != 24576 or np.unique(ids // 4).size != ids.size:
        raise ValueError("Expected 24576 distinct release groups.")
    cache = folder / "sample"
    cache.mkdir(exist_ok=True)
    with h5py.File(filename, "r") as f:
        data = f["traj3d"]
        if data.shape != (327680, 2000, 18) or data.dtype != np.dtype("<f8"):
            raise ValueError(f"Unexpected layout: {data.shape}, {data.dtype}")
        for i, group in enumerate(ids.reshape(-1, 64)[:batches]):
            path = cache / f"batch{i:04d}.npy"
            checksum = path.with_suffix(".sha256")
            if path.exists() and checksum.exists():
                if hashlib.sha256(path.read_bytes()).hexdigest() != checksum.read_text().strip():
                    raise ValueError(f"Checksum mismatch for {path}")
                continue
            # Preserve the order of the randomized sample and all 2000 frames.
            values = np.stack([data[int(row), :, :6] for row in group])
            if not np.isfinite(values).all() or np.abs(np.diff(values[:,:,:3], axis=1)).max() > .20:
                raise ValueError("Unexpected coordinates or velocities.")
            np.save(path, values, allow_pickle=False)
            checksum.write_text(hashlib.sha256(path.read_bytes()).hexdigest() + "\n")
            print(f"Extracted {i+1}/{batches}", flush=True)

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("filename", type=Path)
    parser.add_argument("--batches", type=int, default=384)
    args = parser.parse_args()
    if not 1 <= args.batches <= 384:
        parser.error("Use 1 to 384 batches.")
    extract(args.filename, Path(__file__).resolve().parent, args.batches)

