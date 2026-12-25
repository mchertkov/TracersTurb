# Measuring the correlations from the original record

This optional workflow is for readers who have a local copy of the [TURB-Lagr file](https://smart-turb.roma2.infn.it/init/routes/#/logging/view_dataset/2/tabfile) `full_traj_tracers.h5`. For the published comparisons start with the [notebooks](../) and the included tables.

Use a separate working copy of this folder. The full file is about 94 GB. The extraction caches about 2.36 GB of positions and velocities locally. The analysis needs several GB of additional memory and can take substantial CPU time. It uses NumPy, h5py and a C++17 compiler called `c++` that targets the same architecture as Python. The compiled libraries and intermediate arrays stay local.

## Sample and normalization

`track_ids.txt` gives zero-based rows of `traj3d`, in analysis order. Each is the first member of a distinct release group of four. The first 12,288 labels form A and the remaining 12,288 form B. The file prefix alone samples a restricted region. The code uses the archived labels across the volume and adjusts pair weights for the inferred initial release columns. `controls.py` checks sensitivity to this correction. Positions are unwrapped. Periodic images enter the Gaussian weights for a box of side $2\pi$.

The original extraction used partial reads of the public archive. The supplied `sample.py` reads the same rows locally through h5py, taking the first six channels of the array of shape (327680, 2000, 18). On each machine the adapter computes local checksums when extracting the batches. The campaign checks them again before reading the cache. This checks for changes to a local batch between the two steps. No automatic download is performed.

~~~sh
cd analysis
python -m pip install numpy h5py
python sample.py /path/to/full_traj_tracers.h5
~~~

## Measurements

`project.cpp` implements the three-lag position measurement and the direct velocity quadrature. `map.cpp` resolves the two time offsets. `lags.cpp` computes the dispersion readings used in the tests at fixed time span. The Python wrappers compile these kernels as needed. Run the following from this directory.

~~~sh
python campaign.py
python spans.py A
python spans.py B
python longer.py A
python longer.py B
python map3.py --name long-check-A --mode 1 --width .1344 --half 32 --bin 16 --step 16 --threads 3
python controls.py
python summary.py
python spans.py table
python longer.py table
python shape.py
python contrast.py
python verify.py
~~~

These commands write fresh tables here, leaving the archived [reference tables](../tables/) intact. Compare `two_offsets.csv`, `curves.csv`, `contrast.csv` and `range_control.csv` with the archived versions. Small roundoff differences can arise from compilers and reduction order. The figure script accepts an optional input directory. From here, `python ../figures.py .` renders the fresh tables to the four PDFs in `../figures/`.

## Table conventions

- In `two_offsets.csv`, `i` and `j` count archive frames, with 16 frames per bin. `offset1` and `offset2` are in archive time units. `X_A` denotes positions on cohort A, and `U_B` denotes the velocity quadrature on cohort B. The last two columns exchange the cohorts.
- In `curves.csv`, select `main=1` and `eta=32` for the eleven central lags. The column `eta` gives the filter length in Kolmogorov units. `X_A` uses the three durations with matched starting times. `X_shift_A` checks the finite-record edges. `U_B` is the sum of `E_B`, `M_B` and `L_B`.
- In `contrast.csv`, `outer` and `inside` specify where the change of proximity falls relative to the other observations. The wider grid uses its own common set of starts. The columns marked `JK` quantify the effect of deleting groups of tracer labels within this flow.
- `map_integral.csv` integrates the binned map over all triples of times, while `summary.json` includes results for separate halves of the record. Neighboring offsets or lags share observations.
