# What does the time asymmetry of turbulent pair dispersion measure?

## Paper and movies

[Letter (4 pages)](paper/letter.pdf) · [Supplemental Material (17 pages)](paper/supplement.pdf) · [LaTeX sources and figures](arxiv/)

We mark each tracer by its velocity averaged along its path. The difference between backward and forward pair dispersion measures the transfer of mark energy between mean cloud motion and motion within clouds. The movies show how to follow that transfer and what is lost when we average over the timing of three measurements.

| Movie | Duration | What to watch |
| --- | --- | --- |
| [S1 · What the tracers carry](arxiv/anc/Movie-S1-marks.mp4) | 40 s | A tracer keeps its mark while its neighbors change. Compare the two selections in Fig. 1. |
| [S2 · Where the energy goes](arxiv/anc/Movie-S2-filter.mp4) | 45 s | Follow the energy of the cloud means and the relative motion within clouds, then compare selection at the two ends of one pair record. |
| [S3 · What dispersion misses](arxiv/anc/Movie-S3-correlations.mp4) | 66 s | Follow the marked cells of Fig. 2, then compare the three time orderings in Fig. 3 at equal span and at equal velocity lag. |

The movies are silent MP4s. Section XVI of the Supplement gives a viewing guide. To download a movie, open its link and choose **Download raw file**.

## Numerical study

Two tracers are close now. How far apart were they a time $T$ ago, and how far apart will they be a time $T$ from now? These notebooks compare what we learn from the difference of the two mean squared separations with what we can recover by keeping the full position records.

| Start here | What to check |
| --- | --- |
| [1. Reversing a tracer movie](01_reversal.ipynb) | Recover the two symmetry components, compare positions and velocities, and sum the even part over every measured time cube. |
| [2. From three dispersion lags to a velocity measurement](02_dispersion.ipynb) | Check the discrete inversion, compare two tracer cohorts, vary the ordering of three observations, and regenerate the four quantitative figures. |

The two notebooks run offline on [derived tables](tables/). The input is a single forced isotropic flow in the public [TURB-Lagr archive](https://smart-turb.roma2.infn.it/init/routes/#/logging/view_dataset/2/tabfile). Each cohort contains 12,288 different tracers. The notebooks require no simulation, raw archive or compilation.

## Run the notebooks

From the root of the checkout, use a Python environment with JupyterLab, NumPy and Matplotlib. The archived figures were rendered with Python 3.12, NumPy 1.26.4 and Matplotlib 3.9.2.

~~~sh
python -m pip install -r requirements.txt
jupyter lab
~~~

Open either notebook at the top level and run all cells. To regenerate just the quantitative plots, run `python figures.py`. This replaces the four plot PDFs in `figures/` with plots made from the same tables.

## Reading the results

A time reversal flips three velocity factors and both time offsets. The part even under this operation has opposite signs at opposite offsets. It cancels from the signed dispersion difference at every duration. On the sampled $17\times17$ grid at $\ell=32\eta$, it accounts for 84.6% of the squared velocity map. The fraction depends on the time window. It has no interpretation as an energy fraction.

The relative root-mean-square differences between the two sets of tracers are 1.06% for the full map and 1.39% for the three-lag measurement. Comparing opposite halves of the record gives 14–16% for the map. These comparisons describe sampling within one flow.

The following links lead to the original analysis figures and schematics. For the figures as they appear in the paper, see the [manuscript files](arxiv/).

| Figure | Source |
| --- | --- |
| [Two preparations](figures/pairs.pdf) | [Editable drawing](schematics/pairs.tex) |
| [Positions, velocities and time reversal](figures/reversal.pdf) | [Two-offset map](tables/two_offsets.csv) |
| [The three time readings](figures/timing.pdf) | [Map](tables/two_offsets.csv), [lag estimates](tables/curves.csv), [ordering](tables/contrast.csv) |
| [Unresolved energy](figures/resolution.pdf) and [time geometry](figures/span.pdf) | [TikZ drawings](schematics/) |
| [Filter widths](figures/widths.pdf) and [time windows](figures/window.pdf) | [Lag estimates](tables/curves.csv), [span limits](tables/range_control.csv) |

The independent [analysis code](analysis/) works with a local copy of the original archive. It includes the sample labels and numerical kernels. See [rebuilding from the original data](analysis/README.md) for the full procedure. Raw trajectory arrays are excluded.

To redraw the schematics with pdfLaTeX, TikZ and the standalone class, run the following from the checkout root.

~~~sh
cd schematics
for name in pairs resolution span
do
    pdflatex -halt-on-error -jobname="$name" -output-directory=../figures "\def\art{$name}\input{draw.tex}"
done
~~~

## Rebuild the paper

The [arxiv directory](arxiv/) contains the complete submission sources. Its [00README.json](arxiv/00README.json) puts the Letter first, followed by the Supplement. The three movies are in [anc/](arxiv/anc/). To build the two PDFs with REVTeX 4.2 and TikZ, run the following from the repository root.

~~~sh
cd arxiv
for document in letter supplement
do
    for pass in 1 2 3
    do
        pdflatex -halt-on-error "$document.tex" || exit 1
    done
done
~~~

To package only the tracked submission files, run this command from the repository root in a Git checkout.

~~~sh
git archive --format=zip --output=arXiv-upload.zip HEAD:arxiv
~~~

## Data credit

The trajectory database was produced by L. Biferale, F. Bonaccorso, M. Buzzicotti and C. Calascibetta, [TURB-Lagr](https://arxiv.org/abs/2303.08662). The release groups are described by [Pantea and coauthors](https://doi.org/10.1209/0295-5075/ae943c). Please credit the original database when using these results. The archive time step is 0.00225 and the nominal Kolmogorov length used in the tables is 0.0042.
