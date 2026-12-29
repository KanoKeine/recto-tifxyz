# Reproduce the TIFXYZ gap experiment

The experiment is optional. Read [the data terms](../DATA.md) first. No input data is sold or redistributed in the source release. The synthetic practice grid requires only the root dependencies. For this experiment use a fresh environment. The runs used CPython 3.13.3 on macOS arm64.

## Rebuild from pinned public objects

Run from the repository root. The five meshes total 21,774,116 bytes. The two CT stages collectively use 236,429,267 more bytes of hash-pinned OME-Zarr objects, with shared chunks counted once. Allow additional space for the library wheels and generated figures.

```sh
python -m venv .venv
. .venv/bin/activate
python -m pip install -r benchmark/requirements.txt
python -m unittest discover -s tests
python benchmark/experiment.py --fetch --out run/measured
python benchmark/audit.py --out run/measured
python benchmark/profiles.py --fetch --out run/measured
python benchmark/panels.py --fetch --records run/measured --out run/panels
python benchmark/report.py --records run/measured --panels run/panels --out run/Recto-Report.html
```

Use the same `--cache path` on the first four benchmark commands if storing the inputs elsewhere. Remove `--fetch` for a fully offline run with a populated cache. Hash mismatch means an input changed or a transfer was incomplete. Do not treat it as the published experiment. `design.json` pins the frozen estimator and mesh list. If exploring parameters use separate runs and fresh evaluation scrolls.

## Geometry

Let grid positions be row and column pairs. Fit XYZ jointly by universal kriging on up to four observed Chebyshev rings. The unpenalized trend basis is a constant plus the two centered transformed grid coordinates. Solve the three right-hand sides against the same Matérn-5/2 kernel matrix by Cholesky factorization, with length 7 grid sites and a 1e−9 diagonal nugget.

To choose directions, estimate the local normal with centered differences at intact 3×3 neighborhoods within Euclidean grid distance 6. Project second differences onto that normal. Sum the resulting two-dimensional curvature energy matrices, clipping each trace contribution at five times the median. If there are fewer than 16 usable windows, or the median is negligible, keep the identity. Otherwise form an area-preserving transform that expands the high-curvature axis and shortens its correlation length. The axis ratio is the eigenvalue ratio raised to 0.12, capped at 2.5.

The scale for predictive RMS uses the residual generalized least squares energy divided by the number of support points minus three. The variance accounts for estimating the affine drift. RMS indicates relative risk. Spatial correlation, annotation errors and model misspecification prevent a universal confidence interpretation.

## Gates and controls

- No proposal for a border-connected opening, a protected mask, an unsupported sentinel, fewer than two intact rings, more than 128 sites or more than 960 neighboring samples. No chaining earlier fills into later fits.
- Keep a proposed region empty if it has negative coordinates, invalid diagnostics, an edge outside 0.5–1.5 times the corresponding median surrounding grid spacing, a minimum triangle-to-quad alignment below 0.90 or adjacent normal alignment below 0.75.
- Also withhold if the mean or maximum predicted RMS exceeds 5% or 12% of local pitch respectively. Quantization to float32 must also preserve the checks in the CLI.
- Compare a 4-neighbor harmonic extension, a squared Laplacian, isotropic Hessian energy, thin-plate radial basis functions on 2 or 4 rings, cubic and quintic radial basis functions on 4 rings, and an otherwise identical Matérn model with isotropic metric. Fit only observed coordinates. No algorithm sees the unmasked coordinates under the test mask.

## What was held out

Development used PHerc0139 and PHerc0814. The separate evaluation used PHerc0841, PHerc0172 and PHerc0211. The sizes of the intact sampling regions were checked before freezing the parameters. There was no external preregistration. Each of four PHerc0814 footprints (15, 38, 60 and 103 vertices) is quarter-turned and placed with seeded NumPy permutations. The seed is 241229 plus the scroll number. There are 18 repetitions per footprint on each development mesh and 16 on each evaluation mesh.

The experiment uses masks placed inside intact context with at least three valid rings. The test holes do not overlap, but neighboring context may. A trial gets its own input where only that footprint is erased. The three evaluation meshes provide 192 local tasks, far fewer than 192 independent scrolls. Per-hole 3D mean error, averaged over holes, is primary. With equal counts per scroll the full mean also weights scrolls equally. Subsets are pooled across the retained holes. Normal errors use reference normals only at score time. The contour views do not select the thresholds.

## Natural holes and CT sections

Run `audit.py` to exercise the actual export path and verify the five inputs again. The profile check samples 65 positions along the local unit normal at each candidate and adjacent observed vertex. A median of boundary profiles is the template for zero-shift correlation in the middle 33 positions. Each observed boundary control is excluded from its own template. Compare ±12 voxel offsets. A neighboring sheet may correlate better than the target. No positions are moved by this check.

For each evaluation scroll show the lower median case and maximum case by mean gap error. Also show the worst retained point and all six natural proposals. For each case the window is centered at the grid site nearest the mask centroid. XY uses the rounded model center as the section location, with a radius of 80 voxels. Surface intensities use bilinear interpolation across complete 3D grid quads and trilinear CT sampling. Section lines use a consistent triangulation. One XY-derived intensity window, the 1st to 99th percentile, applies to all views of that crop. Black missing quads encode gaps in the input. Small panels show local evidence only. They do not establish correct layer identity across a segment.

## Optional reader cross-check

Download the public wheel from PyPI. The check verifies its SHA-256 hash before importing the unmodified `reader.py` and `types.py` modules in isolation. No upstream source code is bundled.

```sh
python -m pip download --no-deps --only-binary :all: vesuvius==0.2.4 --dest run/deps
python benchmark/reader_check.py run/deps/vesuvius-0.2.4-py3-none-any.whl --out run/measured
```

This compares the XYZ arrays, masks, UUID, scales and dimensions from two natural outputs and a synthetic anisotropic control. On disk the scale order is X then Y. The library exposes row then column. The newer [vc_reader interface](https://github.com/ScrollPrize/villa/blob/583a11aa0c5ccdb2b9bc2a772b2a6bb52c100519/vc_reader/src/vc_reader/tifxyz.py) has a different API. GUI behavior and full VC3D integration remain untested.

## Optional summary plate

The README figure is a convenience preview of the same lower-median cases in the HTML report. It can be recreated with Node.js 22, the published @napi-rs/canvas 0.1.100 package and the generated panel files. Run `node benchmark/plate.cjs` after generating panels in the default folder, with that package available to Node. This rewrites the local figure in reports. Text metrics can differ across systems. No JavaScript packages are required for the report or analysis.
