# Recto · selective gap proposals for TIFXYZ

[Offline evidence atlas](https://github.com/KanoKeine/recto-tifxyz/releases/download/v0.1.0/Recto-Report.html) · [Reproduce the experiment](benchmark/README.md) · [中文说明](docs/zh.md) · [Data & credit](DATA.md)

Recto fits missing **XYZ coordinates** on an already traced papyrus surface. It picks out small enclosed regions, declines uncertain fits and can export selected components as a separate TIFXYZ proposal for inspection in a volume viewer. No weights, training or GPU. The command never changes the input mesh.

This is a research prototype for the [meshing problem](https://scrollprize.org/2026_open_problems). It cannot tell whether a hole is a tear, an intentional exclusion or a failure to trace papyrus. Review the volume and neighboring sheets before using a proposed patch. There is no ink inference or automatic approval.

![Local surface samples on three evaluation scrolls, with two baseline methods, the estimate, the existing mesh and the same region in the XY plane](reports/median.png)

The selection rule is fixed per panel. Each row shows case 32 of 64 by increasing mean error. The first row would be withheld. Data from [Giorgio Angelotti et al., Vesuvius Challenge](https://scrollprize.org/data), cropped and resampled under [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/). See [DATA.md](DATA.md).

## Try it on a synthetic patch

Use Python 3.11 or later. Start in the unpacked directory. Each run needs a new output folder.

```sh
python -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python -m unittest discover -s tests
python src/example.py run/practice.tifxyz
python src/recto.py run/practice.tifxyz run/check
```

In Windows PowerShell activate the environment with `.venv\Scripts\Activate.ps1`. The example has two small candidates, an edge region, a large interior opening and one protected point. The first command on the mesh writes an audit without creating any new surface. Inspect `review.json` and `proposals.csv`. To make a fresh review mesh containing only the second candidate run

```sh
python src/recto.py run/practice.tifxyz run/selected --export-review-mesh --from-review run/check/review.json --only 2
```

The selected copy proposes 18 new vertices. You can use `--only 1 2` for both candidates. The source hashes, area cap, component IDs and proposed float32 coordinates must agree with the original review. Changes require a fresh inspection. Without a selection, `--export-review-mesh` includes all candidates that passed the geometry checks.

**Outputs**

- `review.json` lists component IDs, grid boxes, exclusion reasons, model RMS, local distortions and input SHA-256 hashes. A box is [row start, column start, row stop, column stop], zero-based with exclusive stops.
- `proposals.csv` contains only proposed vertices, in row and column order within each component. XYZ coordinates are in scan voxels. A model RMS estimates relative uncertainty.
- `review-map.tif` is a grid of classes. Zero denotes observed points, 1 marks exterior regions, 2 means leave empty, 3 denotes proposed points and 4 marks protected cells. Mask-protected vertices have priority in the point map.
- `proposal.tifxyz/` is created only when exporting nonempty proposals. It has XYZ float32 TIFFs, a fresh UUID, the original scale, recomputed bounds and an explicit validity mask. Cached areas, auxiliary files and custom metadata are excluded. Rebuild or transfer auxiliary channels separately if needed.

Use a disposable copy of your segmentation workspace when evaluating proposals. Open the new mesh with the same scan and coordinate frame as the source. Overlay it in the XY, YZ and XZ views, especially across bends. Check for a continuous fiber pattern and adjacent sheets. A small residual does not rule out a wrong layer.

## What changes and what stays empty

Valid points have finite, nonnegative coordinates. Only triplets exactly equal to `(-1, -1, -1)` can be proposed. Input channels must be single-page 2-D float32 under the names `x.tif`, `y.tif` and `z.tif`. Supply `meta.json` with positive X and Y scales. The CLI supports at most 32 million XYZ sites and also needs working memory for labels and copies. Some compressed TIFF codecs require `imagecodecs`.

A zero in `mask.tif` vetoes a proposal even at a sentinel. It also removes the point from fit support. For a finer integer-multiple grid, any zero in a corresponding block vetoes that stored site. Only the first mask page is used. Protected coordinates stay unchanged in the output arrays with a zero validity bit. A consumer that ignores the sidecar can see the underlying coordinates. Keep the mask with the exported mesh. A mesh whose sentinel holes also have zero mask values may yield no candidates by design.

Border-connected regions, ambiguous sentinels and missing collars are excluded. Eight neighbors determine connectivity. A candidate needs two intact surrounding rings, 1 to 128 missing sites and no more than 960 fitted neighbors. Use `--max-area 32` to lower the limit. Each patch sees the original mesh independently.

## Results on the public traces

We took four real hole shapes from PHerc0814 and applied them to intact parts of five meshes. The two development scrolls provided 144 examples. The method and its filters were fixed before measuring 192 separate masks on three other scrolls. Source coordinates were replaced with sentinels before prediction. The reference is an existing trace, with its own errors. Sampling favored intact neighborhoods. This is an internal evaluation, far from a guarantee on natural holes.

| Matched group | Masks | Hidden sites | Recto mean | Isotropic Matérn | Cubic RBF |
| --- | ---: | ---: | ---: | ---: | ---: |
| All evaluation cases | 192 | 10,368 | 0.9066 | 0.9434 | 0.9508 |
| Review candidates | 106 | 5,047 | 0.3889 | 0.4074 | 0.5127 |
| Withheld | 86 | 5,321 | 1.5448 | 1.6040 | 1.4908 |

The primary score is the average of per-hole Euclidean errors in volume voxels. The directional model reduces the overall score by about 3.9% relative to the closest control. Cubic RBF wins on PHerc0841 and has smaller worst-point and pooled 95th-percentile errors. The same review mask was applied to every method. Comparisons between selected and unselected subsets conflate case difficulty with the filtering rule.

One review candidate still has a **5.64-voxel** point error. On the five original traces, 6 of 73 enclosed regions yielded 65 proposed points. A separate CT check found mixed evidence, including two negative median correlations with local boundary profiles. No natural hole is certified fixed. The [offline atlas](https://github.com/KanoKeine/recto-tifxyz/releases/download/v0.1.0/Recto-Report.html) contains 13 comparisons, including every proposed natural opening, difficult controls, raw XY sections, surface samples and switchable overlays.

## Reuse

The [method and reproduction notes](benchmark/README.md) include all controls and negative results. The [full record](reports/summary.json) includes timing and per-scroll results. Round-trip tests loaded both natural proposal meshes and a separate anisotropic masked control with the published `vesuvius` 0.2.4 reader modules. No claim of manual use or VC3D GUI verification is made.

MIT covers the original code, tests and synthetic practice grid. See [DATA.md](DATA.md) for separate attribution, redistribution and noncommercial use of the public data and its derivatives. No raw scans, real mesh files or third-party source modules are bundled. Generative AI assisted with the implementation, evaluation and documentation. This is independent research.
