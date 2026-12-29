# Data provenance

The experiment uses public surface traces and CT from the [Vesuvius Challenge data program](https://scrollprize.org/data). Consult those terms and any asset-specific notes before downloading or sharing. The program lists [CC BY-NC 4.0](https://creativecommons.org/licenses/by-nc/4.0/) as its default. Data, derived comparisons, measurements in `reports/` and the separate illustrated HTML report are for noncommercial research under the applicable source terms. They are excluded from the MIT code grant. The report can be used without any store, advertising or analytics.

**Primary dataset credit**

Giorgio Angelotti, Stephen Parsons, Sean Johnson, Elian Rafael Dal Prà, Johannes Rudolph, Paul Tafforeau, Alessandro Mirone, Paul Henderson, Hendrik Schilling, Forrest McDonald, David Josey, Youssef Nader, C. Seth Parker, W. Brent Seales. *Vesuvius Challenge – CT Scans of Herculaneum Papyri*. Vesuvius Challenge.

The data portal separately credits legacy scans to EduceLab / The University of Kentucky. For EduceLab-Scrolls, see Parsons, S., Parker, C. S., Chapman, C., Hayashida, M., & Seales, W. B. (2023). [EduceLab-Scrolls: Verifiable Recovery of Text from Herculaneum Papyri using X-ray CT](https://doi.org/10.48550/arXiv.2304.02084). The selected volume paths here refer to the newer reconstructions in the Vesuvius Challenge bucket.

## Exact inputs

- [Mesh keys and hashes](benchmark/samples.json) identify one TIFXYZ surface per scroll. The five source directories contained meta.json and three coordinate images. There were no sidecar masks in those directories at measurement time.
- [CT profile keys](benchmark/ct.json) and [section keys](benchmark/panels.json) refer to specific objects below `https://vesuvius-challenge-open-data.s3.us-east-1.amazonaws.com/`. Both include access metadata and content hashes. Identical keys are cached once. New scans of the same scroll may use different coordinate systems.
- Changes from the original data include deterministic masking, interpolation, geometric checks, normal sampling, local CT crops, bilinear surface sampling, display windows and plane-intersection overlays. Coordinates at observed vertices are preserved. No source volume, proprietary model or third-party package is bundled.

The separate synthetic practice input is generated only from analytic functions. Its code and data are covered by MIT. All research data citations are independent of any award or sponsorship.
