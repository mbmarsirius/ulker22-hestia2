# ULKER22 Follow-up of Hestia-2 with WISE and NEOWISE — Motion of the Infrared Excess and Limits on a Stationary Contribution

Mustafa Bulutoglulari · [ORCID](https://orcid.org/0009-0007-7950-8040) · Marsirius AI Labs · 22 December 2026

**[Preprint PDF, 8 pages](preprint.pdf)** · [Version 2.0.0](https://github.com/mbmarsirius/ulker22-hestia2/releases/tag/v2.0.0) · Not peer reviewed

[Version 2 DOI](https://doi.org/10.5281/zenodo.25533220) · [Version 1 DOI](https://doi.org/10.5281/zenodo.25502183) · [Original analysis](https://github.com/mbmarsirius/ulker22-hestia2/releases/tag/v1.0.0) · [Author and publications](https://mbmarsirius.github.io/mustafa-bulutoglulari/)

## What changed in version 2

The extended preprint adds a prediction for three earlier WISE visits. The two-dimensional RMS error is 18.6 mas for an excess moving with the star and 342.6 mas for an entirely stationary excess. These models condition on measured fluxes. A separate 24-visit analysis limits a stationary fraction to 24.6% under a 100 mas error budget with no additional drift. Allowing color and era offsets raises the limit to 39.7%. An unrestricted drift removes this constraint.

The bounds depend on calibration and the adopted stellar contribution. They are feasibility limits. Neither the physical origin of the excess nor a causal link to the optical dimming is established.

## Reproduce the additional results

See the [measurements and code](analysis-v2/) for the input definitions, units and limitations. Use a Python environment with the packages in [requirements.txt](analysis-v2/requirements.txt). Run in a writable copy with assertions enabled.

```sh
cd analysis-v2
python3 -B check.py
```

## Reproduce the original tests from the repository root

Run the following command from this directory with Python 3.9 or later. The program uses the standard library, reads three derived tables, and prints results and consistency checks. It runs offline and writes no output files.

```sh
python3 -B reproduce.py
```

## W2 position forecasts

The script fits the first eight visits and predicts the remaining thirteen without refitting. Each visit has equal weight. The reported error is the square root of the mean of the squared east and north residuals **summed within each visit**.

| Component tested | Moving with the star | Stationary on the sky |
| --- | ---: | ---: |
| Infrared excess | 59.8 mas | 269.4 mas |
| All W2 light | 38.8 mas | 573.3 mas |

`w2_astrometry.csv` contains 21 chronological visit summaries from 102 accepted frames in 2014–2024. The scan direction is encoded as −1 or +1. East and north give the measured W2 position relative to the predicted stellar position in milliarcseconds (mas). The vector G describes the Gaia displacement from epoch 2017.5, including proper motion and parallax.

The excess model predicts each coordinate as

    Y = scan_offset + b × mean(q) − beta × mean(qG)

where q = 1 − 6.46/F and F is the frame flux density in mJy. The table gives visit means of q, qG and G. The product qG is formed before averaging. A separate intercept for each scan direction and a common slope b are estimated for each coordinate by least squares. The total-light model drops the slope term and uses G in place of qG. The moving and stationary cases set beta to 0 and 1, respectively. Late fluxes enter the excess calculation, so the forecasts are conditional on flux and on the assumed photosphere.

## Seasonal comparisons

- `seasons.csv` gives January and August summaries for 2018–2023. W1 and W2 are field-corrected NEOWISE visit medians in mJy. The optical columns give the number of contributing UTC days and relative ASAS-SN g flux. The primary window includes eligible visits of at least three exposures within 15 days of the infrared visit, taking the median within each day and then across days.
- `optical_changes.csv` gives 100 × ln(August flux / January flux) for each of 36 optical window choices. Blank cells mark missing pairs. Positive changes indicate brightening. Each signed offset moves the optical window center relative to the infrared visit. The code checks the primary changes against the seasonal levels.

The 12 paired levels have Spearman ρ = −0.839. Five of six yearly changes have opposite signs. The primary ASAS-SN g and W2 changes have ρ = −0.714, with an inclusive two-sided tail of 98/720. Restricting the comparison to 2019–2023 gives −0.70 for a 15-day half-width and +0.10 for a 3-day half-width.

The search combines three optical series, two infrared bands, four half-widths and three offsets. Of 72 choices, 46 have at least four complete years. For each of the 720 orderings, the same permutation applies to W1 and W2 before removing years with missing optical pairs. The data have no tied input ranks. Integer rank scores count equal absolute correlations in each tail exactly.

For each ordering, the script takes the smallest tail count across eligible choices. This minimum is at most the observed best count (74) in 490/720 orderings, and at most the primary count (98) in 568/720. The adjustment covers this grid only. Year permutations may disrupt trends, and the window sensitivity limits any inference about a physical delay.

## Scope and sources

These calculations start from derived summaries. The repository excludes survey records and images. It does not rerun pixel fitting, catalog calibration, optical window extraction, image injections, or uncertainty estimates. The results share observations with earlier work and do not provide independent validation.

The reductions used [Gaia data from ESA and DPAC](https://gea.esac.esa.int/archive/), [NEOWISE images at NASA/IPAC IRSA](https://irsa.ipac.caltech.edu/ibe/docs/wise/neowiser/p1bm_frm/), the [NEOWISE survey](https://doi.org/10.1088/0004-637X/792/1/30), [ASAS-SN Sky Patrol V3 object 20835](https://asassn-v3.ifa.hawaii.edu/v3/r/59a069d24cd114b7/stars/20835) (release `85548276addd484b`), and [ZTF g and r photometry](https://irsa.ipac.caltech.edu/Missions/ztf.html).

Earlier work includes [ULKER22 Technical Note 1](https://doi.org/10.5281/zenodo.24761297), [Project Hestia](https://skydex.org/hestia-anomalous-ir-excess-k-dwarfs), and a [related infrared study](https://doi.org/10.5281/zenodo.25119982).

Additional background includes [Pinho’s screening](https://doi.org/10.5281/zenodo.25147066), [the Gaia mission](https://doi.org/10.1051/0004-6361/201629272) and [Gaia DR4](https://arxiv.org/abs/2612.06191). Credit for Gaia observations belongs to ESA/Gaia/DPAC.

## Provenance and review

This preprint reports an archival analysis of public observations. OpenAI Codex and multiple AI agents were used for study design, literature review, code, data analysis, verification, plotting and manuscript drafting. The author reviewed the methods, analyses, code outputs and figures and takes scientific responsibility for this work. The linked software reproduces the reported core comparisons from derived tables. No journal peer review is claimed.

Please cite the named author, paper title, version, date and repository URL. Original observations and third-party products remain subject to their respective terms.
