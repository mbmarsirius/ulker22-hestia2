# Hestia-2 | Additional checks for version 2

## Recompute selected results

With the packages listed in requirements.txt, run the following in this folder. The numerical check works offline and overwrites historical.pdf in the working copy. Keep assertions enabled.

    python3 -B check.py

The script checks the forward comparison, matches measured positions to the earlier forecasts, reconstructs the historical control medians, repeats the comparison on identical Moffat and empirical PSF exposures, and recomputes the 24-visit single and joint fits. It repeats the main feasibility limits on a rotated 192-direction grid and the optical window search across all 720 permutations. It draws Figure 2 from the measured data and the original numerical brackets. The file check_results.txt records the expected output. Minor numerical differences can arise between platforms.

## Data map

All tabular inputs are CSV files in data. Tangent-plane coordinates are east and north in mas, time displacements are Julian years relative to J2017.5, and flux densities are in mJy. Fractional coefficients use 0 to 1 units. A negative unconstrained estimate, an empty cell, and a free drift represented by inf have distinct meanings.

* w2_astrometry, seasons and optical_changes come from the [original public code release](https://github.com/mbmarsirius/ulker22-hestia2/releases/tag/v1.0.0). Their original checksums were verified. Figure 1 in the article is unchanged. Its visit numbers count only the 21 NEOWISE visits.
* archive lists 40 candidate WISE exposures. mep_photometry_only gives the 39 matched MEP identifiers and quality fields. forecasts contains the locally fixed, flux-conditioned predictions. target_frames contains three W2 measurement methods. historical_controls contains the accepted affine control residuals before imposing the target's photometry criterion. moffat_frames contains the second reduction. The dates here are numbered 1 to 3.
* frames, gaia and photospheres are the measurements and stellar inputs for the common reduction. In frames, use rows with method equal to affine and ok true for the 140 exposures. Compute products and inverse fluxes before averaging into visits. The table visits numbers all 24 visits in chronological order. The first NEOWISE visit is number 4. A single historical frame lacks MEP W2 and hence color, but has a valid image flux in this calculation.
* radial_upper and radial_required are the reported numerical brackets for compatible maxima and required error budgets. The law field distinguishes beta, C and a combined score at a total flux of 16 mJy. The paper reports separate beta and C maxima. Mode base has a common offset, scan offset and inverse-flux term. Mode calib additionally uses color and historical-era terms and their scan interactions. Mode hard uses color with a scan interaction, individual historical offsets and detector terms. The 192-direction cross-check refines the rounding of Table 2. Figure 2 uses the midpoints of the original brackets. The numerical bracket widths do not measure observational uncertainty.
* geometry, joint_rank, splits, date_scores, sensitivity, omit_reference, control_scores, matched_weights, matched_contrasts, disjoint_summary and pixel_summary give the supporting diagnostics. error_laws and flux_bounds give the separate stochastic examples.

These calculations start from derived measurements. Pixel reductions and artificial-source injections are upstream. The original data sources and retrieval identifiers are provided in the paper and tables.
