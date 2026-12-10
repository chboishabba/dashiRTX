# CIE colour-matching functions

Unmodified CIE 1931 standard colorimetric observer, 2 degree, 360–830 nm
at 1 nm intervals. Original: CIE 018:2019, Table 6.

**Attribution:** CIE 2019, *Colour-matching functions of CIE 1931 standard
colorimetric observer*, International Commission on Illumination (CIE),
Vienna, Austria. DOI: [10.25039/CIE.DS.xvudnb9b](https://doi.org/10.25039/CIE.DS.xvudnb9b).

- [Official catalogue](https://www.cie.co.at/datatable/cie-1931-colour-matching-functions-2-degree-observer)
- [Official metadata](https://files.cie.co.at/Publications-datasets/CIE_xyz_1931_2deg.csv_metadata.json)
- License: [Creative Commons Attribution-ShareAlike 4.0 International](https://creativecommons.org/licenses/by-sa/4.0/). Applies to the CSV, not a statement about the renderer's license.
- Byte-identical mirror recovered from [mikaelsundell/colortool](https://github.com/mikaelsundell/colortool/blob/main/resources/CIE_xyz_1931_2deg.csv), Git blob `9b4e3f73b4bb412a762a6d03cb8060bfea652a6e`.
- Official SHA-256: `fa663e3535a7e0763a745993a1f0a192eb0275ac46ad2d1befd7626841e713c1`.
- Official MD5: `17cca777db64b17170f06f67ce9d3ab7`.

The recovered bytes match the official SHA-256 and the committed Git blob
matches the mirror. Preserve CRLF bytes; do not normalize line endings.
The source metadata specifies linear interpolation and zero extrapolation.
This is nominal standard-observer data, not a display calibration.

The native observer parses exact decimal coefficients and encloses them
on Q40. Source energy normalization and white adaptation are distinct
physical inputs. Tests: [calibration verifier](../tests/rtx_cie_grid_model.py),
[calibrated observer model](../tests/rtx_cie_calibrated_model.js).
Parent: [RTX P0 roadmap](../../RTX_P0_ROADMAP.md).
