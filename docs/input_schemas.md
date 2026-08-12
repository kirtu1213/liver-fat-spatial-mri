# Analysis-ready input schemas

The public scripts intentionally begin after governed data extraction.

## Imaging arrays

- PDFF/FF arrays are floating-point percentages on a 0-100 scale.
- Masks are aligned binary or integer-label arrays.
- Segment labels use `S1` through `S8`.
- UKB 2D IDEAL uses a 2D liver mask; UKB 3D and WHUH use 3D masks.

## Analysis tables

- Participant identifiers may be arbitrary row keys and must be de-identified.
- Dates and direct identifiers are not required by the released functions.
- Covariate names are supplied explicitly to model functions.
- Molecular feature columns contain already QC-filtered measurements.
- Clinical follow-up times are expressed in years from MRI time zero.

Synthetic examples are provided only to check installation and data shape. They
do not reproduce or approximate individual participants.
