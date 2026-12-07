## H2O + H2 Rate Coefficients from MQCT Cross Sections

`compute_rate_coefficients.py` computes state-to-state, effective and thermal rate coefficients
for H2O + H2 (para/ortho-H2O + para/ortho-H2) from the AT-MQCT cross sections, using the
symmetrized method of Mandal & Babikov (2023). 

- **Effective rates:** summed over final H2 rotational states.
- **Thermal rates:** Boltzmann-averaged over initial H2 rotational states.

## Requirements

Python 3, numpy, scipy

## Usage

Unzip the cross sections into `MQCT_Cross_Sections/<system>/`, then run:

    python3 compute_rate_coefficients.py sts   --system para_H2O-para_H2
    python3 compute_rate_coefficients.py final --system para_H2O-para_H2

`<system>`: `para_H2O-para_H2`, `para_H2O-ortho_H2`, `ortho_H2O-para_H2`, `ortho_H2O-ortho_H2`

## Output (`MQCT_Rate_Coefficients/`)

| Folder | Columns |
|---|---|
| `Energy_Levels/` | level number, energy (cm⁻¹), quantum numbers |
| `State_to_State_Rates/` | IS FS IS_H2 FS_H2 k(T) |
| `Effective_Rates/` | IS FS IS_H2 k(T) |
| `Thermal_Rates/` | IS FS k(T) |

Rates are in cm³ s⁻¹, in the H2O de-excitation direction, with level numbers as in
`Energy_Levels/`. Excitation rates follow from detailed balance.

## Citation

Joy, C., Bostan, D., Mandal, B., & Babikov, D. (2024). Rate coefficients for rotational
state-to-state transitions in H2O + H2 collisions as predicted by mixed quantum–classical
theory. *A&A*, 692, A229.

Mandal, B., & Babikov, D. (2023). *A&A*, 678, A51.

## Author

Carolin Joy, December 2026, Version 2.0
