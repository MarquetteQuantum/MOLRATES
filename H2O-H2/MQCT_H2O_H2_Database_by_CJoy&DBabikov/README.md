# compute_rate_coefficients.py: rate coefficients from MQCT cross sections

This Python program computes the state-to-state rate coefficients k(T) for
H2O + H2 (p-H2O + p-H2, p-H2O + o-H2, o-H2O + p-H2, o-H2O + o-H2) from the AT-MQCT cross sections
σ(U). It uses the symmetrized method of Mandal & Babikov, A&A 678, A51, 2023 ("method 3").
The second step gives the level-numbered state-to-state rates, effective rates (sum over the
final H2 level) and thermal rates (Boltzmann average over the initial H2 level).

**Requirements:** Python 3, numpy, scipy.

## References

- Mandal, B. & Babikov, D. 2023, A&A 678, A51 (method)
- Joy, C., Bostan, D., Mandal, B. & Babikov, D. 2024, A&A 692, A229 (H2O + H2 AT-MQCT data)
- Bostan, D., Joy, C., Vijay, V. & Babikov, D. 2026, Comput. Phys. Commun. 110153 (MQCT program)

## Input

One whitespace-separated text file per collision energy U, with one header line and one row per
transition. Energies in cm⁻¹, cross sections in Å². `sigmaU_qu` is the cross section in the
energy-down (quenching) direction, `sigmaU_ex` in the energy-up (excitation) direction, and
`Tot_DeltaE` = E_final − E_initial of the whole system. Columns 15–18 are not used.

## Folders

Put the program in the folder that holds `MQCT_Cross_Sections` and `MQCT_Rate_Coefficients`:

```
compute_rate_coefficients.py
MQCT_Cross_Sections/<system>/U*.txt             input: unzip the U*.zip files in this folder
MQCT_Rate_Coefficients/
    Energy_Levels/<tag>_energies.txt
    State_to_State_Rates/<tag>_sts_rates.txt
    Effective_Rates/<tag>_effective_rates.txt
    Thermal_Rates/<tag>_thermal_rates.txt
```

`<system>` is `para_H2O-para_H2`, `para_H2O-ortho_H2`, `ortho_H2O-para_H2` or `ortho_H2O-ortho_H2`;
`<tag>` is `pH2O-pH2`, `pH2O-oH2`, `oH2O-pH2` or `oH2O-oH2`.

## Usage

```
# 1. compute the rates (written with quantum numbers to MQCT_Rate_Coefficients/work_<tag>/)
python3 compute_rate_coefficients.py sts --system para_H2O-para_H2

# 2. write the files with BASECOL level numbers
python3 compute_rate_coefficients.py final --system para_H2O-para_H2
```

## Output (in `MQCT_Rate_Coefficients/`)

All rate files have the BASECOL layout: a line with the temperatures, then one row per transition
with level numbers and k(T) in cm³ s⁻¹. IS/FS = initial/final H2O level, IS_H2/FS_H2 = initial/final
H2 level, numbered as in `Energy_Levels/<tag>_energies.txt`.

| File | Columns | Notes |
|---|---|---|
| `Energy_Levels/<tag>_energies.txt` | level number, energy (cm⁻¹), quantum numbers | H2O and H2 levels |
| `State_to_State_Rates/<tag>_sts_rates.txt` | IS FS IS_H2 FS_H2 k(T) | H2O de-excitation direction (IS > FS, every H2 j → j′); for rows with IS = FS (H2 transition only) the H2 de-excitation. Zipped (`<tag>_sts_rates.zip`) in this repository. |
| `Effective_Rates/<tag>_effective_rates.txt` | IS FS IS_H2 k(T) | sum over FS_H2 (IS > FS) |
| `Thermal_Rates/<tag>_thermal_rates.txt` | IS FS k(T) | Boltzmann average over IS_H2, weights (2j+1) exp(−E_j/kT) over the H2 levels in the data |

The deposited BASECOL rates were computed from cross-section files with the experimental energies
(H2O: W2024, H2: Dabrowski 1984) in the energy columns.
