# HDO + H2 MQCT cross sections and rate coefficients

State-to-state rate coefficients k(T) for HDO + H2 (HDO + p-H2, HDO + o-H2) computed
from AT-MQCT cross sections σ(U), using the symmetrized method of Mandal & Babikov,
A&A 678, A51, 2023 ("method 3").

Two corrections specific to this deposit are applied on top of the raw MQCT rates:

- An H2-energy correction where the experimental H2
  rotational energies (Salumbides et al. 2011, PRL 107, 043005) shift the sign of a
  transition's energy gap relative to the rigid-rotor H2 energies used in the raw
  MQCT run.
- A JPL-order correction for 14 pairs of near-degenerate HDO levels where our own
  PES-derived energy ordering disagrees with JPL's experimental ordering; affected
  rates are relabeled via detailed balance to the JPL-ordered pair.


## References

- Mandal, B. & Babikov, D. 2023, A&A 678, A51 (method)
- Joy, C., Faure, A. & Babikov, D. 2026, A&A, in press (manuscript aa63667-26; HDO + H2 AT-MQCT data)
- Bostan, D., Joy, C., Vijay, V. & Babikov, D. 2026, Comput. Phys. Commun. 110153 (MQCT program)

## Input

One whitespace-separated text file per collision energy U (zipped per `MQCT_Cross_Sections/<system>/U*.zip`),
with one header line and one row per transition. Energies in cm⁻¹, cross sections in Å².
Columns: `j_i ka_i kc_i j_f ka_f kc_f H2_i(j) H2_f(j) E_i_HDO E_i_H2 E_f_HDO E_f_H2 U
sigmaU_qu(Ang^2) sigmaU_ex(Ang^2) E_coll_qu sigmaE_qu(Ang^2) E_coll_ex sigmaE_ex(Ang^2) Tot_DeltaE`.
`sigmaU_qu`/`sigmaE_qu` are the cross section in the quenching direction,
`sigmaU_ex`/`sigmaE_ex` in the excitation direction, and `Tot_DeltaE` =
E_final − E_initial of the whole system (HDO + H2).

`<system>` is `HDO-para_H2` or `HDO-ortho_H2`; `<tag>` (below) is `HDO-pH2` or `HDO-oH2`.

## Output (in `MQCT_Rate_Coefficients/`)

All rate files have the BASECOL layout: a line with the temperatures (14 values, 50-1200 K),
then one row per transition with level numbers and k(T) in cm³ s⁻¹. IS/FS = initial/final HDO
level, IS_H2/FS_H2 = initial/final H2 level, numbered as in `Energy_Levels/<tag>_energies.txt`.

| File | Columns | Notes |
|---|---|---|
| `Energy_Levels/<tag>_energies.txt` | level number, energy (cm⁻¹), quantum numbers | HDO's own 100 levels (JPL experimental order) |
| `State_to_State_Rates/<tag>_sts_rates.txt` | IS FS IS_H2 FS_H2 k(T) | HDO de-excitation direction (IS > FS), every H2 j → j′. Zipped (`<tag>_sts_rates.zip`) in this repository. |
| `Effective_Rates/<tag>_effective_rates.txt` | IS FS IS_H2 k(T) | sum over FS_H2 (IS > FS) |
| `Thermal_Rates/<tag>_thermal_rates.txt` | IS FS k(T) | Boltzmann average over IS_H2, weights (2j+1) exp(−E_j/kT) over the H2 levels in the data |
