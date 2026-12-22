# What makes the Great Red Spot red?

Ultraviolet light turns ammonia and acetylene into a reddish solid whose color matches Jupiter's storm (Carlson et al., 2016). Nobody has shown which molecules in that solid make the color. This repository holds quantum-chemistry tests of candidate molecules.

**Status:** unpublished work in progress, December 2026. John Picione, Daytona State College.

## Results so far

Each candidate was tested against the measured absorption of the lab solid, with vibration at 300 K included.

| Candidate | Band center (nm) | Strength, L/(mol·cm) | Share of the solid in the best fit |
| --- | --- | --- | --- |
| Diazo compound, one C=C | 502 | 21 ± 4 | 376%, impossible |
| Azo compound, one C=C on each side, trans | 426 | 180 ± 40 | 132%, impossible |
| Azo compound, one C=C on each side, **cis** | 454 | 1,550 ± 250 | 9%, or 15 to 21% after correction |
| Azo compound, two C=C on each side, trans | 429 | 1,190 ± 360 | 28%, but not seen among the main mass peaks |
| Charged chain, 7 carbons, a nitrogen on each end | 471 (shifted) | 233,000 ± 19,000 | Band too narrow to fit |

- The cis form of the short azo compound is now the leading azo candidate. It has the formula C₆H₁₀N₂, one of the families in the mass spectrum, which cannot tell cis from trans.
- It does not explain everything. Its fit is only fair (misfit 0.160 L/(g·cm)), because the solid still absorbs beyond 550 nm and this compound hardly does. It is also about 49 kJ/mol less stable than the trans form, so it would have to be made by the ultraviolet light and then survive.
- No single candidate explains the red yet.
- Azines alone cannot reproduce the solid (misfit 0.321 L/(g·cm)).
- About 1% of charged chains with 5, 7 and 9 carbons fits well (misfit 0.037 L/(g·cm)), but only if their bands are about three times wider than vibration makes them.
- The ± values cover the random choice of vibrating shapes, not errors in the method. For trans-azobenzene, the calculated oscillator strength (0.0093 ± 0.0019) agrees with 0.0082 from measurement, and the band is 0.10 eV too far toward the red. For cis-azobenzene, held still, the calculated strength is 0.039 against 0.025 measured, and the band is 0.08 eV too far toward the red. The corrected range for the cis azo compound uses those two errors.

## What is here

| Folder | Contents |
| --- | --- |
| `calculations/` | `screen/`: 14 small molecules in one fixed shape. `lab_film/`: curves read from two papers. `vibration/`: vibrating shapes of six molecules. `figures.py` redraws every figure. |
| `figures/` | The three figures. |
| `orca/` | Input files for an independent check in ORCA with a larger basis set. Eight molecules, written but not yet run. Start with `RedSpot_ORCA/START_HERE.txt`. |
| `record/` | The notebook of every calculation in the order it was run, including attempts that were later replaced. It is a record and will not run from start to finish. |

## How to use it

**Redraw the figures.** This takes a few seconds and prints the numbers in the table above.

1. `pip install numpy scipy matplotlib`
2. `python calculations/figures.py`

**Repeat the calculations.** These need PySCF, which runs on Linux or macOS (on Windows, use WSL).

1. `pip install -r calculations/requirements.txt`
2. `python calculations/vibration/vib_geo.py DZ2` finds the best shape and the vibrations.
3. `python calculations/vibration/vib_ens.py DZ2 128 300 0 0 1` calculates the vibrating shapes. The other runs are listed at the top of that file.

Molecule codes: `DZ2` diazo, `AZ1` azo with one C=C on each side, `AZ2` azo with two, `AB` azobenzene, `Cy7` the charged 7-carbon chain. A `c` at the end means cis (`AZ1c`, `ABc`, `AZ2c`).

## Methods

- **Shapes in the screen:** GFN2-xTB, all-trans. The tetrazine ring is a flat B3LYP/6-31G(d) shape.
- **Shapes and vibrations:** B3LYP/6-31G(d), gas phase. The saved diazo vibrations came from an analytic calculation, and the others from the faster numerical one in `vib_geo.py`. Rerunning that script on the diazo compound changes its frequencies by up to 20 cm⁻¹.
- **Excitations:** CAM-B3LYP/6-31G(d), gas phase, with PySCF. The neutral molecules use the Tamm-Dancoff approximation. The charged chains use full TD-DFT and are shifted by 0.84 eV, the average error for three measured dyes of the same type.
- **Lab solid:** absorption index read from the vector curve in Figure 3 of Carlson et al., with an assumed density of 1 g/cm³.

## Sources

The papers are copyrighted and are not included.

- Blout, E. R.; Fields, M. *J. Am. Chem. Soc.* 1948, 70, 189–193. https://doi.org/10.1021/ja01181a055 (measured azine spectra)
- Carlson, R. W.; et al. *Icarus* 2016. https://www.sciencedirect.com/science/article/abs/pii/S0019103516001494 (the reddish solid; Cassini spectrum of the storm)
- Ferris, J. P.; Ishikawa, Y. *J. Am. Chem. Soc.* 1988, 110, 4306–4312. https://doi.org/10.1021/ja00221a033
- Keane, T. C. *Orig. Life Evol. Biosph.* 2017, 47, 223–248. https://doi.org/10.1007/s11084-017-9545-2
- Measured streptocyanine dyes, as tabulated in *Phys. Sci. Rev.* https://www.degruyterbrill.com/document/doi/10.1515/psr-2020-0145/html
- Measured azobenzene bands. https://www.rsc.org/suppdata/c7/pp/c7pp00314e/c7pp00314e2.pdf

The code was written with AI assistance (Claude).
