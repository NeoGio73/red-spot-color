# What makes the Great Red Spot red?

Ultraviolet light turns ammonia and acetylene into a reddish solid whose color matches Jupiter's storm (Carlson et al., 2016). Nobody has shown which molecules in that solid make the color. This repository holds quantum-chemistry tests of candidate molecules: the code, the data, and the figures.

**Status:** version 1.0.0, December 2026. The research paper about this work is being submitted to a journal, and its text is not included here. John Picione, Daytona State College.

## Results so far

**One molecule at a time.** Each candidate was tested against the measured absorption of the lab solid, with vibration at 300 K included.

| Candidate | Band center (nm) | Strength, L/(mol·cm) | Share of the solid in the best fit |
| --- | --- | --- | --- |
| Diazo compound, one C=C | 502 | 21 ± 4 | 376%, impossible |
| Azo compound, one C=C on each side, trans | 426 | 180 ± 40 | 132%, impossible |
| Azo compound, one C=C on each side, **cis** | 454 | 1,550 ± 250 | 9%, or roughly 10 to 20% after correction |
| Azo compound, two C=C on each side, trans | 429 | 1,190 ± 360 | 28%, but not seen among the main mass peaks |
| Charged chain, 7 carbons, a nitrogen on each end | 471 (shifted) | 233,000 ± 19,000 | Band too narrow to fit |

- The cis form of the short azo compound is the leading azo candidate. It has the formula C₆H₁₀N₂, one of the families in the mass spectrum, which cannot tell cis from trans.
- It does not explain everything. Its fit is only fair (misfit 0.160 L/(g·cm)), because the solid still absorbs beyond 550 nm and this compound hardly does. The check on cis-azobenzene suggests that its band lies even farther from the green, near 419 nm. There it would hardly improve on azines alone. It is also 49 to 53 kJ/mol less stable than the trans form. The barrier back to trans is calculated to be about 7 kJ/mol higher than in azobenzene, so in the dark it should last days to months at room temperature. Stability is therefore the weaker objection.
- No single candidate explains the red.
- Azines alone cannot reproduce the solid (misfit 0.321 L/(g·cm)).
- Three charged chains, with 5, 7 and 9 carbons, fit well (misfit 0.037 L/(g·cm)) only if their bands are about three times wider than vibration makes them. A mixture of related chains removes that problem, as the next table shows.
- The ± values cover the random choice of vibrating shapes, not errors in the method. Measured azobenzene bands show how large those errors are. For trans-azobenzene, the calculated strength (0.0093 ± 0.0018) agrees with 0.0084 from measurement, and the band is 0.15 eV too far toward the red. For cis-azobenzene, the calculated strength is 1.43 times the measured one, and the band is 0.23 eV too far toward the red. `calculations/azobenzene.py` makes the comparison.

**Independent check with ORCA.** Eight molecules were recalculated with ORCA 6.1.1 and a larger basis set, def2-TZVP(-f), in December 2026. The conclusions did not change.

| Molecule | Share of the solid, this work | Share, ORCA |
| --- | --- | --- |
| Diazo compound, one C=C | 376% | 433% |
| Azo compound, one C=C on each side, trans | 132% | 158% |
| Azo compound, one C=C on each side, cis | 9% | 10% |
| Azo compound, two C=C on each side, trans | 28% | 62% |
| Azo compound, two C=C on each side, cis | not calculated | 2% |

- The shares in this table are before any correction from azobenzene.
- For the 7-carbon charged chain, the two programs agree within 0.01 eV in energy and 3% in strength when both use the same approximation.
- ORCA's band shapes for the azo compounds were not used. With them, the short trans azo compound would need 25% of the solid instead of more than 100%, so this choice matters. The mean energy of a band should lie close to the excitation energy at rest, and these lie 0.12 to 0.43 eV below it. `calculations/orca_check/orca_check.py` shows the test. The cause has not been found.

**Mixtures.** Families of related molecules were fitted together, always with azines. Each band has its width from vibration plus 0.05 eV of disorder. Measured values for six organic semiconductors are 0.035 to 0.060 eV (Kaiser et al., 2021).

| Mixture | Share of the solid | Misfit, L/(g·cm) |
| --- | --- | --- |
| One cis azo compound | 10% | 0.153 |
| Seven cis azo compounds, any amounts | 6% | 0.091 |
| 22 charged chains, one amount for each length | 0.12% | 0.140 |
| 22 charged chains, any amounts | 0.8% | 0.015 |
| A plain exponential curve, with no chemistry in it | none | 0.019 |

- Related charged chains can reproduce the shape of the solid's spectrum without unusually wide bands. Every fit also has a nearly gray background term, which supplies about half of the absorption at 500 nm. The chains explain the color above it, not the background itself. Vibration alone gives widths of 2,190, 1,360 and 1,270 cm⁻¹ for chains of 5, 7 and 9 carbons.
- Cis azo compounds cannot do it alone, because none of them absorbs enough beyond 550 nm.
- **A good fit is not proof.** The solid's curve is so smooth that an exponential fits it about as well, and the best mixture has 25 adjustable amounts. It also needs a chain that absorbs near 440 nm. In the family of 22, only one strained isomer does, but others can take its place.

**Mass spectrum.** The published spectrum allows the chains but does not show them. Nine peaks fall within 4 mDa of chains with extra methyl groups, and seven of these are small (1% to 7% of the tallest peak). Ring compounds share the same formulas, and the instrument can make such ions by removing hydrogen from larger molecules. An earlier version of this page said that the spectrum does not show the chains. That was based on the plain chains only.

**A proton for the chains.** The chains carry a charge only if something gives them a proton. In a calculation for one pair of molecules, hydrogen cyanide gives its proton to the neutral 5-carbon chain when the surroundings are polar (17 kJ/mol downhill at a dielectric constant of 10, 28 kJ/mol at 40) and takes it back in the gas phase. The strong base DBU should be able to remove the proton again, by 14 kJ/mol, which is what an acid and base test of the film needs. `calculations/proton_transfer/polar.py` makes these numbers.

## What is here

| Folder | Contents |
| --- | --- |
| `calculations/` | `screen/`: 14 small molecules in one fixed shape. `lab_film/`: curves read from two papers. `vibration/`: vibrating shapes of nine molecules. `mixture/`: families of charged chains and cis azo compounds, the mixture fits, and a test of 90 further 5-carbon chains. `mass_spectrum/`: peaks of the published mass spectrum compared with the chains. `proton_transfer/`: how strongly the chains hold their proton, and whether hydrogen cyanide can give them one in polar surroundings (`polar.py`). `barrier/`: how the short cis azo compound turns back to trans. `figures.py` redraws the first three figures. `method_check/`: TDA against full TD-DFT, and the effect of diffuse functions. `azobenzene.py`: calculated bands against measured ones. `orca_check/`: the comparison with ORCA. `si_figures.py`: the figures of the Supporting Information. `storm_model.py`: the comparison with the storm. `shapes.json`: all shapes with their energies. |
| `figures/` | The figures. |
| `paper/` | What the paper needs besides its text. `red_spot_shapes.xyz` holds all 82 molecular shapes. `build.py` prints every number in the paper, and `build_si.py` prints every table of the Supporting Information. `structures.py` draws the molecules, and `toc.py` draws the small picture for the table of contents. |
| `orca/` | Input files (`RedSpot_ORCA/`) and results (`results/`) of the independent check with ORCA. |
| `record/` | `literature_check.md` says what has been published about the red molecules. `notebook.ipynb` holds every calculation in the order it was run, including attempts that were later replaced. It is a record and will not run from start to finish. |

## How to use it

**Redraw the figures.** This takes less than a minute and prints the numbers in the tables above.

1. `pip install numpy scipy matplotlib`
2. `python calculations/figures.py`
3. `python calculations/mixture/mixture.py`
4. `python calculations/mass_spectrum/peaks.py`
5. `python calculations/azobenzene.py`
6. `python calculations/orca_check/orca_check.py`
7. `python paper/build.py` and `python paper/build_si.py` print the numbers of the paper and the tables of its Supporting Information.

**Repeat the calculations.** These need PySCF, which runs on Linux or macOS (on Windows, use WSL).

1. `pip install -r calculations/requirements.txt`
2. `python calculations/vibration/vib_geo.py DZ2` finds the best shape and the vibrations.
3. `python calculations/vibration/vib_ens.py DZ2 128 300 0 0 1` calculates the vibrating shapes. The other runs are listed at the top of that file.

Molecule codes: `DZ2` diazo, `AZ1` azo with one C=C on each side, `AZ2` azo with two, `AB` azobenzene, `Cy5`, `Cy7` and `Cy9` the charged chains with 5, 7 and 9 carbons. A `c` at the end means cis (`AZ1c`, `ABc`, `AZ2c`).

## Methods

- **Shapes in the screen:** GFN2-xTB, all-trans. The tetrazine ring is a flat B3LYP/6-31G(d) shape.
- **Shapes and vibrations:** B3LYP/6-31G(d), gas phase. The saved vibrations of the diazo compound and cis-azobenzene came from an analytic calculation, and the others from the faster numerical one in `vib_geo.py`. Rerunning that script on the diazo compound changes its frequencies by up to 20 cm⁻¹.
- **Excitations:** CAM-B3LYP/6-31G(d), gas phase, with PySCF. The neutral molecules use the Tamm-Dancoff approximation. The charged chains use full TD-DFT and are shifted by 0.84 eV, the average error for three measured dyes of the same type.
- **Mixtures:** the charged chains have GFN2-xTB shapes. The cis azo compounds have B3LYP/6-31G(d) shapes. Band widths were calculated for the plain chains of 5, 7 and 9 carbons and for one cis azo compound, and copied to their relatives.
- **Lab solid:** absorption index read from the vector curve in Figure 3 of Carlson et al., with an assumed density of 1 g/cm³.

## Sources

The papers are copyrighted and are not included.

- Blout, E. R.; Fields, M. *J. Am. Chem. Soc.* 1948, 70, 189–193. https://doi.org/10.1021/ja01181a055 (measured azine spectra)
- Carlson, R. W.; et al. *Icarus* 2016. https://doi.org/10.1016/j.icarus.2016.03.008 (the reddish solid; Cassini spectrum of the storm)
- Ferris, J. P.; Ishikawa, Y. *J. Am. Chem. Soc.* 1988, 110, 4306–4312. https://doi.org/10.1021/ja00221a033
- Kaiser, C.; et al. *Nat. Commun.* 2021, 12, 3988. https://doi.org/10.1038/s41467-021-24202-9 (disorder in organic solids)
- Keane, T. C. *Orig. Life Evol. Biosph.* 2017, 47, 223–248. https://doi.org/10.1007/s11084-017-9545-2
- Measured streptocyanine dyes, as tabulated in *Phys. Sci. Rev.* https://www.degruyterbrill.com/document/doi/10.1515/psr-2020-0145/html
- Measured azobenzene bands. https://www.rsc.org/suppdata/c7/pp/c7pp00314e/c7pp00314e2.pdf

## License and citation

| License | File | Covers |
| --- | --- | --- |
| MIT | `LICENSE` | All code: every `.py` file, wherever it is. |
| CC BY 4.0 | `LICENSE-CONTENT` | Data, figures, molecular shapes, ORCA inputs and outputs, everything in `record/`, and this README. |

Some files in `calculations/lab_film/` and `calculations/mass_spectrum/` hold values read from figures in published papers (Blout and Fields 1948; Carlson et al. 2016). Those values belong to their sources. Please cite the original papers when you use them.

To cite this repository, see `CITATION.cff`.

The code was written with AI assistance (Claude).
