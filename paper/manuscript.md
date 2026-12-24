<!-- Single source of the manuscript. build.py turns it into the PDF and into the text of the shared doc. [@key] cites references.json; [OPEN: ...] marks a gap. -->

## Abstract

Ultraviolet light turns ammonia and acetylene into a red solid whose color resembles that of Jupiter's Great Red Spot. Its mass spectrum gives molecular formulas, which were assigned to azines, azo compounds, and diazo compounds, but it does not show which molecules absorb the green light. I calculated the visible absorption of 14 small candidates and of two larger families, and fitted the results to the published absorption of the solid. Azines alone do not reproduce it. The diazo compound tested and the short azo compound in its trans form absorb too weakly: the best fits would need more than the whole solid. The cis form of the same azo compound is about nine times stronger, and roughly @@CISR@@% of the solid would supply enough absorption, but its band lies too far from the green and absorbs too little beyond 550 nm. The strongest candidates are positively charged chains of 5, 7, or 9 carbon atoms with a nitrogen at each end, the simplest cyanine dyes. Added to a nearly gray background, a mixture of 22 of them reproduces the spectrum of the solid with about 1% of its mass. This is not an identification. A plain exponential curve fits almost as well, so the spectrum cannot select among mixtures. Nine peaks in the published mass spectrum fit chain formulas, but other compounds share those formulas. An acid and base test of the film would separate the charged chains from the azo compounds.

**Keywords:** Jupiter, Great Red Spot, photochemistry, azo compounds, cyanine dyes, density functional theory, chromophore

## Introduction

The color of Jupiter's Great Red Spot has no agreed chemical explanation. The leading laboratory model is a red solid that Carlson and co-workers made by shining 214 nm light on ammonia and acetylene.[@carlson2016] Ferris and Ishikawa had earlier seen a brown deposit form from the same two gases.[@ferris1988] The chemistry suits the storm: ammonia carried up from below meets acetylene that sunlight has made higher in the atmosphere. Models that use the measured optical constants of this solid reproduce the storm's visible spectrum,[@sromovsky2017; @baines2019] and similar models have been applied to the rest of the planet,[@sromovsky2017; @braude2020] although one of them needed a material whose absorption rises more steeply toward the blue.[@braude2020] The solid is not the only candidate. An early proposal was red phosphorus made from phosphine by sunlight.[@prinn1975] Irradiated ammonium hydrosulfide, whose stability toward heat and radiation has been measured,[@loeffler2015] also takes on color,[@loeffler2016; @loeffler2018] and two recent studies place Jupiter's coloring material much deeper, near 1 to 2 bar.[@alexander2026; @irwin2026] Whether this solid colors the storm is still an open question.

This paper asks a narrower question, about the solid itself: which molecules make it red? Carlson and co-workers measured high-resolution mass spectra of the part of the solid that dissolves in dichloromethane. They found families of formulas with two nitrogen atoms, C~2n~H~4n−2~N~2~, C~2n~H~4n~N~2~, and C~2n~H~4n+2~N~2~, repeating every two carbons, and assigned them to azines, azo compounds, and diazo compounds. They also stated plainly that these data do not identify the molecules.[@carlson2016] A formula says how many atoms are present, not how they are connected, and color depends on the connections.

The azines can be tested against old measurements. Blout and Fields recorded the spectra of azines with 8, 12, 16, and 20 carbon atoms.[@blout1948] The absorption moves toward the visible as the chain grows, but in solution even the 20-carbon azine peaks at 404 nm and is weak beyond 500 nm. The red solid still absorbs there. Something else in it must absorb green light, and that absorber makes the difference between yellow and red.

Quantum-chemical calculations suit this problem, because they give the position and the strength of an absorption band for a molecule that nobody has isolated. Strength matters as much as position. A molecule that absorbs at the right wavelength, but weakly, would have to make up most of the solid, or more than all of it. I therefore asked three questions about each candidate. Does it absorb green light? How much of the solid would it have to be? Does its band have the right shape?

The candidates are shown in Figure 1. They include the azo and diazo compounds that Carlson and co-workers proposed, the cis forms of the azo compounds, and one family that, to my knowledge, has not been proposed for this solid: short chains with a nitrogen at each end and one positive charge, H~2~N–(CH=CH)~n~–CH=NH~2~^+^, and their methylated relatives. These are the simplest cyanine dyes. The charge is shared between the two nitrogens, which evens out the single and double bonds and moves the absorption far toward the red for so small a molecule.[@kuhn1949] Measured dyes of this type have molar absorptivities of 65,000 to 350,000 L/(mol·cm), and each added C=C moves the band by about 100 nm.[@malhotra1960; @mustroph2022]

The results do not identify the colored molecules in the solid. They rule out some single-compound explanations, show which mixtures could work and in what amounts, and point to measurements that could decide.

![**Figure 1.** Molecules tested. The azine is a known product of ammonia and acetylene photochemistry.[@ferris1988; @keane2017] The other molecules are candidates for the absorber of green light. The charged 9-carbon chain, two amino azines, an amino azo compound, a dimethyl diazo compound, the neutral 7-carbon chain, and the hydrogen cyanide tetramer were also calculated. One resonance form is shown for the diazo compound and for each charged chain.](figures/structures.png)

## Methods

### Published data

**Absorption of the red solid.** The imaginary part of the refractive index, *k*, was read from the curve in Figure 3 of the accepted manuscript of Carlson et al.,[@carlson2016] where it is stored as a vector graphic and can be read closely. It was converted to decadic absorption per gram in L/(g·cm), 4π*k*/(1000 λρ ln 10), with λ in cm and an assumed density ρ of 1 g/cm³. No measured density is available, and every share of the solid given below scales with this value. The fits use 69 points from 400 to 740 nm. Carlson and co-workers note that the part of the extinction that does not depend on wavelength is hard to determine and may include scattering, so the fits below leave that part free.

**Azines.** The spectra of the 8-, 12-, 16-, and 20-carbon azines were traced from the 1948 figure.[@blout1948] The fits use the two longest. Their traces end at 473 nm (16 carbons) and 510 nm (20 carbons), and were continued to longer wavelengths as straight lines on a logarithmic scale. The 20-carbon azine is red-orange as a solid,[@blout1948] so packing may move its absorption further than a solution spectrum shows.

**Mass spectrum.** Peak positions and heights were read from the vector curve in Figure 5 of the same manuscript, which covers *m/z* 100 to 200. The spectrum was recorded by direct analysis in real time (DART),[@cody2005] so a neutral molecule appears with one added proton. A charged chain appears at the mass of its own ion, which is the same mass as its neutral form plus a proton. The mass axis was calibrated with nine strong peaks of known C, H, N~2~ formula, which then scatter by 2.0 mDa (Table S13). A peak was counted as a match when it lay within 4 mDa of the calculated mass.

### Calculated spectra

All molecules were treated in the gas phase with PySCF,[@sun2020] using density fitting. The code for the calculations and the analysis was written and run with an AI system, as described in the Acknowledgments.

**Shapes.** The first screen used all-trans shapes from GFN2-xTB.[@bannwarth2019] The tetrazine ring was optimized separately, held flat, with B3LYP/6-31G(d).[@becke1993; @lee1988; @hariharan1973] The azo and diazo compounds and the plain charged chains were then optimized with B3LYP/6-31G(d) for the vibration calculations. The 22-chain family has GFN2-xTB shapes, and the cis azo family has B3LYP/6-31G(d) shapes. Coordinates and energies are given in the Supporting Information (Table S21 and the file of shapes).

**Excitations.** Vertical excitations were calculated with CAM-B3LYP/6-31G(d).[@yanai2004] Neutral molecules were treated in the Tamm–Dancoff approximation,[@hirata1999] and charged chains with full time-dependent density functional theory (TD-DFT).

**Correction for the charged chains.** TD-DFT is known to place cyanine bands at too high an energy.[@send2011; @leguennic2015] Three dyes of the same type, with dimethylamino groups and 3, 5, or 7 carbon atoms, have measured maxima of 312, 416, and 519 nm in dichloromethane.[@malhotra1960; @mustroph2022] The calculation puts them 0.844, 0.840, and 0.822 eV too high. The error is large but steady, so every charged chain was moved down by the average, 0.836 eV. When each dye was predicted from the other two, the errors were 1 to 4 nm (Table S3). The correction assumes that chains with NH~2~ ends behave like those with N(CH~3~)~2~ ends, and it carries the effect of the solvent with it. Part of it is also the difference between a vertical excitation, which is what was calculated, and a measured maximum.[@send2011; @leguennic2015] The red solid is probably more polarizable than dichloromethane, which would move the bands slightly further toward the red.

**Mass of the charged chains.** A charged chain needs a negative partner. Figure 2 and the values per gram in the first screen count a cyanide ion (26 g/mol) with each chain. The shares of the solid in the fits count the chain alone. With cyanide they would be about a fifth larger (22% for the best fit in Table 4).

**Vibration.** A molecule held still is a poor guide to the azo and diazo bands, because the lowest band of a symmetric trans azo compound is forbidden until the molecule vibrates. Harmonic vibrations were calculated with B3LYP/6-31G(d). From them, 48 to 128 shapes per molecule were drawn from the 300 K quantum (Wigner) distribution,[@wigner1932; @crespo2012] and the two lowest excitations were calculated for each shape. The temperature is that of the laboratory solid. The haze on Jupiter is much colder, so single bands there would be somewhat narrower. For all but the small diazo compound, displacements were applied along bond lengths, angles, and torsions, so that large twists did not stretch the bonds. The band was summarized by its center, its full width at half maximum *w* (cm^−1^), and its average oscillator strength *f*, and drawn as a Gaussian with peak molar absorptivity ε = *f*/(4.60 × 10^−9^ *w*). The uncertainties given are standard errors, estimated by resampling the shapes 400 times (Table S4). They do not include errors of the method.

Widths were calculated directly for the plain 5-, 7-, and 9-carbon chains and copied to other chains of the same length. Band positions and strengths of the chains are those of the molecules at rest, because the correction above was found for molecules at rest. For the cis azo family, the effect found for one member (12 nm toward the red, 0.0064 added to *f*, width 3,320 cm^−1^) was copied to the others.

**Checks on azobenzene.** Measured bands of both forms of azobenzene in methanol[@vetrakova2017] test the method on close relatives of the azo candidates. The comparison uses the mean energy of each band, weighted by its absorption, and its *f*. Both were worked out here from the positions, widths, and absorptivities that were reported. For trans-azobenzene they are 2.844 eV (436 nm) and 0.0084, and for cis-azobenzene 2.887 eV (429 nm) and 0.0250. The calculations include vibration, with 48 shapes for each form (Table S5, Figure S1). For the trans form, *f* is 0.0093 ± 0.0018, in agreement with the measured value, and the band lies @@ABE@@ eV too far toward the red. For the cis form, *f* is @@ABCF@@ ± @@ABCFS@@, which is @@ABCR@@ times the measured value, and the band lies @@ABCE@@ eV too far toward the red. Vibration does not make this band stronger, as it does for the short cis azo compound. Corrected values for the cis azo compounds divide *f* by @@ABCR@@ and, where stated, move the band by @@ABCE@@ eV toward the blue. The solvent and the errors of the method cannot be separated here, so the correction carries both.

**Checks on the method.** Neutral and charged molecules were treated differently for a reason. For the charged chains, the Tamm–Dancoff approximation makes the band about 60% stronger than full TD-DFT does, and it places the band another 0.35 to 0.43 eV too high. For cis-azobenzene held still, it comes closer to the measured position, which it misses by 0.12 eV and full TD-DFT by 0.24 eV, although full TD-DFT gives a strength closer to the measured one (*f* of 0.028 instead of 0.039). To see how much this choice and the small basis set matter, the main molecules were recalculated with both treatments and with both 6-31G(d) and 6-31+G(d), which adds diffuse functions. The azo and diazo compounds were compared on the same eight vibrating shapes, and the other molecules at rest. With diffuse functions, and with the correction taken from the two shorter measured dyes in the same way, the chain bands move by 3 nm or less and their strengths change by about 2%. The effect on the azo and diazo compounds is given with the results, and all values are in Table S6.

### Fits to the red solid

Each fit is a sum of the measured spectra of the 16- and 20-carbon azines, a term with constant *k*, and the candidate bands. The constant term stands for extinction that does not come from the molecules tested. It takes up the level of 0.69 L/(g·cm) that the solid keeps from 720 to 740 nm, where no candidate absorbs. No amount could be negative (non-negative least squares). The misfit is the root-mean-square difference from the measured curve, in L/(g·cm). For scale, the solid absorbs 5.1 L/(g·cm) at 400 nm, 2.0 at 500 nm, and 1.0 at 600 nm.

Molecules in a solid do not all have the same surroundings, which adds to the width of a band. Fits were made with three levels of this disorder: none, a standard deviation of 0.05 eV, and 0.10 eV. Six films of organic semiconductors have measured values of 0.035 to 0.060 eV,[@kaiser2021] so 0.05 eV is used in the main text. A film made by photolysis may be more disordered than these.

### Independent check with ORCA

Eight of the molecules were recalculated from the start with ORCA 6.1.1[@neese2025] and a larger basis set, def2-TZVP(-f).[@weigend2005] Shapes, harmonic vibrations, and excitations all used CAM-B3LYP in the gas phase. All excitations, including those of the charged chain, used the Tamm–Dancoff approximation. The absorption bands at 298 K came from ORCA's path-integral treatment of vibration,[@desouza2018] in which the excited state has the vibrations of the ground state and is displaced along them according to the force on the molecule (the vertical gradient model). The change of the transition dipole with vibration (Herzberg–Teller terms) was included. A small straight background left by the numerical transform was subtracted before the bands were integrated.

The band shapes were tested before they were used. Absorption lands above the lowest point of the excited state by the full relaxation energy. In this model, the mean energy of the band should therefore be close to the excitation energy of the molecule at rest, and for a molecule with a center of symmetry it cannot be lower. The diazo compound and the charged chain pass this test within @@PASS@@ eV. The three trans azo compounds fail it, with means @@FAILT@@ eV below the energies at rest. In the short one, for example, ORCA finds a relaxation energy of @@RELAX@@ eV, but the mean of its band is only @@CLIMB@@ eV above the lowest point. The displacements of the molecule were not carried fully into the spectrum, which makes the band too narrow and moves it too far toward the red. The cis compounds have no center of symmetry, so a small shift is possible, but theirs are large as well, @@FAILC@@ eV. (In the sampled shapes of this work the mean moves too, by up to 0.12 eV, because they include changes of vibration in the excited state that this model leaves out.) I have not found the cause. The band shapes from ORCA were therefore set aside. This choice matters for one conclusion. Taken as they are, they would lower the need of the short trans azo compound from more than the whole solid to @@RAWAZ@@% of it (Table S7, Figure S2). What does not depend on the displacements was kept: the excitation energies at rest and the total strengths. These were combined with the shift and the width that vibration gave in the sampled shapes described above. The longer azo compound in its cis form was calculated only with ORCA, and it takes its shift and width from the short one.

### Return of the cis form and transfer of a proton

**Return of the cis form.** The barrier between the cis and trans forms of the short azo compound was calculated with B3LYP/6-31G(d) in the gas phase. Two routes were followed: a turn about the N=N bond, and the swing of one C–N=N angle through a straight line (inversion). In the half-turned molecule two electrons are nearly unpaired, so it was treated with a broken-symmetry, unrestricted wave function. The same turn was calculated for azobenzene, whose barrier has been measured. Vibrations were calculated only at the top of the turn in the short azo compound, where one is imaginary, as it should be.

**Transfer of a proton from hydrogen cyanide.** Contact pairs of hydrogen cyanide with the neutral 5-carbon chain and with ammonia were optimized with B3LYP-D3(BJ)/6-31+G(d)[@grimme2011] in a polarizable continuum[@cances1997] that stands for a polar solid, with a dielectric constant of 10 or 40. Each pair was started twice, once as neutral molecules and once as ions. The energies were then calculated with the def2-TZVPD basis set.[@rappoport2010] They are electronic energies without vibration. Separate molecules and ions were compared in the same continuum. For these, the chains and the base DBU (1,8-diazabicyclo[5.4.0]undec-7-ene) kept their GFN2-xTB shapes.

## Results and Discussion

### Azines alone cannot make the red

The best mixture of the two longest azines absorbs too much near 430 nm, too little between 470 and 530 nm, and too much again beyond 560 nm, where only the constant term is left to fill the gap. Its misfit is 0.321 L/(g·cm). At 470 nm it supplies 1.9 L/(g·cm), and the solid has 2.6 L/(g·cm).

### Of 14 small molecules, only charged chains absorb green light strongly

Table 1 and Figure 2 give the first screen, with each molecule held still. Table S2 lists all the excitations. A useful scale is the absorption that a thin haze needs. If light crosses 30 µg/cm² of material twice, about 8.7 L/(g·cm) is enough to remove 70% of it. Most candidates absorb this strongly only in the ultraviolet. The charged chains do so in the visible: the 7-carbon chain at 471 nm and the 9-carbon chain at 575 nm, both above 1,000 L/(g·cm).

The charge is essential. The neutral 7-carbon chain, which differs from the charged one by a single proton, absorbs at 279 nm and is colorless.

**Table 1. First screen: calculated bands of 14 small molecules, each held in one shape**

| Molecule | Formula | Strongest band (nm) | ε, L/(mol·cm) | Bands beyond 380 nm |
|:--|:--|--:|--:|:--|
| Amino azine, short | C~6~H~10~N~4~ | 269 | 125,000 | none |
| Amino azine, long | C~10~H~14~N~4~ | 331 | 186,000 | none |
| Azo, one C=C on each side | C~6~H~10~N~2~ | 246 | 92,000 | 433 nm, forbidden |
| Azo, two C=C on each side | C~10~H~14~N~2~ | 322 | 164,000 | 463 nm, ε ≈ 1 |
| Amino azo | C~4~H~8~N~4~ | 272 | 101,000 | none |
| Diazo, dimethyl | C~3~H~6~N~2~ | 178 | 11,000 | 455 nm, forbidden |
| Diazo, one C=C | C~4~H~6~N~2~ | 207 | 48,000 | 465 nm, ε ≈ 2 |
| Dimethyltetrazine | C~4~H~6~N~4~ | 509 | 700 | 509 nm |
| HCN tetramer | C~4~H~4~N~4~ | 237 | 32,000 | none |
| Neutral chain, 5 C | C~5~H~8~N~2~ | 240 | 85,000 | none |
| Neutral chain, 7 C | C~7~H~10~N~2~ | 279 | 116,000 | none |
| Charged chain, 5 C | C~5~H~9~N~2~^+^ | 372 | 96,000 | none |
| Charged chain, 7 C | C~7~H~11~N~2~^+^ | 471 | 174,000 | 471 nm |
| Charged chain, 9 C | C~9~H~13~N~2~^+^ | 575 | 223,000 | 575 nm |

*All trans, except the HCN tetramer. The charged chains include the 0.836 eV correction. This step does not calculate widths, so ε is the peak value for an assumed full width at half maximum: 2,600 cm^−1^ for the 5-carbon charged chain, 1,990 cm^−1^ for the 7- and 9-carbon charged chains (the widths implied by measured dyes), 2,680 cm^−1^ for the tetrazine and other weak bands, and 4,030 cm^−1^ for the rest. Table 2 uses calculated widths, so its value for the 7-carbon chain is higher.*

![**Figure 2.** First screen. Absorption per gram against band position for the 14 molecules in Table 1 and for the measured azines. Open markers at the bottom are forbidden bands. The shaded range, 450 to 570 nm, covers blue-green and green. The 9-carbon chain peaks just outside it, and the blue side of its band covers the green. The dashed line is the absorption needed to remove 70% of the light that crosses 30 µg/cm² of haze twice.](figures/green_absorber_screen.png)

### Vibration strengthens the azo and diazo bands, but not enough for most of them

The screen underrates the azo and diazo compounds, because it holds them still. Table 2 and Figure 3 show what vibration adds. The diazo compound has a band in the right place, at 502 nm, but it is so weak that the best fit asks for 376% of the solid. The trans form of the short azo compound needs 132%. A test that does not depend on the fit agrees. After the solid's flat long-wavelength level is subtracted, the pure diazo compound would absorb at most 34% as strongly as the solid at any wavelength from 400 to 600 nm, and the pure trans azo compound at most 67% as strongly.

Errors in the calculation are unlikely to rescue the diazo compound. With its band twice as strong and moved by up to 0.15 eV in either direction, it would still need 102% of the solid or more. The trans azo compound is a closer call. Twice the calculated strength would bring it down to 66% of the solid, but the check on trans-azobenzene suggests an error much smaller than that. The choice of method does not change the outcome either. With full TD-DFT, diffuse functions, or both, the diazo compound would need 289 to 413% of the solid and the short trans azo compound 114 to 141%. The independent calculation with ORCA agrees (Table 3). It puts the needed amounts at @@ODZ@@% and @@OAZ@@%. ORCA also makes trans-azobenzene @@ORAT@@ times too strong (Table S5), so its amounts are more likely too low than too high. Correcting the short trans azo compound for the errors found with trans-azobenzene raises the 132% of the main calculation to @@AZ1B@@%.

The longer azo compound, with two C=C on each side, is strong enough at 28% of the solid, but the check with ORCA gives it a weaker band and asks for @@OA2@@%, and the correction from trans-azobenzene raises the 28% to @@AZ2B@@%. If ORCA's own error with trans-azobenzene carried over, its @@OA2@@% would become @@OA2B@@%, which is impossible (Table S10). The strength of this compound is therefore uncertain. It has five double bonds, however, and the main families in the mass spectrum have three or fewer. Its protonated ion belongs at *m/z* 163.12, where the spectrum has a peak only 1.5% as high as the tallest one, and about 63% of that height is expected from the carbon-13 partner of the peak at *m/z* 162.

**Table 2. Bands with vibration at 300 K, and the share of the solid in the best single-compound fit**

| Molecule | Center (nm) | ε, L/(mol·cm) | Share of solid | Misfit, L/(g·cm) |
|:--|--:|--:|--:|--:|
| Diazo, one C=C | 502 | 21 ± 4 | 376% | 0.131 |
| Short azo, trans | 426 | 180 ± 40 | 132% | 0.166 |
| Short azo, cis | 454 | 1,550 ± 250 | 9% | 0.160 |
| Short azo, cis, corrected | @@CNM@@ | @@CEPS@@ | @@CSH@@% | @@CMF@@ |
| Longer azo, trans | 429 | 1,190 ± 360 | 28% | 0.132 |
| Charged chain, 7 C | 471 | 233,000 ± 19,000 | 0.05% | 0.228 |

*Each fit also contains the two azines and the constant term. No disorder is included. A share above 100% is impossible. The charged chain includes the 0.836 eV correction. For the corrected cis compound, the lower share and misfit divide f by @@ABCR@@, and the higher ones also move the band @@ABCE@@ eV toward the blue, away from the green.*

**Table 3. Independent check with ORCA and a larger basis set**

| Molecule | Energy (eV) | ORCA | *f* | ORCA | Share of solid | ORCA |
|:--|--:|--:|--:|--:|--:|--:|
@@TABLEO@@

*Each ORCA column belongs to the quantity on its left. Energies are for the lowest band of the molecule at rest. Values of f include vibration, except for the charged chain, which is compared at rest and without the 0.836 eV correction. All values here use the Tamm–Dancoff approximation. Shares are for the best single-compound fit without disorder, before any correction from azobenzene.*

![**Figure 3.** Absorption per gram of the azo and diazo compounds with vibration at 300 K, before any correction from azobenzene, compared with the red solid (points, after its flat level at 720 to 740 nm is subtracted). Shaded bands show the uncertainty from the random choice of shapes. A compound can supply the color at a given wavelength only where its curve lies above the points.](figures/vibration_test.png)

### The cis azo compound is strong enough but stops too soon

Turning the short azo compound from trans to cis makes its visible band about nine times stronger. The trans form has a center of symmetry, which forbids the band. The cis form does not, so its band is allowed. Azobenzene shows the same effect on a smaller scale, with a cis band about three times as strong as the trans one.[@vetrakova2017]

The cis form therefore needs only 9% of the solid. Dividing its strength by the factor found with cis-azobenzene raises this to @@C1@@%. ORCA gives @@OCIS@@% before correction and @@O1@@% after its own correction, because it makes cis-azobenzene @@OABCR@@ times too strong. With full TD-DFT, diffuse functions, or both, corrected in the same way, the range is @@MCR@@%. Strength is thus not the problem. Roughly @@CISR@@% of the solid would supply enough absorption.

Its formula, C~6~H~10~N~2~, is one that Carlson and co-workers assigned, and the matching peak (*m/z* 111.09) is 18% as high as the tallest one. A mass spectrum cannot tell cis from trans. Ultraviolet light also converts trans azo compounds into cis ones,[@bandara2012] so the light that makes the solid could make this form as well.

What counts against it is the position of its band. The fit is only fair (misfit 0.160 L/(g·cm)), because the solid still absorbs beyond 550 nm and this compound hardly does. The check on cis-azobenzene suggests that the true band lies even farther from the green. With the position corrected as well, the band moves from 454 to @@C2NM@@ nm (@@O2CNM@@ nm with ORCA), and the misfit rises to @@C2MF@@ L/(g·cm) (@@O2CMF@@ with ORCA), where azines alone give 0.321. A compound with its band there would add yellow and almost no red. This correction may be too large for the solid, because methanol can form hydrogen bonds to the nitrogen atoms, which tends to move bands of this kind toward the blue.

Stability is a weaker objection. The cis form lies above the trans form, by 49 kJ/mol with B3LYP/6-31G(d) and @@OGAP@@ kJ/mol with CAM-B3LYP/def2-TZVP(-f) (electronic energies), but a barrier separates them. The easiest way back is a turn about the N=N bond, whose top lies @@BROT@@ kJ/mol above the cis form (Table S15). The other route, an inversion at one nitrogen, needs @@BINV@@ kJ/mol. The same calculation of the turn gives @@BAB@@ kJ/mol for azobenzene. Such calculated tops are too low, because the measured activation enthalpy of azobenzene is @@BH@@ kJ/mol,[@axelrod2023] so only the difference is used here. By that measure the short azo compound turns back more slowly than azobenzene. The measured activation values give cis-azobenzene a half-life of about a day and a half at 25 °C, and a barrier higher by @@BDIF@@ kJ/mol raises this to about three weeks (Table S16). The time depends strongly on the barrier, so the safe statement is days to months, in the dark at room temperature. In the cold haze of Jupiter, this route would be negligible. Light is the greater risk, because visible light also turns cis azo compounds back.[@bandara2012] A route through the triplet state, which has been proposed for azobenzene,[@axelrod2023] was not calculated.

The longer azo compound also has a cis form. In the ORCA calculation it is about four times stronger than the short one, and its band lies closer to the green, at @@O2NM@@ nm. It would need only @@O2SH@@% of the solid, and before correction its fit is the best of any single azo compound (misfit 0.091 L/(g·cm), or 0.156 after both corrections). It has the same formula as the longer trans compound, however, and the mass spectrum shows almost nothing at that mass. It also stops short of 600 nm.

### One charged chain is too narrow; a mixture is not

A single 7-carbon chain cannot reproduce the solid. Vibration at 300 K gives its band a width of only 1,360 cm^−1^, much narrower than the smooth slope of the solid. The calculated widths of the 5-, 7-, and 9-carbon chains are @@W5@@, @@W7@@, and @@W9@@ cm^−1^. For the measured dyes with 5 and 7 carbons, the calculated *f* and the measured peak absorptivity together imply widths of about 2,600 and 2,000 cm^−1^ in solution. The dyes are thus somewhat broader than the calculated chains, as expected when a solvent adds its own disorder, and they narrow with length in the same way.

A photolysis product is unlikely to be one compound, so the next step was to fit families. The chain family has 22 members, with 5, 7, or 9 carbons along the chain, zero to two methyl groups on carbon or nitrogen, and up to three cis bonds. Their bands run from 372 to 617 nm. The azo family has seven cis compounds. Tables S8 and S9 list the members. Table 4 and Figure 4 give the results, and Table S11 gives every amount.

**Table 4. Fits of mixtures to the red solid**

| Candidates, always with azines | Share of solid | Misfit, no disorder | Misfit, 0.05 eV | Misfit, 0.10 eV |
|:--|--:|--:|--:|--:|
@@TABLE3@@

*Misfits are in L/(g·cm). The share is for 0.05 eV of disorder. The exponential curve has three adjustable numbers.*

![**Figure 4.** Fits of mixtures to the red solid. (a) Measured absorption and three fits, with 0.05 eV of disorder. (b) Misfit of each mixture for three levels of disorder: none (open circles), 0.05 eV (filled circles), and 0.10 eV (bars). The dashed line is the misfit of a plain exponential curve with no chemistry in it.](figures/mixture_test.png)

Four results stand out.

1. **Charged chains can reproduce the shape of the whole curve.** With all amounts free, the misfit is @@C22B@@ L/(g·cm) at 0.05 eV of disorder, and the chains are @@C22SHARE@@% of the solid. Even with no disorder, the misfit is only @@C22A@@ L/(g·cm).
2. **The amounts fall with length.** The best fit has @@S5@@% of 5-carbon chains, @@S7@@% of 7-carbon chains, and @@S9@@% of 9-carbon chains, by mass of the solid. A growing chain would be expected to behave this way, but part of the trend comes from the spectrum itself. Longer chains absorb more strongly, and the solid absorbs less toward the red, so any good fit needs less of them.
3. **Cis azo compounds cannot do it alone.** They are strong only when a C=C is attached to each side of the N=N. With conjugation on one side only, *f* is 6 to 15 times smaller. None absorbs enough beyond 550 nm. Adding the longer cis azo compound does not change this (misfit @@FAM8@@ L/(g·cm) for eight compounds). Next to the charged chains they add little: with both families in the fit, the misfit falls only from @@C22B@@ to @@BOTH@@ L/(g·cm).
4. **The detail matters.** With one amount for each chain length, the fit is poor (@@C3B@@ L/(g·cm)). It becomes good only when the individual members can vary.

### What the fits cannot show

The red solid has a very smooth spectrum. A plain exponential curve, with three adjustable numbers and no chemistry in it, has a misfit of 0.019 L/(g·cm). In this curve, the part of the absorption above a flat level of 0.60 L/(g·cm) halves every 58 nm. The 22-chain mixture does @@BETTER@@ than this, but it has 25 adjustable amounts. The good fit is therefore a statement about what is possible, and not evidence that the chains are present.

The constant term is a second reason for caution. In the best fit with chains it supplies @@CONST@@ (Figure S3). Its absorption falls slowly, from 1.3 L/(g·cm) at 400 nm to 0.7 at 740 nm, so it darkens the solid but gives it little color. Carlson and co-workers call this part of the extinction hard to determine, and note that it may include scattering.[@carlson2016] If it does not come from absorption, the chains explain the color. If it is true absorption, something else must cause it. The chains cannot, because without this term their misfit rises from @@C22B@@ to @@NOCONST@@ L/(g·cm).

The fit does not need exact band positions or every chain. Moving every chain band by 0.1 eV in either direction gives misfits of @@MOVE@@ L/(g·cm). When 15 of the 22 chains were drawn at random, @@R15@@% of 300 draws fitted to 0.03 L/(g·cm) or better. With 10 chains, @@R10@@% did (Table S12).

It does lean on one position. The largest component is the 5-carbon chain with methyl groups on C2 and C4. Its band, at 437 nm, is the only one of the 22 between 420 and 471 nm. This chain is also strained: it lies @@STRAIN@@ kJ/mol above its isomer with methyl groups on C1 and C5. Without it the misfit rises from @@C22B@@ to @@NO24@@ L/(g·cm), and every random draw that fitted contained it. To see whether the strain matters, I calculated all other 5-carbon chains with one methyl group, or with two on carbon, in every pattern of cis and trans bonds (Table S22). Several of them absorb close to 440 nm. In place of the strained chain, the isomer with methyl groups on C1 and C4 gives a misfit of @@REP14@@, with about half of the strain. Chains with a single methyl group on C2 or on nitrogen give @@REPC2@@ and @@REPN@@. All three have two cis bonds, and lie @@AB14@@ to @@ABN@@ kJ/mol above the best shape of the same molecule. The mixture thus needs some chain that absorbs near 440 nm, but it does not have to be the strained one.

One limit does hold for every mixture tested. Any combination that fits to 0.03 L/(g·cm) contains at least @@MINCH@@% of charged chains. This holds when the longer cis azo compound is allowed as well (@@MINCH8@@%). The share of cis azo compounds can be anywhere from zero to about @@MAXAZ@@%, or @@MAXAZC@@% if the azo bands are corrected as described above. Another compound could take the place of the chains, but it would also have to absorb beyond 550 nm.

### The mass spectrum allows the chains but does not show them

Nine peaks in the published spectrum lie within 4 mDa of the masses of methylated charged chains (Table 5, Figure 5). Two of them, at *m/z* 111 and 139, belong to a family that Carlson and co-workers assigned to other compounds. The other seven are small, from 1% to 7% of the tallest peak. Five of the seven have an even number of carbons and four or five double bonds or rings (in the neutral form), one or two more than the families assigned so far. The unmethylated 7-carbon chain is a poor match (5.4 mDa), the unmethylated 9-carbon chain is absent, and the unmethylated 5-carbon chain (*m/z* 97.08) lies below the range of the figure.

**Table 5. Peaks in the published mass spectrum whose masses fit charged chains**

| *m/z*, calculated | Ion | Error (mDa) | Height (% of tallest) | Fits this chain |
|--:|:--|--:|--:|:--|
@@TABLE4@@

*The error is the measured minus the calculated mass. Heights are not amounts. Carbon-13 partners of the peaks one unit lower should supply about 63% of the peak at m/z 163 and 19% of the peak at m/z 193.*

![**Figure 5.** Tallest signal near each whole mass in the published mass spectrum of the red solid, replotted from Figure 5 of ref 1. The height axis is logarithmic. Red labels give *m/z* for the nine peaks whose masses fit methylated charged chains within 4 mDa. Two of these also belong to a family that Carlson et al. assigned. Blue labels mark the two tallest peaks.](figures/mass_spectrum.png)

Three other explanations are at least as likely. First, isomers share these formulas. Tetramethylpyrazine, for example, is C~8~H~12~N~2~, the same as a methylated 7-carbon chain without its proton. Second, a DART source can remove hydrogen from a molecule as it ionizes it.[@sekimoto2014; @song2018] All nine peaks lie two hydrogens below a larger one (at *m/z* 139, for example, the height is 50%, and at 141, the second-tallest peak, it is 79%), so some could be made in the instrument from compounds with fewer double bonds. Third, only 15 of the 22 chains in the fits have one of these nine masses, and by themselves they do not fit the absorption well (misfit @@SEEN@@ L/(g·cm) at 0.05 eV of disorder). None of the 15 has a band between 513 and 617 nm, so they leave a gap at 550 to 600 nm. The spectrum also covers only the part of the solid that dissolved in dichloromethane, and salts of small charged chains may not dissolve well in it.

### Could the chains form and keep their charge?

The usual synthesis of these dyes needs an aldehyde, and there is no oxygen in a mixture of ammonia and acetylene. The products suggest another route. In the mechanism that Keane proposed, ethanimine, CH~3~CH=NH, is made early, amines and hydrazine add to it with loss of ammonia, and hydrogen cyanide forms alongside.[@keane2017] If ethanimine also condensed with itself, three molecules that lose two of ammonia would give CH~3~–(CH=CH)~2~–CH=NH, and addition of hydrogen cyanide at its CH~3~ end would give the neutral 7-carbon chain. The atoms balance, but these two steps are my proposal and have not been tested. The second one is unusual. Here the CH~3~ end would have to react through its enamine form, as the nucleophile, with the carbon of hydrogen cyanide. Cyanide normally adds to the carbon of a C=N bond, and that reaction would compete strongly. No barriers were calculated for either step, so I do not claim that this route is likely. Methyl branches would give chains with an even number of carbons in total, which is the pattern in Table 5.

The chain must also gain a proton, and it must keep it in the presence of ammonia. Keeping it should not be a problem. In the gas phase, the neutral 5- and 7-carbon chains take a proton from ammonium with an energy gain of 199 and 213 kJ/mol (B3LYP/def2-TZVP energies with GFN2-xTB zero-point corrections, Table S17), because the charge is spread over the whole chain. Polar surroundings hold the small ammonium ion more tightly than the chain and make the gain smaller. In a continuum with a dielectric constant of 40 it is still @@G5@@ kJ/mol for both chains (Table S18). This is probably too much. The same calculation puts the base DBU @@DBUOVER@@ kJ/mol further above ammonia than measured strengths in acetonitrile do,[@tshepelevitsh2019] because it undervalues the small ammonium ion. With that taken off, about @@GCOR@@ kJ/mol remains, which is still enough for a chain to keep its proton beside ammonia.

Finding a proton is the harder part, because ammonia and acetylene supply no strong acid. Hydrogen cyanide is a known product,[@ferris1988; @keane2017] and it is acidic enough in the presence of ammonia: the two react to form solid ammonium cyanide even at the temperatures of interstellar ice, 60 to 105 K.[@noble2013] The chains should take this proton more easily than ammonia does. The step was calculated for one molecule of hydrogen cyanide beside the neutral 5-carbon chain or beside ammonia (Table S19). In the gas phase, neither base can hold the proton: it returns to the cyanide. In polar surroundings both can. For the chain, the ion pair is then the more stable arrangement, by @@P10C@@ kJ/mol at a dielectric constant of 10 and by @@P40C@@ kJ/mol at 40. For ammonia it is the less stable one, by @@P10N@@ and @@P40N@@ kJ/mol. Ammonia forms its salt anyway. The calculation undervalues the ammonium ion, and in a crystal each ion has many neighbors of opposite charge, which a single pair in a continuum does not have. A large ion gains less from such packing than a small one does, so the comparison is not a proof. It does show that a cyanide salt of a chain is plausible where the solid is polar, and unlikely where it is not.

A cyanide salt would leave a mark in the infrared spectrum. Carlson and co-workers found a band at 2056 cm^−1^ and suggested that it may come from a diazo compound.[@carlson2016] A cyanide ion absorbs close by: at 2092 cm^−1^ in ammonium cyanide,[@noble2013] where hydrogen bonds hold it, and at 2053 cm^−1^ when it is nearly free, in solid neon.[@forney1992] A cyanide ion beside a large organic cation could fall between these limits. This is only one more reading of a single band. An earlier meeting abstract from the same group, on a mixture that also contained methane, named nitrile and isonitrile groups as well as a diazo-type group.[@carlson2012] The cyanide reading can be tested, though, and it would explain why a diazo compound seems to be present although it could not supply the color.

### What this means for the storm

The conclusions above are about the laboratory solid. They carry over to the storm only as far as the solid is the right model for it. In a simple model, light crosses an absorbing haze twice above a white cloud, and the brightness is matched to the storm at the red end (Section 14 of the Supporting Information). The measured solid then follows the Cassini spectrum of the storm with an average gap of 1.9 percentage points of reflectance from 400 to 650 nm. The longer trans azo compound is the closest single molecule tested, with a gap of 3.6 points. This model leaves out scattering, and published radiative-transfer work is the proper test.[@sromovsky2017; @baines2019] That work also suggests that one material may be enough for the whole planet: a layer of the same solid can account for the different colors of the belts, the zones, and the storm if the size of its particles and the optical depth of the layer vary.[@sromovsky2017]

A second storm shows how quickly the color can come and go. Oval BA was white when it formed and turned red in December 2005, in a ring around its center.[@wong2011] In 2018 the ring became white again within about 0.6 years, and it has since reddened once more.[@anguiano2026b] Hubble images point to one main cause for the whitening: the colored haze became optically thinner. Its absorption spectrum differed little from year to year and from region to region, and seems compatible with the ammonia–acetylene solid.[@anguiano2023] A model of the haze reproduces the speed of the change when the sinking of the air in the ring speeds up. Changing the rate at which the haze is made works too slowly.[@anguiano2026b] An earlier study explored a change in temperature over a much wider area instead, but could not prove it,[@wong2011] so the cause is not settled. If the model is right, the color changes because haze is moved, and not because molecules are made or destroyed within months. Oval BA then sets no strict limit on how fast the red molecules must form.

The haze itself offers a clue to the azines. The Hubble data suggest that it has an absorption band centered near 350 nm.[@anguiano2023] In solution, the 12-carbon azine absorbs most strongly from 329 to 344 nm, and the 16-carbon azine near 373 nm.[@blout1948] Azines of this length would fit such a band. The position is rough, because only three of the filters lie near it, at 275, 343, and 395 nm. Short charged chains also absorb close by, from 372 nm, so the band does not decide between them.

Three points call for caution. The first is the amount. Radiative-transfer studies put 20 to 40 µg/cm² of colored haze over the storm. A microphysical model that takes this range as its target finds that standard photochemistry would build up only about 0.1 µg/cm² of ammonia–acetylene product.[@anguiano2026] Oval BA has the same shortage, and the authors suggest that the red material is mixed with something colorless.[@anguiano2026b] A strong absorber would ease this problem. In the best fit, @@C22SHARE@@% of charged chains supply the color of the solid, so 0.1 µg/cm² of the pure chains would color a haze about as much as @@EQUIV@@ µg/cm² of the solid does. This helps only if the chains form without the rest of the solid, and nothing here suggests that they do.

The second is the place. The studies with Hubble data, which reach into the ultraviolet, put the colored haze near and above the 0.2 bar level.[@anguiano2023; @anguiano2026b] Two other studies put the coloring material in the main cloud, near 1 to 2 bar. One covers only the region near the equator.[@irwin2026] The other includes the storm, seen at two viewing angles, and finds most of the material near 1.4 bar, although some of it may reach higher there.[@alexander2026] An earlier study with the same instrument, however, put the material no deeper than 0.2 ± 0.1 bar in the storm.[@braude2020]

The third is the nearly constant background of the laboratory solid, which the storm does not seem to share. The absorption index *k* of the solid falls by a factor of only 2.3 from 475 to 725 nm, because it levels off in the red.[@carlson2016] The index found for the storm's cloud falls almost fivefold over the same range (Figure 23 of ref @@NALEX@@). The index found for its upper haze falls about tenfold from 395 to 631 nm, and that of the solid less than fourfold (Figure 10 of ref @@NANG@@). Mixing with a colorless material would lower the index at every wavelength alike and would not change these ratios. The values for the solid were also worked out without scattering, and including it would lower them.[@anguiano2023] All this fits a background that comes from scattering, or from something else in the film, and not from the absorber of green light. It is only a hint, because the values for the storm were adjusted to fit its light and depend on other quantities in those models.

### Tests that could decide

**Acid and base.** This is the quickest test, and it needs only a film and a spectrometer. Base should remove the proton from a charged chain and bleach its color, and a weak acid should bring the color back. Azo compounds and azines should change much less. The choice of base matters. The chains hold their proton more tightly than ammonium does, so ammonia or bicarbonate may be too weak, and a film that keeps its color in them would prove nothing. A strong organic base such as DBU, in a dry solvent that does not dissolve the film, is a better first choice. The calculation puts DBU ahead of both chains by @@DBUC@@ kJ/mol. On the measured scale for acetonitrile, where ammonium has a p*K*~a~ of 16.5 and protonated DBU has 24.3,[@tshepelevitsh2019] the charged chains would then be near @@CHPK@@. This margin is no larger than the errors of the method. If DBU leaves the color unchanged, a stronger base, such as the phosphazene BTPP (28.4),[@tshepelevitsh2019] should be tried before the chains are ruled out. Water could also break the C=N bonds of the neutral chain, so the acid should follow quickly. Bleaching by a strong base but not by a weak one, reversed by acid, would be good evidence for the chains. If the band at 2056 cm^−1^ belongs to cyanide, the acid should remove it as hydrogen cyanide. The amounts would be tiny, but the gas is very toxic, so this step belongs in a fume hood. Keane used alkali in ethanol and then aqua regia to remove the brown solid from his cell,[@keane2017] so strong base in alcohol may lift the film. The solution should be checked for color, to tell a bleached film from a dissolved one.

**Light and heat.** Cis azo compounds return to the trans form when they are warmed, and visible light can speed this up.[@bandara2012] Loss of absorption between about 420 and 450 nm on warming would point to them. If the comparison with azobenzene above holds, half of the cis form should be gone after about 12 minutes at 100 °C, with a possible range of about one minute to two hours (Table S16).

**Mass spectrometry of the insoluble part.** Accurate masses with fragmentation, in a solvent that dissolves salts, would show whether the small peaks in Table 5 are chains, rings, or fragments made in the instrument.

**X-ray absorption at the nitrogen edge.** This could show which bonds nitrogen forms in the solid. A group at NASA Ames has measured Jupiter-like materials made from ammonia and methane in this way, but the meeting abstract gives no results.[@sciamma2026]

## Conclusions

- Azines alone do not explain the color of the red ammonia–acetylene solid.
- The diazo compound tested and the short trans azo compound absorb too weakly. Each would need more than the whole solid.
- The short azo compound in its cis form is strong enough, at roughly @@CISR@@% of the solid, but its band lies too far from the green. It does not account for the absorption beyond 550 nm. Its return to the trans form is probably slow enough that stability does not rule it out.
- Mixtures of charged polymethine chains can account for the color of the solid at about 1% of its mass. This covers the part of the spectrum above a nearly constant background, whose origin is not known. The spectrum is too smooth to prove that they are present, and the published mass spectrum allows them without showing them. Hydrogen cyanide could give them their proton where the solid is polar.
- An acid and base test of the film would separate the two leading explanations.

The statements about color rest on gas-phase calculations. They hold with diffuse functions added and with full TD-DFT in place of the Tamm–Dancoff approximation. The energies and strengths from an independent calculation with ORCA and a larger basis set support them for the eight molecules it covers, which include one charged chain.

## Associated Content

**Data availability.** The calculated shapes, vibrations, and excitations, the digitized data, and the code for every fit and figure are at https://github.com/NeoGio73/red-spot-color. [OPEN: the repository is private. Make it public and archive a version with a DOI before submission.]

**Supporting Information.** The following files are available free of charge. (PDF) Absorption of the red solid used in the fits; all excitations of the first screen; correction for the charged chains; bands from vibrating shapes; checks on azobenzene, on the method, and with ORCA; the 22 charged chains, the cis azo compounds, and further 5-carbon chains; all fitted amounts; calibration of the mass spectrum; the return of the cis azo compound; proton-transfer energies in the gas phase and in polar surroundings; comparison with the storm; energies of all shapes. (XYZ) Coordinates of the 82 molecular shapes.

## Author Information

**Corresponding author.** John Picione, Department of Biological and Physical Sciences, Daytona State College, Daytona Beach, Florida 32114, United States. Email: john_picione@daytonastate.edu. ORCID: 0009-0007-9182-9664.

**Notes.** The author declares no competing financial interest.

## Acknowledgments

This work received no funding.

**Use of AI.** Claude Opus 5.6 (Anthropic) was used in December 2026, at the direction of the author, to propose candidate molecules, write and run the calculation and analysis code, prepare the figures, search the literature, and draft the text. The author ran the independent ORCA calculations. The author reviewed the scientific claims, data interpretations, equations, and cited references for accuracy, and takes full responsibility for the content of this publication. [OPEN: finish this review before submission]
