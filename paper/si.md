<!-- Text of the Supporting Information. build_si.py fills in @@NAME@@ from ../calculations and makes the PDF, the Word file and the file of shapes. -->

# Files that come with this document

- **red_spot_shapes.xyz** holds all 82 molecular shapes used in the paper, one after another, in ångströms. The comment line of each gives its name, formula, charge, method, and energy. Most molecule viewers can open it. Table S21 lists the contents.
- **The repository**, <https://github.com/NeoGio73/red-spot-color>, holds the vibrations, the excitations of every vibrating shape, the digitized curves, the ORCA input and output files, and the code for every fit, table, and figure. [OPEN: replace with the DOI of the archived version]

Molecules are named here as in the paper. SMILES codes are given where a name could be unclear. In a charged chain, the double bonds of a SMILES code show only one of two resonance forms.

# Absorption of the red solid

The fits use 69 points, one every 5 nm from 400 to 740 nm. Table S1 gives every fourth one. The values of *k* were read from the vector curve in Figure 3 of the accepted manuscript of Carlson et al.[@carlson2016] The absorption per gram is 4π*k*/(1000 λρ ln 10), with λ in cm and an assumed density ρ of 1 g/cm³. If the true density were higher, every value here and every share of the solid would be lower by the same factor.

**Table S1. Absorption of the red solid used in the fits**

@@S_FILM@@

# First screen

**Table S2. Lowest excitations of the 14 molecules in the first screen, each in one shape**

@@S_SCREEN@@

*CAM-B3LYP/6-31G(d) in the gas phase. Neutral molecules: Tamm–Dancoff approximation, three excitations. Charged chains: full TD-DFT, two excitations, before the 0.836 eV correction. Each entry is a wavelength in nm, with the oscillator strength f in parentheses. Bold marks the strongest of these bands. A strength of 0 means less than 0.000005.*

# Correction for the charged chains

Three measured dyes set the correction. They have dimethylamino ends, (CH~3~)~2~N–(CH=CH)~n~–CH=N(CH~3~)~2~^+^, and were measured in dichloromethane.[@malhotra1960; @mustroph2022] Each was also predicted from the average error of the other two.

**Table S3. Measured and calculated bands of three dyes**

@@S_DYES@@

*CAM-B3LYP/6-31G(d), full TD-DFT, gas phase, shapes from GFN2-xTB. The error is the calculated minus the measured energy. Its average is @@DYEAV@@ eV.*

# Vibration

**Table S4. Bands from vibrating shapes at 300 K**

@@S_VIB@@

*Energies are for the lowest excitation. The energy with vibration is the mean over the shapes, weighted by strength. The width is the full width at half maximum of a Gaussian with the same standard deviation. Uncertainties are standard errors from 400 resamplings of the shapes. The last column gives the two lowest vibrations of each molecule. None is imaginary, so every shape is a minimum. Charged chains are listed before the 0.836 eV correction.*

Two rows need a comment. The band of the diazo compound is very weak while the molecule is flat and still, and vibration supplies nearly all of its strength. The longer trans azo compound is the least certain row. Five of its 48 shapes carry @@AZ2TOP@@% of the strength, so its shift of @@AZ2SH@@ eV toward higher energy means nothing, and its strength is known only to about 25%.

The vibrations of the diazo compound and of cis-azobenzene came from analytic second derivatives, and the others from numerical differences of the forces. Vibrations below 20 cm^−1^ would have been raised to that value before the shapes were drawn, but none occurred.

# Check on azobenzene

**Table S5. Measured and calculated bands of azobenzene**

@@S_AB@@

*Measured values were worked out from the Gaussian bands that Vetráková et al. report for azobenzene in methanol.[@vetrakova2017] Trans: one band at 443.3 nm, standard deviation 32.5 nm, 460 L/(mol·cm). Cis: two bands, 425.2 nm, 25.2 nm, 1050 L/(mol·cm), and 453.4 nm, 33.0 nm, 510 L/(mol·cm). The ORCA rows combine the energy at rest and the strength from ORCA with the shift and width from the vibrating shapes.*

The strengths from ORCA are the areas of its bands (Table S7). They are too high for both forms, by factors of @@ORT@@ and @@ORC@@. If ORCA makes the other azo compounds too strong as well, they need more of the solid than Table 3 of the paper gives for ORCA. Table S10 shows how much more.

![**Figure S1.** Lowest band of azobenzene, measured in methanol[@vetrakova2017] and calculated with vibration at 300 K. (a) Trans. (b) Cis. Dotted lines mark the mean energy of each band.](figures/si_azobenzene.png)

# Effect of the method

**Table S6. Tamm–Dancoff approximation (TDA) against full TD-DFT, with and without diffuse functions**

@@S_METHOD@@

*CAM-B3LYP. The first row of each molecule is the setting used in the paper. The diazo and azo compounds were compared on the same eight vibrating shapes, and the other molecules at rest, in their B3LYP/6-31G(d) shapes. The strength is relative to the first row. The shift is that of the band center in the calculation, before any correction. Shares are for the best single-compound fit without disorder, before any correction from azobenzene.*

For the charged chains the correction has to be found anew for each setting, from the dyes with 3 and 5 carbons calculated in the same way. After it, full TD-DFT with 6-31+G(d) places the chains with 5, 7, and 9 carbons at @@CHAINSHIFT@@ nm, against @@CHAINREF@@ nm with 6-31G(d) and the same two dyes.

# Independent check with ORCA

**Table S7. Test of the band shapes from ORCA**

@@S_ORCA@@

*CAM-B3LYP/def2-TZVP(-f), Tamm–Dancoff approximation, 298 K, vertical gradient model with Herzberg–Teller terms. The relaxation energy is the energy at rest minus the energy of the 0–0 line. The mean of the band should lie at or just above the energy at rest for a molecule with a center of symmetry, and close to it for the others. K is the displacement of each vibration in ORCA’s output. The last column shows the share of the solid that the ORCA band would give if it were used as it is. These values were not used in the paper.*

The sum of K² shows how far a molecule moves toward its excited shape. Large movements strain a model that starts from one shape, but they do not explain the failures by themselves. The short trans azo compound has the largest mismatch and one of the smaller sums. The cause was not found.

If the band shapes of ORCA were taken as they are, the short trans azo compound would need @@RAWAZ@@% of the solid and not more than 100%. This is the one conclusion that depends on setting the shapes aside, and it is why the test matters. The band is far too narrow and lies too far toward the red, as Figure S2a shows.

![**Figure S2.** Test of the bands from ORCA. (a) Short azo compound, trans. The mean of the band lies 0.43 eV below the energy at rest, which the model does not allow. The dashed curve is the band used in the paper. (b) Charged 7-carbon chain, without the 0.836 eV correction. The two energies nearly agree.](figures/si_orca_bands.png)

# The two families

**Table S8. The 22 charged chains**

@@S_CHAINS@@

*CAM-B3LYP/6-31G(d), full TD-DFT, shapes from GFN2-xTB. The twist code covers the C–C bonds of the chain in order, single and double alike, t for trans and c for cis. A SMILES code shows the twist of double bonds only, so two rows for the plain 7-carbon chain share one SMILES code and differ in the twist of a single bond. The energy is as calculated, and the wavelength includes the 0.836 eV correction. The amounts are those of the best fit with all amounts free, for a disorder of 0, 0.05, and 0.10 eV, in mass % of the solid. A dash means zero. The fit has many solutions of nearly the same quality, so single amounts mean little. The C2,C4 dimethyl chain is strained: in Table S21 it lies @@STRAIN@@ kJ/mol above its C1,C5 isomer. Table S22 tests other chains in its place.*

**Table S9. The cis azo compounds**

@@S_AZO@@

*CAM-B3LYP/6-31G(d), Tamm–Dancoff approximation, shapes from B3LYP/6-31G(d). For the first seven, the band used in the fits includes the effect of vibration found for the first one: a shift of 0.074 eV toward the red, which is 11 to 13 nm depending on where the band lies, 0.0064 added to f, and a width of 3,320 cm^−1^. The last one was calculated with ORCA. It has the same shift and width, but its strength is the one that ORCA gives with vibration (Table S7), and not its strength at rest plus 0.0064.*

# Fits to the red solid

**Table S10. Fits with one compound**

@@S_ONE@@

*Each fit contains the two azines and the constant term. No disorder is included. Amounts are in mass % of the solid. The constant term is given as its contribution at 500 nm, where the solid absorbs 1.99 L/(g·cm). Its own size varies as 1/λ, because k is constant. “Corrected” means divided by the error in strength and moved by the error in energy found with azobenzene in the same form (Table S5).*

The two ORCA rows for corrected trans azo compounds divide by the factor of @@ORT@@ found with trans-azobenzene. A factor that large may not carry over from one molecule to another, so these rows show how uncertain the strengths of the trans compounds are. They do not give better values.

**Table S11. Fits with families of compounds**

@@S_FITS@@

*Units as in Table S10. The column “Candidates” gives the total for the family. The first line differs slightly from the short cis azo compound in Table S10, because the family uses rounded values for the effect of vibration. With both families and 0.05 eV of disorder, the total of @@BA05@@% is @@BA05A@@% azo compounds and @@BA05C@@% chains. At 0.10 eV the best fit uses no azo compound at all, so its total is that of the chains alone.*

The constant term is large in every good fit. Figure S3 shows the best fit with charged chains at 0.05 eV of disorder. There it supplies @@CONST@@. It is set by the level of 0.69 L/(g·cm) that the solid keeps from 720 to 740 nm, where no candidate absorbs. Without it, the misfit of the chain family rises from @@C22B@@ to @@NOCONST@@ L/(g·cm).

![**Figure S3.** Contributions to the best fit with 22 charged chains and 0.05 eV of disorder. Chains of the same length are added together.](figures/si_best_mixture.png)

**Table S12. How far the mixtures can vary**

@@S_RANGE@@

*The first four rows give the smallest and largest share of a family among all mixtures that fit to 0.03 L/(g·cm) or better, with all amounts of both families free. The other rows test the chain family alone. At 0.05 eV, every random draw that fitted to 0.03 L/(g·cm) contained the C2,C4 dimethyl chain.*

# Mass spectrum

The mass axis was calibrated with nine strong peaks. Their errors before calibration follow a straight line in *m/z*, and scatter about it by @@MSD@@ mDa.

**Table S13. Peaks used to calibrate the mass axis**

@@S_CAL@@

*These are the nine strongest peaks with a known formula. Those at m/z 127 and 155 have an odd number of carbon atoms. They are not in the families marked in Figure 5 of the paper, where they are gray points. The five family peaks left out are weaker than these nine.*

**Table S14. All 11 ions tested against the charged chains**

@@S_IONS@@

*Heights are in % of the tallest peak. The carbon-13 column gives the height expected from the peak one unit lower. The ratio compares the peak with the one two units higher, which has two more hydrogens. The two ions outside 4 mDa are the unmethylated 7- and 9-carbon chains.*

# Return of the cis azo compound

**Table S15. Energies along the routes that lead away from the short cis azo compound**

@@S_BARRIER@@

*B3LYP/6-31G(d), gas phase, density fitting. Energies are electronic and relative to the cis form of the same compound. The tops were found by following the lowest mode uphill, starting from guesses made with GFN2-xTB. For the two turns, the wave function is unrestricted with broken symmetry. The others are restricted. For azobenzene, the search was stopped when the energy changed by less than 0.05 kJ/mol per step, with a largest force of 0.001 hartree/bohr.*

At the top of the turn in the short azo compound, the expectation value of *S*^2^ is @@BS2@@, as expected for two nearly unpaired electrons, and one vibration is imaginary (@@BI@@ cm^−1^). Vibrations lower the top by @@BZ@@ kJ/mol at zero temperature, and the free energy of activation is @@BG@@ kJ/mol at 298 K and nearly the same at 178 K. Vibrations below 50 cm^−1^ were raised to 50 for this. The limit is higher than the 20 cm^−1^ of Table S4, because very soft vibrations distort a free energy more than they distort the sampled shapes. No vibrations were calculated at the other tops, so they are not proven to be tops of single steps. They only show that those routes cost much more.

The ring forms when the two outer carbon atoms of the C=C–N=N–C=C chain join. It is a cyclic azine, 4,5-dimethyl-4,5-dihydropyridazine, with the same formula. It is more stable than both azo forms, but the way to it is much harder than the turn.

The calculated barriers are too low. For azobenzene, the measured activation enthalpy is @@BH@@ kJ/mol and the activation entropy is @@BS@@ J/(mol·K), as quoted by Axelrod et al.[@axelrod2023] Table S16 therefore starts from these measured values and adds the difference of @@BDIF1@@ kJ/mol between the two calculated barriers. The last column doubles the difference, to show how strongly the time depends on it.

**Table S16. Half-life of the cis form in the dark, estimated from azobenzene**

@@S_HALF@@

*Calculated with the Eyring equation. These are estimates for single molecules without a solid around them. A solid can slow the turn or speed it up, and light is not included.*

# Proton transfer to the chains

**Table S17. Energies for the transfer of a proton from ammonium to the neutral chains**

@@S_PROTON@@

*Reaction: chain + NH~4~^+^ → chain-H^+^ + NH~3~, gas phase. B3LYP energies in hartree with the zero-point energy from GFN2-xTB, at GFN2-xTB shapes. The last column gives the reaction energy with def2-TZVP and, in parentheses, with 6-31G(d).*

**Table S18. Separate molecules and ions in a continuum**

@@S_IONSEP@@

*B3LYP-D3(BJ)/def2-TZVPD with IEF-PCM. Energies in hartree. The fourth column is the energy of base + HCN → base-H^+^ + CN^−^ with all four apart. The chains and DBU have GFN2-xTB shapes. The small molecules were optimized in the continuum with B3LYP-D3(BJ)/6-31+G(d).*

**Table S19. One molecule of hydrogen cyanide beside a base**

@@S_PAIRS@@

*B3LYP-D3(BJ)/def2-TZVPD at B3LYP-D3(BJ)/6-31+G(d) shapes, with the continuum (IEF-PCM) in both steps. Electronic energies. A negative value means that the ion pair, base-H^+^ with CN^−^, is the more stable arrangement. “No ion pair” means that the pair started as ions gave the proton back while it relaxed.*

**How far to trust these numbers.** The continuum undervalues the small ammonium ion. In acetonitrile, whose dielectric constant is near 36, protonated DBU has a measured p*K*~a~ of 24.31 and ammonium has 16.46.[@tshepelevitsh2019] The difference is @@MEAS@@ kJ/mol, and the calculation gives @@CALC@@ kJ/mol, which is @@OVER@@ kJ/mol too much. Water points the same way. There, ammonium and hydrogen cyanide are about equally strong acids, so moving the proton from one to the other should cost almost nothing, and the calculation gives +@@W78@@ kJ/mol at a dielectric constant of 78. The values for ammonia in Tables S18 and S19 are therefore too high, and the lead of the chains over ammonia is too large.

DBU and the chains are both large ions, so their comparison should be better. DBU holds the proton more tightly than the 5- and 7-carbon chains, by about @@D5@@ kJ/mol in both cases. Counted from the measured value of DBU, the charged chains would have p*K*~a~ values of @@K5@@ and @@K7@@ in acetonitrile. Zero-point energies are not included. The chains and DBU also kept their gas-phase GFN2-xTB shapes in Table S18, while the small molecules were optimized in the continuum, and the effect of this was not estimated. An error of two or three units would not be surprising.

# Comparison with the storm

The paper compares the solid with the storm in a model without scattering. Light crosses a haze twice above a white cloud:

*R* = 0.08 + 0.92 × 10^−2*au*^

where *a* is the absorption per gram in L/(g·cm), *u* is the mass of haze per area in g/cm², and 1 L = 1000 cm³ makes the exponent a pure number. The value 0.08 is an assumed share of light that never reaches the haze. The charged chain is placed at 471 nm, as in Table 2 of the paper. The haze curve is then scaled so that its mean from 620 to 700 nm equals that of the Cassini spectrum of the storm.[@carlson2016] The amount *u* was chosen for the smallest average gap from 400 to 650 nm.

**Table S20. Smallest gap between each haze and the storm**

@@S_STORM@@

*Gaps are averages in percentage points of reflectance. Calculated molecules have their bands with vibration at 300 K. The solid needs more here than the 20 to 40 µg/cm² that radiative-transfer studies with scattering find, so the amounts are rough. The single charged chain fits worst because its band is narrow.*

# Shapes and energies

**Table S21. Contents of the file red_spot_shapes.xyz**

@@S_SHAPES@@

*Energies are in hartree. Largest force: largest component of the GFN2-xTB gradient, in units of 10^−4^ hartree/bohr, given where the shape was optimized with GFN2-xTB. All these are below 3.0, which confirms that the shapes are optimized. For shapes from DFT, the vibrations in Table S4 or in the ORCA output confirm a minimum, except for the last six members of the cis azo family and the tetrazine, for which vibrations were not calculated. For the shapes added for Tables S15 and S19, vibrations were calculated only at the top of the turn in the short azo compound. For the pairs with HCN, the energy is the one with def2-TZVPD, and ε is the dielectric constant. In the tetrazine, only the ring and the C–C bond lengths were optimized. Four molecules appear twice because they belong to two sets: numbers 12 and 19, 13 and 18, 14 and 21, and 40 and 49. The two shapes in each pair agree within 0.01 Å.*

# Further 5-carbon chains

The best mixture in the paper leans on the C2,C4 dimethyl chain, which is strained. This section tests whether another chain can take its place. All 5-carbon chains with no methyl group, with one, or with two on carbon atoms were built in every pattern of cis and trans bonds, and optimized with GFN2-xTB. Those within 25 kJ/mol of the best shape of the same molecule, @@NMORE@@ in all, had their bands calculated in the same way as the family in Table S8. Table S22 lists the ones between 430 and 450 nm.

**Table S22. Chains that could stand in for the C2,C4 dimethyl chain**

@@S_MORE@@

*The first line is the family of Table S8 without that chain. In each other line, one chain was put in its place. Misfits are in L/(g·cm), for a disorder of 0, 0.05, and 0.10 eV. With the family as it is in Table S8, they are @@FAM3@@. Energies are in kJ/mol, above the best shape of the same molecule and above the best shape of any isomer in this set. The C2,C4 lines are the strained molecule itself, for comparison. Every chain with its band at 434 nm or beyond restores the fit at 0.05 eV. An error of 0.1 eV in a calculated position is 15 nm here, so the exact order of these chains means little. The coordinates are in the repository.*
