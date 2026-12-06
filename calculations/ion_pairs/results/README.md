# Ion pairs and anion–CO₂ complexes: Mahameru results (roadmap step 3.5)

Jobs 576441, 576612 and 576613 (27–30 Nov 2026), then 577160 (30 Nov, the CO₂-complex fix below),
`../submit.sh` and `../pipeline.py`, starting from the current ion structures (not yet the CREST
conformers):

| Stage | Runs | Wall time (16 runs side by side) |
|---|---|---|
| A: GFN2-xTB optimisation of every start | 2,940 | 4.5 h |
| B: r²SCAN-3c optimisation of up to 3 distinct structures per system | 359 | about 27 h |
| B, direct: r²SCAN-3c from every start GFN2-xTB spoiled, 10 CO₂ complexes (job 577160) | 142 | 4.7 h |
| C: ωB97X-D3/def2-TZVPD single points (complex, host and guest at the complex geometry) | 393 | 10 h |

Interaction energies for all 133 systems (110 ion pairs, 23 anion–CO₂ complexes):
E_int = E(complex) − E(host) − E(guest), all at the complex geometry, no counterpoise correction,
lowest of the stage-B structures.

Files: `results.tsv` (energies), `selected_A.tsv` and `selected_B.tsv` (what each stage kept), the job
logs, `geometries/` (r²SCAN-3c structures, 501; `__dNN` are the direct runs), `singlepoints/` (stage C
outputs, not in git).

## Check against coupled cluster

| Reference | n | MAD (kJ/mol) | Mean signed | Max abs | Spearman |
|---|---|---|---|---|---|
| Karu 2018, DLPNO-CCSD(T)/CBS | 16 | 3.0 | −0.7 | 10.2 | 0.97 |
| IL-2013, CCSD(T)/CBS (lowest structure per pair) | 13 | 4.3 | −0.6 | 16.0 | 0.98 |
| Stavarache 2026, PBE-D3(BJ)/DZP, no CP (not a reference, a cross-check) | 25 | mean signed +0.6, SD 8.5 | | | 0.92 |

(IL-2013 row corrected 6 Dec: the first count matched only 3 of the 13 pairs that `data/literature_reference/reference_values.csv` has for our systems; over all 13 the largest deviations are [C3MPYR][Tf2N] −16.0, where IL-2013 reports a single structure and ours is more strongly bound, and [BMIM][DCA] +6.1 and [EMIM][DCA] +4.3, where GFN2-xTB kept 10 of 21–22 starts.) Within the 3–5 kJ/mol expected for this level (IL-2013). The two largest deviations, [BMIM][C(CN)₃]
(−10.2) and [C4PY][SCN] (+8.8), are systems where most GFN2-xTB starts were thrown out (next section),
so stage B saw few structures.

## GFN2-xTB bonds CO₂ to oxygen and nitrogen anions

A start is kept only if its set of bonded atom pairs (distance < sum of covalent radii + 0.45 Å) is
unchanged. GFN2-xTB often pulls CO₂ onto an anion O or N (O–C 1.6–1.8 Å, bent CO₂), which removes the
start:

- all starts lost: [DCA]⁻·CO₂, [DEPO4]⁻·CO₂ (no result);
- one or two starts left: [MeSO3]⁻ (15 of 16 lost), [HSO4]⁻ (16 of 17), [TOS]⁻ (18 of 21),
  [MeSO4]⁻ (15 of 18), [DMPO4]⁻ (15 of 19), [C(CN)₃]⁻ (12 of 16), [EtSO4]⁻ (10 of 18), [SCN]⁻ (6 of 14);
- the same happens in some ion pairs with N-donor anions (for example [C4PY][SCN] 13 of 19,
  [BMIM][C(CN)₃] 13 of 21, [C4PY][DCA] 10 of 18).

The surviving structure could be unrepresentative: in the first run [MeSO3]⁻·CO₂ gave −8.2 kJ/mol,
against about −30 for the other sulfates and sulfonates.

**Fix for the CO₂ complexes** (job 577160, 30 Nov): `../direct.txt` lists the 10 complexes, and
`pipeline.py prepare-direct` sends every dropped start of them to stage B as it is (`<system>__dNN`,
142 runs, no GFN2-xTB). select-b takes the lowest of all stage-B structures and redoes stage C when the
choice changes. r²SCAN-3c kept the bonding of every one of the 142 starts (CO₂ stays physisorbed), so
the bonding came from GFN2-xTB. E_int in kJ/mol, first run → fixed:

| Complex | First run | Fixed | Lowest structure |
|---|---|---|---|
| [MeSO3]⁻·CO₂ | −8.2 | **−37.4** | d12 |
| [HSO4]⁻·CO₂ | −30.7 | −36.7 | d11 |
| [TOS]⁻·CO₂ | −30.3 | −36.2 | d15 |
| [EtSO4]⁻·CO₂ | −30.8 | −34.5 | d12 |
| [MeSO4]⁻·CO₂ | −30.6 | −34.4 | d05 |
| [DMPO4]⁻·CO₂ | −35.2 | −40.3 | d05 |
| [DEPO4]⁻·CO₂ | none | −41.8 | d16 |
| [DCA]⁻·CO₂ | none | −26.7 | d12 |
| [SCN]⁻·CO₂ | −30.5 | −30.5 | d03 (same structure) |
| [C(CN)₃]⁻·CO₂ | −17.3 | −17.3 | first-run structure kept |

The anion families now give smooth trends: sulfates and sulfonates −34 to −37, phosphates −40 to −42,
carboxylates ([TFA], [C3F7CO2]) −38 to −41, [NO3] −43, the diffuse fluorinated anions −16 to −28. CO₂
binds most strongly where the charge sits on a few oxygen atoms.

**Checked against published values** (2 Dec 2026, `scripts/check_anion_co2_reference.py`, job 577653,
`calculations/anion_co2_reference/comparison.csv`). Indarto & Palgunadi 2012 (*Ionics* 18, 143) give MP2/6-311+G(d)
counterpoise binding energies against relaxed monomers for four of our anions. On our complex geometries
(kJ/mol):

| Complex | ours, E_int (step 3.5) | ours + counterpoise | + deformation (binding) | their method on our geometry | published | DLPNO-CCSD(T)/aug-cc-pVTZ + CP, E_int |
|---|---|---|---|---|---|---|
| [BF4]⁻·CO₂ | −28.3 | −27.7 | −24.8 | −18.0 | −18.8 | −28.7 |
| [PF6]⁻·CO₂ | −21.6 | −21.0 | −19.3 | −13.2 | −13.8 | −22.0 |
| [DMPO4]⁻·CO₂ | −40.3 | −39.6 | −33.0 | −23.7 | −25.1 | −38.8 |
| [DEPO4]⁻·CO₂ | −41.8 | −41.0 | −34.9 | −24.0 | −22.6 | (not finished in 12 h) |

Their method on our geometries reproduces the published numbers to 0.6–1.4 kJ/mol (mean +0.3), so our
complexes are the same minima. Our ωB97X-D3 counterpoise interaction energies are within 0.8–1.0 kJ/mol of
DLPNO-CCSD(T)/aug-cc-pVTZ, while MP2/6-311+G(d) with counterpoise is 7–9 kJ/mol too weak (its basis-set
superposition error is about 9 kJ/mol). The gap between our step-3.5 values and the published ones is
therefore definition (counterpoise 0.6–0.8, deformation 2–7) plus the small MP2 basis, not an error in
ours. The 110 ion pairs
are unchanged. The N-donor ion pairs that lost starts ([C4PY][SCN], [BMIM][C(CN)₃], [C4PY][DCA], …) wait
for the selective rerun after step 3.2, with the direct path.

## Rerun of 29 pairs on the COSMO-phase structures (step 3.2 → 3.5)

After step 3.2 every QM feature uses, per ion, the structure lowest in the COSMO conductor
(`calculations/conformers_r2scan3c/selected_cosmo.tsv`). 15 dataset ions changed by more than 1 kcal/mol
there, in 29 ion pairs (no CO₂ complex). Those 29 were rerun from scratch with the same pipeline in
`calculations/ion_pairs_cosmo/` (726 GFN2-xTB starts, 85 r²SCAN-3c optimisations, 87 ωB97X-D3 single
points): job 577645 (2–3 Dec) hit its 23 h limit with 11 of the 87 single points done, job 578539 (3–4 Dec,
3.4 h) finished the rest; all runs ended normally. `scripts/merge_ion_pairs.py` writes
**`results_current.tsv`**, the table to use: all 133 systems, the 29 from the rerun (`run = cosmo`), the
other 104 from the first run. The first-run `results.tsv` stays as it was.

Old → new E_int over the 29 (`calculations/ion_pairs_cosmo/results/comparison.tsv`): mean +2.0, median +0.9,
mean |change| 5.1 kJ/mol, from −8.5 ([BMPYR][Tf2N]) to +23.8 ([thma][MeSO4]); the complex is lower in total
gas-phase energy for 23 of 29 (the new search found lower minima even though the cation structures were
chosen in the conductor). Largest changes: [thma][MeSO4] +23.8 (complex 27 kJ/mol higher: the extended
cation chosen in the conductor binds the anion less well in the gas phase), [BBIM][MeSO3] +11.2,
[N1,4,4,4][MeSO4] +10.4, [BMPYR][Tf2N] −8.5. GFN2-xTB changed the bonding in 57 of 726 starts; most in
[P2,4,4,4][DEPO4] (21 of 27), [PMPip][FSA] (11 of 28), [OMIM][SCN] (9 of 24), [OMIM][C(CN)₃] (8 of 23).

Against the references, merged table (kJ/mol; first run in brackets):

| Reference | n | MAD | Mean signed | Max abs | Spearman |
|---|---|---|---|---|---|
| Karu 2018, DLPNO-CCSD(T)/CBS | 16 | 4.2 (3.0) | −2.2 (−0.7) | 10.2 (10.2) | 0.96 (0.97) |
| IL-2013, CCSD(T)/CBS | 13 | 4.5 (4.3) | −0.8 (−0.6) | 16.0 (16.0) | 0.98 (0.98) |
| Stavarache 2026, PBE-D3(BJ), binding energy (cross-check) | 25 | 5.8 (6.5) | +0.3 (+0.6) | 16.6 (16.6) | 0.93 (0.92) |

The Karu MAD rises because five of its 16 pairs are [BMPYR] pairs, and the new [BMPYR] conformer binds
every anion 2–9 kJ/mol more strongly (DLPNO-CCSD(T) − ours: [Tf2N] +8.8, [TfO] +6.0, [SCN] +5.4,
[C(CN)₃] +4.4, [DCA] +0.1; first run −2.1 to +1.9). These are different structures, not a method error:
Karu's values are for their B2PLYP-D3 minimum, and on the published geometries our ωB97X-D3 has a MAD of 3.7 kJ/mol
(3.0 without [Cl]⁻) against the coupled-cluster values (step 2.1, `calculations/benchmark_ion_pairs/RESULTS.md`). Every new [BMPYR] pair is also
lower in total energy (4–12 kJ/mol). Still within the 3–5 kJ/mol expected for this level.
