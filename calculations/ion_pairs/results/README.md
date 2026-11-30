# Ion pairs and anion–CO₂ complexes: Mahameru results (roadmap step 3.5)

Jobs 576441, 576612 and 576613 (27–30 Nov 2026), `../submit.sh` and `../pipeline.py`, starting from the
current ion structures (not yet the CREST conformers):

| Stage | Runs | Wall time (16 runs side by side) |
|---|---|---|
| A: GFN2-xTB optimisation of every start | 2,940 | 4.5 h |
| B: r²SCAN-3c optimisation of up to 3 distinct structures per system | 359 | about 27 h |
| C: ωB97X-D3/def2-TZVPD single points (complex, host and guest at the complex geometry) | 393 | 10 h |

Interaction energies for 131 of 133 systems (110 ion pairs, 21 of 23 anion–CO₂ complexes):
E_int = E(complex) − E(host) − E(guest), all at the complex geometry, no counterpoise correction,
lowest of the stage-B structures.

Files: `results.tsv` (energies), `selected_A.tsv` and `selected_B.tsv` (what each stage kept), the job
logs, `geometries/` (r²SCAN-3c structures), `singlepoints/` (stage C outputs, not in git).

## Check against coupled cluster

| Reference | n | MAD (kJ/mol) | Mean signed | Max abs | Spearman |
|---|---|---|---|---|---|
| Karu 2018, DLPNO-CCSD(T)/CBS | 16 | 3.0 | −0.7 | 10.2 | 0.97 |
| IL-2013, CCSD(T)/CBS (lowest structure per pair) | 3 | 1.9 | +1.9 | 4.3 | 1.00 |
| Stavarache 2026, PBE-D3(BJ)/DZP, no CP (not a reference, a cross-check) | 25 | mean signed +0.6, SD 8.5 | | | 0.92 |

Within the 3–5 kJ/mol expected for this level (IL-2013). The two largest deviations, [BMIM][C(CN)₃]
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

The surviving structure can be unrepresentative: [MeSO3]⁻·CO₂ gives −8.2 kJ/mol, against about −30
for the other sulfates and sulfonates, so it is very likely not the lowest structure. These values
should not be used until the affected starts are re-optimised directly at r²SCAN-3c.

**Fix for the CO₂ complexes** (job 577160): `../direct.txt` lists the 10 complexes, and
`pipeline.py prepare-direct` sends every dropped start of them to stage B as it is (`<system>__dNN`,
142 runs, no GFN2-xTB). select-b then takes the lowest of all stage-B structures and redoes stage C
when the choice changes. Laptop test on four starts: r²SCAN-3c keeps CO₂ physisorbed (C···O or C···N
2.5–2.8 Å, O–C–O 172–174°, bonding unchanged), and two [MeSO3]⁻·CO₂ starts end 30 kJ/mol below the
structure kept in the first run. The N-donor ion pairs wait for the selective rerun after step 3.2.
This folder keeps the first-run results; the rerun results replace them when the job is back.
