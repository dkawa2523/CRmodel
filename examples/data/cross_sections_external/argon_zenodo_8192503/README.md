# Argon 4p excitation candidates

This directory holds eight ground-state electron-impact excitation curves
selected from Anthony Schmalzried's *Bolsig+ format cross section of e-N2,
O2, NO, Ar, O, N*, version 1 (2023), under CC BY 4.0.
[Source dataset](https://doi.org/10.5281/zenodo.8192503)

| Use | Upper states | Selection and verification |
|---|---|---|
| [Six-kernel Ar benchmark](../../../benchmarks/ar_six_kernel_candidate/README.md) | 2p1, 2p6, 2p7, 2p8, 2p9, 2p10 | [Bundle manifest](manifest.yaml) records the original artifact, exact process labels, and file and curve-data hashes for six inputs. |
| [Additional ALEXIS comparisons](../../../validation/williamson_2026_alexis/README.md) | 2p2, 2p3 | The [ALEXIS extension pack](../../species_packs/ar_4p_alexis_extension.yaml) records the two source selections and file hashes. |

The extraction preserves all 200 numerical rows per selected process in
`energy_eV,sigma_m2` CSV. The CSV comments declare the threshold convention
for evaluation below the table. The original archive groups excitation to
2p4 and 2p5 in one curve, so the ALEXIS comparison reports the transitions that
need separate data for those levels.

These curves represent direct excitation from ground-state Ar and are
candidates for validation. Quantitative OES use requires checking the
state-resolved data and whether stepwise excitation, cascade, quenching, or
radiation trapping contribute under the target plasma conditions.
