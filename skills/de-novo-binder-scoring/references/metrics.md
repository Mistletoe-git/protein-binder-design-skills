# Measurements and input contracts

The confidence reader accepts an AF3-style JSON object containing `pae` and `token_chain_ids`. Every element must be finite and nonnegative. The matrix must be square, with exactly one label per row. The parser selects chain labels explicitly even when other chains occur between them in token order. A direction R→P uses R rows (alignment frames) and P columns (scored positions). [AF3 output specification](https://github.com/google-deepmind/alphafold3/blob/main/docs/output.md)

| CSV value | Definition |
| --- | --- |
| `pae_receptor_to_partner_angstrom`, `pae_partner_to_receptor_angstrom` | Arithmetic mean of every cross-chain PAE in each direction. The labels describe which chain supplies the frame. |
| `ipae_angstrom` | Average of the two directional means. The pinned DigBioLab implementation already symmetrizes its intermediate `ipae_asym`, so its final `max` line has that same symmetric value. |
| Directional `lis_*`, `lis` | In each direction, average (12 − PAE)/12 over cells with PAE ≤ 12 Å. Exactly 12 Å contributes zero and is counted. With no qualifying pair, the directional value is zero. The pair-level LIS averages the two directional scores. Retain the included cell counts. |
| `protein_ipsae*` | Optional canonical protein-residue calculation. Use cells with PAE strictly below the requested cutoff. For each aligned residue, derive the length scale from its number of passing partners, average 1/(1 + (PAE/d₀)²) over its passing cells, and take the highest row mean in that direction. The pair score is the larger directional score. Empty rows contribute zero. |
| `af3_iptm`, `af3_ptm`, `af3_pair_iptm_*` | Values reported by the optional summary for the same sample. Global ipTM includes all interfaces. The pair values are matrix elements preserved in input order. Optional values appear as empty CSV cells if unavailable. |
| `fit_ca_rmsd_angstrom`, `partner_ca_rmsd_after_receptor_fit_angstrom` | Root mean square Euclidean displacement after fitting the reference and mobile receptor Cα coordinates. The same rigid transform is applied once to the partner chain. Inspect `fit_ca_count` and `partner_ca_count` before interpreting either number. |

The ipSAE length scale is `max(1, 1.24 * (max(27, n) - 15) ** (1/3) - 1.8)` in ångströms. DigBioLab pins the earlier short-chain convention in its source. Later upstream IPSAE code changed that convention. Use the recorded source revision when comparing published values. Raw token-level LIS and iPAE coincide with the protein-residue values when each selected token represents one retained residue. Modified residues split into multiple tokens require an explicit token-to-residue mapping before comparing with residue-based studies. The prediction JSON alone does not establish chemical identity. [DigBioLab implementation](https://github.com/DigBioLab/de_novo_binder_scoring/blob/3d4fc2710ae23e578190503164777240f99ce976/scripts/ipsae_w_ipae.py) · [ipSAE paper](https://doi.org/10.1101/2025.02.10.637595) · [LIS paper](https://doi.org/10.1101/2024.02.19.580970)

**Chain mapping.** Modern AF3 summary files can carry `chain_ids`, which the reader uses directly. For an older summary with a pair matrix, supply its actual chain order via `--chain-order`. Any explicit order must agree with the file and cover all token chains once. A real prediction can use different chain IDs from a reference PDB. Align the sample and chain map from the run metadata before comparing the two. Preserve both input hashes when the summary comes from a separate file.

**Coordinate selection.** Pose accepts uncompressed PDB files and matches standard amino-acid ATOM records by author chain, residue number, insertion code and residue identity. The reference and mobile chains must expose identical sets of observed Cα atoms, and receptor fitting requires three noncollinear points. Select alternate locations explicitly when needed. Use `scripts/compare_poses.py` for the coordinate mapping and transformation in JSON. The RMSDs have units of length. Binding, specificity and affinity require experimental evidence from the study.

## Reading the 1RSU example

The example uses a synthetic confidence matrix for two target and two partner residues. At a 10 Å cutoff, it gives an ipSAE of 0.313074, LIS of 0.4375 and iPAE of 6.75 Å. The separate pose example compares the experimental coordinates with themselves and therefore gives an RMSD near zero. [Experimental structure](https://doi.org/10.2210/pdb1RSU/pdb) · [Primary paper](https://doi.org/10.1006/jmbi.1996.0061)

## Scientific and software context

DigBioLab's repository accompanies a retrospective comparison of predictions and experimental observations. These commands preserve per-sample measurements and their origins. For the authors' statistical analysis, experimental endpoints, cohort composition and protocol-specific associations, consult the study and its archived dataset. [Pinned code and benchmark citation](https://github.com/DigBioLab/de_novo_binder_scoring/tree/3d4fc2710ae23e578190503164777240f99ce976) · [Benchmark preprint](https://www.biorxiv.org/content/10.1101/2025.08.14.670059v2) · [Benchmark data](https://doi.org/10.5281/zenodo.15722219)

