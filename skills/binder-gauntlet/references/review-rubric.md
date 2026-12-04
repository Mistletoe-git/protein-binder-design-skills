# Review rubric for an existing binder panel

<!-- SPDX-License-Identifier: Apache-2.0. Changes by the Protein Binder Design contributors: consolidated the upstream review instructions, backtesting notes, threshold interpretation and developability checklist into an existing-data review rubric. -->

This rubric adapts Anthropic's Binder Gauntlet review sequence, backtesting notes, threshold guidance and developability checklist for interpreting records already available to the reviewer. [Pinned source tree](https://github.com/anthropics/life-sciences/tree/b39023a486b5b8ae97a5aa4cc2913dd6d5a3951c/binder-gauntlet)

| Review question | Evidence to inspect | What to record |
| --- | --- | --- |
| Was the check held out during selection? | Model family and revision, initial selection criteria, seeds and templates | Identify shared architecture or training data. A distinct family alone cannot establish statistical independence. |
| Does the existing refold reproduce the claimed pose? | Receptor-frame alignment to an identified reference and atom correspondence on the partner | Report alignment/frame, residues included, model identifier, metric and units for every sample. Confidence and pose agreement answer different questions. |
| Do the controls answer the same question? | Experimental positive, experimental negative or explicitly presumed negative, same target construct and protocol | Display values for controls alongside candidates. Record reused sequences, construct mismatches and missing scores. |
| What did the comparison measure? | Raw outputs, metric definition and relevant calibration cohort | Keep the numerical result. For a cutoff, record the source, cohort, experimental endpoint and whether the rule was chosen before inspecting the data. |
| Are function and specificity supported? | Relevant experimental observations, or supplied comparisons with natural partner, alternative construct or specificity panel | Identify each measured or model-derived result and its limitations. A single observed pose cannot establish competition or selectivity. |
| How robust is the conclusion? | Per-sample values and actual pose comparisons under known protocols | Preserve disagreement, repeated seeds, missing samples and excluded candidates with reasons. Report the spread and count. |
| Does the format match the intended context? | Sequence vs observed residues, attachment points, oligomerization, partner domains and relevant structural coverage | Record any construct change or unresolved coordinates that would affect interpretation. |
| What is known about developability? | Sequence descriptors alongside any experimental values available for that construct | Map liability motifs back to sequence positions. Resolve solvent exposure and interface membership from a separate structural analysis. Record unavailable measurements explicitly. |

## Read the sequence table

The bundled upstream-derived profiler calculates free-chain mass, estimated pI and net charge at pH 7.4, GRAVY, reduced extinction coefficient, residue counts, liability motifs and their positions, and local hydropathy and charge windows. Positions are one-based. A short sequence may lack a full sliding window. Its descriptor cell stays empty. Limited solubility, aggregation, oxidation and proteolysis depend on the construct, solvent exposure and conditions. Keep those experimental endpoints separate from sequence-derived flags.

The local report can store observed evidence on expression, aggregation, stability, affinity or kinetics. Use units, conditions and a source for each result. In an experimental comparison, biological replicate, sample identity and assay conditions belong with the result. In a structure comparison, identify the deposited or modeled structure, sequence coverage and chain namespace.

## Finish the dossier

A concise disposition names the member, the claim, the strongest relevant evidence, any credible disagreement and the missing observation that limits the conclusion. Report scope for function, specificity, robustness, native context, developability and interface quality. The upstream dossier template offers a longer section-by-section format. The archived example wording in the limitations reference requires fresh calibration and citation for any performance claim. [Dossier template](upstream/dossier-template.md) · [Interpretation notes](upstream/honest-limits.md)
