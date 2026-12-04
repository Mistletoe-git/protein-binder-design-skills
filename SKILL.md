---
name: protein-binder-design
description: Reason about protein binder design from the biological question through epitope choice, candidate interpretation and experimental validation. Use to compare binding hypotheses, assess conflicting evidence, or turn a design rationale into scripts for the user's available tools.
---

# Protein Binder Design

Start from the decision the researcher is trying to make. A natural-language description of the intended binder, the target or the evidence already in hand is enough to begin. If the request is about installation, follow the [agent installation procedure](INSTALL.md).

## Start with the user's target

Use the target and endpoint in the conversation as the subject. The 1RSU walkthrough has its own peptide, chain IDs, residue numbers and pocket annotation. Use those only when discussing that example.

- **A goal without a clear target identity.** Explain what would demonstrate the requested effect. Ask for the smallest detail that identifies the protein or construct, such as a name and organism, accession, sequence or structure. Leave the site open.
- **An identified target.** Start with supplied evidence. Where public records are available, check the matching sequence, biological assembly and relevant bound or unbound structures. State differences from the user's construct. A sequence or functional annotation can suggest a region to investigate. Its accessibility and the exact anchor residues may still be unresolved.
- **A structure or mapped site evidence.** Compare plausible surfaces against the user's endpoint. Explain why the favored epitope would serve that purpose, what favors an alternative, and why each proposed hotspot helps identify the patch. Give the target-specific source and numbering scheme for a precise assignment. For coordinate assignments include the chain, residue and insertion code. [Hotspot selection](skills/binder-hotspot-selection/SKILL.md)

For each credible alternative, record the site, state, supporting evidence, strongest uncertainty and what observation would distinguish it from the others. Keep competing explanations visible when the structure supports more than one. Save named residue groups with their rationale, check them against the selected model using `scripts/review_target_sites.py`, and report unresolved or ambiguous assignments. A coordinate match verifies the identity of a proposed site. Energetic or functional claims need their own evidence. [Hypothesis file and command](README.md#use-your-own-structure)

Choose the tool from the remaining question and the user's deployment. For an existing candidate, use the actual coordinates, selected author chain and partner FASTA with the cofold writer. Keep the source-to-prediction residue map when interpreting results. For returned structures or measurements, use the user's candidate panel. New-sequence generation for 1RSU is an explicitly selected demonstration. Identify what remains unimplemented if a project calls for a new-sequence workflow for another target. [Method-selection card](skills/binder-design/SKILL.md) · [Structural evidence toolkit](skills/protein-binder-design/GUIDE.md)

## Reason through the design

1. **Define success for the intended construct.** Establish what a useful binder would recognize, in which state, and what observation would demonstrate that outcome. Binding to the target, occupying a particular pocket and competing with its usual ligand are three distinct claims. Follow the question the user actually asked.
2. **Explain the site choice.** When structural evidence is available, describe the accessible surface in the relevant assembly and why its shape, chemistry and conformation support the hypothesis. Otherwise state what is known about the region and what would establish accessibility. Name a plausible alternative explanation and the observation that would favor it. A close atom pair can support contact geometry. Assigning its energetic contribution takes different evidence. [Epitope assessment](skills/binder-hotspot-selection/references/epitope-assessment.md)
3. **Choose evidence that can change the decision.** Identify what the structure already shows, what a calculation could distinguish, and what requires measurement. In the 1RSU example, two confident predictions can place a peptide on different faces. Align on streptavidin and inspect which footprint overlaps the tag pocket. Pocket overlap supports a site hypothesis. Direct binding and competition each need an appropriate readout. [Worked pocket comparison](skills/binder-hotspot-selection/references/pocket-state-comparison.md)
4. **Explain the recommendation.** Say which hypothesis or candidate to carry forward for the stated purpose, why, the most important uncertainty and what would change that judgment. Distinguish a measured result from a prediction, and account for shared model families when assessing apparent agreement. For planned experiments, connect each control to the alternative explanation it addresses. [Experimental handoff](README.md#before-wet-lab-work)

For a planning question, deliver the scientific rationale with the information available. When the user wants scripts, use the tool names, environments and paths they have given in conversation. A saved profile can carry those details across jobs. If the agent has server access, inspect the deployment details needed for the requested step. When a path is still unknown, identify which command depends on it and continue the parts of the analysis that are supported.

## Choose a local module

| Start with | Open locally | Deliver |
| --- | --- | --- |
| A biological goal or a plausible alternative binding mode | [Binder design reasoning](skills/binder-design/SKILL.md) | A testable explanation for the intended construct, an alternative and the evidence that could distinguish them |
| Choose an epitope, compare hotspot counts or evaluate a competition claim | [Binder Hotspot Selection](skills/binder-hotspot-selection/SKILL.md) and [structural evidence](skills/protein-binder-design/GUIDE.md) | A state-specific epitope decision, the requested sites and realized footprint, and the structural or experimental evidence needed for the proposed effect |
| Decide which candidates to test | [Experimental handoff](README.md#before-wet-lab-work) and [panel review](skills/binder-gauntlet/SKILL.md) | Candidate-specific missing evidence, plausible controls and a rationale for each selection |
| A new analysis or an unfamiliar backend | [Module catalog](CATALOG.md) and [local setup](skills/setup/SKILL.md) | A matching input type, local action and runtime requirements |
| Write generation or screening scripts for a server | [Server workflow authoring](README.md#turn-a-design-rationale-into-scripts) and [profile example](examples/server-profile.json) | Map each requested stage to a scientific question and an available tool, then write the job and its candidate handoff |
| A known sequence pair for structure prediction | [ESMFold2](skills/esmfold2/SKILL.md) or [OpenDDE](skills/opendde/SKILL.md) | A prediction input, native command and chain/score handoff |
| The 1RSU pocket example | [Target preparation](skills/pdb/SKILL.md) and [workflow](skills/protein-design-workflow/SKILL.md) | The receptor, deposited sequences, predictor inputs and linked result dossier |
| An RFdiffusion3, RFD4-Proteina or BindCraft2 task | [RFdiffusion3](skills/rfdiffusion3/SKILL.md), [RFD4-Proteina](skills/rfd4-proteina/SKILL.md) or [BindCraft2](skills/bindcraft2/SKILL.md) | Native input preparation and output review for the selected method |
| Independent prediction results or candidate evidence | [Binder Gauntlet](skills/binder-gauntlet/SKILL.md) | A panel dossier with prediction conditions, sequence descriptors and unresolved checks |
| Confidence files, pose pairs or score tables | [De novo binder scoring](skills/de-novo-binder-scoring/SKILL.md) | Named metrics with units, direction, evidence class and sample identity |
| A binding assay or expression readout | [Binding characterization](skills/binding-characterization/SKILL.md) or [cell-free expression](skills/cell-free-expression/SKILL.md) | Construct, assay conditions, readout and limitations |

Resolve paths from this skill root and follow the selected card's working directory. For a CPU-only example run `python scripts/review_pocket.py --out ../1rsu-review` with a fresh output location. When writing a job, document the command, input/output mapping and follow-up review. Report which steps were prepared, tested locally or executed on the server.
