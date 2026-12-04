---
name: binder-design
description: Match a binder design question to the evidence that could resolve it. Use when comparing epitope hypotheses, interpreting a positive reference or choosing a method for a defined uncertainty.
---

# Choose evidence for a binder design question

Ask which binder format should recognize which target construct, in what state, and which similar interaction would be undesirable. A free affinity tag and the same tag on a fusion protein present different questions about whether the pocket is reachable.

## Choose a method for the user's target

| Starting point | Scientific question and tool role |
| --- | --- |
| A target and a desired effect | First explain the candidate epitope and the evidence for it. If the user needs new sequences, consider a design method such as BindCraft2 when the deployed method supports the requested binder format and site information. |
| Known candidate sequences | A cofold predictor such as ESMFold2 or OpenDDE can examine a pose for each actual target–candidate pair. Record whether the model family already contributed to candidate selection. |
| Predicted structures, ranked outputs or assay results | Choose the structural review, scoring readers or Binder Gauntlet according to the files available. Interpret site occupancy, model agreement and assay measurements against the stated endpoint. |

Explain what the chosen tool would resolve, which input it requires, and which observation would change the decision. The shipped RFdiffusion3 and RFD4-Proteina configurations demonstrate fixed-sequence pose tasks. The modules' examples illustrate tool roles. A new target needs its own inputs and numbering.

## Worked example

In the streptavidin case, the next step depends on what is uncertain.

| Question | What would help distinguish the possibilities? |
| --- | --- |
| Could the proposed partner reach the exposed pocket? | Inspect the pocket mouth and the approach of the whole partner in the relevant assembly. The tag in 1RSU establishes access for that peptide. For a fusion, consider where the attached protein would sit. |
| Why might an alternative pose score well? | Compare the occupied surfaces after receptor alignment. A confident pose elsewhere might explain target binding while leaving the pocket available. Record how the intended endpoint affects the choice between poses. |
| Would a positive signal establish pocket recognition? | Ask whether the signal could come from the assay surface, a tag or another face of the receptor. Connect a specificity control, blank or competition readout to the particular alternative it would address. |

Return the proposed explanation, the strongest observation supporting it, and a result that would make you reconsider. [Hotspot evidence](../binder-hotspot-selection/SKILL.md) · [Experimental handoff](../../README.md#before-wet-lab-work)

### Reproduce the 1RSU input

Run from the installed `protein-binder-design` root with a fresh output path.

```sh
python scripts/prepare_pocket.py --out ../pocket-input
```

The manifest identifies the deposited 1RSU example. For another target, use its own sequence, construct and coordinate records.

[Related guide](../rfdiffusion3/SKILL.md) · [Source and license record](../../README.md#sources-and-licensing)
