---
name: binder-hotspot-selection
description: Assess a proposed binder epitope and target hotspots using the biological assembly, local surface chemistry, published recognition evidence and measured contacts. Use to compare hotspot hypotheses, interpret model conditioning and state which claims need experiments.
---

# Binder Hotspot Selection

Start with what the binder should do on the user's construct. For example, a detection reagent intended to preserve an enzyme's activity gives you a reason to inspect accessible surfaces away from the substrate footprint. This separation is a structural hypothesis. Retained activity still needs a functional readout.

For each plausible epitope, describe its relation to the intended effect and the evidence that a binder of the intended size could reach it in the relevant state. Within a supported patch, explain each proposed anchor using its side-chain orientation, exposure, neighboring chemistry or mapped recognition evidence. If the evidence supports a region but cannot distinguish individual anchors, report the region and which observation would resolve the uncertainty. The [coordinate identity review](../protein-binder-design/references/structure-review.md) maps chains, residues and insertion codes in the user's files.

The 1RSU example asks **which feature of the biotin-binding pocket explains recognition of Strep-tag II?** The primary study identifies a particular charged contact. A search for the closest atoms or the most exposed aromatic residue would answer a different question. [Experimental study](https://doi.org/10.1006/jmbi.1996.0061)

## Which surface deserves a closer look?

The original BindCraft guide favors surface patches on secondary structure and calls out **Phe, Tyr, Trp, Ile, Leu and Met**. When inspecting a proposed site, check which way its side chain points, what packing surface surrounds it and where buried polar groups could make contacts. In 1RSU the experimental evidence identifies **Arg B84** as part of the recognition interaction. This is a reason to carry a charged residue forward even though it falls outside the shortlist. [BindCraft hotspot guidance](https://github.com/martinpacesa/BindCraft/wiki/De-novo-binder-design-with-BindCraft#target-preparation--hotspot-selection) · [1RSU study](https://doi.org/10.1006/jmbi.1996.0061)

Two plausible surface types are a stable groove that admits the partner and an exposed helix or sheet with a mixed packing surface. A protruding aromatic group is informative when contacts can extend around it. A mobile loop needs evidence for the relevant conformation. A flat, strongly charged face needs a credible polar interaction network. Use **8 to 15 Å** as an optional viewing scale to inspect a continuous surface. Report which observation favors the proposed patch and what would reverse that judgment. The five classes express an order of inspection, with no measured success rate attached. [Five surface types](references/epitope-assessment.md#read-the-surface-in-its-biological-state) · [Four physical considerations](references/epitope-assessment.md#why-aromatic-and-hydrophobic-residues-recur)

## Compare alternative hotspot hypotheses on the user's target

Give each plausible group a name and explain the biological observation it would account for. Two groups may describe different interpretations of the same patch or genuinely different epitopes. Describe which structure or measurement could distinguish them. Carry an unconditioned group through an existing comparison when one is available. If the evidence supports only one group, record why the alternatives are unresolved.

Use `scripts/review_target_sites.py` from the skill root to check the named groups against the supplied structure. Compare the requested sites with the contacts actually observed in each returned pose. Keep source residue IDs, insertion codes and model positions available to interpret discrepancies. The absence of coordinates leaves the site's status open. [Command and input example](../../README.md#use-your-own-structure)

## How many hotspots, and what should their placement explain?

A single anchor, several sites on a compact patch and an unconditioned control represent different site hypotheses. State which hypothesis each available run tested and why its sites were chosen. Confirm that the selected side chains face one accessible three-dimensional patch, even when they are far apart in sequence. Compare the observed footprints at a matched sampling budget. [Count comparisons and readouts](references/epitope-assessment.md#how-many-hotspots-describe-the-hypothesis)

In original RFdiffusion a site list conditions placement. In first-generation BindCraft it contributes to a composite objective, and a pose can drift toward another surface. Record the actual contacts before interpreting either result. [Model-specific evidence](references/epitope-assessment.md#compare-existing-model-runs)

For a claim about competition, report **where the binder anchors** and **what space its bound body occupies**. An adjacent anchor can support an overhanging pose or leave the neighboring pocket open. Fit the shared target first, then inspect the two occupants in that fixed frame. The Strep-tag II and biotin structures illustrate shared occupancy at one streptavidin pocket. Report the required competition readout alongside the structural observation. [Worked same-pocket comparison](references/epitope-assessment.md#separate-pocket-occupancy-from-function)

## Decide what the evidence supports

1. **Define the epitope.** Identify the target construct, partner, biological state and outcome of interest. Describe the region a binder could occupy, the evidence that it is relevant and whether it is accessible in the intended assembly. If the pocket is known only from an isolated chain or bound state, identify the missing comparison.
2. **Name the type of hotspot.** A **design hotspot** is a site supplied to a model as a spatial cue. An **energetic hotspot** has evidence that changing the residue changes binding free energy. A **functional hotspot** has evidence linking the residue or region to a particular biological endpoint. A contact annotation records what was observed in one structure. Label an inference when a site has evidence for only one of these roles.
3. **Examine the three-dimensional neighborhood.** For each proposed site, inspect side-chain orientation, steric access, hydrophobic packing and possible polar partners. Compare the available states or conformers. Identify a plausible alternative interpretation, such as a hydrophobic patch exposed only by removing another chain. The [surface and evidence guide](references/epitope-assessment.md) covers pockets, flat surfaces, protruding aromatics, flexible loops and charged regions.
4. **Resolve residue identity and check the footprint.** State model, author chain, residue name, number and insertion code. For a model input, also record any renumbering. In a returned pose, inspect the residues actually contacted. For an existing comparison of conditioning choices, retain controls, sample counts and evidence of off-site poses. [Model comparisons](references/epitope-assessment.md#compare-existing-model-runs)
5. **Deliver a decision.** Say which patch or annotation you would carry forward for the stated purpose, which you would use as a comparator or defer, why, and what evidence could change that decision. Use one row per region or site. Keep contact geometry, energetic evidence and the functional endpoint in separately labeled fields.

| Region or site | Structural state and access | Observed contact or other evidence | Supported interpretation | Open question or resolving observation |
| --- | --- | --- | --- | --- |
| 1RSU pocket, Arg B84 | Peptide-bound asymmetric unit | NH1 to Glu P8 OE1, 2.950 Å, with recognition evidence in the paper | Carry as a literature-supported pocket annotation | How much does B84 contribute to affinity in matched constructs? |
| Same pocket, Ser B27 | Same model and chains. The terminal Lys P9 has weak electron density. | OG to Lys P9 CB, 2.608 Å | Keep as a geometric comparator. CB is a carbon atom. | How reliably is the terminal side chain positioned? This atom pair cannot establish a conventional hydrogen bond. |

## Run the worked case

From the installed **skill root**, run the following in an environment with Biopython and NumPy. Use a fresh output directory.

```sh
python scripts/review_pocket.py --geometry --out ../1rsu-hotspot-review
```

Open `../1rsu-hotspot-review/hotspot-evidence.md` for the two atom pairs, evidence limits and source digests. The index links the underlying contact table. For an existing 1RSU complex review, [pocket_evidence.py](scripts/pocket_evidence.py) can write the table directly. For solvent-accessible area, residue-neighborhood CSVs and an editable PyMOL view, follow the [coordinate and rendering walkthrough](../protein-binder-design/references/hotspot-selection.md). To interpret a proposed assay or competition claim, use the [experimental handoff](../../README.md#before-wet-lab-work).

Open `../1rsu-hotspot-review/pocket-overlap.json` for the separate receptor-aligned comparison with biotin in 1STP. The file records the receptor fit and distances between the two alternative occupants. You can also run the fixed-case [pocket comparison script](scripts/compare_pocket_states.py) on its own with NumPy. [Method and coordinate sources](references/pocket-state-comparison.md)
