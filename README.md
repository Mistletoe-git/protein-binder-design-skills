# protein-binder-design-skills

This skill helps you **design and evaluate protein binders** with an AI agent. Start with your target and what you want the binder to do. The agent helps you compare potential epitopes and hotspots, choose methods for generating and screening candidates, and identify experiments that could test the proposed binding mode and function. You can then work with the agent to turn your design plan into scripts for the tools on your server. The [catalog](CATALOG.md) contains 33 local modules.

![Strep-tag II bound in the biotin-binding pocket of streptavidin](docs/1rsu-pocket.png)

The worked example uses the **streptavidin–Strep-tag II complex (PDB 1RSU)**. Eight of the ten deposited tag residues have coordinates, providing an experimental reference for the contact analysis below. [Structure](https://www.rcsb.org/structure/1RSU) · [Experimental study](https://doi.org/10.1006/jmbi.1996.0061)

## Start with a design question

### Bring your own target

> My target is [protein name and organism, accession, or attached file]. I want a binder that detects my purified enzyme while preserving its activity. Which surface would you consider, why does it fit that purpose, and what would make you choose a different one? Explain which residues, if any, have enough evidence to propose as hotspots. Then tell me which tools would help generate candidates or screen the ones I already have.

You can start with the intended effect in ordinary language. If the target is ambiguous, the agent asks for the identifying detail it needs. It can use a matching public structure or your own construct, coordinates and annotations. With the target identified, it should compare possible epitopes against the goal and cite the evidence behind any residue assignment. With only a sequence or functional description, it can explain a site hypothesis and the missing evidence. A saved server profile is optional for this discussion. [Own-target workflow](SKILL.md#start-with-the-users-target) · [Hotspot reasoning](skills/binder-hotspot-selection/SKILL.md)

#### Use your own structure

> Here is my target structure. I want to detect the folded protein while preserving its activity. Identify the relevant construct and chain from the file. Compare the surfaces supported by the available evidence. For each plausible site, explain why it fits the goal, how its proposed anchors map to the structure, and which observation would favor a different site. Record alternative hotspot groups separately. If the structure leaves the active site or chain identity uncertain, tell me what you need to resolve it.
>
> I also have a FASTA sequence for an existing candidate. Use the predictor available on my server to write its cofold job. Save the original residue numbering alongside the prediction input. For any returned structures and scores, explain which site they support, what is still uncertain and which measurements would establish binding and retained activity.

The agent can record several site hypotheses and check their residue identities against your PDB or mmCIF. For a known candidate, the job writer reads the selected target chain and partner FASTA, selects a compatible deployed predictor, and writes the native input and shell script. Existing candidate panels can go directly to evidence review. The bundled **new-sequence generation** job is a worked 1RSU example selected with `--demo-1rsu`. The repository does not provide an automatic new-sequence generator for arbitrary targets. [Method selection](skills/binder-design/SKILL.md)

From the skill root, `python scripts/review_target_sites.py --help` shows how to check named groups of residues in a PDB or mmCIF model. The hypotheses file contains a `purpose` and a `hypotheses` list. Each group has a `name`, a `rationale` and `sites` with the author chain, residue number and optional insertion code and residue name. For an existing partner sequence, `python scripts/write_server_task.py --help` lists the inputs for the cofold job. Supply the study’s target structure, author chain, partner FASTA and deployment profile.

### Worked example with 1RSU

> I want a peptide that recognizes the streptavidin pocket occupied by Strep-tag II. What makes that pocket a plausible epitope? If two candidates both look convincing but sit on different faces, which would you take forward for this purpose, and what evidence would change your mind?

For this example, the decision turns on three questions.

- **Why this site?** The deposited tag establishes that a peptide can enter the pocket. The original study assigns a recognition role to the interaction between streptavidin Arg B84 and the tag's glutamate. A shorter distance elsewhere in the structure involves a carbon atom on the tag's poorly resolved terminal lysine. Ranking contacts by distance would miss that distinction. [Pocket evidence](skills/binder-hotspot-selection/SKILL.md)
- **What would distinguish the candidates?** Align the predicted complexes on streptavidin and compare the surfaces each peptide occupies. A reproducible pose on another face is an alternative binding hypothesis. For a pocket-specific design, prioritize the candidate with evidence for the intended footprint and explain how much that judgment depends on the predictor. [Candidate evidence](skills/binder-gauntlet/SKILL.md)
- **What remains open?** A direct binding measurement can establish association with streptavidin. A claim of competition with biotin calls for a competition readout and an assay setup that leaves the pocket accessible. The known tag provides a positive control. [Experimental handoff](#before-wet-lab-work)

You can have this discussion before choosing software or accessing a server.

## Install by giving your agent this repository URL

Copy the URL of this repository from your browser and paste it into **Codex, Claude Code, DeepSeek Harness or another coding agent** with this request:

> Install the Protein Binder Design skill from https://github.com/Mistletoe-git/protein-binder-design-skills into this project for the harness we are using. Follow INSTALL.md, verify the single installed skill and run its offline 1RSU example.

The agent needs access to that URL for the initial download, a shell, Python 3.10+ and write access to the project's skills directory. The repository contains the method cards, Python scripts, demonstration data, references and license notices. Installation makes a local copy of this repository's packaged files. The three upstream skill projects are attribution sources and have **no installation or runtime fetch step**. [Installation instructions for agents](INSTALL.md)

### Install from a local clone or ZIP

Run one of the following from the directory containing this README. Use an absolute path for your project. For a personal installation remove `--project` and its argument.

| Host | Install into a project |
| --- | --- |
| Codex | `python tools/install_skill.py --agent codex --project "/path/to/project"` |
| Claude Code | `python tools/install_skill.py --agent claude-code --project "/path/to/project"` |
| DeepSeek Harness | `python tools/install_skill.py --agent deepseek-harness --project "/path/to/project"` |
| OpenCode | `python tools/install_skill.py --agent opencode --project "/path/to/project"` |
| Another harness | `python tools/install_skill.py --dest "/path/to/its/skills"` |

The installer prints the path to **one directory**, `protein-binder-design/`. The host reads its top-level `SKILL.md`, and all tool cards live underneath it. The same installer works offline from an extracted ZIP. A project using DeepSeek as the model inside Claude Code uses the Claude Code path. [Host paths and installation procedure](INSTALL.md)

## Turn a design rationale into scripts

When you want scripts, describe your tools and paths in the same conversation. You can also give the agent an existing profile or ask it to check the relevant paths on a connected server. In this example, author chain B is streptavidin and chain P is the tag. [1RSU structure and chain identities](https://www.rcsb.org/structure/1RSU)

> I want to test short peptides for the Strep-tag II pocket in 1RSU. We have BindCraft2 for generation and OpenDDE for a second prediction. Use the server paths I gave you earlier, or read my `server-profile.json` if I've saved one. Write two editable scripts in my project and tell me how to run them in order.
>
> 1. **Generate.** Write `generation/run.sh` using my executable, working directory and weight settings. If BindCraft2 is available, start from the bundled streptavidin pocket design example. Have the script write `candidates.tsv` with each retained peptide's original ID, actual sequence, structure path and source run. If the run retains zero candidates, report that outcome.
> 2. **Screen.** Write `screening/run.sh` to read that table. For every candidate, build a predictor input from its exported sequence and the same streptavidin construct. Use a deployed predictor such as ESMFold2 or OpenDDE, and record whether its model family was already used during selection. Align the predicted complexes on streptavidin, check where each peptide contacts the pocket, and flag conflicting poses, duplicate sequences and missing results. Keep Strep-tag II as a separate control.
> 3. **Prepare the experimental handoff.** Have the screening script write a shortlist and `validation.md`. For each candidate, give a reason to advance or hold it, cite the supporting result, and list the most important missing check. Tell me which checks I can complete before ordering and which questions require a measurement.
>
> If only predictors are available, write the screening script for an existing candidate table and tell me which generator entry or candidate files you need. If I have generated structures but lack a second predictor, review the available structures and flag the missing independent prediction.

### Before wet-lab work

| When | Questions the report should answer for this pocket |
| --- | --- |
| Before ordering peptides | Do the IDs and sequences match the generator's output? Is the pocket accessible in the intended streptavidin assembly? Does the pose recur across samples or a held-out predictor? Flag potential solubility issues and identify shortlisted peptides with distinct sequences or poses. |
| When planning the first measurements | How will peptide identity and purity be confirmed? Which direct binding readout will use Strep-tag II as a positive control, an unrelated peptide as a specificity control, and a blank? Will the capture chemistry leave the biotin pocket accessible? If the claim is competition with biotin, which competition measurement will test it? |

For each recovered peptide, give the cofold writer the target coordinates, selected chain and a FASTA file containing that candidate's sequence. It prepares ESMFold2 or OpenDDE input without edits to a template. Keep the original candidate ID with its job and prediction samples. Once those records are mapped into `panel.json`, candidate review produces `panel/dossier.md`, `panel/checks.csv` and `validation.md`. [Panel format and outputs](skills/binder-gauntlet/references/panel-format.md)

## Run the pocket example

From the repository root or the installed directory, choose a new output location:

```sh
python scripts/review_pocket.py --out ../1rsu-review
```

Open **`../1rsu-review/index.md`**. The standard-library example writes the deposited sequences, an isolated receptor, four predictor input formats and sequence descriptors. It computes DigBioLab-derived metrics from a labeled synthetic confidence matrix. The Gauntlet review imports that score table using the case, sample and protocol identities. Its dossier shows which measurements are present and which checks still lack evidence.

To include distances measured on the **experimental coordinates**, use a Python environment with Biopython and NumPy:

```sh
python scripts/review_pocket.py --geometry --out ../1rsu-with-contacts
```

For model 1, the 5 Å analysis finds **38 contacting residue pairs and 391 heavy-atom pairs** between B and P. The closest modeled atom pair is 2.608 Å apart. The literature-mapped Arg B84–Glu P8 pair is 2.950 Å apart. These distances and the synthetic confidence values have separate labels in the dossier. [Contact definition](skills/protein-binder-design/references/interface-contacts.md) · [Hotspot evidence](skills/binder-hotspot-selection/SKILL.md)

The same command writes `pocket-overlap.json`. It fits the streptavidin core in 1RSU to the biotin-bound reference 1STP and finds **34 peptide–biotin heavy-atom pairs closer than 2.0 Å** across the aligned structures. This is a geometric check that the two experimental poses use the same pocket on one subunit. Both coordinate inputs ship with the skill. [Reproduce the comparison](skills/binder-hotspot-selection/references/pocket-state-comparison.md)

## What ships

| Part | Local capability |
| --- | --- |
| 24 Adaptyv-organized modules | Target preparation, sequence and structure inputs, tool-specific guides, existing-result review, QC and assay interpretation. Includes local UniProt cross-reference and MPNN sample readers, and two complete upstream reference guides. Each card identifies the supported task. [Module map](CATALOG.md) |
| Structural evidence and Binder Hotspot Selection | Assess the epitope in its biological state, inspect pocket geometry and chemistry, and distinguish model-conditioning sites from energetic and functional evidence. The 1RSU geometry workflow writes `hotspot-evidence.md` with measured atom pairs, sources and open questions. Includes Python utilities for structure inspection and optional PyMOL views. [Hotspot guide](skills/binder-hotspot-selection/SKILL.md) · [Structural toolkit](skills/protein-binder-design/GUIDE.md) |
| ESMFold2 and OpenDDE | Prepare a two-protein prediction from your target chain and an existing candidate sequence. The job records author residue numbers, insertion codes, model positions and input provenance. Both tools also have a worked pocket example. [ESMFold2](skills/esmfold2/SKILL.md) · [OpenDDE](skills/opendde/SKILL.md) |
| Three native design method modules | 1RSU configurations, matching coordinates, native invocation instructions and output parsers. RFdiffusion3 and RFD4-Proteina use fixed-sequence peptide examples. BindCraft2 has a separate one-trajectory, 12-residue peptide example. [RFdiffusion3](skills/rfdiffusion3/SKILL.md) · [RFD4-Proteina](skills/rfd4-proteina/SKILL.md) · [BindCraft2](skills/bindcraft2/SKILL.md) |
| Binder Gauntlet | Independent-prediction evidence, control and sample mapping, sequence developability descriptors, a machine-readable observations table and an English dossier. Accepts local contact, pose and score outputs. [Panel review](skills/binder-gauntlet/SKILL.md) |
| De novo binder scoring | Directed mean PAE, iPAE, LIS, protein ipSAE, source-reported AF3 confidence, receptor-aligned partner RMSD and sample-keyed score joins. [Scoring commands](skills/de-novo-binder-scoring/SKILL.md) |

**Runtime requirements.** Python 3.10+ suffices for installation, preparation and the default pocket review. Geometry uses Biopython and NumPy. RFD4 native mmCIF import uses Gemmi, with a Zstandard reader when needed. Inference requires the selected backend, its compatible weights and hardware. Foldseek searches require a local Foldseek binary and database. [Runtime guide](skills/protein-binder-design/references/tools.md)

## Use with a coding agent

Invoke the installed `protein-binder-design` skill with your host's skill selector. Example requests:

- “Prepare the bundled 1RSU input for Chai and Boltz. Show which peptide residues have experimental coordinates.”
- “Review my streptavidin runs with one, several or no specified hotspots. Show which surfaces each group contacted in the predicted structures, and what I would need to measure before claiming competition with biotin.”
- “Open the RFD4-Proteina card. Explain how the local condition indices map to the author chain and residue numbers.”
- “Review this BindCraft2 results directory. Show which trajectory appears in each stage and keep the original scores.”
- “Import my saved confidence matrix into the Gauntlet review and tell me which independent checks still lack evidence.”

The same commands run directly in a terminal. Use the [full local catalog](CATALOG.md) to find each tool and its working directory.

## Optional server profile for repeat jobs

If several jobs share the same deployment, the agent can save your natural-language description in `server-profile.json`. The bundled `write_server_task.py` command reads this file through `--profile`. Either prompt below gives the agent the information it needs to prepare it. [Example profile](examples/server-profile.json)

### When you already know the paths

> I'm working from my laptop. Use the installed protein-binder-design skill to write `server-profile.json` in my current project for these two tools on my Linux server.
>
> - **OpenDDE** — My checkout is `/srv/src/OpenDDE`. I launch `runner/batch_inference.py` there with `/opt/envs/opendde/bin/python`. My data root is `/srv/model-data/opendde` and the checkpoint is `checkpoint/opendde_v2.pt` under that root.
> - **ESMFold2** — My checkout is `/srv/src/esm`, my interpreter is `/opt/envs/esm/bin/python`, and my model snapshot is `/srv/weights/esmfold2`. It contains `model.safetensors.index.json` and `ccd.pkl`.
>
> Turn those paths into a profile using the bundled template. Keep the OpenDDE interpreter and script as separate command tokens. Validate the saved file with the skill's `tools/server_profile.py`, give me its location and mark the server paths as supplied by me.

The validator can check the JSON structure on your laptop. Filesystem checks belong on the machine that hosts those paths.

### When the agent is connected to the server

> You're in my project on the Linux server. Build `server-profile.json` from the tools you find. My environments are under `/opt/envs`, source checkouts under `/srv/src`, and model files under `/srv/weights` and `/srv/model-data`.
>
> Start with the skill's `tools/server_profile.py discover --out discovered-tools.json` to generate a draft. Pass the relevant environment `bin` directories with repeated `--bin-dir` options. If ESMFold2 is installed, use its environment's Python to inspect that package. Check the actual launchers and working directories, including tools launched from a Python source file. Record the weight directories in the appropriate runtime settings and individual checkpoint files under `files`. List any paths you could not confirm.
>
> Save the file in my current project. Run the skill's `tools/server_profile.py` on it with `--check-local --json` and tell me which executables, directories and named files were found. A path check is sufficient for this inventory.

## Sources and licensing

| Project | Contribution and source |
| --- | --- |
| Adaptyv protein-design-skills | Module organization and selected reference guides. [Source](https://github.com/adaptyvbio/protein-design-skills) · [Bundled license](skills/_shared/adaptyv-LICENSE.txt) |
| Anthropic Binder Gauntlet | Sequence profiler, review rubric, dossier template and interpretation guidance. [Source](https://github.com/anthropics/life-sciences) · [License and attribution](skills/binder-gauntlet/THIRD-PARTY-NOTICES.md) |
| DigBioLab de_novo_binder_scoring | Confidence calculations and reference methods for existing output. [Source](https://github.com/DigBioLab/de_novo_binder_scoring) · [Implementation credits](skills/de-novo-binder-scoring/third_party/NOTICE.md) |
| Biohub ESM | Local ESMFold2 model API, checkpoint, paper and confidence outputs. [Tool and sources](skills/esmfold2/SKILL.md) |
| Aureka Research OpenDDE | Native prediction input, server CLI, writer, model generations, weight licenses and technical report. [Sources](skills/opendde/references/sources.md) |
| RosettaCommons Foundry | RFdiffusion3 native input and output contracts. [Source and publication](skills/rfdiffusion3/references/sources.md) |
| RosettaCommons RFD4-Proteina | Condition specifications, coordinate provenance and method preprint. [Source and publication](skills/rfd4-proteina/references/formats-and-sources.md) |
| PacesaLab BindCraft2 | Campaign configuration, stage tables and software citation. The card distinguishes the BindCraft2 software record from the first-generation BindCraft paper. [Source and citation](skills/bindcraft2/references/sources.md) |

Original code and documentation are available under the MIT license. Redistributed materials retain their upstream notices. The 1RSU and 1STP experimental coordinates are available under CC0. [MIT license](LICENSE) · [Coordinate data credits](skills/protein-binder-design/third_party/DATA-NOTICE.md) · [1STP reference](skills/binder-hotspot-selection/references/pocket-state-comparison.md)

This skill was created with assistance from Codex (GPT-6.2 Astra).

