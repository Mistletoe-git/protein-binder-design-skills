# Local module catalog

One installed skill contains the following **33 modules**. Open a card by its relative path. Commands in the three native method cards use that card’s directory. Other cards state their own working directory. Each card describes which steps use the packaged Python utilities and which need a provisioned scientific backend.

Start with the [binder design questions](SKILL.md#reason-through-the-design). Use the [experimental handoff](README.md#before-wet-lab-work) for a candidate decision, or the [server workflow](README.md#turn-a-design-rationale-into-scripts) to implement the selected analysis.

## Target, sequence and pocket

| Module | Work supported |
| --- | --- |
| [PDB structure preparation](skills/pdb/SKILL.md) | Extract chain B from the deposited 1RSU asymmetric unit and retain an explicit sequence/coordinate map. |
| [UniProt and coordinate cross-references](skills/uniprot/SKILL.md) | Resolve the database accession associated with a deposited construct using local PDB DBREF records or a saved UniProtKB JSON response. |
| [Binder Hotspot Selection](skills/binder-hotspot-selection/SKILL.md) | Evaluate a candidate epitope in its biological state, distinguish design, energetic and functional evidence, and reproduce a residue-level 1RSU evidence table. |
| [Structural evidence toolkit](skills/protein-binder-design/GUIDE.md) | Inspect chain identity, measure contacts and pose agreement, annotate structures and compile evidence. |
| [Foldseek](skills/foldseek/SKILL.md) | Search for structural neighbors of the prepared receptor with a local Foldseek database. |

## Method selection and design

| Module | Work supported |
| --- | --- |
| [Binder design reasoning and method selection](skills/binder-design/SKILL.md) | Decide which observation could distinguish proposed binding modes for the intended construct and choose a method that answers that question. |
| [RFdiffusion](skills/rfdiffusion/SKILL.md) | Review first-generation RFdiffusion backbone outputs and their mapping to a supplied reference. |
| [RFdiffusion3](skills/rfdiffusion3/SKILL.md) | Run the fixed Foundry input example in a provisioned environment and archive native coordinate/metadata pairs. |
| [RFD4-Proteina](skills/rfd4-proteina/SKILL.md) | Use an all-heavy-atom condition file for the fixed peptide sequence and read generated mmCIF outputs. |
| [BindCraft](skills/bindcraft/SKILL.md) | Review a first-generation BindCraft complex and identify its design and prediction stages. |
| [BindCraft2](skills/bindcraft2/SKILL.md) | Prepare receptor-only PDB input, read a native peptide campaign file and reconcile the trajectory, refolding and ranking tables. |
| [BoltzGen](skills/boltzgen/SKILL.md) | Review the coordinate, sequence and confidence artifacts belonging to a BoltzGen output sample. |
| [Germinal](skills/germinal/SKILL.md) | Review the chain assignments and residue numbering of antibody-format Germinal outputs. |
| [Mosaic](skills/mosaic/SKILL.md) | Read a completed Mosaic objective trace alongside independent evidence. |

## Sequence and structure models

| Module | Work supported |
| --- | --- |
| [ProteinMPNN](skills/proteinmpnn/SKILL.md) | Inspect sequence samples from a local ProteinMPNN FASTA, preserving full headers and multichain segments. |
| [LigandMPNN](skills/ligandmpnn/SKILL.md) | Relate a saved LigandMPNN sequence file to the chemical context of its source coordinates. |
| [SolubleMPNN](skills/solublempnn/SKILL.md) | Review sequence output produced with a soluble-protein checkpoint. |
| [AlphaFold](skills/alphafold/SKILL.md) | Prepare the paired 1RSU sequences for native AF3 and inspect existing prediction confidence. |
| [Boltz](skills/boltz/SKILL.md) | Write the native two-entity Boltz YAML for the deposited streptavidin/tag pair. |
| [Chai-1](skills/chai/SKILL.md) | Prepare typed FASTA entities for Chai and map prediction chains back to the crystallographic pair. |
| [Protenix](skills/protenix/SKILL.md) | Export an ordered two-protein native JSON input for the streptavidin/tag reference pair. |
| [ESMFold2](skills/esmfold2/SKILL.md) | Prepare a fixed known sequence pair, run the locally provisioned Biohub model and inspect predicted coordinates and confidence. |
| [OpenDDE](skills/opendde/SKILL.md) | Write a native sequence-pair input for an installed OpenDDE predictor and locate each sample’s coordinate and confidence outputs. |
| [ESM sequence and structure evidence](skills/esm/SKILL.md) | Interpret embeddings, sequence likelihoods and existing ESM structure predictions. |

## Scoring, characterization and reporting

| Module | Work supported |
| --- | --- |
| [ipSAE and directional confidence](skills/ipsae/SKILL.md) | Interpret inter-chain confidence for an explicitly ordered receptor and partner. |
| [De novo binder scoring](skills/de-novo-binder-scoring/SKILL.md) | Calculate directed confidence, protein ipSAE, LIS and iPAE, compare poses and join sample tables. |
| [Binder Gauntlet](skills/binder-gauntlet/SKILL.md) | Review independent-prediction evidence, sequence descriptors, control provenance and conflicts in one dossier. |
| [Protein quality checks](skills/protein-qc/SKILL.md) | Inspect sequence properties, interface confidence and structural agreement as separate quantities. |
| [Binding characterization](skills/binding-characterization/SKILL.md) | Review SPR and BLI observations against the construct and model of binding. |
| [Cell-free expression records](skills/cell-free-expression/SKILL.md) | Interpret an existing expression observation and relate it to the construct that was measured. |
| [Campaign records](skills/campaign-manager/SKILL.md) | Keep candidate, model run, assay and decision records joined through explicit identifiers. |

## Installation and workflow

| Module | Work supported |
| --- | --- |
| [Local setup](skills/setup/SKILL.md) | Choose an interpreter and inspect the local scientific tools available to this skill. |
| [Protein design workflow](skills/protein-design-workflow/SKILL.md) | Review a pocket through target preparation, sequence inspection, model-confidence evaluation and results reporting. |
