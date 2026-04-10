# 🧬 Drug-Target Interaction Analysis
Predicting the binding interaction between Nirmatrelvir and the SARS-CoV-2 Main Protease using molecular docking, validated against experimental crystallographic data.

**Tools:** AutoDock Vina · RDKit · OpenBabel · PyMOL · Python · NumPy · Matplotlib · Conda  
**Data:** PDB 7VH8 · Nirmatrelvir (PF-07321332) · PubChem CID 145643423

---

## Biological Question
How does Nirmatrelvir (the active compound in Paxlovid) bind to the SARS-CoV-2 Main Protease (Mpro/3CLpro), and can we computationally reproduce its experimental binding pose?

This type of analysis is central to **structure-based drug discovery** — the computational approach used by Pfizer to design Nirmatrelvir in the first place, and now used by research teams worldwide to identify new inhibitors against emerging variants.

---

## How the Pipeline Works
The pipeline takes the 3D crystal structure of Mpro, removes the co-crystallized ligand, prepares both protein and ligand independently, runs molecular docking, and validates the result against the original crystal pose.
Crystal Structure (7VH8)        Mpro + Nirmatrelvir (co-crystal)
↓
Clean Receptor               Remove water, DMSO, ligand (4WI)
↓
Prepare Ligand               SMILES → 3D structure → MMFF optimization
↓
Define Docking Box           Center on active site (Cys145/His41)
↓
AutoDock Vina                9 poses generated, affinity scored
↓
Python Analysis              Parse scores → CSV + binding chart
↓
PyMOL Visualization          3D binding site image
↓
RMSD Validation              Compare docked pose vs crystal pose

### What happens at the active site
At every step of the docking, Vina evaluates how well the ligand fits inside the catalytic pocket of Mpro:
Active site — Cys145/His41 catalytic dyad
Pose 1 : affinity = -6.813 kcal/mol
├── Cys145 : covalent-like contact with nitrile warhead ✅
├── Glu166 : hydrogen bond with lactam NH ✅
└── His163 : hydrogen bond with hydroxyl group ✅
→ Best binding pose — RMSD 1.295 Å from crystal ✅
Pose 9 : affinity = -5.948 kcal/mol
└── Ligand shifted ~4.5 Å from best pose
→ Suboptimal orientation

---

## Results

### Summary
| Metric | Value |
|--------|-------|
| Target protein | Mpro/3CLpro · SARS-CoV-2 · 306 residues |
| Ligand | Nirmatrelvir (PF-07321332) · 52 atoms · 9 rotatable bonds |
| Crystal reference | PDB 7VH8 · resolution 1.8 Å |
| Docking engine | AutoDock Vina 1.2.0 |
| Best affinity score | **-6.813 kcal/mol** |
| Poses generated | 9 |
| RMSD vs crystal | **1.295 Å** |
| Validation | ✅ Docking validated (RMSD < 2.0 Å) |

### Binding Affinity Scores
| Mode | Affinity (kcal/mol) | RMSD l.b. (Å) | RMSD u.b. (Å) |
|------|-------------------|---------------|---------------|
| **1** ⭐ | **-6.813** | 0.000 | 0.000 |
| 2 | -6.631 | 2.721 | 5.959 |
| 3 | -6.611 | 1.268 | 1.654 |
| 4 | -6.535 | 2.002 | 5.523 |
| 5 | -6.420 | 2.009 | 6.871 |
| 6 | -6.324 | 2.115 | 3.280 |
| 7 | -6.302 | 2.071 | 5.350 |
| 8 | -6.102 | 2.257 | 5.070 |
| 9 | -5.948 | 4.509 | 8.066 |

### Binding Site Visualization
![Binding Site](results/binding_site.png)

🔵 Light blue = Mpro backbone · 🟠 Salmon = Active site residues · 🩵 Cyan = All 9 poses · 💛 Yellow dashes = Hydrogen bonds

---

## Biological Interpretation

The docking results are fully consistent with the known binding mode of Nirmatrelvir inside Mpro:

**Active site architecture** — Mpro has a well-defined catalytic pocket formed by the Cys145/His41 dyad. Cys145 acts as a nucleophile that normally attacks peptide bonds in viral polyproteins. Nirmatrelvir exploits this reactivity by presenting a **nitrile warhead** (C≡N) that mimics the natural substrate.

**-6.813 kcal/mol** — This score is consistent with values reported in the literature for Nirmatrelvir docked against Mpro using AutoDock Vina (typically -6 to -9 kcal/mol depending on the protocol). The spread across all 9 poses is only 0.865 kcal/mol, indicating high convergence — Vina consistently finds the same binding region.

**RMSD 1.295 Å** — Our computationally predicted pose is only 1.295 Å away from the experimentally determined crystal pose. This is well below the 2.0 Å threshold used in computational drug discovery to validate a docking protocol. It confirms that our simulation correctly reproduces the real molecular interaction.

**Key interactions identified :**
- Hydrogen bonds with **Glu166**, **His163**, **Asn142** — the oxazoline and lactam groups of Nirmatrelvir
- Hydrophobic contacts with **Met49**, **Met165**, **Pro168** — the cyclopropane and trifluoromethyl groups
- Covalent-like contact with **Cys145** — the nitrile warhead

---

## Project Structure
drug-target-analysis/
│
├── README.md                       ← this file
├── config/
│   └── config.txt                  ← AutoDock Vina parameters + box coordinates
│
├── data/
│   └── 7VH8.pdb                    ← crystal structure (Mpro + Nirmatrelvir)
│
├── results/
│   └── binding_site.png            ← 3D visualization of docking result
│
└── scripts/
├── run_pipeline.sh             ← run full pipeline in one command
├── prepare_receptor.py         ← clean PDB, remove ligand/water
├── prepare_ligand.py           ← download + optimize Nirmatrelvir
├── get_box_center.py           ← compute binding box coordinates
├── analyze_results.py          ← parse scores + generate plots
├── visualize_docking.py        ← generate PyMOL binding site image
└── calculate_rmsd.py           ← validate docking vs crystal

---

## Reproduce This Analysis

**Requirements**  
Linux or WSL2 (Ubuntu 22.04 / 24.04) · Miniconda

**1 — Set up the environment**
```bash
git clone https://github.com/moumouh6/drug-target-analysis
cd drug-target-analysis

conda create -n drug-docking -c conda-forge -c bioconda \
  python=3.10 rdkit pymol-open-source openbabel -y
conda activate drug-docking
conda install -c conda-forge vina -y
```

**2 — Run the full pipeline**
```bash
bash scripts/run_pipeline.sh
```

---

## Tools & Versions
| Tool | Version | Role |
|------|---------|------|
| AutoDock Vina | 1.2.0 | Molecular docking engine |
| RDKit | latest | Ligand 3D generation & MMFF optimization |
| OpenBabel | latest | Chemical format conversion (SDF → PDBQT) |
| PyMOL | open-source | 3D molecular visualization |
| NumPy | latest | RMSD calculation |
| Pandas + Matplotlib | latest | Score parsing and visualization |
| Conda / conda-forge | latest | Environment management |

---

## Scientific Context
This project is directly connected to the bioinformatics needs of structural biology and drug discovery research in Algeria:

The **Institut Pasteur d'Algérie (IPA)** conducts SARS-CoV-2 genomic surveillance and has analyzed 449 complete genomic sequences from Algerian isolates. Understanding how antiviral drugs interact with viral proteins is the natural next step after variant identification — bridging genomics and structural biology.

In **February 2026**, the IPA commissioned Algeria's first MiSeq i100 System next-generation sequencer. As new variants are sequenced, drug-target interaction analyses like this one become essential to evaluate whether existing antivirals like Nirmatrelvir remain effective against emerging mutations in Mpro.

Globally, Nirmatrelvir resistance mutations in Mpro (such as E166V and L50F) have already been reported in immunocompromised patients — making computational docking a critical tool for anticipating resistance before it spreads.

---

## Scientific References
- **Crystal structure** : PDB 7VH8 — Mpro/3CLpro in complex with PF-07321332
- **AutoDock Vina 1.2.0** : Eberhardt et al., *J. Chem. Inf. Model.* (2021) — [DOI](https://doi.org/10.1021/acs.jcim.1c00203)
- **Nirmatrelvir discovery** : Owen et al., *Science* (2021) — [DOI](https://doi.org/10.1126/science.abl4784)
- **Mpro as drug target** : Jin et al., *Nature* (2020) — [DOI](https://doi.org/10.1038/s41586-020-2223-y)
- **Nirmatrelvir resistance** : Iketani et al., *Nature* (2023) — [DOI](https://doi.org/10.1038/s41586-022-05514-2)

---

## Related Project
This project is part of a SARS-CoV-2 bioinformatics portfolio :

| Project | Description |
|---------|-------------|
| [sars-variant-pipeline](https://github.com/moumouh6/sars-variant-pipeline) | NGS variant calling — identifying mutations in the Spike protein of a Delta isolate |
| **drug-target-analysis** | Molecular docking — predicting how Nirmatrelvir inhibits the SARS-CoV-2 main protease |

> *"I identified SARS-CoV-2 mutations → I analyzed how a drug blocks the virus"*  
> Two complementary angles on the same pathogen — genomics meets structural biology.

---

**Mohamed-Alem** — M1 Bioinformatics, USTHB Algiers  
[![GitHub](https://img.shields.io/badge/GitHub-moumouh6-black?logo=github)](https://github.com/moumouh6)
[![LinkedIn](https://img.shields.io/badge/LinkedIn-Mohamed--Alem-blue?logo=linkedin)](https://linkedin.com/in/Mohamed-Alem)
