# SARS-CoV-2 Variant Calling Pipeline 🧬

---

## Vue d'ensemble

Ce pipeline bioinformatique identifie les variants génomiques du SARS-CoV-2
en comparant un échantillon de séquençage Illumina au génome de référence Wuhan-Hu-1 (NC_045512.2).

Il reproduit le type d'analyse utilisé dans les programmes de surveillance
génomique comme celui mené par l'Institut Pasteur d'Algérie (IPA),
qui a analysé 449 séquences génomiques complètes d'isolats algériens.

**Question biologique :**
> Quelles mutations différencient un isolat SARS-CoV-2 Delta (B.1.617.2)
> du génome de référence Wuhan-Hu-1 (NC_045512.2) ?

---

## Données utilisées

| Paramètre | Valeur |
|---|---|
| Échantillon | SRR15607266 |
| Variant | B.1.617.2 (Delta) |
| Instrument | Illumina MiSeq |
| Source | NCBI SRA / EBI ENA |
| Reads | 1,264,290 paires (PAIRED-END) |
| Taille téléchargée | 62.5 MB |
| Génome référence | NC_045512.2 (Wuhan-Hu-1) |
| Taille génome | 29,903 bases |

---

## Pipeline

```
Reads bruts (R1 + R2 — format FASTQ)
            ↓
      [Snippy 4.0.2]
  Alignement BWA-MEM sur référence
  + Variant Calling (détection des différences)
            ↓
    Fichiers de sortie :
    .bam .vcf .tab .txt .html
            ↓
    [Python + Pandas + Matplotlib]
    Parsing des variants
    + Statistiques
    + Visualisation
            ↓
    variants_summary.csv
    variant_map.png
```

---

## Résultats

### Résumé général

| Métrique | Valeur |
|---|---|
| Génome de référence | NC_045512.2 (29,903 bp) |
| Total variants détectés | **35** |
| SNPs (substitutions) | **32** |
| Délétions | **3** |
| Insertions | 0 |
| Outil utilisé | Snippy 4.0.2 |

### Carte des variants

![Carte des variants](results/SRR15607266/variant_map.png)

> Chaque point bleu = un SNP. Chaque triangle rouge = une délétion.  
> La zone orange = protéine Spike (positions 21,563–25,384).  
> Le variant D614G (position 23,403) est annoté.

### Variants biologiquement significatifs

| Position | REF | ALT | Type | Gène | Signification biologique |
|---|---|---|---|---|---|
| 23,403 | A | G | SNP | Spike | **D614G** — augmente fortement la transmissibilité |
| 22,028 | GAGTTCA | G | DEL | Spike | Délétion 6 bases — signature Delta |
| 21,987 | G | A | SNP | Spike | Mutation région NTD |
| 22,917 | T | G | SNP | Spike | Mutation région RBD |
| 28,247 | AGATTTC | A | DEL | N | Protéine Nucléocapside — signature Delta |
| 28,270 | TA | T | DEL | N | Protéine Nucléocapside |

### Interprétation biologique

L'analyse identifie **35 variants** par rapport au génome Wuhan-Hu-1,
cohérents avec le profil mutationnel connu du variant Delta (B.1.617.2).

Points clés :

- **D614G (pos. 23,403)** — présente dans quasiment tous les variants post-2020.
  Cette mutation dans la protéine Spike augmente significativement la transmissibilité
  en stabilisant la conformation ouverte du domaine RBD.

- **Délétion pos. 22,028** — délétion de 6 bases (GAGTTCA→G) dans le domaine NTD
  de la Spike. Signature moléculaire caractéristique du variant Delta,
  associée à l'évasion des anticorps neutralisants.

- **Délétions pos. 28,247 et 28,270** — dans la protéine N (Nucléocapside).
  Typiques du Delta, elles affectent la structure de la nucléocapside
  et peuvent interférer avec certains tests de diagnostic.

- **Densité de variants dans la Spike** — plusieurs mutations dans la région
  21,563–25,384 confirment le profil Delta et son avantage sélectif.

---

## Structure du projet

```
sars-variant-pipeline/
│
├── README.md                        ← ce fichier
│
├── scripts/
│   └── summarize_variants.py        ← parsing + visualisation Python
│
├── reads/
│   ├── SRR15607266_1.fastq.gz       ← reads R1 (téléchargés depuis ENA)
│   └── SRR15607266_2.fastq.gz       ← reads R2
│
├── reference/
│   └── reference.fasta              ← génome Wuhan-Hu-1 (NC_045512.2)
│
└── results/
    └── SRR15607266/
        ├── SRR15607266.vcf          ← tous les variants (format standard)
        ├── SRR15607266.tab          ← variants en tableau lisible
        ├── SRR15607266.txt          ← résumé général
        ├── SRR15607266.bam          ← reads alignés sur la référence
        ├── SRR15607266.html         ← rapport visuel Snippy
        ├── variants_summary.csv     ← export CSV (généré par Python)
        └── variant_map.png          ← graphique des variants
```

---

## Prérequis

- Linux ou WSL2 (Ubuntu 22.04 / 24.04)
- Miniconda ou Anaconda

---

## Installation

```bash
# 1. Cloner le dépôt
git clone https://github.com/moumouh6/sars-variant-pipeline
cd sars-variant-pipeline

# 2. Créer l'environnement conda
conda create -n sars-pipeline -c bioconda snippy fastqc fastp multiqc -y
conda activate sars-pipeline

# 3. Installer les dépendances Python
pip install pandas matplotlib
```

---

## Reproduire l'analyse — étape par étape

### Étape 1 — Télécharger les reads

```bash
wget ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR156/066/SRR15607266/SRR15607266_1.fastq.gz \
     -O reads/SRR15607266_1.fastq.gz

wget ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR156/066/SRR15607266/SRR15607266_2.fastq.gz \
     -O reads/SRR15607266_2.fastq.gz
```

### Étape 2 — Télécharger le génome de référence

```bash
wget "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_045512.2&rettype=fasta" \
     -O reference/reference.fasta
```

### Étape 3 — Lancer Snippy (alignement + variant calling)

```bash
snippy \
  --ref reference/reference.fasta \
  --R1 reads/SRR15607266_1.fastq.gz \
  --R2 reads/SRR15607266_2.fastq.gz \
  --outdir results/SRR15607266 \
  --prefix SRR15607266 \
  --cpus 2
```

### Étape 4 — Parser et visualiser les résultats

```bash
python scripts/summarize_variants.py
```

**Outputs générés :**
- `results/SRR15607266/variants_summary.csv` — tableau des variants
- `results/SRR15607266/variant_map.png` — graphique

---

## Technologies utilisées

| Outil | Version | Rôle |
|---|---|---|
| Snippy | 4.0.2 | Alignement BWA-MEM + variant calling |
| BWA-MEM | inclus dans Snippy | Alignement des reads sur la référence |
| Samtools | inclus dans Snippy | Manipulation des fichiers BAM |
| Freebayes | inclus dans Snippy | Génotypage des variants |
| Python | 3.x | Parsing + visualisation |
| Pandas | latest | Manipulation des données tabulaires |
| Matplotlib | latest | Génération des graphiques |
| Conda / Bioconda | latest | Gestion de l'environnement |

---

## Environnement reproductible

```bash
# Recréer l'environnement exact
conda env create -f environment.yml
conda activate sars-pipeline
```

`environment.yml` :
```yaml
name: sars-pipeline
channels:
  - bioconda
  - conda-forge
  - defaults
dependencies:
  - snippy=4.0.2
  - fastqc
  - fastp
  - multiqc
  - pip:
    - pandas
    - matplotlib
```

---

## Contexte scientifique

Ce projet s'inscrit dans le contexte de la surveillance génomique
du SARS-CoV-2 en Algérie :

- L'**Institut Pasteur d'Algérie (IPA)** a été désigné laboratoire national
  de référence pour la surveillance génomique du SARS-CoV-2 et a analysé
  **449 séquences génomiques complètes** d'isolats algériens.

- En février 2026, l'IPA a acquis le **séquenceur MiSeq i100 System**,
  inaugurant une nouvelle capacité de séquençage à haut débit en Algérie.

- L'IPA est partenaire du projet **PerMediNA** — initiative de médecine
  de précision pour le Maghreb, financée par le Ministère français
  des Affaires étrangères.

Le type d'analyse réalisé dans ce pipeline est directement applicable
aux données produites par ces programmes de surveillance.

---
