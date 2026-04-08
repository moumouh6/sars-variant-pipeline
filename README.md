# 🧬 SARS-CoV-2 Variant Calling Pipeline

> Identifying genomic mutations in a Delta isolate vs. the Wuhan-Hu-1 reference genome using a reproducible NGS pipeline.

**Tools:** Snippy · BWA-MEM · Freebayes · Python · Pandas · Matplotlib · Conda  
**Data:** SRR15607266 (Delta B.1.617.2) · Illumina MiSeq · NCBI SRA  

---

## Biological Question

> Which mutations differentiate a SARS-CoV-2 Delta isolate (B.1.617.2)
> from the original Wuhan-Hu-1 reference genome (NC_045512.2)?

This type of analysis is used in genomic surveillance programs such as the one
conducted by the **Institut Pasteur d'Algérie (IPA)**, which has analyzed
449 complete genomic sequences from Algerian isolates.

---

## How the Pipeline Works

The pipeline takes raw Illumina sequencing reads and compares them to the reference genome to find every position where the sample differs — these differences are called **variants**.

```
Raw Reads (R1 + R2)          1,264,290 paired-end reads
        ↓
   BWA-MEM Alignment         Each read mapped to its position on NC_045512.2
        ↓
   BAM file                  Stack of aligned reads at every genome position
        ↓
   Freebayes Genotyping       Position-by-position comparison vs. reference
        ↓
   VCF / TAB output          List of confirmed variants with quality scores
        ↓
   Python Script              Parsing + statistics + visualization
        ↓
   CSV + PNG                 variants_summary.csv · variant_map.png
```

### What happens at each position

At every base of the 29,903 bp genome, Freebayes counts how many reads
agree with the reference and how many disagree:

```
Position 23,403 — Reference: A
  ├── 2,944 reads say: G  (100%) ← variant confirmed
  └──     0 reads say: A  (  0%)
  → SNP called: A → G  (D614G mutation)

Position 15,000 — Reference: C
  ├── 1,998 reads say: C  (99.9%) ← matches reference
  └──     2 reads say: T  ( 0.1%) ← sequencing error
  → No variant called
```

---

## Results

### Summary

| Metric | Value |
|---|---|
| Reference genome | NC_045512.2 · Wuhan-Hu-1 · 29,903 bp |
| Sample | SRR15607266 · Delta B.1.617.2 |
| Total reads | 1,264,290 pairs |
| Tool | Snippy 4.0.2 |
| **Total variants** | **35** |
| SNPs | 32 |
| Deletions | 3 |
| Insertions | 0 |

### Variant Map

![Variant Map](results/SRR15607266/variant_map.png)

> 🔵 Blue dots = SNPs (32) · 🔴 Red triangles = Deletions (3)  
> 🟡 Orange region = Spike protein (positions 21,563–25,384)

### Key Variants

| Position | REF | ALT | Type | Gene | Biological Significance |
|---|---|---|---|---|---|
| 23,403 | A | G | SNP | Spike | **D614G** — increases transmissibility in all post-2020 variants |
| 22,028 | GAGTTCA | G | DEL | Spike NTD | 6 bp deletion — **Delta signature**, antibody evasion |
| 23,604 | C | G | SNP | Spike RBD | **P681R** — enhances cell fusion, Delta hallmark |
| 21,987 | G | A | SNP | Spike NTD | NTD region mutation |
| 28,247 | AGATTTC | A | DEL | N protein | Nucleocapsid — **Delta signature** |
| 28,270 | TA | T | DEL | N protein | Nucleocapsid deletion |

### Biological Interpretation

The 35 variants identified are fully consistent with the known mutational
profile of the **Delta variant (B.1.617.2)**:

- **D614G (pos. 23,403)** — Universal in all post-2020 variants. Stabilizes
  the open conformation of the RBD domain, significantly increasing
  ACE2 receptor binding and viral transmissibility.

- **6 bp deletion at pos. 22,028** — In the NTD domain of the Spike protein.
  A molecular signature of Delta, associated with evasion of class 1/2
  neutralizing antibodies.

- **P681R (pos. 23,604)** — At the furin cleavage site of Spike.
  Enhances proteolytic processing and membrane fusion efficiency —
  a key driver of Delta's increased pathogenicity.

- **Deletions at pos. 28,247 and 28,270** — In the N (Nucleocapsid) protein.
  Delta signatures that can interfere with some diagnostic assays.

---

## Project Structure

```
sars-variant-pipeline/
│
├── README.md                          ← this file
├── environment.yml                    ← reproducible conda environment
│
├── scripts/
│   └── summarize_variants.py          ← variant parsing + visualization
│
├── reads/                             ← raw reads (not tracked by git)
│   ├── SRR15607266_1.fastq.gz
│   └── SRR15607266_2.fastq.gz
│
├── reference/                         ← reference genome (not tracked)
│   └── reference.fasta
│
└── results/
    └── SRR15607266/
        ├── SRR15607266.vcf            ← all variants (standard VCF format)
        ├── SRR15607266.tab            ← human-readable variant table
        ├── SRR15607266.txt            ← Snippy summary report
        ├── SRR15607266.bam            ← aligned reads
        ├── SRR15607266.html           ← Snippy visual report
        ├── variants_summary.csv       ← parsed CSV output
        └── variant_map.png            ← variant visualization
```

---

## Reproduce This Analysis

### Requirements

- Linux or WSL2 (Ubuntu 22.04 / 24.04)
- Miniconda

### 1 — Set up the environment

```bash
git clone https://github.com/moumouh6/sars-variant-pipeline
cd sars-variant-pipeline

conda env create -f environment.yml
conda activate sars-pipeline
pip install pandas matplotlib
```

### 2 — Download the data

```bash
# Reference genome (Wuhan-Hu-1)
wget "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_045512.2&rettype=fasta" \
     -O reference/reference.fasta

# Raw reads from EBI ENA
wget ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR156/066/SRR15607266/SRR15607266_1.fastq.gz \
     -O reads/SRR15607266_1.fastq.gz

wget ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR156/066/SRR15607266/SRR15607266_2.fastq.gz \
     -O reads/SRR15607266_2.fastq.gz
```

### 3 — Run Snippy

```bash
snippy \
  --ref reference/reference.fasta \
  --R1 reads/SRR15607266_1.fastq.gz \
  --R2 reads/SRR15607266_2.fastq.gz \
  --outdir results/SRR15607266 \
  --prefix SRR15607266 \
  --cpus 2
```

### 4 — Parse and visualize

```bash
python scripts/summarize_variants.py
```

---

##  Tools & Versions

| Tool | Version | Role |
|---|---|---|
| Snippy | 4.0.2 | Pipeline wrapper — alignment + variant calling |
| BWA-MEM | bundled | Read alignment to reference genome |
| Freebayes | bundled | Bayesian variant genotyping |
| Samtools | bundled | BAM file processing |
| Python | 3.x | Result parsing and visualization |
| Pandas | latest | Tabular data manipulation |
| Matplotlib | latest | Plot generation |
| Conda / Bioconda | latest | Environment management |

---

## Scientific Context

This pipeline reproduces the core analysis used in SARS-CoV-2 genomic
surveillance programs in Algeria:

- The **Institut Pasteur d'Algérie (IPA)** is the national reference laboratory
  for SARS-CoV-2 genomic surveillance and has analyzed **449 complete genomic
  sequences** from Algerian isolates using bioinformatics tools.

- In February 2026, the IPA commissioned Algeria's first **MiSeq i100 System**
  next-generation sequencer, opening new capacity for genomic data production
  that requires exactly this type of bioinformatics analysis.

- The IPA is a partner in **PerMediNA** — a precision medicine initiative
  for the Maghreb region funded by the French Ministry of Foreign Affairs.

