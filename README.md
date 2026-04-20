# 🧬 NGS RNA-seq Upstream Processing Pipeline

![Pipeline Status](https://img.shields.io/badge/Pipeline-Passing-brightgreen)
![STAR](https://img.shields.io/badge/Aligner-STAR%202.7.10-blue)
![License](https://img.shields.io/badge/License-MIT-yellow)
![Platform](https://img.shields.io/badge/Platform-Linux%20%7C%20HPC-lightgrey)

A production-ready upstream RNA-seq processing pipeline covering raw read QC, adapter trimming, splice-aware alignment to GRCh38, and read quantification. Built for the **Himes et al. 2014** dataset (GSE52778 / SRP033351) — human airway smooth muscle (HASM) cells treated with dexamethasone.

> **Downstream DESeq2 differential expression analysis** of this dataset lives in the companion repo: [`bulk-rnaseq-deseq2-analysis`](https://github.com/Dr-SS03/bulk-rnaseq-deseq2-analysis)

---

## 📋 Dataset

| Field | Value |
|---|---|
| **GEO Accession** | [GSE52778](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778) |
| **SRA Project** | [SRP033351](https://www.ncbi.nlm.nih.gov/sra?term=SRP033351) |
| **Publication** | [Himes et al. 2014, PLoS One](https://doi.org/10.1371/journal.pone.0099625) |
| **Organism** | *Homo sapiens* |
| **Tissue** | Human Airway Smooth Muscle (HASM) cells |
| **Design** | 4 cell lines × 2 conditions (untreated vs dexamethasone), paired-end reads |
| **Samples** | 8 (SRR1039508 – SRR1039515) |

---

## 🔄 Pipeline Workflow

```
Raw FASTQ (SRA Download)
        │
        ▼
  ┌─────────────┐
  │   FastQC    │  ← Per-sample quality metrics
  └─────────────┘
        │
        ▼
  ┌─────────────┐
  │    fastp    │  ← Adapter trimming, quality filtering
  └─────────────┘
        │
        ▼
  ┌─────────────────────────────┐
  │  STAR (2-pass alignment)    │  ← Splice-aware mapping to GRCh38
  └─────────────────────────────┘
        │
        ├──── BAM files (coordinate-sorted + indexed)
        │
        ▼
  ┌──────────────────┐
  │  featureCounts   │  ← Gene-level read quantification (GENCODE v38)
  └──────────────────┘
        │
        ▼
  ┌─────────────┐
  │   MultiQC   │  ← Aggregated QC report across all samples
  └─────────────┘
        │
        ▼
  Count Matrix (gene × sample)
  → Input for DESeq2 downstream analysis
```

---

## 🛠️ Tools & Versions

| Tool | Version | Purpose |
|---|---|---|
| [SRA Toolkit](https://github.com/ncbi/sra-tools) | 3.0+ | Download raw reads from NCBI SRA |
| [FastQC](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/) | 0.12+ | Per-sample read quality assessment |
| [fastp](https://github.com/OpenGene/fastp) | 0.23+ | Adapter trimming & quality filtering |
| [STAR](https://github.com/alexdobin/STAR) | 2.7.10+ | Splice-aware RNA-seq alignment |
| [SAMtools](http://www.htslib.org/) | 1.17+ | BAM sorting, indexing, flagstat |
| [featureCounts](https://subread.sourceforge.net/) | 2.0+ | Gene-level read quantification |
| [MultiQC](https://multiqc.info/) | 1.15+ | Aggregated QC report |

---

## 📁 Repository Structure

```
ngs-rnaseq-pipeline/
├── README.md
├── .gitignore
├── environment.yml              # Conda environment specification
├── config/
│   └── config.sh                # All pipeline parameters in one place
├── scripts/
│   ├── 00_setup_directories.sh  # Create output directory structure
│   ├── 01_download_sra.sh       # Fetch FASTQ from NCBI SRA
│   ├── 02_fastqc.sh             # Raw read quality control
│   ├── 03_fastp_trimming.sh     # Adapter trimming & filtering
│   ├── 04_star_genome_index.sh  # Build STAR genome index
│   ├── 05_star_alignment.sh     # 2-pass STAR alignment
│   ├── 06_featurecounts.sh      # Read quantification
│   └── 07_multiqc.sh            # Aggregate QC report
├── R/
│   └── count_matrix_qc.R        # Count matrix inspection & sample correlation
└── reference/                   # (not tracked) genome + GTF files go here
```

---

## 🚀 Quick Start

### 1. Clone the repository

```bash
git clone https://github.com/Dr-SS03/ngs-rnaseq-pipeline.git
cd ngs-rnaseq-pipeline
```

### 2. Set up the conda environment

```bash
conda env create -f environment.yml
conda activate rnaseq-pipeline
```

### 3. Download reference genome (GRCh38 + GENCODE v38 GTF)

```bash
# Genome FASTA
wget https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_38/GRCh38.primary_assembly.genome.fa.gz \
     -P reference/GRCh38/

# Annotation GTF
wget https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_38/gencode.v38.annotation.gtf.gz \
     -P reference/GRCh38/

gunzip reference/GRCh38/*.gz
```

### 4. Edit the config file

Open `config/config.sh` and update `BASE_DIR` to your working directory path.

### 5. Run the pipeline end-to-end

```bash
bash scripts/00_setup_directories.sh
bash scripts/01_download_sra.sh
bash scripts/02_fastqc.sh
bash scripts/03_fastp_trimming.sh
bash scripts/04_star_genome_index.sh
bash scripts/05_star_alignment.sh
bash scripts/06_featurecounts.sh
bash scripts/07_multiqc.sh
```

---

## 📊 Expected Outputs

| Output | Location | Description |
|---|---|---|
| Raw FASTQ files | `data/fastq/` | Paired-end reads per sample |
| Trimmed FASTQs | `data/trimmed/` | fastp-filtered reads |
| Sorted BAM files | `data/aligned/` | Coordinate-sorted + indexed BAM |
| FastQC reports | `qc/fastqc/` | Per-sample HTML reports |
| fastp JSON reports | `qc/fastp/` | Trimming statistics |
| STAR alignment logs | `logs/star/` | Mapping rate per sample |
| Count matrix | `data/counts/all_samples_counts.txt` | Gene × sample raw counts |
| MultiQC report | `qc/multiqc_report.html` | Aggregated QC dashboard |

### Typical alignment statistics for this dataset

| Sample | Input Reads | Uniquely Mapped | % Mapped |
|---|---|---|---|
| SRR1039508 | ~22M | ~20.8M | ~94.5% |
| SRR1039509 | ~21M | ~19.8M | ~94.3% |
| SRR1039510 | ~18M | ~17.1M | ~95.0% |
| ... | ... | ... | ~93–96% |

---

## ⚙️ HPC / SLURM Usage

Each script can be submitted as a SLURM job array. Example:

```bash
sbatch --array=0-7 --cpus-per-task=8 --mem=32G scripts/05_star_alignment.sh
```

---

## 📚 Reference

Himes BE, Jiang X, Wagner P, Hu R, Wang Q, Klanderman B, Whitaker RM, Duan Q, Lasky-Su J, Nikolos C, et al. (2014).
**RNA-Seq Transcriptome Profiling Identifies CRISPLD2 as a Glucocorticoid Responsive Gene that Modulates Cytokine Function in Airway Smooth Muscle Cells.**
*PLoS ONE* 9(6): e99625. https://doi.org/10.1371/journal.pone.0099625

---

## 📄 License

MIT License. See [LICENSE](LICENSE) for details.
