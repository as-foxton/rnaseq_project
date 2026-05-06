# 🧬 RNA-Seq Analysis Pipeline

![CI](https://github.com/asfoxton97/rnaseq-pipeline/actions/workflows/ci.yml/badge.svg)
![Python](https://img.shields.io/badge/python-3.11+-blue.svg)
![Nextflow](https://img.shields.io/badge/nextflow-≥23.04-brightgreen.svg)
![Docker](https://img.shields.io/badge/docker-enabled-blue.svg)
![License](https://img.shields.io/badge/license-MIT-green.svg)

An end-to-end RNA-seq analysis pipeline — from raw FASTQ reads to differential expression results and publication-quality figures. Built with **Nextflow**, containerised with **Docker**, and deployable on **Azure Batch**.

---

## 🔬 What It Does

```
Raw FASTQ reads (public GEO data)
        ↓
  Quality Control     FastQC + MultiQC
        ↓
  Adapter Trimming    Trimmomatic
        ↓
  Genome Alignment    STAR (v2.7)
        ↓
  Read Counting       featureCounts (Subread)
        ↓
  Differential Expr.  DESeq2 (PyDESeq2)
        ↓
  Figures + Report    Volcano · MA · PCA · Heatmap
```

---

## 📊 Example Output

| Figure | Description |
|--------|-------------|
| `volcano_plot.png` | Significant genes by fold change and adjusted p-value |
| `ma_plot.png` | Mean expression vs log₂ fold change |
| `pca_plot.png` | Sample clustering by condition |
| `heatmap.png` | Top DE genes, Z-score normalised, clustered |
| `de_analysis_report.html` | Self-contained HTML report with all figures and tables |

---

## 🚀 Quick Start

### Prerequisites

- Python 3.11+
- Docker Desktop
- Nextflow (≥23.04)
- Java 11+ (required by Nextflow)

### Install Docker

```bash
# macOS
brew install --cask docker

# Ubuntu/Debian
sudo apt-get update
sudo apt-get install docker.io
sudo usermod -aG docker $USER   # then log out and back in
```

### Install Nextflow

```bash
curl -s https://get.nextflow.io | bash
sudo mv nextflow /usr/local/bin/
nextflow -version
```

### Clone & Run

```bash
git clone https://github.com/asfoxton97/rnaseq-pipeline.git
cd rnaseq-pipeline

# Install Python dependencies
pip install -r requirements.txt

# Generate simulated test data (or use your own counts.txt)
python analysis/simulate_data.py

# Run the Python analysis layer (no Docker/Nextflow needed)
python analysis/differential_expression.py \
    --counts data/raw/counts.txt \
    --metadata config/metadata.csv \
    --outdir results/de_analysis
```

### Run the Full Nextflow Pipeline (with Docker)

```bash
cd pipeline
nextflow run main.nf \
    --reads '../data/raw/*_{1,2}.fastq.gz' \
    --genome '../data/reference/genome.fa' \
    --gtf    '../data/reference/annotation.gtf' \
    --outdir '../results' \
    -profile local
```

### Run on Azure Batch

```bash
nextflow run pipeline/main.nf \
    --reads  'az://myblobcontainer/raw/*_{1,2}.fastq.gz' \
    --genome 'az://myblobcontainer/reference/genome.fa' \
    --gtf    'az://myblobcontainer/reference/annotation.gtf' \
    --outdir 'az://myblobcontainer/results' \
    --azure_storage_account $AZURE_STORAGE_ACCOUNT \
    --azure_storage_key      $AZURE_STORAGE_KEY \
    --azure_batch_account    $AZURE_BATCH_ACCOUNT \
    --azure_batch_key        $AZURE_BATCH_KEY \
    -profile azure
```

---

## 🧪 Running the Tests

```bash
# Full test suite with HTML report
pytest tests/test_pipeline.py -v --html=results/test_report.html --self-contained-html

# Quick run (no report)
pytest tests/test_pipeline.py -v
```

**32 tests** covering:
- Data loading & validation
- Low-count gene filtering
- DESeq2 normalisation and Wald test
- DE gene classification (up/down/ns)
- All four figure outputs
- HTML report generation

---

## 📁 Repository Structure

```
rnaseq-pipeline/
├── pipeline/
│   ├── main.nf              # Nextflow workflow
│   └── nextflow.config      # Profiles: local, azure, test
├── analysis/
│   ├── differential_expression.py   # DESeq2 analysis + figures
│   └── simulate_data.py             # Realistic test data generator
├── tests/
│   └── test_pipeline.py     # 32-test pytest suite
├── config/
│   └── metadata.csv         # Sample condition assignments
├── data/
│   └── raw/                 # FASTQ or counts input
├── results/
│   ├── de_analysis/         # DE results, figures, HTML report
│   └── test_report.html     # Pytest HTML report
├── .github/
│   └── workflows/ci.yml     # GitHub Actions: test + lint + docker build
├── Dockerfile
├── requirements.txt
└── README.md
```

---

## ⚙️ Parameters

| Parameter | Default | Description |
|-----------|---------|-------------|
| `--reads` | `data/raw/*_{1,2}.fastq.gz` | Paired FASTQ input |
| `--genome` | `data/reference/genome.fa` | Reference genome FASTA |
| `--gtf` | `data/reference/annotation.gtf` | Gene annotation GTF |
| `--outdir` | `results/` | Output directory |
| `--threads` | `4` | CPU threads per process |
| `--padj` | `0.05` | Adjusted p-value threshold |
| `--lfc` | `1.0` | log₂ fold change threshold |

---

## 🧬 Getting Public Data

The pipeline is tested with publicly available RNA-seq datasets from NCBI GEO. To download SRA data:

```bash
# Install sra-tools
conda install -c bioconda sra-tools

# Download and convert a GEO dataset
prefetch SRR1234567
fastq-dump --gzip --split-files SRR1234567
```

---

## 🏗️ Tech Stack

| Layer | Technology |
|-------|------------|
| Pipeline orchestration | Nextflow DSL2 |
| Containerisation | Docker |
| Cloud compute | Azure Batch |
| QC | FastQC, MultiQC |
| Trimming | Trimmomatic |
| Alignment | STAR v2.7 |
| Quantification | featureCounts (Subread) |
| DE analysis | PyDESeq2 |
| Data / visualisation | Python, pandas, matplotlib, seaborn |
| Testing | pytest |
| CI/CD | GitHub Actions |

---

## 👤 Author

**Alex Foxton** · Bioinformatics Engineer  
[LinkedIn](https://linkedin.com) · [GitHub](https://github.com/asfoxton97)  
MSc Molecular Genetics & Biotechnology, Leiden University

---

## 📄 License

MIT License — see [LICENSE](LICENSE) for details.
