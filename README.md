# Genome annotation workflow 

**A standardized and scalable workflow for comprehensive multi-omics analysis in TickPathDB**

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

> **Manuscript title:** TickPathDB: A Comprehensive Multi-Omics Platform for Ticks and Tick-Associated Pathogens
>
> **Author:** Yangfan Wu
>
> **Affiliation:** School of Clinical Medicine, Wannan Medical University, Wuhu, China
>
> **Email:** wuyf2025wmc@outlook.com
>
> **Laboratory:** http://www.wnmc-bioinfo.com/team/

---

## Overview

**TickPathDB** is a multi-omics resource for ticks and tick-associated pathogens. This repository provides the modular, command-line workflow used to generate genome annotation for the database, from raw genome assemblies and RNA-seq reads to publication-ready annotations and reproducible result tables:

1. **Genome quality assessment** with BUSCO or compleasm.
2. **Repeat annotation and genome masking** with EDTA and HiTE.
3. **Structural annotation** with EGAPx.
4. **Functional annotation** with eggNOG-mapper, PANNZER, and Swiss-Prot BLASTP.
5. **Transcriptomic integration** with the SRA Toolkit and Trinity.

The workflow is built around eukaryotic genomes and the RNA-seq evidence that supports their gene prediction. Every step is independent and can be run on its own. All commands are written explicitly so that the exact parameters used in a study can be recorded, reviewed, and reproduced.

### Workflow at a glance

| Step | Purpose | Main tools | Typical output |
|---|---|---|---|
| 1 | Genome quality assessment | BUSCO, compleasm | Completeness reports |
| 2 | Repeat annotation and masking | EDTA, HiTE | TE annotation, soft-masked genome |
| 3 | Structural annotation | EGAPx | GFF3/GTF, CDS, proteins |
| 4 | Functional annotation | eggNOG-mapper, PANNZER, Swiss-Prot BLASTP | GO/KEGG/COG assignments, putative homolog descriptions |
| 5 | Transcriptomic integration | SRA Toolkit, Trinity | Assembled transcripts |

---

## Repository layout

```text
genome-annotation-workflow/
├── README.md                       # This file
├── LICENSE                         # MIT License
├── VERSION                         # Release version
└── scripts/
    ├── gca_fna.sh                  # Batch-download genome FASTA by GCA accession
    ├── gca_faa.sh                  # Batch-download protein FASTA by GCA accession
    ├── setup_local_cache.sh        # Download the EGAPx local cache with rsync
    └── add_swissprot_annotation.py # Attach Swiss-Prot BLASTP hits to FAA headers
```

---

## 1. Prerequisites

### 1.1 Software

**Genome assessment**

- [BUSCO](https://busco.ezlab.org/) (v5.8.3 or later)
- [compleasm](https://github.com/huangnengCSU/compleasm), a faster and more accurate reimplementation of BUSCO

**Repeat annotation and genome masking**

- [EDTA](https://github.com/oushujun/EDTA)
- [HiTE](https://github.com/CSU-KangHu/HiTE)

**Structural annotation**

- [EGAPx](https://github.com/ncbi/egapx) for eukaryotic genomes

**Functional annotation**

- [eggNOG-mapper](http://eggnog-mapper.embl.de/)
- [PANNZER](http://ekhidna2.biocenter.helsinki.fi/sanspanz/)

**Transcriptomic integration**

- [SRA Toolkit](https://github.com/ncbi/sra-tools)
- [Trinity](https://github.com/trinityrnaseq/trinityrnaseq)

**Utilities**

- [DIAMOND](https://github.com/bbuchfink/diamond)
- [NCBI BLAST+](https://blast.ncbi.nlm.nih.gov/Blast.cgi)
- `wget`, `unzip`, and `rsync` for data download and cache synchronization
- Miniconda or Mamba for environment management (recommended)

**Tool note.** DIAMOND provides fast protein alignment for functional annotation (Buchfink et al., 2015), and BLAST+ provides the NCBI alignment suite (Camacho et al., 2009).

Install the tools in dedicated conda environments, as shown in the sections below. Record the exact version of every tool in the methods section and, where possible, use the version-pinned environments provided by the tool developers.

### 1.2 Databases

| Database | Used by | Source |
|---|---|---|
| `arachnida_odb12` | BUSCO / compleasm | https://busco-data.ezlab.org/v5/data/lineages/arachnida_odb12.2025-02-25.tar.gz |
| EGAPx `local_cache` | EGAPx | https://github.com/ncbi/egapx |
| UniProt Swiss-Prot | Swiss-Prot BLASTP (Section 5.3) | https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/uniprot_sprot.fasta.gz |

### 1.3 Datasets

- Genome assemblies: [NCBI Datasets](https://www.ncbi.nlm.nih.gov/datasets/genome/)
- RNA-seq reads: [NCBI SRA](https://www.ncbi.nlm.nih.gov/sra/)

The accession numbers analyzed in the manuscript are listed in its supplementary tables. The scripts below retrieve the corresponding files directly from NCBI.

Paths such as `./tickdb/genome.fna` are placeholders; replace them with the actual locations on your system.

### 1.4 Batch download of genomes and proteins

The download scripts take a two-column sheet with a sample prefix and an assembly accession. Columns may be separated by tabs or spaces.

`assemblies_sheet.tsv`:

```tsv
prefix	assembly
sample01	GCA_000000000.0
sample02	GCA_000000001.0
```

Replace the placeholder accessions with real accessions from NCBI.

- `prefix` is the sample name. It is also used as the prefix for output files and, during annotation, as the locus-tag prefix. Keep it at most 24 characters and use only letters, digits, underscores, dots, and hyphens.
- `assembly` is the assembly accession to download; both GCA and GCF accessions are accepted.

A header row such as `prefix<TAB>assembly` is optional and is skipped.

Download the genome (`.fna`) and protein (`.faa`) files:

```bash
bash scripts/gca_fna.sh assemblies_sheet.tsv   # writes genomes/<prefix>.fna
bash scripts/gca_faa.sh assemblies_sheet.tsv   # writes proteins/<prefix>.faa
```

Both scripts skip files that already exist, so they can be re-run safely after an interruption. They require `wget`, `unzip`, and network access to the NCBI Datasets API.

Genome and protein records are retrieved from NCBI Datasets (NCBI, 2026a).

---

## 2. Genome assessment

Assembly completeness is estimated with BUSCO; compleasm provides a faster alternative that is well suited to large eukaryotic genomes.

### 2.1 BUSCO

Inputs:

- `genome.fna`
- `arachnida_odb12` lineage directory

Create the environment:

```bash
conda create -n busco -c conda-forge -c bioconda busco -y
conda activate busco
```

Run BUSCO in genome mode:

```bash
busco -i ./tickdb/genome.fna \
      -l ./arachnida_odb12 \
      -o ./busco_output \
      -m geno \
      --cpu 32 \
      --offline
```

Inspect the short summary:

```bash
cat ./busco_output/short_summary.specific.arachnida_odb12.out.txt
```

**Tool note.** BUSCO estimates genome completeness by searching for lineage-specific single-copy orthologs (Simão et al., 2015); the v5 lineage sets and workflow are described by Manni et al. (2021).

### 2.2 compleasm

compleasm is a faster and more accurate reimplementation of BUSCO. Its lineage files are organized differently from those of BUSCO, so download the lineage in the compleasm format and pass the resulting directory with `-L`:

```bash
python compleasm.py run \
    -t 16 \
    -l arachnida \
    -L ./arachnida_odb12 \
    -a ./tickdb/genome.fna \
    -o compleasm_output
```

**Tool note.** compleasm reimplements the BUSCO workflow with a protein-to-genome alignment step, which improves both speed and completeness estimates on large eukaryotic genomes (Huang & Li, 2023).

---

## 3. Repeat annotation and genome masking

EDTA and HiTE are complementary. EDTA builds a consensus transposable element (TE) library and produces a soft-masked genome for gene prediction; HiTE adds structure-aware TE discovery. At minimum, run EDTA and soft-mask the genome before structural annotation.

### 3.1 EDTA

Input: `genome.fna`

Run the following commands from the EDTA source directory (the directory containing `EDTA.pl`):

```bash
perl EDTA.pl \
    --genome ./tickdb/genome.fna \
    --overwrite 1 \
    -t 12 \
    --sensitive 1 \
    --anno 1 \
    --force 1 \
    --evaluate 1
```

The run writes the TE annotation to `./tickdb/genome.fna.mod.EDTA.TEanno.out`. Convert hard masking to soft masking with that file:

```bash
perl ./util/make_masked.pl \
    -genome ./tickdb/genome.fna \
    -minlen 80 \
    -hardmask 0 \
    -t 10 \
    -rmout ./tickdb/genome.fna.mod.EDTA.TEanno.out
```

The soft-masked genome (`./tickdb/genome.fna.masked`) is the input for EGAPx in Section 4.

**Tool note.** EDTA combines multiple TE detection methods and builds a non-redundant consensus library for whole-genome annotation and masking (Ou et al., 2019).

### 3.2 HiTE

Input: `genome.fna`

HiTE annotates the genome with its own TE library and writes `HiTE.out`, `HiTE.gff`, and `HiTE.tbl` when annotation is enabled (Hu et al., 2024). Run the following command from the HiTE source directory (the directory containing `main.py`):

```bash
python main.py \
    --genome ./tickdb/genome.fna \
    --outdir ../hite_output \
    --thread 12 \
    --annotate 1 \
    --plant 0
```

HiTE keeps many intermediate files so that an interrupted run can be resumed with `--recover 1`. A successful run produces a directory like:

```text
hite_output/
├── longest_repeats_*.fa
├── longest_repeats_*.flanked.fa
├── confident_tir_*.fa
├── confident_helitron_*.fa
├── confident_non_ltr_*.fa
├── confident_other_*.fa
├── confident_ltr_cut.fa.cons
├── confident_TE.cons.fa
├── HiTE.out      # requires --annotate 1
├── HiTE.gff      # requires --annotate 1
└── HiTE.tbl      # requires --annotate 1
```

---

## 4. Gene prediction and structural annotation

Eukaryotic structural annotation is performed with EGAPx. Inputs:

- `genome.fna.masked` (the soft-masked genome from Section 3.1)
- `input.yaml`
- `egapx_0.4.0-alpha.sif`
- the EGAPx `local_cache`
- the NCBI TaxID of the target organism

> `taxid` is the NCBI Taxonomy identifier. If the species-level TaxID is unknown, the TaxID of a higher taxonomic level can be used. Look up the TaxID at https://www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi.

**Tool note.** EGAPx is NCBI's eukaryotic genome annotation pipeline (NCBI, 2026b). It runs as a Nextflow workflow (Di Tommaso et al., 2017) inside Singularity containers (Kurtzer et al., 2017), which is why both tools are installed in the environment below.

### 4.1 Create the environment

```bash
conda create -n egapx -c conda-forge -c bioconda python=3.11 pyyaml nextflow singularity -y
conda activate egapx
```

Pull the EGAPx container:

```bash
singularity pull docker://ncbi/egapx:0.4.0-alpha
```

This writes `egapx_0.4.0-alpha.sif` to the current directory. If the default registry is slow or unavailable, the same image can be pulled from a public mirror and tagged with the expected filename:

```bash
singularity pull --name egapx_0.4.0-alpha.sif docker://docker.1ms.run/ncbi/egapx:0.4.0-alpha
```

Clone the EGAPx repository:

```bash
git clone https://github.com/ncbi/egapx.git
cd egapx
```

### 4.2 Populate the local cache

Run the commands in this subsection from the cloned `egapx/` directory.

Use the built-in downloader:

```bash
python3 ui/egapx.py -dl -lc ../local_cache
```

Alternatively, create the cache manually with rsync:

```bash
mkdir -p ../local_cache
cd ../local_cache
mkdir -p gnomon ortholog_references target_proteins taxonomy \
         reference_sets misc cmsearch busco_downloads/lineages

rsync --copy-links --recursive --times --verbose rsync://ftp.ncbi.nlm.nih.gov/genomes/TOOLS/EGAP/support_data/gnomon/2 gnomon/
rsync --copy-links --recursive --times --verbose rsync://ftp.ncbi.nlm.nih.gov/genomes/TOOLS/EGAP/support_data/ortholog_references/3 ortholog_references/
rsync --copy-links --recursive --times --verbose rsync://ftp.ncbi.nlm.nih.gov/genomes/TOOLS/EGAP/support_data/target_proteins/2 target_proteins/
rsync --copy-links --recursive --times --verbose rsync://ftp.ncbi.nlm.nih.gov/genomes/TOOLS/EGAP/support_data/taxonomy/2 taxonomy/
rsync --copy-links --recursive --times --verbose rsync://ftp.ncbi.nlm.nih.gov/genomes/TOOLS/EGAP/support_data/reference_sets/3 reference_sets/
rsync --copy-links --recursive --times --verbose rsync://ftp.ncbi.nlm.nih.gov/genomes/TOOLS/EGAP/support_data/misc/2 misc/
rsync --copy-links --recursive --times --verbose rsync://ftp.ncbi.nlm.nih.gov/genomes/TOOLS/EGAP/support_data/cmsearch/1 cmsearch/

cd ../egapx
```

A helper script wraps the same steps. Run it from the repository root (not from `egapx/`); the cache is created in the repository root, so `-lc ../local_cache` is still correct once you are back in `egapx/`:

```bash
chmod +x scripts/setup_local_cache.sh
bash scripts/setup_local_cache.sh
```

### 4.3 Write the input YAML

EGAPx reads a YAML file with the following required keys:

```yaml
genome: /path/to/genome.fna.masked
taxid: 6945
reads:
  - /path/to/reads_1.fastq.gz
  - /path/to/reads_2.fastq.gz
annotation_provider: TickPathDB
annotation_name_prefix: TickPathDB
locus_tag_prefix: tick
```

- `genome`: assembled genome in FASTA format (soft-masked is recommended).
- `taxid`: NCBI Taxonomy identifier of the target organism.
- `reads`: RNA-seq reads used as transcript evidence. Paired-end reads can be given as separate files; the pipeline also accepts SRA accessions.
- `annotation_provider`: name recorded in the GFF3 annotation.
- `annotation_name_prefix`: prefix used for annotation names.
- `locus_tag_prefix`: prefix used for locus tags. Keep it short and unique within the project.

### 4.4 Run EGAPx

```bash
python3 ui/egapx.py input.yaml \
    -e singularity \
    -w anno \
    -o egapx_output \
    -lc ../local_cache
```

If the first run stops because no container is configured, point EGAPx to the SIF image and rerun:

```bash
echo "process.container = '$(pwd)/egapx_0.4.0-alpha.sif'" >> egapx_config/singularity.config
python3 ui/egapx.py input.yaml \
    -e singularity \
    -w anno \
    -o egapx_output \
    -lc ../local_cache
```

### 4.5 Outputs

The main annotation file is `complete.genomic.gff` in the output directory:

```text
egapx_output/
├── annot_builder_output/
├── annotated_genome.asn
├── annotation_data.cmt
├── complete.cds.fna
├── complete.genomic.fna
├── complete.genomic.gff
├── complete.genomic.gtf
├── complete.proteins.faa
├── complete.transcripts.fna
├── nextflow.log
├── resume.sh
├── run.report.html
├── run.timeline.html
├── run.trace.txt
├── run_params.yaml
├── stats/
└── validated/
```

- `complete.genomic.gff`: final annotation in GFF3 format.
- `complete.genomic.gtf`: final annotation in GTF format.
- `complete.genomic.fna`: genome sequences in FASTA format.
- `complete.cds.fna`: annotated coding sequences (CDS) in FASTA format.
- `complete.transcripts.fna`: annotated transcripts in FASTA format, including UTRs.
- `complete.proteins.faa`: annotated protein products in FASTA format.
- `annotated_genome.asn`: final annotation in ASN.1 format.
- `run_params.yaml`: exact parameters used for the run, which should be archived with the results.

---

## 5. Functional annotation

### 5.1 eggNOG-mapper

Input: `pep.faa`

The web server is sufficient for small protein sets:

1. Open http://eggnog-mapper.embl.de/.
2. Upload `pep.faa`.
3. Select the appropriate taxonomic scope and annotation options.
4. Download the `.emapper.annotations` table.

For local, high-throughput runs, install eggNOG-mapper and its database, then run:

```bash
download_eggnog_data.py -y
emapper.py -i pep.faa --output eggnog -m diamond --cpu 16
```

The main output is `eggnog.emapper.annotations`, which contains GO terms, KEGG orthologs, COG categories, and free-text descriptions for each protein.

**Tool note.** eggNOG-mapper v2 assigns orthology and functional annotations from precomputed eggNOG orthologous groups, using DIAMOND for the sequence search (Cantalapiedra et al., 2021; Buchfink et al., 2015).

### 5.2 PANNZER

Input: `pep.faa`

1. Open http://ekhidna2.biocenter.helsinki.fi/sanspanz/.
2. Upload `pep.faa`.
3. Choose the appropriate annotation mode (PANNZER2 is recommended for general use).
4. Download the result table.

PANNZER returns GO terms, enzyme commission numbers, and descriptive annotations. Because it is a web service, record the submission date and the database version reported in the result file.

**Tool note.** PANNZER2 is a rapid functional annotation web server that predicts GO terms and enzyme commission numbers from protein sequence (Törönen et al., 2018).

### 5.3 Swiss-Prot homology-based annotation

Input: `protein.faa`

This step transfers the description of the best BLASTP hit (Camacho et al., 2009) against the manually reviewed Swiss-Prot section of UniProt (UniProt Consortium, 2025). It provides a useful **putative** annotation for proteins that are absent from, or poorly represented in, the other annotation sources.

Download the current Swiss-Prot FASTA and build a BLAST database:

```bash
mkdir -p db/swiss_prot
wget -P db/swiss_prot \
  https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/uniprot_sprot.fasta.gz
gunzip -f db/swiss_prot/uniprot_sprot.fasta.gz

makeblastdb \
  -in db/swiss_prot/uniprot_sprot.fasta \
  -dbtype prot \
  -title swiss_prot \
  -parse_seqids \
  -out db/swiss_prot/uniprot_sprot
```

If your BLAST+ build rejects `-parse_seqids` for the Swiss-Prot identifier format, omit that option; the search still works with the default database indexing.

Search the protein FASTA:

```bash
blastp \
  -query protein.faa \
  -db db/swiss_prot/uniprot_sprot \
  -evalue 1e-5 \
  -max_target_seqs 5 \
  -max_hsps 1 \
  -num_threads 50 \
  -outfmt "6 qseqid sseqid pident length evalue bitscore stitle" \
  -out protein.blastp.tsv
```

Attach the best hit to each FASTA header and write a tabular summary:

```bash
python3 scripts/add_swissprot_annotation.py \
  --query protein.faa \
  --blast protein.blastp.tsv \
  --out protein.swissprot.faa \
  --summary protein.swissprot.tsv \
  --mark-missing
```

The annotated headers look like:

```text
>protein_1 swissprot=sp|P12345|EXAMPLE pident=62.5 length=200 evalue=1e-45 bitscore=180 Example protein
```

The helper keeps the lowest-E-value hit per query, breaks ties by bit score and then by percent identity, and can mark proteins without a retained hit as `swissprot=no_hit`. The summary table contains one row per query. Use `--min-pident` (for example, `--min-pident 30`) to discard low-identity transfers that pass the E-value threshold.

> **Interpretation caution:** a Swiss-Prot BLASTP hit is a homology-based annotation, not an orthology assignment. Check percent identity, alignment length, E-value, and the description before transferring a function; low-identity hits can be misleading.

---

## 6. Transcriptomic integration

### 6.1 SRA Toolkit

Input: SRA accession (for example, `SRRxxxxxxx`).

```bash
prefetch SRRxxxxxxx
fasterq-dump --split-3 --threads 8 SRRxxxxxxx
```

`--split-3` writes `SRRxxxxxxx_1.fastq` and `SRRxxxxxxx_2.fastq` for paired-end runs; for single-end runs it writes a single FASTQ file. Compress large files with `gzip` if disk space is limited.

**Tool note.** The SRA Toolkit retrieves runs from the NCBI Sequence Read Archive (Leinonen et al., 2011; NCBI, 2026c).

### 6.2 Trinity

Inputs:

- `SRRxxxxxxx_1.fastq`
- `SRRxxxxxxx_2.fastq`

Create the environment:

```bash
conda create -n trinity -c conda-forge -c bioconda python=3.8 trinity -y
conda activate trinity
```

Run Trinity:

```bash
Trinity \
    --seqType fq \
    --max_memory 200G \
    --left SRRxxxxxxx_1.fastq \
    --right SRRxxxxxxx_2.fastq \
    --CPU 28 \
    --trimmomatic \
    --full_cleanup
```

Two files are written to the working directory:

- `trinity_out_dir.Trinity.fasta`: the assembled transcripts.
- `trinity_out_dir.Trinity.fasta.gene_trans_map`: the transcript-to-gene map.

The FASTA file is the reference transcriptome used in downstream analyses.

**Tool note.** Trinity performs de novo transcriptome assembly from RNA-seq reads without a reference genome (Grabherr et al., 2011); its `--trimmomatic` option invokes Trimmomatic for read trimming (Bolger et al., 2014).

---

## 7. Reproducibility

The workflow is designed so that every analysis can be repeated from the archived code, the recorded parameters, and public data:

- **Explicit commands.** No hidden defaults: every tool invocation is written out in this README or in the step scripts.
- **Recorded software versions.** Run `tool --version` for every tool and archive the output with the results.
- **Fixed random seeds.** Wherever a tool accepts a seed, fix it and record the value with the results.
- **Parameter snapshots.** EGAPx writes `run_params.yaml`, which records the exact parameters of a run.
- **Checkpointing.** Long steps can be resumed: the download scripts skip files that already exist, and HiTE keeps its intermediate files so that an interrupted run can be continued with `--recover 1`.
- **Versioned releases.** Tag each release that is used for an analysis, so that the exact code behind a published result can be retrieved later.

When reporting results, include the exact version numbers, the masking and annotation strategy, and the database releases. Small numerical differences between CPU counts or software builds are expected; fixing the thread count is recommended when bit-wise reproducibility is required.

---

## 8. License

This project is released under the MIT License. See [`LICENSE`](LICENSE) for the full text.

---

## 9. Contact

- **Author:** Yangfan Wu
- **Email:** wuyf2025wmc@outlook.com
- **Laboratory:** http://www.wnmc-bioinfo.com/team/
- **Issues:** please open an issue on the GitHub repository for bug reports and questions about the workflow.

---

## 10. References

References are formatted in a generic author-year style; adapt punctuation and journal abbreviations to the target journal's requirements.

1. Bolger AM, Lohse M, Usadel B. Trimmomatic: a flexible trimmer for Illumina sequence data. *Bioinformatics*. 2014;30(15):2114-2120. https://doi.org/10.1093/bioinformatics/btu170
2. Buchfink B, Xie C, Huson DH. Fast and sensitive protein alignment using DIAMOND. *Nat Methods*. 2015;12(1):59-60. https://doi.org/10.1038/nmeth.3176
3. Camacho C, Coulouris G, Avagyan V, et al. BLAST+: architecture and applications. *BMC Bioinformatics*. 2009;10:421. https://doi.org/10.1186/1471-2105-10-421
4. Cantalapiedra CP, Hernández-Plaza A, Letunic I, Bork P, Huerta-Cepas J. eggNOG-mapper v2: Functional Annotation, Orthology Assignments, and Domain Prediction at the Metagenomic Scale. *Mol Biol Evol*. 2021;38(12):5825-5829. https://doi.org/10.1093/molbev/msab293
5. Di Tommaso P, Chatzou M, Floden EW, Barja PP, Palumbo E, Notredame C. Nextflow enables reproducible computational workflows. *Nat Biotechnol*. 2017;35(4):316-319. https://doi.org/10.1038/nbt.3820
6. Grabherr MG, Haas BJ, Yassour M, et al. Full-length transcriptome assembly from RNA-Seq data without a reference genome. *Nat Biotechnol*. 2011;29(7):644-652. https://doi.org/10.1038/nbt.1883
7. Hu K, Ni P, Xu M, et al. HiTE: a fast and accurate dynamic boundary adjustment approach for full-length transposable element detection and annotation. *Nat Commun*. 2024;15(1):5573. https://doi.org/10.1038/s41467-024-49912-8
8. Huang N, Li H. compleasm: a faster and more accurate reimplementation of BUSCO. *Bioinformatics*. 2023;39(10):btad595. https://doi.org/10.1093/bioinformatics/btad595
9. Kurtzer GM, Sochat V, Bauer MW. Singularity: Scientific containers for mobility of compute. *PLoS One*. 2017;12(5):e0177459. https://doi.org/10.1371/journal.pone.0177459
10. Leinonen R, Sugawara H, Shumway M; International Nucleotide Sequence Database Collaboration. The Sequence Read Archive. *Nucleic Acids Res*. 2011;39(Database issue):D19-D21. https://doi.org/10.1093/nar/gkq1019
11. Manni M, Berkeley MR, Seppey M, Simão FA, Zdobnov EM. BUSCO Update: Novel and Streamlined Workflows along with Broader and Deeper Phylogenetic Coverage for Scoring of Eukaryotic, Prokaryotic, and Viral Genomes. *Mol Biol Evol*. 2021;38(10):4647-4654. https://doi.org/10.1093/molbev/msab199
12. NCBI. 2026a. NCBI Datasets. https://www.ncbi.nlm.nih.gov/datasets/ (accessed 20 November 2026).
13. NCBI. 2026b. EGAPx: Eukaryotic Genome Annotation Pipeline. https://github.com/ncbi/egapx (accessed 20 November 2026).
14. NCBI. 2026c. SRA Toolkit. https://github.com/ncbi/sra-tools (accessed 20 November 2026).
15. Ou S, Su W, Liao Y, et al. Benchmarking transposable element annotation methods for creation of a streamlined, comprehensive pipeline. *Genome Biol*. 2019;20:275. https://doi.org/10.1186/s13059-019-1905-y
16. Simão FA, Waterhouse RM, Ioannidis P, Kriventseva EV, Zdobnov EM. BUSCO: assessing genome assembly and annotation completeness with single-copy orthologs. *Bioinformatics*. 2015;31(19):3210-3212. https://doi.org/10.1093/bioinformatics/btv351
17. Törönen P, Medlar A, Holm L. PANNZER2: a rapid functional annotation web server. *Nucleic Acids Res*. 2018;46(W1):W84-W88. https://doi.org/10.1093/nar/gky350
18. UniProt Consortium. UniProt: the Universal Protein Knowledgebase in 2025. *Nucleic Acids Res*. 2025;53(D1):D609-D617. https://doi.org/10.1093/nar/gkae1010
