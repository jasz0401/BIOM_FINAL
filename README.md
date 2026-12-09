# BIOM_FINAL: A-G editing at a fixed target in public ABEmax amplicon data 
BIOM 5350 final project - Jasmine (Jingtian) Zhang
## Goal
Measure the percentage of reads carrying an A to G edit at fixed positions of the Pcsk9 target, and compare ABEmax-treated samples with an untreated sample.
The output is a table of percent editing per position and sample, plus a heatmap of those percentages.

## 1. Background

An adenine base editor (ABEmax) converts A to G within a narrow window of the guide RNA's target. The guide pairs with the strand opposite the reference, so an edit appears in the reference-strand reads as T>C. In this project:
- Reference base at each position = T (counted as "matched")
- Edited base = C (counted as "edited")

---

## Step 0. Environment Setup — ABEmax Amplicon Preprocessing.
I used AI to help set up the environment and draft this section. I edited the draft before adding it to the README. This is the only section of the README that began as AI-generated text.

#### a. Scope

| In scope | Out of scope |
|---|---|
| Building a reproducible conda environment for the shell preprocessing pipeline (trim → align → sort → pileup) | The preprocessing script itself |
| CoCalc-specific installation constraints and how they were handled | Per-position editing quantification, tables, heatmap |
| Version recording for the methods section | R and R package installation (uses CoCalc's system R) |

The analysis stage runs in R, outside this environment, so no R packages and no
Python scientific stack are defined here. This is deliberate — see §4.

#### B. Project context

Measuring A→G editing by ABEmax at each adenine of the sgRNA-mP01 target in
mouse *Pcsk9*, treated versus untreated.

- **Source:** Rothgangl et al. 2021, *Nature Biotechnology* — "In vivo adenine
  base editing of PCSK9 in macaques reduces LDL cholesterol levels"
- **Accessions:** GEO GSE168365; SRA BioProject PRJNA707033
- **Samples:** 5 mouse Hepa1-6, paired-end MiSeq (~150 bp)
  - `SRR13865446`–`SRR13865449` — ABEmax + sgRNA-mP01
  - `SRR13865456` — untreated control
- **Reference:** 151 bp mouse *Pcsk9* amplicon between the HTS primers of
  Supplementary Table 6
- **Target reference positions:** 79, 77, 70, 67, 66 (guide adenines A4, A6,
  A13, A16, A17)

#### C. Platform requirements

Built in a CoCalc project (`~/P00_Final_Project`).

**Internet access is mandatory.** CoCalc projects without a license upgrade have
no outbound network access, and conda cannot reach anaconda.org. The failure
presents as a download timeout rather than a permissions error, which is
misleading. Confirm an applied license in Project Settings before starting.

**Only `$HOME` persists.** Project restarts discard anything outside the home
directory, so the conda installation and all environments live under `~`.

**CoCalc's system Anaconda is read-only.** A new environment cannot be created
inside it, which is why a private conda installation is required rather than
reusing the system one.

#### D. What is installed, and why

##### D.1 Installed packages

Defined in `environment.yml`.

| Package | Role | Rationale |
|---|---|---|
| `python=3.12` | Interpreter | Arrives regardless as a cutadapt dependency; pinned explicitly so the file alone fully specifies the environment |
| `cutadapt` | Adapter and quality trimming engine | Does the actual trimming work |
| `trim-galore` | Wrapper over cutadapt + FastQC | Lab-standard interface; pulls `perl` and `cutadapt` itself |
| `bwa` | Read alignment | Aligns reads to the 151 bp amplicon reference |
| `samtools` | BAM view/sort/index, `mpileup` | Produces the text pileup consumed by the R analysis |

**Channels:** `conda-forge` first, then `bioconda`, with
`channel_priority: strict`. Order matters — bioconda's documented setup places
conda-forge first, and reversing it allows the solver to select bioconda builds
of core libraries, producing conflicts that are difficult to diagnose.

##### D.2 Deliberate omissions

The package list was derived by reviewing an older project's setup notes and
discarding anything this workflow does not need. Recorded here so the reasoning
is not lost.

| Excluded | Reason |
|---|---|
| `fastqc` | CoCalc provides v0.12.1 system-wide. The conda package drags in `openjdk` (~180 MB download, ~400 MB installed), which exceeded the project disk quota. An activated conda environment searches system paths after its own, so `trim_galore --fastqc` still resolves it. |
| `bowtie2` | Redundant. One aligner is sufficient; nothing here requires two. |
| `perl` (explicit) | Installed automatically as a `trim-galore` dependency. The older notes attributed perl to FastQC, but FastQC is Java-based. |
| `bam-readcount` | Counting is done by parsing `samtools mpileup` text output instead. |
| `pysam`, `biopython` | Analysis moved to R; no Python BAM or sequence handling needed. |
| `pandas`, `numpy`, `matplotlib`, `seaborn` | Analysis stack superseded by R + tidyverse/ggplot2. |
| `sra-tools` | Data was already retrieved as paired `.fastq.gz`. |
| Read merger (`bbmerge`/`flash2`/`fastp`) | Decision made to align R1/R2 as pairs rather than merging overlaps. |
| `multiqc` | Optional convenience only; commented out in `environment.yml`. Five samples produce a manageable number of FastQC reports. |
| `bcftools` | No variant calling in this workflow. |
| `r-base`, R packages | Analysis uses CoCalc's system R, keeping the conda environment small. |
| `ipykernel` | Workflow is a shell script plus an R script, not notebooks. |

#### E. Setup procedure

Reproducible from scratch in a fresh CoCalc project.

```bash
# --- 1. Install Miniforge into $HOME ---------------------------------------
# Mambaforge was retired in January 2025; Miniforge3 now ships mamba.
cd ~
curl -L -O "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh"
bash Miniforge3-Linux-x86_64.sh -b -p "$HOME/miniforge3"
rm Miniforge3-Linux-x86_64.sh

# --- 2. Make conda available now and in future shells ----------------------
source "$HOME/miniforge3/etc/profile.d/conda.sh"
conda init bash

# --- 3. Prevent base from auto-activating ----------------------------------
# Keeps system R and system Python off conda's PATH unless explicitly asked.
# Matters because R compiling source packages can otherwise link against
# conda's compilers and libraries and produce an unloadable build.
conda config --set auto_activate_base false

# --- 4. Channel configuration ----------------------------------------------
conda config --add channels conda-forge
conda config --set channel_priority strict

# --- 5. Build the environment ----------------------------------------------
cd ~/P00_Final_Project
mamba env create -f environment.yml
conda clean -a -y          # reclaim the package cache

# --- 6. Activate -----------------------------------------------------------
conda activate baseedit
```

R packages are installed separately, **with the environment deactivated**:

```bash
conda deactivate
R -e 'library(tidyverse)'   # already present on CoCalc; install only if this fails
```
#### F. Verification

```bash
conda activate baseedit

for t in bwa samtools cutadapt trim_galore; do
  printf '%-12s %s\n' "$t" "$(command -v $t || echo MISSING)"
done
printf '%-12s %s\n' fastqc "$(command -v fastqc || echo MISSING)"
```

Expected: the first four resolve inside `~/miniforge3/envs/baseedit/bin`;
`fastqc` resolves to a path **outside** it, confirming fall-through to CoCalc's
system binary.

#### G. Recorded versions

<!-- Fill the table below from the output of:
       conda activate baseedit && conda list
       fastqc --version
     Then commit this file. Exact versions are required for the methods section;
     the >= constraints in environment.yml do not record what actually ran.     -->

| Tool | Version | Source |
|---|---|---|
| python | _TODO_ | conda (conda-forge) |
| cutadapt | _TODO_ | conda (bioconda) |
| trim-galore | _TODO_ | conda (bioconda) |
| bwa | _TODO_ | conda (bioconda) |
| samtools | _TODO_ | conda (bioconda) |
| fastqc | 0.12.1 | CoCalc system |
| R | _TODO_ | CoCalc system |
| Miniforge | _TODO_ | github.com/conda-forge/miniforge (latest) |

Full dependency listing generated with:

```bash
conda activate baseedit
conda list > env_versions_$(date +%F).txt
echo "fastqc (CoCalc system): $(fastqc --version)" >> env_versions_$(date +%F).txt
```

#### H. Issues encountered

Kept as a record, since each cost real time.

1. **`Disk quota exceeded` during `openjdk` download.** The FastQC dependency
   alone exceeded the project allocation. Resolved by excluding `fastqc` and
   using CoCalc's system copy (§4.2). Recovery required
   `conda env remove -n baseedit`, `conda clean -a`, and deleting the installer
   before rebuilding — a failed `mamba env create` leaves a partial environment
   and a populated package cache behind.

2. **`bash: cd: too many arguments`.** A stray space in `cd ~/ P00_Final_Project`
   passed two arguments. Avoid spaces in project and file names; they propagate
   into pipeline scripts as a persistent source of bugs.

3. **Package name vs. command name.** The conda package is `trim-galore`
   (hyphen); the installed executable is `trim_galore` (underscore).

4. **A valid `environment.yml` is not an environment.** The file is the recipe;
   `mamba env create` builds from it. Confirm with `conda env list`, not by
   inspecting the file.

#### I. Reproducing elsewhere

`environment.yml` is portable to any machine with conda/mamba:

```bash
mamba env create -f environment.yml
conda activate baseedit
```

Two caveats outside CoCalc:

- **FastQC will be absent.** It is intentionally excluded and supplied by the
  CoCalc image. Elsewhere, either uncomment `- fastqc` in `environment.yml` or
  install it separately.
- **R is absent.** The analysis assumes a system R with tidyverse/ggplot2
  available.

---

## 2. Data
Public amplicon sequencing data from Rothgangl et al. 2021 (mouse Hepa1-6 cells):
- GEO: GSE168365, SRA project: PRJNA707033
- Treated (ABEmax + sgRNA-mP01): SRR13865446, SRR13865447, SRR13865448, SRR13865449
- Untreated: SRR13865456
- Paired-end FASTQ files named SRR..._1.fastq.gz and SRR..._2.fastq.gz
The FASTQ files is not included in this repository and needs to be downloaded from SRA.

---

 ## 3. Reference genome
- "pcsk9_amplicon.fa" is the 151 bp mouse Pcsk9 amplicon (mouse genome build mm10 / GRCm38) that lies between the two high-throughput sequencing primers (mPCSK9_HTS_Fw and mPCSK9_HTS_Rev) listed in Supplementary Table 6 of Rothgangl et al. 2021.
- The supplement gives the primer sequences only, so the amplicon sequence was taken from the genome between those primers.

---

## 4. Step 1: ngs_pipeline_BIOM_final.sh

The read trimming, alignment, sorting, indexing, and pileup steps in this script were adapted from a pipeline I had used previously. After adapting those steps, I asked Claude to walk me through the script line by line. I then added comments throughout to document my understanding.

I wrote the edit-counting section based on what I learned in lecture. I asked Claude to review it, then incorporated it into the pipeline.

For each `*_1.fastq.gz` file in the working directory, the script processes the paired reads as follows:

1. **Trim:** Trim Galore processes the read pair with `--paired --fastqc`, trimming adapters and low-quality ends and generating FastQC reports.
2. **Align:** `bwa mem` aligns the trimmed reads to the reference using its default settings.
3. **Sort and index:** Samtools sorts the alignments, removes the unsorted BAM file, and indexes the sorted BAM.
4. **Generate pileup:** `samtools mpileup` records the bases observed at each reference position.
   - `-d 100000` raises the maximum read depth considered at each position.
   - `-Q 20` excludes bases with a base quality below 20.
5. **Count edits:** For each pileup and each position listed in `positions`, AWK reads the bases column and:
   - removes read-start markers (`^` and the following character) and read-end markers (`$`);
   - counts `C` or `c` as edited reads;
   - counts `.` or `,` as reads matching the reference;
   - writes the counts to `edit_counts.tsv`.
  
---

## 5. Step 2: ABE_editing_analysis.R
Uses the tidyverse. The script:
1. Reads edit_counts.tsv.
2. Adds the guide label (A4 ... A17) with a lookup table, and a readable label for each sample (Rep 1–4, Untreated).
3. Computes percent_edited = 100 * edited / (edited + matched).
4. Writes editing_percent.csv.
5. Draws a heatmap (geom_tile) of percent editing with positions on the x axis and samples on the y axis, and saves it as editing_heatmap.png.

---

## 6. How to run

Run both steps from the directory containing the FASTQ files and `pcsk9_amplicon.fa`. The pipeline expects the reference file to be named `pcsk9_amplicon.fa` and available from the working directory.

```bash
# Go to the data directory
cd /path/to/data_folder

# Run the pipeline with the required environment active
bash /path/to/repo/ngs_pipeline_BIOM_final.sh

# Generate the editing table and heatmap
Rscript /path/to/repo/ABE_editing_analysis.R
```<img width="2099" height="2099" alt="editing_heatmap" src="https://github.com/user-attachments/assets/c3ce399e-87d9-4465-ab42-07a99ae021f8" />
```

---

## 7. Result
 <img width="2099" height="2099" alt="image" src="https://github.com/user-attachments/assets/935a558a-720d-4f36-b610-ee9c3de8a09f" />

---

## 8. Use of AI

AI assistance

I used Claude to help develop the edit-counting approach. Claude inferred from the guide-to-reference coordinate mapping that the target was on the reverse strand and that adenine base editing would appear as a T-to-C change in the reference-oriented reads. Claude also suggested the `samtools mpileup` settings I used (`-d 100000 -Q 20`), flagged the `-B` option for me to test, explained pipeline commands, and reviewed my edit-counting code. Claude wrote the initial `environment.yml` and the CoCalc installation instructions. It also generated a full README draft. I used the README outline and adapted the environment setup section in my own words. I used Claude to revise this disclosure.

My contributions

I decided which tools the environment needed, ran the setup in CoCalc, and checked which tools were already available there. I adapted the trimming, alignment, sorting, indexing, and pileup steps directly from my existing pipeline and wrote comments to document my understanding. I verified the reference bases with `samtools faidx` and wrote the edit-counting section using course material. I reviewed Claude’s suggestions and kept most of my original implementation. I wrote and debugged `ABE_editing_analysis.R` and wrote the remaining README sections using the outline I developed with Claude.

---

## 9. Reference

Rothgangl, T., Dennis, M.K., Lin, P.J.C. et al. In vivo adenine base editing of PCSK9 in macaques reduces LDL cholesterol levels. Nat Biotechnol 39, 949–957 (2021). https://doi.org/10.1038/s41587-021-00933-4
