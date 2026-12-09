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

I adapted the shell script and the approach to setting up its software environment from an amplicon sequencing pipeline I already use in my research. Since we did not cover environment setup in class, I asked Claude to help me adapt the setup for CoCalc. Claude drafted `environment.yml` and the installation instructions, and I checked the instructions against the steps I ran. On CoCalc, I use micromamba to create a Conda environment from `environment.yml` without root access. The Bash pipeline runs in that environment and handles trimming, alignment, sorting, and pileup generation. The downstream analysis runs separately using CoCalc’s system installation of R and produces the editing percentage table and heatmap.

### Packages

Defined in `environment.yml` (channels: `conda-forge`, then `bioconda`).

| Package | Role |
|---|---|
| `python=3.12` | Interpreter (also needed by cutadapt) |
| `cutadapt` | Adapter and quality trimming engine |
| `trim-galore` | Wrapper that runs cutadapt and FastQC on paired reads |
| `bwa` | Aligns reads to the 151 bp amplicon reference |
| `samtools` | Sorts and indexes BAM files; `mpileup` produces the pileup used for counting |
| `pip` | Installed with the environment (not used by the pipeline) |

**Not in the environment, on purpose**

| Tool | Why |
|---|---|
| FastQC | CoCalc already provides FastQC 0.12.1. The environment is searched first and system paths after, so `trim_galore --fastqc` finds it (FastQC ran in my pipeline log). |
| R and R packages | The analysis uses CoCalc's system R with the tidyverse. |
| bowtie2, bam-readcount, pysam, biopython, pandas, matplotlib | Not needed. One aligner is enough, and counting is done by parsing `samtools mpileup` text with awk. |
| sra-tools | The data were already available as paired `.fastq.gz` files. |
| a read merger | Reads are aligned as pairs, not merged. |
| ipykernel | The workflow is a shell script plus an R script, not notebooks. |

### Build the environment

CoCalc gives no root access, so micromamba was used as a single executable stored at
`~/bin/micromamba`. The environment is built from `environment.yml`:

```bash
cd <path/to/repo>
~/bin/micromamba create -y -n baseedit -f environment.yml
```

### Check the environment

```bash
~/bin/micromamba run -n baseedit bash -c '
bwa 2>&1 | head -3
samtools --version | head -1
trim_galore --version | head -5
cutadapt --version
fastqc --version
python --version
'
```

Expected output: bwa 0.7.19, samtools 1.25, Trim Galore 2.7.0, cutadapt 5.2, FastQC 0.12.1
(CoCalc's system copy), Python 3.12.16.

### Recorded versions

| Tool | Version | Source |
|---|---|---|
| python | 3.12.16 | conda (conda-forge) |
| cutadapt | 5.2 | conda (bioconda) |
| trim-galore | 2.7.0 | conda (bioconda) |
| bwa | 0.7.19 | conda (bioconda) |
| samtools | 1.25 | conda (bioconda) |
| fastqc | 0.12.1 | CoCalc system |
| R | 4.5.2 | CoCalc system |

### Issues I ran into

1. **Project disk quota.** Old environments and the package cache filled my CoCalc project.
   I fixed it by deleting unused environments and running `micromamba clean --all --yes`.
   The environment above is small (about 90 MB to download) because it leaves out matplotlib,
   pandas and FastQC.
2. **Command not found: `trim_galore`.** The conda package is `trim-galore` (hyphen), but the
   command is `trim_galore` (underscore).
3. **File not found.** The scripts look for the reference and FASTQ files in the folder they are
   run from, so run them from the data folder.

### Running somewhere other than CoCalc

`environment.yml` works with any conda or mamba installation:

```bash
mamba env create -f environment.yml
conda activate baseedit
```

Two things are not in the environment: FastQC (add `- fastqc` to `environment.yml`, or install it
separately; the pipeline needs it because of the `--fastqc` option) and R with the tidyverse.
--

## 2. Data
The FASTQ files used here are not included in this repository but are included in Cocalc folder: P00_Final_Project_Data/. It is a subset of the ublic amplicon sequencing data from Rothgangl et al. 2021 (mouse Hepa1-6 cells):
- GEO: GSE168365, SRA project: PRJNA707033
- Treated (ABEmax + sgRNA-mP01): SRR13865446, SRR13865447, SRR13865448, SRR13865449
- Untreated: SRR13865456
- Paired-end FASTQ files named SRR..._1.fastq.gz and SRR..._2.fastq.gz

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

## 6. How to run (on CoCalc)

This pipeline was run in a CoCalc project. The code is in "~/P00_Final_Project" (the files in this repository) and the data are in "~/P00_Final_Project_Data": the paired FASTQ files and the reference "pcsk9_amplicon.fa". The data are not stored in this repository. The scripts read and write files in the folder they are run from, so they are run from the data folder.

**1. Build the environment (once; skip if `baseedit` already exists)**

Check whether it exists:

```bash
~/bin/micromamba env list
```

If `baseedit` is not listed, build it:

```bash
cd ~/P00_Final_Project
~/bin/micromamba create -y -n baseedit -f environment.yml
```

**2. Go to the data folder**

```bash
cd ~/P00_Final_Project_Data
ls
```

You should see the reference genome "pcsk9_amplicon.fa" and the ten FastQ files `SRR..._1.fastq.gz` / `SRR..._2.fastq.gz` files.

**3. Run the shell pipeline** (trim, align, sort, index, pileup, count edits)

```bash
~/bin/micromamba run -n baseedit bash ~/P00_Final_Project/ngs_pipeline_BIOM_final.sh
```

It ends with `Pipeline complete, next run ABE_editing_analysis.R`.

**4. Run the R script** (percent editing table and heatmap)

```bash
Rscript ~/P00_Final_Project/ABE_editing_analysis.R
```

This uses CoCalc's system R with the tidyverse package.

**5. Output** (written to `~/P00_Final_Project_Data`)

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
