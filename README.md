# SRA Assembly & Annotation Pipeline

A collection of Python scripts for pulling viral sequencing data from NCBI (SRA/BioSample/GenBank), checking what's already been assembled or annotated in [BV-BRC](https://www.bv-brc.org/), and submitting new IRMA assembly and genome annotation jobs for the samples that are still missing. The scripts were built around an Influenza A workflow but the NCBI-facing steps are general-purpose.

The scripts are meant to be run in sequence as a loosely-coupled pipeline — each one reads a table produced by an earlier step and writes a table consumed by a later one. They are not wired together by a single driver script, so you run them one at a time and pass files along yourself.

## Pipeline overview

| Step | Script | Purpose | Input | Output |
|---|---|---|---|---|
| 1 | `fetch_sra_runs_by_bioproject.py` | Pull all SRA run metadata for one or more BioProjects | BioProject accession(s) | `sra_runinfo.tsv`/`.csv` |
| 2 | `extract_sra_metadata.py` | Enrich a list of SRA IDs with BioSample attributes and reshape for BV-BRC upload | list of SRA IDs (`.txt`) | Excel workbook (`Raw Data` + `BVBRC` sheets) |
| 3 | `biosample_to_genbank.py` | Look up GenBank (nuccore) accessions already linked to a BioSample | BioSample accession(s) | CSV/TSV of linked GenBank accessions |
| 4 | `join_tables_by_biosample.py` | Join the SRA table with the GenBank table on BioSample to see which samples already have GenBank records | SRA table + GenBank table | joined TSV/CSV |
| 5 | `sra_in_bvbrc.py` | Check which SRA accessions already exist as genomes in BV-BRC | CSV with a `Run` column | CSV with an `exists_in_bv_brc` column |
| 6 | `submit_viral_assembly_v2.py` | Submit BV-BRC IRMA assembly jobs for BioSamples that still have no GenBank accession | joined TSV from step 4 | IRMA assembly jobs in BV-BRC |
| 7 | `annotate_influenza_genome_v2.py` | Collect IRMA segment FASTAs, combine them, and submit a BV-BRC genome annotation job | genome list TSV (SRR + strain name) | genome annotation jobs in BV-BRC |

In short: steps 1-2 gather metadata from NCBI, steps 3-5 figure out which samples are already assembled/annotated elsewhere, and steps 6-7 assemble and annotate the ones that are missing.

## Requirements

- Python 3.8+
- Python packages: `biopython`, `pandas`, `requests`, `openpyxl`
- [NCBI EDirect](https://www.ncbi.nlm.nih.gov/books/NBK179288/) (`esearch`/`efetch`) — used by `extract_sra_metadata.py`
- [SRA Toolkit](https://github.com/ncbi/sra-tools) (`fasterq-dump`) — used by `submit_viral_assembly_v2.py`
- [BV-BRC CLI](https://www.bv-brc.org/docs/cli_tutorial/index.html) (`p3-whoami`, `p3-login`, `p3-ls`, `p3-cp`, `p3-mkdir`, `p3-submit-viral-assembly`, `p3-submit-genome-annotation`) — used by `submit_viral_assembly_v2.py` and `annotate_influenza_genome_v2.py`, and you must be logged in (`p3-login <username>`) before running those two scripts

Install the Python dependencies:

```bash
pip install biopython pandas requests openpyxl
```

An NCBI Entrez account email is required for any script that talks to Entrez (`--email`), and an NCBI API key is recommended (`--api-key`/`--api_key`) to raise the request rate limit.

## Scripts

### 1. `fetch_sra_runs_by_bioproject.py`

Fetches all SRA runs (RunInfo) for one or more BioProject accessions using Biopython's Entrez client, with on-disk caching and retry/backoff so repeated runs don't hammer NCBI.

```bash
python fetch_sra_runs_by_bioproject.py \
    --bioprojects PRJNA1122849 PRJNA123456 \
    --email you@example.com \
    --output sra_runinfo.tsv --format tsv \
    --cache-dir cache_ncbi
```

You can also pass `--bioproject-file` with one accession per line instead of `--bioprojects`, and optionally restrict results with `--sra-mindate`/`--sra-maxdate` (`YYYY-MM-DD`).

### 2. `extract_sra_metadata.py`

Given a plain-text file of SRA run IDs, fetches SRA RunInfo and the linked BioSample attributes (via local NCBI EDirect calls), cleans up geographic location fields (splitting into country/state/city and expanding US state abbreviations), and writes an Excel workbook with two sheets: `Raw Data` (everything pulled from SRA + BioSample) and `BVBRC` (a subset of columns renamed and reshaped for a BV-BRC metadata upload, including a constructed `genome_name`/`strain`).

```bash
python extract_sra_metadata.py list_sra_ids.txt outputfile.xlsx
```

Notes:
- Requires NCBI EDirect installed locally; the path is set via the `edirect_path` variable near the top of the script — update it to match your machine before running.
- Uses `GeoLocation.csv` (included in this repo) to map each sample's country to a BV-BRC "geographic group".
- The subtype/H-type/N-type columns are currently hardcoded to H5N1 (`subtype`, `h_type`, `n_type`) — edit these if you're working with a different subtype.

### 3. `biosample_to_genbank.py`

Looks up nucleotide (GenBank/nuccore) records linked to a BioSample accession via Entrez `elink`, along with a best-effort submission/publication date for each record.

```bash
# single BioSample
python biosample_to_genbank.py SAMN12345678 --email you@example.com --out results.csv

# batch mode from a CSV/TSV with a BioSample column
python biosample_to_genbank.py --input_csv biosamples.csv --email you@example.com --out results.csv
python biosample_to_genbank.py --input_csv samples.tsv --column sample_id --email you@example.com --out results.tsv --format tsv
```

Add `--efetch-date` to fall back to fetching the full GenBank XML record when a date isn't available from the summary (slower, but more complete).

### 4. `join_tables_by_biosample.py`

Joins an SRA table (e.g. the output of step 1) with a GenBank table (e.g. the output of step 3) on a shared BioSample column. GenBank rows are grouped by BioSample first, so a BioSample with multiple GenBank records gets pipe-separated `genbank_accessions`, `genbank_titles`, `genbank_dates`, and combined `genbank_records` fields attached to every matching SRA row.

```bash
python join_tables_by_biosample.py \
    --sra-table sra.tsv --genbank-table genbank.tsv --out joined.tsv
```

Column names can be overridden with `--sra-biosample-col`, `--gb-biosample-col`, `--gb-accession-col`, and `--gb-title-col` if your files use different headers; the script also tries several common column-name fallbacks automatically. Output format (CSV vs TSV) is inferred from the `--out` extension unless `--format` is set explicitly.

The `genbank_accessions` column in the joined output is what `submit_viral_assembly_v2.py` (step 6) checks to decide whether a sample still needs to be assembled.

### 5. `sra_in_bvbrc.py`

Checks a list of SRA run accessions against the BV-BRC genome API to see which ones already exist as genomes in BV-BRC, and adds an `exists_in_bv_brc` boolean column to the input table.

```bash
python sra_in_bvbrc.py
```

This script currently has its input/output paths and the SRA column name set as constants at the top of the file (`INPUT_CSV`, `OUTPUT_CSV`, `SRA_COLUMN`) rather than command-line arguments — edit those before running.

### 6. `submit_viral_assembly_v2.py`

Reads a TSV (typically the output of step 4), finds rows where `genbank_accessions` is empty, groups the corresponding SRA runs by BioSample, and submits one BV-BRC IRMA assembly job per BioSample:

- A BioSample backed by a single SRA run is submitted directly with `--srr-id` (no download needed).
- A BioSample backed by multiple SRA runs has each run downloaded with `fasterq-dump`, concatenated into merged paired- or single-end FASTQs, uploaded to a BV-BRC workspace, and submitted with `--paired-end-libs`/`--single-end-lib`.

```bash
python submit_viral_assembly_v2.py final_table_pipeline.tsv \
    '/username@bvbrc/home/genomes/viruses/IAV' \
    '/username@bvbrc/home/reads'

# or use the built-in defaults
python submit_viral_assembly_v2.py final_table_pipeline.tsv
```

Requires the BV-BRC CLI and an active `p3-login` session; the script checks login status before doing anything else. Default workspace paths are set as constants (`DEFAULT_WORKSPACE`, `DEFAULT_UPLOAD_WORKSPACE`) near the top of the file — update them for your own BV-BRC account.

### 7. `annotate_influenza_genome_v2.py`

For each sample in a genome list, locates the per-segment IRMA assembly FASTA files that `submit_viral_assembly_v2.py` produced in the BV-BRC workspace, downloads them, concatenates them into one combined multi-segment FASTA, uploads that back to the workspace, and submits a BV-BRC genome annotation job.

```bash
python annotate_influenza_genome_v2.py genome_list.tsv \
    '/username@bvbrc/home/genomes/viruses/IAV'
```

- `genome_list.tsv` is a two-column, tab-separated file: `SRR_ACCESSION<TAB>STRAIN_NAME` (blank lines and lines starting with `#` are skipped).
- Expects 8 segment FASTAs per sample (Influenza A has 8 genome segments); it will warn if it finds a different number.
- Annotation defaults (`TAXON_ID`, `ORGANISM`, `RECIPE`, `GENETIC_CODE`) are set as constants near the top of the file for Influenza A — change these for other organisms.
- Also requires the BV-BRC CLI and an active `p3-login` session.

## Data files

- `GeoLocation.csv` — a lookup table mapping country/location names to BV-BRC "geographic group" regions, used by `extract_sra_metadata.py`.

## A few things to know before running this

- Several scripts have machine-specific defaults hardcoded near the top of the file rather than exposed as CLI flags — notably the EDirect path in `extract_sra_metadata.py`, the input/output CSV paths in `sra_in_bvbrc.py`, and the BV-BRC workspace paths in `submit_viral_assembly_v2.py`/`annotate_influenza_genome_v2.py`. Review and edit these before running on a new machine or account.
- Scripts that hit NCBI Entrez require `--email` (an NCBI requirement) and respect a rate limit; passing `--api-key`/`--api_key` speeds this up.
- Scripts that submit to BV-BRC require the BV-BRC CLI to be installed and an active login session (`p3-login <username>`).
