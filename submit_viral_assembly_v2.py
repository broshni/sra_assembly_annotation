#!/usr/bin/env python3
"""
submit_viral_assembly.py

Reads a TSV file, finds rows where genbank_accessions is empty,
groups SRR runs by BioSample accession, and submits one IRMA assembly
job per BioSample via BV-BRC.

  - BioSample with 1 SRR  -> submitted directly with --srr-id
  - BioSample with N SRRs -> reads downloaded with fasterq-dump,
                             merged (cat), uploaded to workspace,
                             submitted with --paired-end-libs or
                             --single-end-lib

Usage:
    python submit_viral_assembly_v2.py <input_tsv> [output_workspace_path] [upload_workspace_path]

Example:
    python submit_viral_assembly_v2.py final_table_pipeline.tsv \\
        '/rbhattac@bvbrc/home/genomes/viruses/IAV' \\
        '/rbhattac@bvbrc/home/reads'

    # Use all defaults
    python submit_viral_assembly_v2.py final_table_pipeline.tsv
"""

import sys
import csv
import subprocess
import os
import tempfile
import shutil
from collections import defaultdict


# ---------------------------------------------------------------------------
# Configuration defaults
# ---------------------------------------------------------------------------
DEFAULT_WORKSPACE        = "/rbhattac@bvbrc/home/assembly"
DEFAULT_UPLOAD_WORKSPACE = "/rbhattac@bvbrc/home/reads"
STRATEGY = "IRMA"


# ---------------------------------------------------------------------------
# Helper: BV-BRC login check
# ---------------------------------------------------------------------------

def check_bvbrc_login():
    """Verify the user is logged into BV-BRC."""
    print("=== Checking BV-BRC login status ===")
    result = subprocess.run(["p3-whoami"], capture_output=True, text=True)
    if result.returncode != 0 or "logged out" in result.stdout.lower():
        print("ERROR: Not logged into BV-BRC. Run 'p3-login <username>' first.")
        sys.exit(1)
    print(result.stdout.strip())
    print()


# ---------------------------------------------------------------------------
# Helper: TSV parsing  – group by BioSample
# ---------------------------------------------------------------------------

def get_biosample_srr_map(tsv_path):
    """
    Parse the TSV and return an OrderedDict:
        { biosample_id : [srr1, srr2, ...] }
    Only rows where genbank_accessions is empty are included.
    Insertion order (first appearance of each BioSample) is preserved.
    """
    biosample_map = defaultdict(list)
    biosample_order = []

    required = ("Run", "BioSample", "genbank_accessions")

    with open(tsv_path, newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")

        for col in required:
            if col not in reader.fieldnames:
                print(f"ERROR: Column '{col}' not found in TSV header.")
                print(f"Columns found: {reader.fieldnames}")
                sys.exit(1)

        for row in reader:
            run       = row["Run"].strip()
            biosample = row["BioSample"].strip()
            genbank   = row["genbank_accessions"].strip()

            if run and biosample and not genbank:
                if biosample not in biosample_map:
                    biosample_order.append(biosample)
                biosample_map[biosample].append(run)

    # Return as list of (biosample, [srrs]) in original order
    return [(bs, biosample_map[bs]) for bs in biosample_order]


# ---------------------------------------------------------------------------
# Helper: download + merge reads for multiple SRRs
# ---------------------------------------------------------------------------

def download_srr(srr_id, out_dir):
    """
    Run fasterq-dump for one SRR into out_dir.
    Returns the list of fastq files produced (sorted).
    Raises RuntimeError on failure.
    """
    print(f"    Downloading {srr_id} with fasterq-dump ...")
    cmd = ["fasterq-dump", srr_id, "--outdir", out_dir, "--split-files", "--force"]
    result = subprocess.run(cmd, capture_output=True, text=True)
    if result.returncode != 0:
        raise RuntimeError(
            f"fasterq-dump failed for {srr_id}:\n{result.stderr.strip()}"
        )

    # Collect produced fastq files for this SRR
    files = sorted(
        os.path.join(out_dir, f)
        for f in os.listdir(out_dir)
        if f.startswith(srr_id) and f.endswith(".fastq")
    )
    if not files:
        raise RuntimeError(f"No FASTQ files found for {srr_id} in {out_dir}")

    print(f"      -> {[os.path.basename(f) for f in files]}")
    return files


def detect_layout(srr_files_list):
    """
    Determine if reads are paired-end or single-end.
    srr_files_list: list of per-SRR file lists, e.g. [[s1_1.fq, s1_2.fq], [s2_1.fq, s2_2.fq]]
    Returns 'paired' or 'single'.
    """
    counts = {len(f) for f in srr_files_list}
    if counts == {2}:
        return "paired"
    if counts == {1}:
        return "single"
    # Mixed – fall back to single (concatenate everything)
    print("    WARNING: inconsistent file counts across SRRs; treating as single-end.")
    return "single"


def merge_fastq_files(file_lists, layout, out_dir, biosample_id):
    """
    Concatenate per-SRR fastq files into merged output file(s).
    Returns (r1_path, r2_path) for paired, or (r1_path, None) for single.
    """
    if layout == "paired":
        r1_out = os.path.join(out_dir, f"{biosample_id}_merged_R1.fastq")
        r2_out = os.path.join(out_dir, f"{biosample_id}_merged_R2.fastq")

        r1_files = [flist[0] for flist in file_lists]
        r2_files = [flist[1] for flist in file_lists]

        print(f"    Merging R1 reads -> {os.path.basename(r1_out)}")
        _cat_files(r1_files, r1_out)

        print(f"    Merging R2 reads -> {os.path.basename(r2_out)}")
        _cat_files(r2_files, r2_out)

        return r1_out, r2_out

    else:  # single
        r1_out = os.path.join(out_dir, f"{biosample_id}_merged.fastq")
        all_files = [f for flist in file_lists for f in flist]

        print(f"    Merging single-end reads -> {os.path.basename(r1_out)}")
        _cat_files(all_files, r1_out)

        return r1_out, None


def _cat_files(input_paths, output_path):
    """Concatenate a list of files into output_path."""
    with open(output_path, "wb") as out_fh:
        for path in input_paths:
            with open(path, "rb") as in_fh:
                shutil.copyfileobj(in_fh, out_fh)


# ---------------------------------------------------------------------------
# Helper: job submission
# ---------------------------------------------------------------------------

def submit_single_srr(srr_id, biosample_id, workspace_output):
    """Submit a job using --srr-id (no local download needed)."""
    job_name = f"irma_{biosample_id}"
    cmd = [
        "p3-submit-viral-assembly",
        "--srr-id", srr_id,
        "--strategy", STRATEGY,
        workspace_output,
        job_name,
    ]
    return _run_submission(cmd)


def submit_merged_reads(r1_path, r2_path, biosample_id,
                        workspace_output, upload_workspace):
    """
    Submit a job using local merged read files.
    Files are uploaded to upload_workspace automatically via
    --workspace-upload-path.
    """
    job_name = f"irma_{biosample_id}"

    if r2_path:
        # Paired-end
        cmd = [
            "p3-submit-viral-assembly",
            "--workspace-upload-path", upload_workspace,
            "--overwrite",
            "--paired-end-libs", r1_path, r2_path,
            "--strategy", STRATEGY,
            workspace_output,
            job_name,
        ]
    else:
        # Single-end
        cmd = [
            "p3-submit-viral-assembly",
            "--workspace-upload-path", upload_workspace,
            "--overwrite",
            "--single-end-lib", r1_path,
            "--strategy", STRATEGY,
            workspace_output,
            job_name,
        ]

    return _run_submission(cmd)


def _run_submission(cmd):
    """Execute the submission command. Returns True on success."""
    print(f"  Command: {' '.join(cmd)}")
    result = subprocess.run(cmd, capture_output=True, text=True)

    if result.returncode == 0:
        print("  [OK] Job submitted successfully.")
        if result.stdout.strip():
            print(f"  Output: {result.stdout.strip()}")
        return True
    else:
        print("  [FAILED] Submission failed.")
        if result.stderr.strip():
            print(f"  Error: {result.stderr.strip()}")
        return False


# ---------------------------------------------------------------------------
# Helper: summary
# ---------------------------------------------------------------------------

def print_summary(biosample_groups, submitted, failed):
    total = len(biosample_groups)
    print("=" * 50)
    print("              Submission Summary")
    print("=" * 50)
    print(f"  Total BioSamples processed : {total}")
    print(f"  Successfully submitted     : {len(submitted)}")
    print(f"  Failed submissions         : {len(failed)}")

    if failed:
        print("\n  Failed BioSamples:")
        for bs in failed:
            print(f"    - {bs}")

    if submitted:
        print("\n  Submitted BioSamples:")
        for bs, srrs in submitted:
            tag = f"({len(srrs)} SRRs merged)" if len(srrs) > 1 else f"({srrs[0]})"
            print(f"    - {bs}  {tag}")

    print()


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    if len(sys.argv) < 2:
        print("Usage: python submit_viral_assembly.py <input_tsv> "
              "[output_workspace_path] [upload_workspace_path]")
        print("Example:")
        print(f"  python submit_viral_assembly.py final_table_pipeline.tsv \\")
        print(f"      '{DEFAULT_WORKSPACE}' '{DEFAULT_UPLOAD_WORKSPACE}'")
        sys.exit(1)

    input_tsv        = sys.argv[1]
    workspace_output = sys.argv[2] if len(sys.argv) > 2 else DEFAULT_WORKSPACE
    upload_workspace = sys.argv[3] if len(sys.argv) > 3 else DEFAULT_UPLOAD_WORKSPACE

    print(f"Input TSV         : {input_tsv}")
    print(f"Workspace output  : {workspace_output}")
    print(f"Upload workspace  : {upload_workspace}")
    print(f"Strategy          : {STRATEGY}")
    print()

    # Step 1: Check login
    check_bvbrc_login()

    # Step 2: Parse TSV -> {biosample: [srr, ...]}
    print("=== Grouping SRR IDs by BioSample (no GenBank accession) ===")
    biosample_groups = get_biosample_srr_map(input_tsv)

    if not biosample_groups:
        print("No BioSamples with missing GenBank accessions found. Nothing to submit.")
        sys.exit(0)

    print(f"Found {len(biosample_groups)} BioSample(s) to assemble:")
    for bs, srrs in biosample_groups:
        label = f"{len(srrs)} SRR(s): {', '.join(srrs)}"
        print(f"  - {bs}  ->  {label}")
    print()

    # Step 3: Submit one job per BioSample
    print("=== Submitting viral assembly jobs ===")
    submitted = []
    failed    = []

    for biosample, srr_list in biosample_groups:
        print(f"\nBioSample: {biosample}  (SRRs: {', '.join(srr_list)})")

        # ── Single SRR: submit directly ──────────────────────────────────
        if len(srr_list) == 1:
            print("  Mode: single SRR -> using --srr-id")
            ok = submit_single_srr(srr_list[0], biosample, workspace_output)

        # ── Multiple SRRs: download, merge, then submit ───────────────────
        else:
            print(f"  Mode: {len(srr_list)} SRRs -> downloading and merging reads")
            tmp_dir = tempfile.mkdtemp(prefix=f"irma_{biosample}_")
            try:
                # Download each SRR
                per_srr_files = []
                download_ok = True
                for srr in srr_list:
                    try:
                        files = download_srr(srr, tmp_dir)
                        per_srr_files.append(files)
                    except RuntimeError as e:
                        print(f"    ERROR: {e}")
                        download_ok = False
                        break

                if not download_ok:
                    print("  [FAILED] Aborting due to download error.")
                    ok = False
                else:
                    # Detect paired vs single-end
                    layout = detect_layout(per_srr_files)
                    print(f"  Detected layout: {layout}-end")

                    # Merge
                    r1, r2 = merge_fastq_files(
                        per_srr_files, layout, tmp_dir, biosample
                    )

                    # Submit
                    ok = submit_merged_reads(
                        r1, r2, biosample, workspace_output, upload_workspace
                    )

            finally:
                # Always clean up temp files
                shutil.rmtree(tmp_dir, ignore_errors=True)
                print(f"  Temp files cleaned up.")

        if ok:
            submitted.append((biosample, srr_list))
        else:
            failed.append(biosample)

    # Step 4: Summary
    print()
    print_summary(biosample_groups, submitted, failed)

    if submitted:
        print("Monitor job status with:")
        print("  p3-job-status <job-id>")
        print(f"Or check your workspace at: {workspace_output}")
        print()

    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()