#!/usr/bin/env python3
"""
annotate_influenza_genome_v2.py

Reads a genome_list TSV (SRR_ACCESSION <TAB> STRAIN_NAME), locates the
IRMA assembly FASTA files for each sample in the BV-BRC workspace
(produced by submit_viral_assembly.py), builds a combined multi-segment
FASTA locally, uploads it back to the workspace, and submits a
BV-BRC genome annotation job.

Usage:
    python annotate_influenza_genome_v2.py <genome_list> [assembly_workspace] [annotation_workspace]

Arguments:
    genome_list           TSV file: SRR_ACCESSION <TAB> STRAIN_NAME
    assembly_workspace    BV-BRC workspace path where IRMA jobs were written
                          (default: /rbhattac@bvbrc/home/genomes/viruses/IAV)
    annotation_workspace  BV-BRC workspace path for annotation output
                          (default: same as assembly_workspace)

Example:
    python annotate_influenza_genome_v2.py genome_list.tsv \\
        '/rbhattac@bvbrc/home/genomes/viruses/IAV'

Expected workspace layout (from submit_viral_assembly.py):
    <assembly_workspace>/.irma_SRRXXXX/
        A_PB2.fasta
        A_PB1.fasta
        A_PA.fasta
        A_HA_H5.fasta       (subtype suffix varies, e.g. H1, H3, H5)
        A_NP.fasta
        A_NA_N1.fasta       (subtype suffix varies, e.g. N1, N2)
        A_MP.fasta
        A_NS.fasta

Notes:
    - Requires BV-BRC CLI tools (p3-ls, p3-cp, p3-mkdir,
      p3-submit-genome-annotation) to be installed and in PATH.
    - You must be logged in: run 'p3-login <username>' first.
"""

import sys
import subprocess
import os
import tempfile


# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------
DEFAULT_WORKSPACE     = "/rbhattac@bvbrc/home/genomes/viruses/IAV"
TAXON_ID              = 11320
ORGANISM              = "Influenza A virus"
RECIPE                = "viral"
GENETIC_CODE          = 11
DOMAIN                = "Bacteria"          # required field by BV-BRC even for viruses
EXPECTED_SEGMENTS     = 8   # Influenza A has 8 segments


# ---------------------------------------------------------------------------
# BV-BRC workspace helpers
# ---------------------------------------------------------------------------

def run_cmd(cmd, check=True):
    """Run a shell command list, return CompletedProcess."""
    result = subprocess.run(cmd, capture_output=True, text=True)
    if check and result.returncode != 0:
        raise RuntimeError(
            f"Command failed: {' '.join(cmd)}\n"
            f"STDOUT: {result.stdout.strip()}\n"
            f"STDERR: {result.stderr.strip()}"
        )
    return result


def check_bvbrc_login():
    """Verify the user is logged into BV-BRC."""
    print("=== Checking BV-BRC login status ===")
    result = run_cmd(["p3-whoami"], check=False)
    if result.returncode != 0 or "logged out" in result.stdout.lower():
        print("ERROR: Not logged into BV-BRC. Run 'p3-login <username>' first.")
        sys.exit(1)
    print(result.stdout.strip())
    print()


def workspace_ls(ws_path):
    """
    List files/folders at a workspace path.
    Returns a list of entry names (not full paths), or [] if path doesn't exist.
    """
    result = run_cmd(["p3-ls", ws_path], check=False)
    if result.returncode != 0:
        return []
    # p3-ls returns one entry per line; strip whitespace
    return [line.strip() for line in result.stdout.splitlines() if line.strip()]


def workspace_file_exists(ws_path):
    """Return True if the workspace path exists (file or folder)."""
    parent = ws_path.rsplit("/", 1)[0]
    name   = ws_path.rsplit("/", 1)[-1]
    entries = workspace_ls(parent)
    return name in entries


def workspace_cp_to_local(ws_src, local_dst):
    """Copy a file from the BV-BRC workspace to a local path."""
    run_cmd(["p3-cp", f"ws:{ws_src}", local_dst])


def workspace_cp_from_local(local_src, ws_dst):
    """Copy a local file up to the BV-BRC workspace."""
    run_cmd(["p3-cp", local_src, f"ws:{ws_dst}"])


def workspace_mkdir(ws_path):
    """Create a directory in the BV-BRC workspace (no error if it exists)."""
    run_cmd(["p3-mkdir", ws_path], check=False)


# ---------------------------------------------------------------------------
# FASTA helpers
# ---------------------------------------------------------------------------

def build_combined_fasta(segment_files, sra_accn, output_path):
    """
    Concatenate per-segment FASTA files into a single multi-FASTA.
    Original IRMA FASTA headers are preserved exactly as-is.

    segment_files : list of (stem, local_fasta_path)
    sra_accn      : SRR accession string (used only for warnings)
    output_path   : local path for combined FASTA output
    Returns number of segments written.
    """
    segments_written = 0

    with open(output_path, "w") as out_fh:
        for stem, fasta_path in segment_files:
            header_seen = False
            with open(fasta_path, "r") as in_fh:
                for line in in_fh:
                    out_fh.write(line)   # write every line unchanged
                    if line.startswith(">"):
                        header_seen = True
            if not header_seen:
                print(f"    WARNING: No FASTA header found in {fasta_path}")
            else:
                segments_written += 1

    return segments_written


# ---------------------------------------------------------------------------
# Per-sample processing
# ---------------------------------------------------------------------------

def find_fasta_files_in_workspace(assembly_workspace, sra_accn):
    """
    Locate IRMA assembly FASTA files for a given SRR in the BV-BRC workspace.

    submit_viral_assembly.py writes output to:
        <assembly_workspace>/.irma_SRRXXXX/

    The FASTA files are placed directly in that folder by BV-BRC, named with
    IRMA conventions: A_PB2.fasta, A_HA_H5.fasta, A_NA_N1.fasta, etc.

    Original IRMA filenames and headers are preserved as-is.

    Returns (list of (original_stem, workspace_path) tuples, irma_dir string).
    E.g. stem "A_HA_H5" for file "A_HA_H5.fasta".
    """
    # Primary path (BV-BRC uses a leading dot for job output folders)
    irma_dir = f"{assembly_workspace}/.irma_{sra_accn}"
    entries  = workspace_ls(irma_dir)

    if not entries:
        # Fallback: without leading dot
        irma_dir = f"{assembly_workspace}/irma_{sra_accn}"
        entries  = workspace_ls(irma_dir)

    if not entries:
        return [], irma_dir

    # Keep only .fasta files (exclude subdirs and non-FASTA files)
    fasta_entries = [e for e in entries if e.lower().endswith(".fasta")]

    if not fasta_entries:
        return [], irma_dir

    # Build (original_stem, full_workspace_path) pairs — preserve IRMA names
    found = []
    for fname in fasta_entries:
        stem    = fname.rsplit(".", 1)[0]   # e.g. "A_HA_H5", "A_NA_N1", "A_MP"
        ws_path = f"{irma_dir}/{fname}"
        found.append((stem, ws_path))

    found.sort(key=lambda x: x[0])         # alphabetical sort
    return found, irma_dir


def process_sample(sra_accn, strain, assembly_workspace, annotation_workspace, tmpdir):
    """
    Full pipeline for one sample:
      1. Find FASTA files in workspace
      2. Download them locally
      3. Build combined multi-FASTA
      4. Upload combined FASTA to workspace
      5. Submit annotation job
    Returns True on success, False on failure.
    """
    print(f"\n{'─' * 60}")
    print(f"  Sample : {sra_accn}")
    print(f"  Strain : {strain}")
    print(f"{'─' * 60}")

    # Step 1: Find FASTA files in workspace
    print(f"  [1/5] Locating FASTA files in workspace...")
    segment_ws_files, irma_dir = find_fasta_files_in_workspace(assembly_workspace, sra_accn)

    if not segment_ws_files:
        print(f"  ERROR: No FASTA files found at workspace path:")
        print(f"         {irma_dir}")
        print(f"         Has the IRMA assembly job completed for {sra_accn}?")
        return False

    print(f"  Found {len(segment_ws_files)} FASTA file(s):")
    for seg, path in segment_ws_files:
        print(f"    - {seg}: {path}")

    if len(segment_ws_files) != EXPECTED_SEGMENTS:
        print(f"  WARNING: Expected {EXPECTED_SEGMENTS} segment FASTA files, found {len(segment_ws_files)}")

    # Step 2: Download FASTA files locally
    print(f"  [2/5] Downloading FASTA files from workspace...")
    local_sample_dir = os.path.join(tmpdir, sra_accn)
    os.makedirs(local_sample_dir, exist_ok=True)

    local_segment_files = []
    for segment, ws_path in segment_ws_files:
        local_path = os.path.join(local_sample_dir, f"{segment}.fasta")
        try:
            workspace_cp_to_local(ws_path, local_path)
            local_segment_files.append((segment, local_path))
            print(f"    Downloaded: {segment}.fasta")
        except RuntimeError as e:
            print(f"  ERROR downloading {segment}.fasta:\n{e}")
            return False

    # Step 3: Build combined multi-FASTA
    print(f"  [3/5] Building combined multi-FASTA...")
    combined_fasta_local = os.path.join(local_sample_dir, f"{sra_accn}.multi.fasta")
    n_written = build_combined_fasta(local_segment_files, sra_accn, combined_fasta_local)
    print(f"  Combined FASTA written: {combined_fasta_local}  ({n_written} segments)")

    # Step 4: Upload combined FASTA to workspace
    print(f"  [4/5] Uploading combined FASTA to workspace...")
    upload_dir  = f"{annotation_workspace}/{sra_accn}"
    ws_fasta    = f"{upload_dir}/{sra_accn}.multi.fasta"

    workspace_mkdir(upload_dir)
    try:
        workspace_cp_from_local(combined_fasta_local, ws_fasta)
        print(f"  Uploaded to: {ws_fasta}")
    except RuntimeError as e:
        print(f"  ERROR uploading combined FASTA:\n{e}")
        return False

    # Step 5: Submit annotation job
    print(f"  [5/5] Submitting annotation job...")
    genome_name    = f"{ORGANISM} {strain}"
    output_path    = f"{annotation_workspace}/{sra_accn}"
    output_name    = sra_accn

    cmd = [
        "p3-submit-genome-annotation",
        "--scientific-name", genome_name,
        "--taxonomy-id",     str(TAXON_ID),
        "--contigs-file",    f"ws:{ws_fasta}",
        "--recipe",          RECIPE,
        "--genetic-code",    str(GENETIC_CODE),
        "--domain",          DOMAIN,
        "--index-nowait",
        "--overwrite",
        "--public",
        output_path,
        output_name,
    ]

    print(f"  Command: {' '.join(cmd)}")

    result = run_cmd(cmd, check=False)
    if result.returncode == 0:
        print(f"  [OK] Annotation job submitted successfully.")
        if result.stdout.strip():
            print(f"  Output: {result.stdout.strip()}")
        return True
    else:
        print(f"  [FAILED] Annotation submission failed.")
        if result.stderr.strip():
            print(f"  Error: {result.stderr.strip()}")
        return False


# ---------------------------------------------------------------------------
# Input parsing
# ---------------------------------------------------------------------------

def parse_genome_list(genome_list_path):
    """
    Parse genome_list TSV: SRR_ACCESSION <TAB> STRAIN_NAME
    Returns list of (sra_accn, strain) tuples.
    """
    samples = []
    with open(genome_list_path, newline="", encoding="utf-8") as fh:
        for lineno, line in enumerate(fh, 1):
            line = line.rstrip("\n")
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.split("\t", 1)
            if len(parts) < 2:
                print(f"WARNING: Skipping malformed line {lineno}: {line!r}")
                continue
            sra_accn = parts[0].strip()
            strain   = parts[1].strip()
            if not sra_accn or not strain:
                print(f"WARNING: Skipping line {lineno} with empty fields: {line!r}")
                continue
            samples.append((sra_accn, strain))
    return samples


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    if len(sys.argv) < 2:
        print(__doc__)
        sys.exit(1)

    genome_list_path     = sys.argv[1]
    assembly_workspace   = sys.argv[2].rstrip("/") if len(sys.argv) > 2 else DEFAULT_WORKSPACE
    annotation_workspace = sys.argv[3].rstrip("/") if len(sys.argv) > 3 else assembly_workspace

    print("=" * 60)
    print("  BV-BRC Influenza Genome Annotation Submitter")
    print("=" * 60)
    print(f"  Genome list          : {genome_list_path}")
    print(f"  Assembly workspace   : {assembly_workspace}")
    print(f"  Annotation workspace : {annotation_workspace}")
    print(f"  Recipe               : {RECIPE}")
    print(f"  Taxon ID             : {TAXON_ID}")
    print()

    # Check login
    check_bvbrc_login()

    # Parse input
    samples = parse_genome_list(genome_list_path)
    if not samples:
        print("No valid samples found in genome list. Exiting.")
        sys.exit(0)

    print(f"=== Found {len(samples)} sample(s) to process ===")
    for sra, strain in samples:
        print(f"  {sra}  ->  {strain}")
    print()

    # Process each sample in a shared temp directory
    submitted = []
    failed    = []

    with tempfile.TemporaryDirectory(prefix="bvbrc_annotate_") as tmpdir:
        print(f"Using temp directory: {tmpdir}\n")
        for sra_accn, strain in samples:
            success = process_sample(
                sra_accn, strain,
                assembly_workspace,
                annotation_workspace,
                tmpdir
            )
            if success:
                submitted.append(sra_accn)
            else:
                failed.append(sra_accn)

    # Summary
    print(f"\n{'=' * 60}")
    print("              Annotation Submission Summary")
    print(f"{'=' * 60}")
    print(f"  Total samples processed : {len(samples)}")
    print(f"  Successfully submitted  : {len(submitted)}")
    print(f"  Failed                  : {len(failed)}")

    if submitted:
        print("\n  Submitted:")
        for s in submitted:
            print(f"    - {s}")

    if failed:
        print("\n  Failed:")
        for s in failed:
            print(f"    - {s}")

    print()
    if submitted:
        print("Monitor job status with:")
        print("  p3-job-status <job-id>")
        print(f"Or browse your workspace at: {annotation_workspace}")
        print()

    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()