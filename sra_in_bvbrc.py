#checks whether a sra exists in bv-brc


import csv
import math
import time
from pathlib import Path
from typing import List, Set

import pandas as pd
import requests

BASE_URL = "https://www.bv-brc.org/api/genome/"
INPUT_CSV = "/Users/rbhattac/Desktop/BV-BRC_Flu_SRA/All_no_genbank_Mar16.csv"      # change this
OUTPUT_CSV = "/Users/rbhattac/Desktop/BV-BRC_Flu_SRA/All_sra_exists_results.csv"
SRA_COLUMN = "Run"      # change if your column has a different name

# Safer than the theoretical max of ~3125, since one SRA may map to multiple rows.
# Keep batch size modest to avoid extremely long URLs; we'll also further split
# a batch by URL length in fetch_existing_sras to prevent HTTP 414 errors.
BATCH_SIZE = 200
TIMEOUT = 60
# maximum safe URL length for GET requests (conservative)
MAX_URL_LEN = 2000


def chunked(items: List[str], size: int):
    for i in range(0, len(items), size):
        yield items[i:i + size]


def build_query_url(sras: List[str]) -> str:
    # Example pattern:
    # ?in(sra_accession,(SRR1,SRR2))&select(sra_accession)&limit(25000,0)
    joined = ",".join(sras)
    return (
        f"{BASE_URL}"
        f"?in(sra_accession,({joined}))"
        f"&select(sra_accession)"
        f"&limit(25000,0)"
    )


def fetch_existing_sras(batch: List[str]) -> Set[str]:
    # The BV-BRC API limits the request URI; split the provided batch into
    # smaller sub-batches such that the generated URL length stays below
    # MAX_URL_LEN. Then query each sub-batch and aggregate results.
    headers = {"Accept": "application/json"}
    found = set()

    # helper to query a sub-batch and extract sra_accession values
    def _query(subbatch: List[str]):
        url = build_query_url(subbatch)
        try:
            r = requests.get(url, headers=headers, timeout=TIMEOUT)
            r.raise_for_status()
        except requests.exceptions.HTTPError as e:
            # propagate for caller to see, but include URL length info
            raise
        data = r.json()
        local = set()
        if isinstance(data, list):
            for row in data:
                if isinstance(row, dict) and row.get("sra_accession"):
                    local.add(str(row["sra_accession"]).strip())
        elif isinstance(data, dict):
            for key in ("items", "data", "results"):
                if key in data and isinstance(data[key], list):
                    for row in data[key]:
                        if isinstance(row, dict) and row.get("sra_accession"):
                            local.add(str(row["sra_accession"]).strip())
                    break
        return local

    # Build sub-batches by accumulating SRAs until the URL would exceed MAX_URL_LEN
    subbatch = []
    for s in batch:
        candidate = subbatch + [s]
        # rough URL length estimate
        est_url = len(build_query_url(candidate))
        if est_url <= MAX_URL_LEN:
            subbatch = candidate
        else:
            # query current subbatch
            if subbatch:
                found.update(_query(subbatch))
                time.sleep(0.15)
            # start new subbatch with current s
            subbatch = [s]

    # final subbatch
    if subbatch:
        found.update(_query(subbatch))

    return found


def main():
    df = pd.read_csv(INPUT_CSV, dtype=str)

    if SRA_COLUMN not in df.columns:
        raise ValueError(f"Column '{SRA_COLUMN}' not found in {INPUT_CSV}. Columns: {list(df.columns)}")

    # Clean input
    input_sras = (
        df[SRA_COLUMN]
        .dropna()
        .astype(str)
        .str.strip()
    )
    input_sras = input_sras[input_sras != ""].tolist()

    # Keep unique SRAs for querying, but preserve original order for output
    unique_sras = list(dict.fromkeys(input_sras))

    all_found = set()

    total_batches = math.ceil(len(unique_sras) / BATCH_SIZE)
    for i, batch in enumerate(chunked(unique_sras, BATCH_SIZE), start=1):
        print(f"Querying batch {i}/{total_batches} with {len(batch)} SRAs...")
        found = fetch_existing_sras(batch)
        all_found.update(found)
        time.sleep(0.2)  # polite pause

    # Add existence result back onto the original input DataFrame (preserve all rows)
    # Create a cleaned SRA column for matching (strip whitespace); treat NA/empty as not found
    cleaned = (
        df[SRA_COLUMN]
        .astype(str)
        .fillna("")
        .str.strip()
    )

    df["exists_in_bv_brc"] = cleaned.isin(all_found)

    # Write the augmented input table (original columns + exists_in_bv_brc)
    df.to_csv(OUTPUT_CSV, index=False)
    print(f"Done. Wrote {OUTPUT_CSV} (original input with exists_in_bv_brc column)")
    print(df["exists_in_bv_brc"].value_counts(dropna=False))


if __name__ == "__main__":
    main()