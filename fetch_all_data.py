#!/usr/bin/env python3
"""Download all four GSE245561 samples and organize them into standard 10x dirs.

Downloads matrix.mtx.gz / features.tsv.gz / barcodes.tsv.gz for each GSM via
GEO FTP direct links, verifies gzip integrity, and places them in
samples/<GSM>_<name>/ ready for analyze.py.

Usage:
    python fetch_all_data.py
"""
import os
import gzip
import shutil
import subprocess
import time

BASE = os.path.dirname(os.path.abspath(__file__))
FTP = "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM7845nnn"
DL = os.path.join(BASE, "samples_dl")
SAMPLES = os.path.join(BASE, "samples")
os.makedirs(DL, exist_ok=True)
os.makedirs(SAMPLES, exist_ok=True)

SAMPLES_LIST = [
    ("GSM7845000", "GSM7845000_AF-TD-FAW-1"),
    ("GSM7845001", "GSM7845001_AF-TD-FAW-2"),
    ("GSM7845002", "GSM7845002_AF-TD-TED-2"),
    ("GSM7845003", "GSM7845003_AF-TTF-1"),
]


def curl_download(url, dest):
    """Resume-capable download with retries."""
    cmd = [
        "curl", "-L", "-4", "-sS", "--retry", "3", "--retry-delay", "5",
        "--max-time", "900", "-C", "-", "-o", dest, url,
    ]
    for attempt in range(5):
        r = subprocess.run(cmd, capture_output=True, text=True)
        if r.returncode == 0 and os.path.exists(dest) and os.path.getsize(dest) > 0:
            return True
        print(f"    retry {attempt + 1}/5 for {os.path.basename(dest)}", flush=True)
        time.sleep(8)
    return False


def verify_gzip(path):
    """Stream-decompress to confirm the gzip is not truncated."""
    n = 0
    with gzip.open(path, "rb") as f:
        while True:
            chunk = f.read(1 << 20)
            if not chunk:
                break
            n += len(chunk)
    return n


def main():
    for gsm, name in SAMPLES_LIST:
        print(f"=== {gsm} ({name}) ===", flush=True)
        remote = f"{FTP}/{gsm}/suppl/{name}"
        local_dir = os.path.join(SAMPLES, name)
        os.makedirs(local_dir, exist_ok=True)
        for token, suffix in [
            ("matrix", "_matrix.mtx.gz"),
            ("features", "_features.tsv.gz"),
            ("barcodes", "_barcodes.tsv.gz"),
        ]:
            dest = os.path.join(local_dir, f"{token}.mtx.gz" if token == "matrix"
                                else f"{token}.tsv.gz")
            if os.path.exists(dest):
                try:
                    n = verify_gzip(dest)
                    print(f"  {os.path.basename(dest)}: already OK ({n} bytes)", flush=True)
                    continue
                except Exception:
                    print(f"  {os.path.basename(dest)}: corrupt, re-downloading", flush=True)
                    os.remove(dest)
            url = f"{remote}{suffix}"
            print(f"  downloading {os.path.basename(dest)} ...", flush=True)
            if not curl_download(url, dest):
                raise SystemExit(f"Failed to download {url}")
            n = verify_gzip(dest)
            print(f"  {os.path.basename(dest)}: OK ({n} bytes decompressed)", flush=True)
    print("ALL_SAMPLES_READY", flush=True)
    print("Sample directories:", sorted(os.listdir(SAMPLES)), flush=True)


if __name__ == "__main__":
    main()
