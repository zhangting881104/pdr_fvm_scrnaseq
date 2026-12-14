#!/usr/bin/env python3
"""Download the 3 missing GSE245561 samples via per-GSM direct links with resume.
Sample GSM7845003 is already present in samples/ from the earlier partial tar.
"""
import os, subprocess, sys, time

BASE = "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM7845nnn"
OUT = "samples_dl"
os.makedirs(OUT, exist_ok=True)

SAMPLES = [
    ("GSM7845000", "GSM7845000_AF-TD-FAW-1"),
    ("GSM7845001", "GSM7845001_AF-TD-FAW-2"),
    ("GSM7845002", "GSM7845002_AF-TD-TED-2"),
]

def download(url, dest, expect=None):
    """Use curl with retry + resume (-C -). Returns True if file looks complete."""
    if os.path.exists(dest):
        size = os.path.getsize(dest)
        if expect and size >= expect:
            print(f"  SKIP {os.path.basename(dest)} ({size} bytes)", flush=True)
            return True
    cmd = ["curl", "-L", "-4", "-sS", "--retry", "3", "--retry-delay", "5",
           "--max-time", "600", "-C", "-", "-o", dest, "-w",
           "HTTP=%{http_code} SIZE=%{size_download} SPEED=%{speed_download}",
           url]
    print(f"  GET {os.path.basename(dest)}", flush=True)
    for attempt in range(5):
        r = subprocess.run(cmd, capture_output=True, text=True)
        print(f"    try{attempt+1}: {r.stdout.strip()} rc={r.returncode}", flush=True)
        if os.path.exists(dest):
            sz = os.path.getsize(dest)
            if expect and sz >= expect:
                return True
            if r.returncode == 0 and (not expect or sz == expect):
                return True
        time.sleep(8)
    return False

def main():
    for gsm, fname in SAMPLES:
        base = f"{BASE}/{gsm}/suppl/{fname}"
        print(f"=== {gsm} ===", flush=True)
        # features + barcodes are tiny (333KB / 6-10KB)
        for token, suffix in [("features", "features.tsv.gz"),
                              ("barcodes", "barcodes.tsv.gz")]:
            url = f"{base}_{suffix}"
            dest = os.path.join(OUT, f"{gsm}_{token}.tsv.gz")
            download(url, dest, expect=None)
        # matrix ~15MB; resume-capable
        url = f"{base}_matrix.mtx.gz"
        dest = os.path.join(OUT, f"{gsm}_matrix.mtx.gz")
        ok = download(url, dest, expect=None)
        print(f"  RESULT {gsm}: {'OK' if ok else 'INCOMPLETE'}", flush=True)
    print("ALL_DONE", flush=True)

if __name__ == "__main__":
    main()
