#!/usr/bin/env python3
"""Verify gzip integrity of downloaded GSM files and organize into standard 10x dirs."""
import os, gzip, shutil

BASE = os.path.dirname(os.path.abspath(__file__))
DL = os.path.join(BASE, "samples_dl")
SAMPLES = os.path.join(BASE, "samples")

MAP = {
    "GSM7845000": ("GSM7845000_AF-TD-FAW-1",),
    "GSM7845001": ("GSM7845001_AF-TD-FAW-2",),
    "GSM7845002": ("GSM7845002_AF-TD-TED-2",),
    "GSM7845003": ("GSM7845003_AF-TTF-1",),  # already in samples/
}

def verify(path):
    """Stream-decompress to confirm gzip is not truncated."""
    n = 0
    with gzip.open(path, "rb") as f:
        while True:
            chunk = f.read(1 << 20)
            if not chunk:
                break
            n += len(chunk)
    return n

def copy_if_needed(src, dst):
    if not os.path.exists(dst) or os.path.getsize(dst) != os.path.getsize(src):
        shutil.copyfile(src, dst)

ok = True
for gsm, (fname,) in MAP.items():
    if gsm == "GSM7845003":
        d = os.path.join(SAMPLES, "GSM7845003_AF-TTF-1")
        # verify existing files
        for token in ("matrix.mtx.gz", "features.tsv.gz", "barcodes.tsv.gz"):
            p = os.path.join(d, token)
            try:
                nbytes = verify(p)
                print(f"{gsm}/{token}: OK ({nbytes} bytes decompressed)", flush=True)
            except Exception as e:
                print(f"{gsm}/{token}: FAIL {e}", flush=True)
                ok = False
        continue

    d = os.path.join(SAMPLES, fname)
    os.makedirs(d, exist_ok=True)
    srcs = {
        "matrix.mtx.gz": os.path.join(DL, f"{gsm}_matrix.mtx.gz"),
        "features.tsv.gz": os.path.join(DL, f"{gsm}_features.tsv.gz"),
        "barcodes.tsv.gz": os.path.join(DL, f"{gsm}_barcodes.tsv.gz"),
    }
    for token, src in srcs.items():
        if not os.path.exists(src):
            print(f"{gsm}/{token}: MISSING SOURCE", flush=True)
            ok = False
            continue
        try:
            nbytes = verify(src)
            print(f"{gsm}/{token}: OK ({nbytes} bytes decompressed)", flush=True)
        except Exception as e:
            print(f"{gsm}/{token}: GZIP FAIL {e}", flush=True)
            ok = False
            continue
        copy_if_needed(src, os.path.join(d, token))

print("ALL_OK" if ok else "HAS_ERRORS", flush=True)
print("SAMPLE DIRS:", sorted(os.listdir(SAMPLES)), flush=True)
