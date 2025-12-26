#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Parse GSE25401 series matrix to extract sample metadata (obese vs lean)."""

import gzip
import os
import re

DATA_DIR = os.path.join(os.path.dirname(os.path.dirname(__file__)), "data", "GSE25401")
MATRIX_FILE = os.path.join(DATA_DIR, "GSE25401_series_matrix.txt.gz")
OUT_META = os.path.join(DATA_DIR, "GSE25401_sample_meta.tsv")

geo_accession = []
title = []
chars_lines = []

with gzip.open(MATRIX_FILE, "rt", errors="replace") as f:
    for line in f:
        if line.startswith("!Sample_geo_accession"):
            geo_accession = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
        elif line.startswith("!Sample_title"):
            title = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
        elif line.startswith("!Sample_characteristics_ch1"):
            vals = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            chars_lines.append(vals)
        elif line.startswith("!series_matrix_table_begin"):
            break

n = len(geo_accession)
print(f"Found {n} samples")

# Determine group from title (e.g., WAT_Obese [48] or WAT_Nonobese [13])
groups = []
for t in title:
    if "Obese" in t and "Nonobese" not in t:
        groups.append("obese")
    elif "Nonobese" in t:
        groups.append("lean")
    else:
        groups.append("unknown")

# Write metadata file
with open(OUT_META, "w", newline="") as out:
    out.write("sample\tgroup\ttitle\n")
    for i in range(n):
        out.write(f"{geo_accession[i]}\t{groups[i]}\t{title[i]}\n")

print(f"Wrote {OUT_META}")
print(f"Groups: {groups.count('obese')} obese, {groups.count('lean')} lean, {groups.count('unknown')} unknown")
