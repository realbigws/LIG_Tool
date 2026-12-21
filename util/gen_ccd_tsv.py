#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
gen_ccd_tsv.py -- build a LIG_Tool CCD override table (TSV) from components.cif

The LIG_Tool binary embeds a generated CCD lookup table (Ligand_Utility.cpp). Adding a
newly released ligand used to require regenerating that C++ file and recompiling.
This script produces an external override table instead:

    id <TAB> pdbx <TAB> cameo

    id    : 3-letter CCD component id (as it appears in the PDB HETATM resName column)
    pdbx  : _chem_comp.pdbx_type (e.g. HETAIN); falls back to _chem_comp.name /
            _chem_comp.pdbx_synonyms when the type is absent    cameo : CAMEO ligand class, derived from _chem_comp.pdbx_type with the same rule
            the builtin generator uses (Chemical_Component_Dictionary.cpp):
              HETAI / HETIC                     -> I  (ion)
              HETAIN / ATOMS / HETAC / HETAD    -> O  (organic)
              ATOMN                             -> N  (poly-nucleotide)
              ATOMP                             -> P  (peptide)
              anything else / missing           -> X  (unknown)

Excluded by default (for exact parity with the builtin table):
  * HOH          -- water is deliberately not a ligand in LIG_Tool
  * the 20 standard amino acids -- the builtin generator emits them in lower case,
    so they never match the upper-case PDB HETATM resName column. Keeping them in the
    TSV would make free/modified amino acids appear as ligands, which is a behaviour
    change. Use --keep-excluded if you really want them.

Usage:
    python3 gen_ccd_tsv.py --from-cif components.cif --out ccd_override.tsv
    python3 gen_ccd_tsv.py --from-cif components.cif.gz --out ccd_override.tsv

The generated file is sorted by id, so repeated runs on the same components.cif are
byte-identical (good for md5 pinning in logs / provenance).
"""

import argparse
import gzip
import os
import sys

# CAMEO classes, same rule as source_code/util_src/Chemical_Component_Dictionary.cpp
CAMEO_MAP = {
    "HETAI": "I",
    "HETIC": "I",
    "HETAIN": "O",
    "ATOMS": "O",
    "HETAC": "O",
    "HETAD": "O",
    "ATOMN": "N",
    "ATOMP": "P",
}

WATER = "HOH"
STANDARD_AA = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
}

WANTED_TAGS = (
    "_chem_comp.id",
    "_chem_comp.pdbx_type",
    "_chem_comp.name",
    "_chem_comp.pdbx_synonyms",
)


def read_text(path):
    """read components.cif or components.cif.gz as text"""
    if path.endswith(".gz"):
        with gzip.open(path, "rb") as fh:
            return fh.read().decode("utf-8", "replace")
    with open(path, "rb") as fh:
        return fh.read().decode("utf-8", "replace")


def tokenize(text):
    """very small mmCIF tokenizer: yields (kind, token) with kind in {TOKEN, VALUE}"""
    lines = text.splitlines()
    i = 0
    nlines = len(lines)
    while i < nlines:
        line = lines[i]
        if line.startswith(";"):  # semicolon-delimited multi-line text field
            buf = [line[1:]]
            i += 1
            while i < nlines and not lines[i].startswith(";"):
                buf.append(lines[i])
                i += 1
            i += 1  # closing ';'
            yield ("VALUE", "\n".join(buf))
            continue
        j = 0
        n = len(line)
        while j < n:
            c = line[j]
            if c in " \t\r":
                j += 1
                continue
            if c == "#":  # comment until end of line
                break
            if c in ("'", '"'):
                quote = c
                j += 1
                start = j
                while j < n:
                    if line[j] == quote and (j + 1 == n or line[j + 1] in " \t\r"):
                        break
                    j += 1
                yield ("VALUE", line[start:j])
                j += 1
            else:
                start = j
                while j < n and line[j] not in " \t\r":
                    j += 1
                yield ("TOKEN", line[start:j])
        i += 1


def is_structural(kind, tok):
    if kind != "TOKEN":
        return False
    low = tok.lower()
    return tok.startswith("_") or low.startswith("data_") or low in ("loop_", "stop_")


def parse_components(text):
    """return list of dicts (one per data_ block) with the wanted _chem_comp.* items"""
    toks = list(tokenize(text))
    blocks = []
    cur = None
    i = 0
    n = len(toks)
    while i < n:
        kind, tok = toks[i]
        low = tok.lower()
        if kind == "TOKEN" and low.startswith("data_"):
            cur = {}
            blocks.append(cur)
            i += 1
            continue
        if kind == "TOKEN" and low == "loop_":
            i += 1
            while i < n and toks[i][0] == "TOKEN" and toks[i][1].startswith("_"):
                i += 1
            while i < n and not is_structural(toks[i][0], toks[i][1]):
                i += 1
            continue
        if kind == "TOKEN" and tok.startswith("_"):
            tag = low
            value = None
            if i + 1 < n and not is_structural(toks[i + 1][0], toks[i + 1][1]):
                value = toks[i + 1][1]
                i += 2
            else:
                i += 1
            if cur is not None and tag in WANTED_TAGS and tag not in cur:
                cur[tag] = value
            continue
        i += 1
    return blocks


def clean_value(value):
    """normalise a CIF value; return '' for missing (?, .)"""
    if value is None:
        return ""
    value = " ".join(str(value).split())
    if value in ("?", "."):
        return ""
    return value


def cameo_of(pdbx_type):
    return CAMEO_MAP.get(pdbx_type.strip().upper(), "X")


def build_table(blocks, keep_excluded=False):
    """return (rows, stats) where rows is a list of (id, pdbx, cameo) sorted by id"""
    rows = []
    seen = set()
    stats = {
        "blocks": len(blocks),
        "no_id": 0,
        "duplicate": 0,
        "water": 0,
        "standard_aa": 0,
        "no_pdbx_type": 0,
    }
    for blk in blocks:
        cid = clean_value(blk.get("_chem_comp.id", "")).upper()
        if not cid:
            stats["no_id"] += 1
            continue
        if not keep_excluded:
            if cid == WATER:
                stats["water"] += 1
                continue
            if cid in STANDARD_AA:
                stats["standard_aa"] += 1
                continue
        if cid in seen:
            stats["duplicate"] += 1
            continue
        seen.add(cid)
        pdbx_type = clean_value(blk.get("_chem_comp.pdbx_type", ""))
        if not pdbx_type:
            stats["no_pdbx_type"] += 1
            # keep the row usable: fall back to name / synonyms for the pdbx column
            pdbx_type = clean_value(blk.get("_chem_comp.name", "")) or \
                clean_value(blk.get("_chem_comp.pdbx_synonyms", "")) or "?"
        rows.append((cid, pdbx_type, cameo_of(pdbx_type)))
    rows.sort(key=lambda r: r[0])
    return rows, stats


def write_tsv(rows, out_path):
    tmp = out_path + ".tmp"
    with open(tmp, "w", encoding="utf-8", newline="\n") as fh:
        for cid, pdbx, cameo in rows:
            fh.write("%s\t%s\t%s\n" % (cid, pdbx, cameo))
    os.replace(tmp, out_path)


def main(argv=None):
    ap = argparse.ArgumentParser(
        description="Generate a LIG_Tool CCD override TSV from components.cif(.gz)")
    ap.add_argument("--from-cif", required=True, metavar="CIF",
                    help="input components.cif or components.cif.gz")
    ap.add_argument("--out", default="ccd_override.tsv", metavar="TSV",
                    help="output TSV [default: ccd_override.tsv]")
    ap.add_argument("--keep-excluded", action="store_true",
                    help="keep HOH and the 20 standard amino acids (NOT recommended: "
                         "changes the ligand set relative to the builtin table)")
    args = ap.parse_args(argv)

    if not os.path.isfile(args.from_cif):
        sys.stderr.write("gen_ccd_tsv: input not found: %s\n" % args.from_cif)
        return 2

    text = read_text(args.from_cif)
    blocks = parse_components(text)
    rows, stats = build_table(blocks, keep_excluded=args.keep_excluded)
    write_tsv(rows, args.out)

    print("wrote %d entries to %s" % (len(rows), args.out))
    print("  data blocks       : %d" % stats["blocks"])
    print("  skipped (no id)   : %d" % stats["no_id"])
    print("  skipped (dup id)  : %d" % stats["duplicate"])
    if not args.keep_excluded:
        print("  skipped (HOH)     : %d" % stats["water"])
        print("  skipped (20 AA)   : %d" % stats["standard_aa"])
    print("  no pdbx_type      : %d (pdbx column fell back to name/synonyms, cameo=X)"
          % stats["no_pdbx_type"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
