# LIG_Tool

[![Version](https://img.shields.io/badge/version-1.07--tsv-blue.svg)](#version--changelog)
[![Language](https://img.shields.io/badge/language-C%2B%2B-informational.svg)](#build-from-source)

**`LIG_Tool`** is a high-speed C++ command-line tool for extracting macromolecular chains, small-molecule ligands (`HETATM`), binding-site residues, and point-cloud (`PC`) representations directly from PDB structures—powered by the wwPDB Chemical Component Dictionary (CCD) with external zero-recompile TSV overrides and positive/negative CCD filtering.

---

## Key Features

- **Automated ligand and receptor extraction**: Separates protein chains and contacting ligands into clean PDB files using customizable chain-length (`-n`), binding-distance (`-d`), minimum binding-residue (`-m`), minimum contact-atom (`-M`), and minimum ligand-atom (`-N`) cutoffs.
- **CAMEO ligand class filtering (`-t`)**: Filters ligands by chemical class: `I` (Ion), `O` (Organic small molecule), `P` (Peptide/polymeric), `N` (Nucleotide/poly-nucleotide), and `X` (Other/unknown).
- **Zero-recompile external CCD override table (`--ccd-tsv`, v1.07-tsv)**: Combines the built-in 36,861-entry CCD table with an external tab-separated override file (`util/gen_ccd_tsv.py` from wwPDB `components.cif`) so newly released PDB ligands are recognized immediately without recompiling C++.
- **Strict-by-default unknown-CCD protection (`--ccd-strict` / `--ccd-warn`)**: Never silently drops unrecognized `HETATM` ligands—aborts with a clear diagnostic (`exit 3`) by default, or logs coverage warnings when `--ccd-warn` is explicitly requested.
- **Positive whitelist (`--ccd-keep`) and negative blacklist (`-f`)**: Supports extracting only specified target CCD IDs (`--ccd-keep <file>`, mutually exclusive with `-f`) or filtering out crystallization artifacts using bundled BioLiP, Binding MOAD, P2Rank, and scPDB artifact lists in `filter_data/`.
- **Binding-site point clouds & utility suite (`-O`, `util/`)**: Outputs labeled receptor/ligand point clouds (Cα+Cβ, backbone+Cβ, or full-atom) alongside helper binaries for coordinate conversion, DCC/DCA pocket evaluation, and contact-residue extraction.

---

## Build from Source

Requires `g++` and `make` (optional Python 3 for `util/gen_ccd_tsv.py`).

```bash
git clone https://github.com/realbigws/LIG_Tool.git
cd LIG_Tool

# Compile ./LIG_Tool and helper binaries in ./util/
cd source_code
make
cd ..
```

Verify the binary and embedded CCD fingerprint:

```bash
./LIG_Tool --version
```

---

## Quickstart & Usage Examples

```bash
# 1. Extract protein chains and contacting ligands (defaults: -d 4.0 Å, -n 25, -t IOPNX)
./LIG_Tool -i examples/1paz.pdb

# 2. Extract ligands together with detailed chain/ligand/binding log files (-l 1)
./LIG_Tool -i examples/1paz.pdb -l 1

# 3. Export binding-site point cloud (PC) in the current directory
./LIG_Tool -i examples/1paz.pdb -O ./

# 4. Generate scPDB-style full-atom binding pockets (-d 6.5 Å, organic/peptide/other ligands)
./LIG_Tool -i examples/10mh.pdb -l 1 -d 6.5 -O ./ -T 1 -t 'OPX'

# 5. Exclude unwanted/artifact ligands using a blacklist file (-f)
./LIG_Tool -i examples/1paz.pdb -l 1 -f filter_data/biolip_artifact_list

# 6. Extract ONLY specific target ligands using a positive whitelist (--ccd-keep)
#    (keep.txt contains one 3-letter CCD code per line, e.g., HEM; mutually exclusive with -f)
./LIG_Tool -i examples/1paz.pdb --ccd-keep keep.txt -p ./chains -q ./ligands

# 7. Use an external CCD override table generated from wwPDB components.cif
python3 util/gen_ccd_tsv.py --from-cif components.cif.gz --out ccd_override.tsv
./LIG_Tool -i examples/1paz.pdb --ccd-tsv ccd_override.tsv

# 8. Convert extracted receptor and ligand PDBs to labeled XYZ point clouds
util/PDB_To_XYZ -i 1pazA.pdb -o 1pazA.xyz -a 1
util/PDB_To_XYZ -i 1paz_CU__0___.pdb -o 1paz_CU__0___.xyz -f 1
```

---

## Command-Line Reference

```text
Usage: ./LIG_Tool <-i input_pdb> [-o out_name] [-p chain_root] [-q ligand_root]
                  [-L log_root] [-n length_cut] [-d distance_cut] [-l log]
                  [-O PC_out] [-T PC_type] [-t LG_type] [-f filter | --ccd-keep file]
                  [-m mincut] [-M atomcut] [-N minnum]
                  [--ccd-tsv tsv] [--ccd-strict | --ccd-warn] [--version]
```

### Core I/O & Cutoff Options

| Option | Default | Description |
|---|---|---|
| `-i <pdb>` | *(required)* | Input PDB file (e.g., `examples/1paz.pdb`). |
| `-o <name>` | `<input_basename>` | Base prefix for generated output files. |
| `-p <dir>` | `./` | Output directory for extracted protein chains. |
| `-q <dir>` | `./` | Output directory for extracted ligand PDB files. |
| `-n <int>` | `25` | Minimum polymer chain length cutoff (residues). |
| `-d <float>` | `4.0` | Heavy-atom distance cutoff (Å) defining ligand–receptor contacts. |
| `-l <0\|1>` | `0` | Write binding/chain/ligand log files (`1` = enable, `0` = disable). |
| `-L <dir>` | *(none)* | Output directory for log files (when `-l 1`). |
| `-m <int>` | `1` | Minimum number of contacting binding residues required to keep a ligand. |
| `-M <int>` | `1` | Minimum number of contacting receptor atoms required to keep a ligand. |
| `-N <int>` | `1` | Minimum number of heavy atoms in a ligand. |

### Ligand Classification, Filtering & Point-Cloud Options

| Option | Default | Description |
|---|---|---|
| `-t <classes>` | `IOPNX` | Subset of CAMEO ligand classes to retain: `I` = ion, `O` = organic, `P` = peptide, `N` = nucleotide, `X` = other/unknown. |
| `-f <file>` | *(none)* | **Blacklist**: file listing CCD codes to exclude (one per line). Mutually exclusive with `--ccd-keep`. |
| `--ccd-keep <file>` | *(none)* | **Whitelist** (v1.07-tsv): positive selection file listing the only CCD codes to extract (one per line). Mutually exclusive with `-f` (supplying both exits `2`). |
| `-O <dir>` | *(none)* | Output directory for binding-residue point-cloud (`.pc_xyz`) files. |
| `-T <-1\|0\|1>` | `0` | Point-cloud atom representation: `-1` = `CA + CB`, `0` = backbone + `CB`, `1` = full heavy atoms. |

### CCD Override & Diagnostics (v1.07-tsv)

| Option | Default | Description |
|---|---|---|
| `--ccd-tsv <path>` | auto | External CCD override table (`id<TAB>pdbx<TAB>cameo`, no header). Lookup order: `--ccd-tsv` → `$LIGTOOL_CCD` → `<exe_dir>/ccd_override.tsv`. |
| `--ccd-strict` | *(default)* | Fail fast (`exit 3`) if an unrecognized non-`HOH` `HETATM` CCD code is encountered in neither the built-in table nor the TSV override. |
| `--ccd-warn` | off | Development mode: warn once per unknown CCD code, skip it, and report coverage summary at exit. |
| `--version` | — | Print build timestamp, built-in CCD fingerprint, active override table path, and exit `0`. |

---

## CCD Resolution & Updating the Ligand Dictionary

1. **Built-in table first**: Every `HETATM` residue name is checked against the compiled 36,861-entry CCD snapshot (`Ligand_Utility.cpp`) so legacy behavior is preserved byte-for-byte.
2. **External TSV fallback (recommended for weekly PDB updates)**: Generate an up-to-date override table from wwPDB `components.cif(.gz)` without recompiling:
   ```bash
   python3 util/gen_ccd_tsv.py --from-cif components.cif.gz --out ccd_override.tsv
   ```
   Format (tab-separated, `#` comments allowed, duplicate IDs fail fast):
   ```text
   <CCD_ID>	<pdbx_type>	<CAMEO_class: I|O|P|N|X>
   ```
3. **Water (`HOH`)** is always ignored silently.
4. **Full C++ table rebuild (legacy option)**: `./update_Ligand_Utility.sh -1` downloads `components.cif.gz` and regenerates `source_code/Ligand_Utility_cpp/Ligand_Utility.cpp` via `util/Chemical_Component_Dictionary`, after which you re-run `cd source_code && make`.

The built-in CCD snapshot, external TSV override, and `--ccd-keep` whitelist preserve legacy default outputs byte-for-byte (verified 135/135 identical in head-to-head regression tests).

---

## Bundled Filter Lists & Utilities

- **`filter_data/`**: Curated artifact/validity filter lists for major ligand benchmarks:
  - `biolip_artifact_list` (BioLiP)
  - `moad_filter_data*`, `moad_valid_data*`, `moad_invalid_data*` (Binding MOAD)
  - `p2rank_filter_list` (P2Rank)
  - `scPDB_filter_data*` (scPDB)
- **`util/`**: Companion tools built alongside `LIG_Tool`:
  - `gen_ccd_tsv.py` / `test_gen_ccd_tsv.py` — External CCD override TSV builder and unit tests
  - `PDB_To_XYZ`, `XYZ_To_PDB` — PDB ↔ point-cloud XYZ conversion
  - `XYZ_ContResi`, `XYZ_Gen_Feature`, `XYZ_DCCnDCA`, `Mapping_Label_filter` — Binding-site contact, feature, and pocket-accuracy (DCC/DCA) utilities
  - `Chemical_Component_Dictionary` — `components.cif` → `Ligand_Utility.cpp` generator
  - `multi_ligand_dump_chain.sh`, `multi_ligand_dump_protein.sh` — Batch ligand extraction wrappers

---

## Repository Layout

```text
LIG_Tool/
├── LIG_Tool                      # Compiled Linux executable
├── README.md                     # Documentation (this file)
├── update_Ligand_Utility.sh      # Legacy script to regenerate built-in Ligand_Utility.cpp
├── filter_data/                  # BioLiP, MOAD, P2Rank, and scPDB ligand filter lists
├── examples/                     # Example inputs (1paz.pdb, 10mh.pdb, 1col.pdb, filt)
├── util/                         # Helper binaries, gen_ccd_tsv.py, and shell wrappers
└── source_code/
    ├── Makefile
    ├── LIG_Tool_src/             # Active v1.07-tsv C++ source (LIG_Tool.cpp, CCD_Override.{h,cpp})
    ├── Ligand_Utility_cpp/       # Generated built-in CCD lookup table
    ├── DeepOpen_source/          # Shared structural biology library
    └── util_src/                 # C++ source for util/ binaries
```

---

## Related Projects

- [Canonical_PDB_Corpus](https://github.com/realbigws/Canonical_PDB_Corpus) — Preserve-first canonical corpus of 247,160 experimental PDB structures (Zenodo DOI `10.5281/zenodo.25159427`)
- [PDB_Load](https://github.com/realbigws/PDB_Load) — Fast protein/DNA/RNA PDB normalization utility
- [PDB_Tool](https://github.com/realbigws/PDB_Tool) — Protein PDB slicing, reconstruction, and structural feature extraction
- [Complex_Tool](https://github.com/realbigws/Complex_Tool) — Intra-/inter-chain contact extraction for protein and protein–nucleic acid complexes

---

## Author & Funding

- **Author**: Sheng Wang, Shanghai Zelixir Biotech, Shanghai, China (`wangsheng@zelixir.com`)
- **Funding**: National Key R&D Program of China (`2023YFA0915500` to S.W.)
