#pragma once
#include <cstdio>
#include <string>
using namespace std;

//-----------------------------------------------------------------------------------------------------------//
// CCD override table (external TSV) support
//
// design:
//   * the builtin generated table (Ligand_Utility.cpp) is ALWAYS consulted first and is never modified at runtime;
//   * the TSV is consulted only when the builtin lookup fails (retv == -1);
//   * TSV-only components get a synthetic internal index (CCD_TSV_INDEX_BASE + row number) that never collides
//     with builtin indices (builtin max index is 36860);
//   * the TSV carries the CAMEO ligand class explicitly, so downstream "lig_type" and the default '-t IOPNX'
//     filter behave exactly like for builtin components.
//-----------------------------------------------------------------------------------------------------------//

#define CCD_TSV_INDEX_BASE 100000          // synthetic index base for TSV entries
#define CCD_EXIT_UNKNOWN_COMPONENT 3       // exit code: strict mode hit an unknown HETATM component
#define CCD_EXIT_BAD_TABLE 4               // exit code: override table missing/unreadable/malformed

// runtime configuration (set by process_args in LIG_Tool.cpp)
extern string CCD_TSV_PATH;   // --ccd-tsv <path>  (highest priority; empty => env / exe-dir default)
extern int CCD_WARN_MODE;     // 0 = strict (default), 1 = --ccd-warn (skip unknown + coverage report)

// builtin table fingerprint (injected by the Makefile from Ligand_Utility.cpp)
const char* CCD_Builtin_Date();
const char* CCD_Builtin_Md5();
int CCD_Builtin_Entries();

// load the override table; resolution order: --ccd-tsv > $LIGTOOL_CCD > <exe_dir>/ccd_override.tsv
// returns false with a human readable message in err (missing *explicit* table is an error)
bool CCD_Load_TSV(string &err);

bool CCD_Has_TSV();
int CCD_TSV_Rows();
string CCD_TSV_Path();
string CCD_TSV_Md5();

// resolve a 3-letter component id: builtin first (builtin_index is the caller's Ligand_Num_Code result),
// then the TSV. on success out_index is the builtin index or a synthetic one, pdbx/cameo are filled.
bool CCD_Resolve(const char *id3, int builtin_index, int &out_index, string &pdbx, string &cameo);

// water is deliberately absent from the builtin table (the generator drops HOH); keep that behaviour
bool CCD_Is_Water(const char *id3);

// true the first time this unknown component is seen (used to print one warning per component)
bool CCD_Warn_Unknown_Once(const char *id3);

// coverage bookkeeping (--ccd-warn). group_key identifies a HETATM residue (chain+resSeq+iCode).
void CCD_Coverage_Add(const string &group_key, bool known, const char *id3, bool water);
void CCD_Coverage_Report(FILE *fp);

// provenance line printed once per run / by --version
void CCD_Log_Source(FILE *fp);
void CCD_Print_Version(FILE *fp);
