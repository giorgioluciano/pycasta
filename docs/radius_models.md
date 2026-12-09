# Radius models

Selectable models (`radius_models.MODELS`). Base radius, probe and weight are separate; the probe is added at most once, after assignment. New models fail on unknown atoms (no silent fallback). Selection is ATOM records only (existing pipeline).

| id | Label | Source | Status |
|---|---|---|---|
| `pycasta_universal` (alias `legacy_element`) | PyCASTa Universal: per-element radii | H 1.20, C 1.70, N 1.55, O 1.52, S 1.80 A; default 1.5 | Baseline; silent default kept for historical results (reported in element_report); optional probe, default 0 |
| `explicit` | Explicit radii | User-supplied JSON bound to the input coordinates | Unchanged |
| `alpha41_opls` | Alpha Shapes 4.1 - param.dat (OPLS) | `volbl-utilities/param.dat`, radii column only | Experimental; table fidelity tested; not certified as the CAST 1998 table |
| `vadar15_richards` | VADAR 1.5 - Richards | `area/tables.c` (RICH_RAD), `area/calc.c` (radasn), `libc/util.c` (aliases) | Verified against the VADAR 1.5 sources; not a validation against CAST 1998 |

## alpha41_opls

- Lookup is exact on (residue, atom) from `param.dat`; only the `radi` column is used, as the Alpha Shapes FAQ states.
- Tested: the loaded table equals an independent parse of the file; documented values; every row is returned by the lookup; unknown atoms (including hydrogens) raise an error.
- Differences from the original `pdb2alf` (documentation and strings of the binary):
  - Unknown atoms: `pdb2alf` assigns 1.2 (names starting with H) or 1.8 with a warning; this model raises an error.
  - Default solvent radius: `pdb2alf` uses 1.40 when `-r` is omitted; here the probe is an explicit parameter.
  - The binary references HETATM records; this model uses ATOM records only.
  - The usage text says single-letter nucleic residues A, C, T, G are read as ADE, CYT, THY, GUA; not implemented.
  - The binary also handles digits in names (purpose not established); not implemented.
- The binary is an i386 Linux executable (interpreter `/lib/ld-linux.so.1`, libc.so.5) and was not executed; behaviour on unusual names is therefore unverified.
- The header of `param.dat` says "for illustration purpose only. Modify to suit your need": a modified table may have been used for CAST. The CAST paper (Protein Science 7:1884-1897, 1998) names PDB2ALF for radii assignment but does not give the table.

## Alpha Shapes 2.2 table (reference only, not selectable)

`utilities/pdb2wa.h` (264 entries, default radius 1.95, hydrogens 1.0) is a different table from `param.dat`: of 491 `param.dat` rows, 172 are equal, 119 differ (86 heavy atoms, 33 hydrogens) and 200 are absent. Largest differences for standard residues: ASP/CG and GLU/CD (1.675 vs 1.875), ASN/CG (1.875 vs 1.95), CYS/CB (1.952 vs 1.90). `pdb2wa` reads ATOM and HETATM records and assigns the default radius to unknown atoms.

## vadar15_richards

- 26 radii, 24 residue rule sets and 5 aliases match the sources; the model was cross-checked on 515 cases (`verify_vadar15_source.py`, `vadar15_source_provenance.json`, archive SHA-256 recorded there).
- VADAR order reproduced: aliases, then backbone (CA, C, O, N), residue rules, terminal oxygens (OT, OXT, OT1, OT2) last; ZN assigns Z2ION to any atom.
- TRP/CB maps to N3H (1.70 A) as in the VADAR source (probable upstream anomaly, reproduced and tested).
- Names VADAR cannot read (more than 3 characters or containing spaces) are rejected. Fifteen rules in `radasn()` are unreachable for that reason or because of alias rewriting.
- Stricter than VADAR by design: hydrogens, alternative locations, insertion codes and duplicate identities are rejected; VADAR skips them. VADAR by default processes only the first segment; this model processes the whole input.
