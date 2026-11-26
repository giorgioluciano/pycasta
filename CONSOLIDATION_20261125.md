# Consolidated topology 0.2.0
Source checkpoint: 8aab345. Schema: cast-region-dual-v2.

- dual_set = closure of selected tetrahedra minus alpha complex.
- interior_dual_set preserves the previous interior definition.
- Mouths, tetrahedra, flow and measures unchanged by promotion.
- Two mouths: simple_connector; >=3: multiple_connector.
- Existing operational entry points use cast_alpha.py.
- No original CAST equivalence certification; no analytic physical measures.

## Prior evidence
1FKF, 832 ATOM atoms, experimental local vadar15_richards, probe 1.4 A,
alpha_squared=0: five regions, four mouths; boundaries/mouths unchanged.
Six audit and 21 radii/integration tests passed BEFORE consolidation.
Run consolidated tests; this document does not assert they have passed.

## References
Legacy references are untouched. Full comparison requires matching schema.
launch.py --without-reference explicitly disables comparison, not migration.
Default remains strict. Do not silently regenerate frozen references.

## Temporary files
Audit engines and comparison script remain only until consolidated tests pass.
compare_cast_audit.py is no longer the previous baseline-vs-candidate oracle:
baseline import now resolves to the promoted engine. Do not use it for that claim.
Archive/remove those temporary tools in a later reviewed commit.
Checkpoint 8aab345 retains their original versions.

## Scope
Support tetrahedral volume and optional MC remain; no analytic free volume,
molecular area or mouth area/perimeter. Preprocessing/radii limitations remain.

## Consolidamento verificato — 2026-11-25

La suite selezionata ha completato 38 test con esito OK nell'ambiente
Conda pycasta: test_cast_alpha, test_cast_dual_set, test_vadar15,
test_radius_models e test_app_integration.

Il motore operativo è cast_alpha.py, versione 0.2.0,
schema topologico cast-region-dual-v2.

Le copie cast_alpha_audit.py, run_cast_pdb_audit.py e lo strumento
compare_cast_audit.py sono stati ritirati dal percorso operativo.
Le versioni precedenti restano nel checkpoint 8aab345.

Il superamento della suite non certifica l'equivalenza con CAST storico,
non costituisce una prova manuale della GUI e non aggiunge misure analitiche.

## Rimozione del modello di una sola struttura
vadar14_richards, valido soltanto per il PDB 1FKF congelato, e stato rimosso dai
modelli selezionabili. vadar14_1fkf_reference.json resta come fixture dei test e
vadar14_1fkf_observed.csv come osservazione VADAR 1.4 per il confronto con
vadar15_richards. L'accordo su 1FKF non e una validazione generale.
