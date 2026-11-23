# pycasta_cast

Clone di CAST (1998) basato su weighted Delaunay esatta (CGAL via pocketlab).

## Ambiente
Serve Python 3.12 con il backend compilato `pocketlab.core` (conda env `pycasta`):

    C:\Users\Giorgio\miniconda3\envs\pycasta\python.exe

Non usare il `python` del PATH (3.14): non carica il modulo `.pyd`.
Hash atteso di `core.cp312-win_amd64.pyd`: `5c0ee926f8563197d615ed54637a1ee6f4860f0668e6703dcd36c4cfaf91c929`.

## Run di esempio (1FKF, Richards +1.4)

    & $py run_cast_radii_ab.py <manifest_baseline.json> --radii-file <radii_*.json> --out <cartella_output>

## Verifica di riferimento
Il run Richards +1.4 su 1FKF deve produrre `cast_complex_all_dims.json` con SHA-256
`A61E107F6FE64DD571E241F0373ABF5742118F518D23D9CDF2F169C863774123`
(5 regioni, 4 bocche).

## Regole
Non si modificano flow, alpha, raggi o partizione per far tornare i conteggi del paper.
Le uniche variabili esplorate sono pubbliche e documentate: sonda e tabelle di raggi atomici.
