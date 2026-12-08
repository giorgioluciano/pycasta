"""Versioned radius selection. Does not execute external molecular programs."""
import hashlib
import json
import math
from pathlib import Path

MODELS = ('pycasta_universal', 'alpha41_opls', 'vadar15_richards', 'explicit', 'castp_protor', 'castp_protor_se', 'castp_protor_se_p')
ALIASES = {'legacy_element': 'pycasta_universal'}
LABELS = {'pycasta_universal': 'PyCASTa Universal (per-element baseline; not CAST)'}
DEFAULT_PARAM = Path(r'C:\tmp\alphashape\alpha-4.1-extracted\alpha-4.1\volbl-utilities\param.dat')

def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def load_param(path):
    table, duplicates = {}, []
    for number, raw in enumerate(Path(path).read_text(encoding='utf-8-sig').splitlines(),1):
        fields = raw.split('#',1)[0].split()
        if not fields or fields[:2] == ['resi','atom']:
            continue
        if len(fields) != 6:
            raise ValueError(f'param.dat line {number}: expected 6 columns')
        key = tuple(fields[:2])
        try:
            values = [float(v) for v in fields[2:]]
        except ValueError as exc:
            raise ValueError(f'param.dat line {number}: invalid number') from exc
        if not all(math.isfinite(v) for v in values) or values[-1] < 0:
            raise ValueError(f'param.dat line {number}: invalid values')
        radius = values[-1]
        if key in table:
            if table[key] != radius:
                raise ValueError(f'Conflicting radii for {key} at line {number}')
            duplicates.append(dict(line=number,residue=key[0],atom=key[1]))
        table[key] = radius
    if not table:
        raise ValueError('Empty radius table')
    return table, duplicates

def validate(values, n):
    if not isinstance(values, list) or len(values) != n:
        raise ValueError('Radii count differs from selected ATOM count')
    if any(type(v) not in (int,float) or not math.isfinite(v) or v <= 0 for v in values):
        raise ValueError('Radii must be finite and strictly positive; zero-radius policy not implemented')
    return [float(v) for v in values]

def lookup_records(records, table):
    values, assignments, missing = [], [], []
    for i, row in enumerate(records):
        key = (str(row['residue_name']).strip(),str(row['atom_name']).strip())
        identity = {k:str(row.get(k,'')) for k in ('atom_number','chain_id','residue_number','insertion','residue_name','atom_name','alt_loc')}
        if key not in table:
            missing.append(dict(index=i,identity=identity))
        else:
            values.append(table[key])
            assignments.append(dict(index=i,identity=identity,rule='exact residue/atom',base_radius=table[key]))
    if missing:
        raise ValueError('Unrecognized atoms; no fallback: '+json.dumps(missing,ensure_ascii=False))
    return validate(values,len(records)), assignments

def _legacy_table():
    try:
        from pycasta2.pdbio import ATOMIC_RADII_DICT, DEFAULT_RADIUS
    except ImportError:
        return None, None
    return dict(ATOMIC_RADII_DICT), DEFAULT_RADIUS

def element_report(elements, table, default):
    counts, unknown = {}, {}
    for e in (str(x) for x in elements):
        counts[e] = counts.get(e, 0) + 1
        if e not in table:
            unknown[e] = unknown.get(e, 0) + 1
    return dict(element_counts=dict(sorted(counts.items())), default_radius=default,
                defaulted_atoms=sum(unknown.values()), defaulted_elements=dict(sorted(unknown.items())),
                empty_element_atoms=counts.get('', 0))
def assign(model, ppdb, coordinates, pdb_path, legacy_values, param_file=None, radii_file=None, probe=0.0):
    requested = model
    model = ALIASES.get(model, model)
    if model not in MODELS:
        raise ValueError('Unknown radius model')
    if not math.isfinite(probe) or probe < 0:
        raise ValueError('Probe must be finite and nonnegative')
    df = ppdb.df['ATOM']
    if df[['x_coord','y_coord','z_coord']].to_numpy().tolist() != coordinates:
        raise ValueError('ATOM coordinates/order mismatch')
    n = len(df)
    meta = dict(schema_version=1,model=model,requested_model=requested,selection='ATOM only; HETATM excluded (existing pipeline)',probe_radius=probe)
    if model == 'explicit' and probe != 0:
        raise ValueError('Probe must be 0 for explicit; explicit radii are used as supplied')
    if model == 'pycasta_universal':
        base = validate(list(legacy_values),n)
        meta.update(policy='existing calculate_atomic_radii including historical default',status='legacy baseline')
        table, default = _legacy_table()
        meta['element_report'] = (element_report(df['element_symbol'].tolist(), table, default)
                                  if table is not None and 'element_symbol' in df else None)
    elif model == 'explicit':
        if not radii_file:
            raise ValueError('explicit requires --radii-file')
        data = json.loads(Path(radii_file).read_text(encoding='utf-8-sig'))
        if not isinstance(data,dict):
            raise ValueError('Expected JSON object with atomic_radii')
        if 'coordinates' not in data or data['coordinates'] != coordinates:
            raise ValueError('PDB explicit mode requires matching coordinates in radii JSON; use existing app.py radii MANIFEST for vector-only references')
        if data.get('input_sha256') is not None and data['input_sha256'] != sha(pdb_path):
            raise ValueError('Explicit radii input SHA256 mismatch')
        base = validate(data.get('atomic_radii'),n)
        meta.update(source_sha256=sha(radii_file),status='explicit coordinate-bound values')
    elif model == 'alpha41_opls':
        for col in ('alt_loc','insertion'):
            if col in df and df[col].fillna('').astype(str).str.strip().ne('').any():
                raise ValueError('Unvalidated input context: '+col)
        if df.duplicated(['chain_id','residue_number','atom_name']).any():
            raise ValueError('Duplicate atom identity / multiple models unsupported')
        path = Path(param_file) if param_file else DEFAULT_PARAM
        table, duplicates = load_param(path)
        base, assignments = lookup_records(df.to_dict('records'),table)
        meta.update(source=str(path.resolve()),source_sha256=sha(path),duplicates=duplicates,
                    assignments=assignments,status='experimental exact lookup; not yet compared with PDB2ALF 4.1',
                    documentation_date='FAQ prepared 1996-10-25; modified 1996-10-28; not a release date',
                    limitations='No terminal inference, no aliases, zero radii rejected; no CAST 1998 equivalence claim')
    elif model in ('castp_protor', 'castp_protor_se', 'castp_protor_se_p'):
        from pycasta2.castp_radii import protor_radius
        for col in ('alt_loc','insertion'):
            if col in df and df[col].fillna('').astype(str).str.strip().ne('').any():
                raise ValueError('Unvalidated input context: '+col)
        base, assignments = [], []
        for i, row in enumerate(df.to_dict('records')):
            name = str(row['atom_name']).strip()
            element = str(row.get('element_symbol','')).strip().upper() or name.lstrip('0123456789')[:1].upper()
            if element in ('H','D'):
                raise ValueError('castp_protor ignores hydrogens but the pipeline keeps every ATOM record: remove hydrogens from the PDB first')
            normalized = None
            if model in ('castp_protor_se', 'castp_protor_se_p') and element == 'SE' and name == 'SE' and str(row['residue_name']).strip() == 'MET':
                element, normalized = 'S', 'SE'
            radius = protor_radius(str(row['residue_name']), name, element, allow_p=(model == 'castp_protor_se_p'))
            base.append(radius)
            assignments.append(dict(index=i,residue_name=str(row['residue_name']).strip(),atom_name=name,element=element,base_radius=radius,normalized_from=normalized))
        meta.update(source='castp_radii.py (ProtOr table of CASTpFold; atom types assigned from residue/atom names by this project)',
                    assignments=assignments,
                    status='ProtOr radii; not certified equivalent to CASTp' + ('; SE atom of MET treated as S' if model != 'castp_protor' else '') + ('; P atoms 1.82 A (NucProt P4H0u)' if model == 'castp_protor_se_p' else ''),
                    limitations='Hydrogens rejected, only C/N/O/S supported' + (' plus P' if model == 'castp_protor_se_p' else '') + ', alt_loc/insertion rejected, ATOM records only')
    elif model == 'vadar15_richards':
        from pycasta2.vadar15_richards import assign_dataframe
        base, details = assign_dataframe(df)
        meta.update(details)
    else:
        raise ValueError('Unknown radius model')
    effective = validate(base if probe == 0 else [round(v+probe,8) for v in base],n)
    meta.update(base_atomic_radii=base,effective_atomic_radii=effective,
                backend_input='radii (not squared weights); backend implementation unchanged')
    return effective, meta
