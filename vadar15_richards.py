"""Experimental local VADAR 1.5 Richards radius assigner, not a VADAR pipeline clone."""
import hashlib
import json
from pathlib import Path

DATA_PATH=Path(__file__).with_name('vadar15_richards_data.json')

def load_data():
    return json.loads(DATA_PATH.read_text(encoding='utf-8'))

def atom_type(residue, atom, data=None):
    d=load_data() if data is None else data
    if len(atom)>3 or ' ' in atom:raise ValueError('VADAR 1.5 reads at most 3 non-blank characters of an atom name: '+repr(atom))
    a=d['aliases'].get(atom,atom)
    if a in ('OT','OXT','OT1','OT2'):return a,'O1O2H'
    if a=='CA':return a, 'C4D' if residue=='DEU' else 'C4H'
    if a in ('C','O','N'):return a,dict(C='C3',O='O1',N='N3H')[a]
    if residue=='ZN':return a,'Z2ION'
    try:return a,d['residue_atom_types'][residue][a]
    except KeyError as exc:raise ValueError('No VADAR 1.5 rule for '+residue+'/'+atom+' (normalized '+a+')') from exc

def assign_records(records):
    d=load_data();values=[];report=[];errors=[]
    for i,row in enumerate(records):
        res=str(row['residue_name']).strip();name=str(row['atom_name']).strip()
        try:
            if name.startswith(('H','D','Q')) or (name and name[0].isdigit() and name[1:2] in ('H','D')):
                raise ValueError('Hydrogen/deuterium/pseudoatom not supported: prepare heavy-atom PDB explicitly')
            normalized,typ=atom_type(res,name,d)
            value=d['radii'][typ]
            if value<=0:raise ValueError('Zero/nonpositive radius; unresolved policy')
            values.append(float(value))
            report.append(dict(index=i,residue=res,original_atom=name,normalized_atom=normalized,atom_type=typ,base_radius=value,
                identity={k:str(row.get(k,'')) for k in ('atom_number','chain_id','residue_number','insertion','alt_loc')}))
        except ValueError as exc:errors.append(dict(index=i,residue=res,atom=name,error=str(exc)))
    if errors:raise ValueError('No fallback; input rejected: '+json.dumps(errors))
    return values,dict(status=d['status'],source_sha256=hashlib.sha256(DATA_PATH.read_bytes()).hexdigest(),
        assignments=report,selection_policy='Existing ATOM selection retained; no silent atom removal',
        limitations='Not historical read_pdb emulation: alternative locations, insertion codes, duplicate identities rejected; explicit heavy atoms only; HETATM unchanged/excluded by runner',
        source_reference=d['provenance'])

def assign_dataframe(df):
    for col in ('alt_loc','insertion'):
        if col in df and df[col].fillna('').astype(str).str.strip().ne('').any():
            raise ValueError('VADAR15 experimental: prepare blank '+col+' explicitly')
    keys=['chain_id','residue_number','atom_name']
    if all(k in df for k in keys) and df.duplicated(keys).any():
        raise ValueError('VADAR15 experimental: duplicate identities/multiple models rejected')
    return assign_records(df.to_dict('records'))
