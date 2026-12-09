"""Freeze a v2 topology reference only if the run matches a declared radii reference."""
import argparse,hashlib,json,subprocess
from pathlib import Path
from pycasta2 import cast_alpha
ROOT=Path(__file__).resolve().parent
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('--complex',required=True,type=Path)
p.add_argument('--manifest',required=True,type=Path)
p.add_argument('--radii-from',required=True,type=Path)
p.add_argument('--name',required=True)
p.add_argument('--write',action='store_true')
a=p.parse_args()
rd=lambda q:json.loads(q.read_text(encoding='utf-8-sig'))
sha=lambda q:hashlib.sha256(q.read_bytes()).hexdigest()
g,m,ref=rd(a.complex),rd(a.manifest),rd(a.radii_from)
if m['atomic_radii']!=ref['atomic_radii']:raise SystemExit('STOP: manifest radii differ from --radii-from')
if 'coordinates' in ref and m['coordinates']!=ref['coordinates']:raise SystemExit('STOP: coordinates differ')
if ref.get('input_sha256') and m.get('input_sha256')!=ref['input_sha256']:raise SystemExit('STOP: input hash differs')
if m.get('alpha_squared')!=g.get('alpha_squared'):raise SystemExit('STOP: manifest/complex alpha differ')
report=cast_alpha.reconstruct(g)
try:commit=subprocess.check_output(['git','rev-parse','HEAD'],cwd=ROOT,text=True).strip()
except Exception:commit=None
report['provenance']=dict(name=a.name,engine_version=cast_alpha.VERSION,topology_schema=report['topology_schema'],
    git_commit_at_freeze=commit,complex_sha256=sha(a.complex),manifest_sha256=sha(a.manifest),
    radii_reference_sha256=sha(a.radii_from),input_sha256=m.get('input_sha256'),alpha_squared=g.get('alpha_squared'),
    n_atoms=len(m['atomic_radii']),backend_sha256=m.get('backend_sha256'),
    note='Regression reference for this implementation only; not independent CAST validation.')
dest=ROOT/'data'/'reference'/'1fkf_baseline'/('topology_v2_'+a.name+'.json')
regions=report['regions']
print('Regions:',len(regions),'| mouths:',sum(r['n_mouths'] for r in regions))
print('Classes:',[r['classification'] for r in regions])
print('Target:',dest)
if not a.write:raise SystemExit('Dry run: nothing written. Add --write to freeze.')
with dest.open('x',encoding='utf-8') as f:json.dump(report,f,indent=1,allow_nan=False)
print('Written',dest.stat().st_size,'bytes')
