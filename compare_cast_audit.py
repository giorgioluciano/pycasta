import argparse,json,csv
from pathlib import Path
import cast_alpha as baseline
import cast_alpha_audit as candidate
p=argparse.ArgumentParser(description='Same CGAL complex, old vs audit topology. No backend run, no frozen-reference updates.')
p.add_argument('--complex',required=True,type=Path);p.add_argument('--out',required=True,type=Path);a=p.parse_args()
g=baseline.load(a.complex);old=baseline.reconstruct(g);new=candidate.reconstruct(g)
a.out.mkdir(parents=True,exist_ok=False)
by={frozenset(r['tetra_indices']):r for r in old['regions']};rows=[]
for r in new['regions']:
    o=by[frozenset(r['tetra_indices'])]
    row=dict(region_id=r['region_id'],tetrahedra=len(r['tetra_indices']),old_class=o['classification'],new_class=r['classification'],
             mouths_unchanged=r['mouths']==o['mouths'],boundary_unchanged=r['closure_boundary']==o['closure_boundary'],
             interior_matches_old=r['interior_dual_set']==o['dual_set'],bad_edges=len(r['raw_boundary_edge_contacts']))
    for k in candidate.NAMES:row[k+'_added']=len(r['dual_set'][k])-len(o['dual_set'][k])
    rows.append(row)
with (a.out/'comparison.csv').open('w',newline='',encoding='utf-8') as f:
    writer=csv.DictWriter(f,fieldnames=list(rows[0]) if rows else ['region_id']);writer.writeheader();writer.writerows(rows)
summary=dict(old_regions=len(old['regions']),new_regions=len(new['regions']),old_mouths=sum(r['n_mouths'] for r in old['regions']),
    new_mouths=sum(r['n_mouths'] for r in new['regions']),regions=rows,physical_measures_recomputed=False)
(a.out/'summary.json').write_text(json.dumps(summary,indent=2),encoding='utf-8')
print(json.dumps(summary,indent=2))
