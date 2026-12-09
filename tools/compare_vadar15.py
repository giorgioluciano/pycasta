import argparse,csv,json
from pathlib import Path
from pycasta2.vadar15_richards import assign_records
p=argparse.ArgumentParser(description='Compare source-derived VADAR15 radii against supplied VADAR14 1FKF observations; NOT VADAR15 binary validation')
p.add_argument('--reference',type=Path,default=Path(__file__).with_name('vadar14_1fkf_observed.csv'))
p.add_argument('--out',type=Path,default=Path('output_vadar15_comparison'))
a=p.parse_args()
rows=list(csv.DictReader(a.reference.open(newline='',encoding='utf-8-sig')))
values,meta=assign_records([dict(residue_name=r['res'],atom_name=r['atom']) for r in rows])
a.out.mkdir(parents=True,exist_ok=False)
diff=[]
for r,value,assignment in zip(rows,values,meta['assignments']):
    old=float(r['vdw'])
    if abs(value-old)>1e-9:diff.append(dict(index=r['i'],residue_number=r['num'],residue=r['res'],atom=r['atom'],old_vadar14=old,new_source15=value,delta=round(value-old,8),atom_type=assignment['atom_type']))
with (a.out/'differences.csv').open('w',newline='',encoding='utf-8') as f:
    writer=csv.DictWriter(f,fieldnames=['index','residue_number','residue','atom','old_vadar14','new_source15','delta','atom_type']);writer.writeheader();writer.writerows(diff)
summary=dict(total=len(rows),different=len(diff),equal=len(rows)-len(diff),reference='VADAR14 1FKF supplied observations, not 1.5 binary',model=meta)
(a.out/'summary.json').write_text(json.dumps(summary,indent=2))
print('Compared:',len(rows),'Different:',len(diff),'Output:',a.out)
