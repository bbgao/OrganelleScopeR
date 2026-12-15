from pathlib import Path
import csv
pkg=Path(__file__).resolve().parents[1]
import numpy as np
rng=np.random.default_rng(1701)
fractions=['1K','3K','6K','12K','24K','80K'];conditions=['Control','Treatment'];n=240
classes=['Mitochondrion','ER','Cytosol','Nucleus']
centers=np.array([[0,0.8,2.4,1.4,0.3,0],[0,0.2,0.5,1.5,2.5,1],[0,0,0.2,0.3,1,2.5],[2.5,1.5,0.5,0.2,0,0]])
meta=[{'sampleid':f'{c}_R{r}_F{f}','Treatments':c,'Replicate':str(r),'Fraction':f} for c in conditions for r in [1,2,3] for f in fractions]
x=np.zeros((n,len(meta))); class_idx=np.repeat(np.arange(4),60)
protein_offsets=rng.normal(20,0.4,n); individual=rng.normal(0,0.12,(n,6))
for j,m in enumerate(meta):
 k=fractions.index(m['Fraction']); x[:,j]=protein_offsets+centers[class_idx,k]+individual[:,k]+rng.normal(0,0.08,n)
 if m['Treatments']=='Treatment':
  if k==1:x[:12,j]+=1.6
  if k==2:x[:12,j]-=1.6
  x[60:72,j]+=0.9
ids=[f'P{i+1:05d}' for i in range(n)]
fd=[{'UniqueID':ids[i],'Protein.ID':ids[i],'Gene.Name':f'SYN{i+1:05d}',
 'final_location':classes[class_idx[i]],'final_source':'Synthetic marker',
 'simulation_group':'shape_shift' if i<12 else ('abundance_only' if 60<=i<72 else 'background')} for i in range(n)]
for name,rows in [('sample_metadata.csv',meta),('feature_metadata.csv',fd)]:
 with (pkg/'inst/extdata'/name).open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
with (pkg/'inst/extdata/expression.csv').open('w',newline='') as f:
 w=csv.writer(f);w.writerow(['UniqueID']+[m['sampleid'] for m in meta]);w.writerows([[ids[i]]+[f'{v:.10f}' for v in x[i]] for i in range(n)])
sets=[{'term':cl+'_example_set','gene':row['Gene.Name']} for cl in classes for row in fd if row['final_location']==cl]
with (pkg/'inst/extdata/term2gene.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=['term','gene']);w.writeheader();w.writerows(sets)
(pkg/'inst/extdata/README.txt').write_text('Synthetic fixture: 240 artificial proteins; 2 conditions; 3 matched replicate pairs; 6 fractions; 36 samples. SYN identifiers are invented, not organism genes. Shape shifts are planted in P00001-P00012; additive abundance shifts in P00061-P00072. No missing values. Not a biological validation dataset. Generator: tools/generate_example.py. Seed 1701, NumPy PCG64.\n')
