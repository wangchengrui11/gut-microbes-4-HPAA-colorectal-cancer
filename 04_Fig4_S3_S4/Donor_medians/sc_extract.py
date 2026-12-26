"""Summarize GSE132465 raw UMIs by donor, tissue and annotated cell type."""
from pathlib import Path
import csv, gzip
import shutil
import numpy as np

base=Path(__file__).resolve().parent
raw=base/'raw'
anno=next(raw.glob('*annotation.txt.gz'))
matrix=next(raw.glob('*count_matrix.txt.gz'))
with gzip.open(anno,'rt') as f:
    cells={r['Index']: (r['Patient'],r['Class'],r['Cell_type']) for r in csv.DictReader(f,delimiter='\t')}
with gzip.open(matrix,'rb') as f:
    ids=f.readline().decode().rstrip().split('\t')[1:]
    assert len(ids)==len(set(ids))==len(cells) and set(ids)==set(cells)
    groups=sorted(set(cells.values()))
    order={g:i for i,g in enumerate(groups)}
    group=np.array([order[cells[i]] for i in ids])
    size=np.bincount(group)
    total=np.zeros(len(ids),dtype=np.int64)
    genes={}
    for line in f:
        name,values=line.split(b'\t',1)
        vec=np.fromstring(values, dtype=np.int32,sep='\t')
        assert len(vec)==len(ids)
        total+=vec
        if name in (b'CA1',b'CA2'):
            assert name not in genes
            genes[name]=(np.bincount(group,weights=vec),np.bincount(group,weights=(vec>0)))
    library=np.bincount(group,weights=total)
assert len(genes)==2
with (base/'GSE132465_donor_summary.csv').open('w',newline='',encoding='utf-8') as f:
    wr=csv.writer(f);wr.writerow(['patient','tissue','cell_type','gene','cells','positive_cells','gene_UMI','total_UMI','CPM'])
    for i,g in enumerate(groups):
        for gene,(counts,pos) in sorted(genes.items()):
            wr.writerow([*g,gene.decode(),size[i],int(pos[i]),int(counts[i]),int(library[i]),counts[i]*1e6/library[i]])
(base/'source').mkdir(exist_ok=True)
shutil.copyfile(base/'GSE132465_donor_summary.csv',base/'source'/'sc_donor.csv')
print('cells',len(ids),'patients',len({g[0] for g in groups}),'types',sorted({g[2] for g in groups}),'tissues',sorted({g[1] for g in groups}))
