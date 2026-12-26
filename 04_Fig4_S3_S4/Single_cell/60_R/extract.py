"""python extract.py DIRECTORY_WITH_GEO_FILES [OUTPUT_DIRECTORY]. Python 3 and NumPy.
Count matrix and cell annotations from https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE132465
All cell types and subtypes follow the supplied GEO annotation. Report descriptive QC only.
"""
import csv, gzip, hashlib, sys
from pathlib import Path
from collections import Counter
import numpy as np

raw=Path(sys.argv[1])
out=Path(sys.argv[2]) if len(sys.argv)>2 else Path(__file__).resolve().parent
out.mkdir(exist_ok=True,parents=True)
anno=raw/'GSE132465_GEO_processed_CRC_10X_cell_annotation.txt.gz'
matrix=raw/'GSE132465_GEO_processed_CRC_10X_raw_UMI_count_matrix.txt.gz'
prefix='GSE132465_'
def export(filename,cols,rows):
    with (out/(prefix+filename+'.csv')).open('w',newline='',encoding='utf-8') as f:
        w=csv.writer(f)
        w.writerow(cols.split())
        w.writerows(rows)
with gzip.open(anno,'rt') as f:
    cellrows=list(csv.DictReader(f,delimiter='\t'))
    cells={r['Index']: (r['Patient'],r['Class'],r['Cell_type']) for r in cellrows}
classes=['Epithelial cells','Stromal cells','Myeloids','B cells','T cells','Mast cells']
markers=dict(zip(classes,['EPCAM KRT8 KRT18 KRT19','COL1A1 DCN VWF PECAM1','LYZ LST1 FCER1G','MS4A1 CD79A CD79B','CD3D CD3E TRAC','TPSAB1 TPSB2 KIT']))
m2c={m:ct for ct,ms in markers.items() for m in ms.split()}
with gzip.open(matrix,'rb') as f:
    ids=f.readline().decode().rstrip().split('\t')[1:]
    assert len(ids)==len(set(ids))==len(cells)==len(cellrows) and set(ids)==set(cells)
    groups=sorted(set(cells.values()))
    order={g:i for i,g in enumerate(groups)}
    group=np.array([order[cells[i]] for i in ids])
    cl=np.array([classes.index(cells[i][2]) for i in ids])
    samples=sorted({(g[0],g[1]) for g in groups})
    sm=np.array([samples.index((cells[i][0],cells[i][1])) for i in ids])
    size=np.bincount(group)
    total=np.zeros(len(ids),dtype=np.int64)
    ngene=np.zeros_like(total)
    mt=np.zeros_like(total)
    genes={}
    for k,line in enumerate(f,1):
        name,values=line.split(b'\t',1)
        name=name.decode('utf8')
        vec=np.fromstring(values,dtype=np.int32,sep='\t')
        assert len(vec)==len(ids) and vec.min()>=0
        total+=vec
        ngene+=vec>0
        if name.startswith('MT-'): mt+=vec
        if name in m2c or name in ('CA1','CA2'):
            assert name not in genes
            genes[name]=vec
    library=np.bincount(group,weights=total)
assert np.all(total>0)
print(len(ids),k,len(groups),len(samples),len(genes),set(m2c)-set(genes),total.min(),ngene.min(),mt.max())
expr=[]
for gene in ('CA1','CA2'):
    v=genes[gene]
    counts=np.bincount(group,weights=v)
    pos=np.bincount(group,weights=(v>0))
    for i,g in enumerate(groups):
        expr.append((*g,gene,size[i],int(pos[i]),int(counts[i]),int(library[i]),counts[i]*1e6/library[i],100*pos[i]/size[i]))
export('donor_expression','patient tissue cell_type gene cells positive_cells gene_UMI total_UMI CPM detection_pct',sorted(expr))
summary=[]
for gene,ct in m2c.items():
    if gene not in genes: continue
    v=genes[gene]
    for i,lab in enumerate(classes):
        ii=cl==i
        x=v[ii]
        cp10k=x*1e4/total[ii]
        summary.append((gene,ct,lab,len(x),sum(x>0),100*np.mean(x>0),np.mean(cp10k),np.log1p(np.mean(cp10k))))
export('marker_distribution','gene reference_lineage annotated_class cells positive_cells detection_pct mean_cp10k ln1p_mean_cp10k',summary)
def metrics(idx):
    vals=[total[idx],ngene[idx],100*mt[idx]/total[idx]]
    return [len(vals[0])]+[val for v in vals for val in np.percentile(v,[0,25,50,75,100])]
qc=[[p,t,*metrics(sm==i)] for i,(p,t) in enumerate(samples)]
qc.append(['All','All',*metrics(cl>=0)])
export('sample_QC','patient tissue cells '+' '.join(a+'_'+b for a in ['nUMI','nGene','mitochondrial_pct'] for b in ['minimum','Q1','median','Q3','maximum']),qc)
sub=Counter((r['Cell_type'],r['Cell_subtype'],r['Class']) for r in cellrows)
export('cell_labels','cell_type cell_subtype tissue cells',[(*g,n) for g,n in sorted(sub.items())])
export('input_files','file sha256',[(p.name,hashlib.sha256(p.read_bytes()).hexdigest()) for p in [anno,matrix]])
print(qc[-1])
