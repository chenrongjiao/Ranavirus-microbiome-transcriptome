#!/usr/bin/env python3
"""Recompute host-level PCoA from the revised unrarefied genus workbook.
Use every supplied genus classification category (including unresolved
labels), normalize within sample, and retain the verified final S1 20
paired individuals using the historical sample-expression crosswalk.
The historical ordination provides sample metadata and sign anchors only.
Final revised input: the PCoA and downstream joint analysis were validated on the original server.
"""
import argparse, hashlib
from pathlib import Path
import pandas as pd
import numpy as np
from scipy.spatial.distance import pdist,squareform
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('--genus',required=True,type=Path)
p.add_argument('--old-pcoa-dir',required=True,type=Path)
p.add_argument('--out',required=True,type=Path)
a=p.parse_args()
a.out.mkdir(parents=True,exist_ok=False)
old=pd.read_csv(a.old_pcoa_dir/'Genus_PCoA_coordinates_28samples.tsv',sep='\t')
match=pd.read_csv(a.old_pcoa_dir/'Integration_PCoA_Historical20.tsv',sep='\t')
g=pd.read_excel(a.genus,sheet_name='Genus_counts').set_index('Genus')
g.columns=g.columns.str.replace('^RC_','AC_',regex=True)
assert len(old)==28 and old.Sample_ID.is_unique
assert len(match)==20 and match.Sample_ID.is_unique and match.RNA_expression_ID.is_unique
assert set(match.Sample_ID)==set(old.loc[old.Historical20=='YES','Sample_ID'])
assert g.index.is_unique and g.index.notna().all() and g.columns.is_unique and set(g.columns)==set(old.Sample_ID)
arr=g.to_numpy(dtype=float)
assert np.isfinite(arr).all() and (arr>=0).all() and np.equal(arr,np.floor(arr)).all()
assert arr.sum()==1932926 and (arr.sum(axis=0)>0).all()
# Use the same closed relative-abundance step and Lingoes correction as the original PCoA.
rel=g/g.sum()
new=old.copy(); summ=[]
for h,n,m in [('AS',8,7),('QS',10,6),('AC',10,7)]:
    md=old[old.Host==h]
    assert len(md)==n and sum(match.Host==h)==m
    samples=md.Sample_ID.tolist()
    d=squareform(pdist(rel[samples].T,'braycurtis'))
    j=np.eye(n)-np.ones((n,n))/n
    raw=np.linalg.eigvalsh(-.5*j@(d*d)@j)
    tol=max(1,abs(raw).max())*1e-10
    c=-raw.min() if raw.min() < -tol else 0.
    dc2=d*d+2*c; np.fill_diagonal(dc2,0)
    e,v=np.linalg.eigh(-.5*j@dc2@j)
    ix=np.argsort(e)[::-1]; e=e[ix]; v=v[:,ix]
    tol=max(1,abs(e).max())*1e-10
    assert e.min()>=-tol
    pos=e>tol; e=e[pos]; v=v[:,pos]
    assert len(e)>=2
    coords=v*np.sqrt(e)
    variance=100*e/e.sum()
    for idx in range(2):
        # Eigenvector signs are arbitrary. Align signs to historical axes,
        # without rotating axes, only to make comparison interpretable.
        if coords[:,idx]@md[f'PCoA{idx+1}'].to_numpy()<0:
            coords[:,idx]*=-1
        new.loc[new.Host==h,f'PCoA{idx+1}']=coords[:,idx]
        new.loc[new.Host==h,f'PCoA{idx+1}_percent']=variance[idx]
    summ.append([h,n,m,int(sum(md.Restored21=='YES')),int(sum(raw < -tol)),c,len(e),*variance[:2],sum(variance[:2])])
    pd.DataFrame(d,index=samples,columns=samples).to_csv(a.out/f'{h}_Genus_BrayCurtis_distance.tsv',sep='\t')
new.to_csv(a.out/'Genus_PCoA_coordinates_28samples.tsv',sep='\t',index=False)
m=new.set_index('Sample_ID').loc[match.Sample_ID].reset_index()
assert (m.Host.values==match.Host.values).all() and (m.MCP_status.values==match.MCP_status.values).all()
m['RNA_expression_ID']=match.RNA_expression_ID.to_numpy()
m.to_csv(a.out/'Integration_PCoA_Historical20.tsv',sep='\t',index=False)
columns=['Host','Ordination_N','Historical_matched_N','Restored_matched_N','Raw_negative_eigenvalues','Lingoes_constant','Positive_corrected_axes','PCoA1_percent','PCoA2_percent','PCoA1_2_cumulative_percent']
pd.DataFrame(summ,columns=columns).to_csv(a.out/'Genus_PCoA_variance_explained.tsv',sep='\t',index=False)
pd.DataFrame({'Sample_ID':g.columns,'Final_genus_reads':g.sum().values}).to_csv(a.out/'Genus_input_sample_depth.tsv',sep='\t',index=False)
pd.DataFrame([(str(a.genus),hashlib.sha256(a.genus.read_bytes()).hexdigest())],columns=['Input','SHA256']).to_csv(a.out/'Genus_input_checksum.tsv',sep='\t',index=False)
print(pd.DataFrame(summ,columns=columns).to_string(index=False))
print('PASS: 28 final microbiome profiles; 20 matched individuals; outputs saved separately.')
