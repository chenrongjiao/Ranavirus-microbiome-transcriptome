#!/usr/bin/env python3
"""Reconstruct AS and AC GO ORA from full historical primary DE workbooks.

No gene-set library expansion: deduplicate the GO IDs supplied for each
annotated gene; the background is all genes with at least one GO ID.
Use all annotated DEGs passing |log2FC| >= 1 and FDR < 0.05.
The two final tables are reference inputs for equivalence checks and names.
"""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import hypergeom

p=argparse.ArgumentParser(description=__doc__)
for arg in ['as-workbook','ac-workbook','as-reference','ac-reference','out']:
    p.add_argument('--'+arg,required=True,type=Path)
a=p.parse_args()
a.out.mkdir(parents=True,exist_ok=False)
summaries=[]
for host,source,reference,gene,go,fc,q,N,ndeg,TB,TS,nterms,nhit,nnom,nsig in [
    ('AS',a.as_workbook,a.as_reference,'Gene_ID','GO_Term','log2FC','FDR',56546,112,12885,40,10397,173,92,0),
    ('AC',a.ac_workbook,a.ac_reference,'gene_id','GO','log2(fc)','qval',10176,83,8975,68,9157,426,186,5)]:
    d=pd.read_excel(source,usecols=[gene,go,fc,q])
    assert len(d)==N and d[gene].notna().all() and d[gene].is_unique
    deg=set(d.loc[(d[fc].abs()>=1)&(d[q]<.05),gene])
    assert len(deg)==ndeg
    pairs=(d[[gene,go]].assign(GO_ID=d[go].fillna('').astype(str).str.findall(r'GO:\d{7}'))
           .explode('GO_ID').dropna(subset=['GO_ID'])[[gene,'GO_ID']].drop_duplicates())
    hit=pairs[pairs[gene].isin(deg)]
    assert pairs[gene].nunique()==TB and hit[gene].nunique()==TS
    b=pairs.groupby('GO_ID')[gene].nunique()
    s=hit.groupby('GO_ID')[gene].nunique().reindex(b.index,fill_value=0)
    genes=hit.groupby('GO_ID')[gene].agg(lambda x:';'.join(sorted(x.astype(str))))
    assert len(b)==nterms and sum(s>0)==nhit
    x=pd.DataFrame({'B':b,'S':s})
    x['P']=hypergeom.sf(x.S-1,TB,x.B,TS)
    x['FDR']=np.nan
    order=x.P.sort_values().index
    x.loc[order,'FDR']=np.minimum(1,np.minimum.accumulate(
        (x.loc[order,'P'].to_numpy()*len(x)/np.arange(1,len(x)+1))[::-1])[::-1])
    x['TS']=TS; x['TB']=TB
    x['Input_Genes']=genes.reindex(x.index).fillna('')
    ref=pd.read_csv(reference,sep='\t').set_index('GO_ID')
    assert ref.index.is_unique
    if host=='AS':
        ref=ref.rename(columns={'S gene number':'S','B gene number':'B','PValue':'P','FDR_all':'FDR',
                                'TS gene number':'TS','TB gene number':'TB'})
        y=x[x.S>0].reindex(ref.index)
        assert set(x[x.S>0].index)==set(ref.index)
    else:
        assert set(x.index)==set(ref.index); y=x.reindex(ref.index)
    for field in ['B','S','TS','TB']:
        assert np.array_equal(y[field],ref[field]), (host,field)
    for field in ['P','FDR']:
        assert np.allclose(y[field],ref[field],rtol=1e-8,atol=1e-14),(host,field)
    assert (sum(x.P<.05),sum(x.FDR<.05))==(nnom,nsig)
    x['GO_Term']=ref['GO_Term'].reindex(x.index)
    x.sort_values(['P','FDR']).to_csv(a.out/f'{host}_GO_full_reconstructed.tsv',sep='\t',na_rep='NA')
    x[x.FDR<.05].sort_values('P').to_csv(a.out/f'{host}_GO_FDR005.tsv',sep='\t',na_rep='NA')
    summaries.append([host,TB,TS,nterms,nhit,nnom,nsig])
pd.DataFrame(summaries,columns=['Host','Background','Input','Tested','Hit','Nominal','Significant']).to_csv(a.out/'GO_summary.tsv',sep='\t',index=False)
print('PASS: AS and AC counts, hypergeometric probabilities, BH FDR, and significant term totals agree.')
