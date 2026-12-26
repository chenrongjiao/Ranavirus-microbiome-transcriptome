#!/usr/bin/env python3
"""Reconstruct the final OG filter, ranking and KEGG support from frozen inputs.
The 2,620 single-copy orthogroup candidate table is the starting input (not
a new OrthoFinder run or a reconstruction of missing original protein mapping).
"""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd

p=argparse.ArgumentParser(description=__doc__)
p.add_argument('--audit',required=True,type=Path,help='00_Revision_Audit containing final historical input tables')
p.add_argument('--out',required=True,type=Path)
a=p.parse_args()
a.out.mkdir(parents=True,exist_ok=False)
o=a.audit/'Orthology_Final_Historical_Mapping'
k=a.audit/'KEGG_Final_Historical_Mapping'
r=a.audit/'GSEA_Final_Historical_Analysis'/'Ranks'
d=pd.read_csv(o/'All_2620_single_copy_OG_mapping.tsv',sep='\t')
hosts=['AS7','QS','AC']
assert len(d)==2620 and d.Orthogroup.is_unique
valid=pd.Series(True,index=d.index)
for h in hosts:
    ok=(d[h+'_gene_ID'].notna() & np.isfinite(d[h+'_log2FC']) &
        d[h+'_PValue'].between(0,1) & d[h+'_FDR'].between(0,1))
    assert ok.equals(d[h+'_valid'])
    valid &= ok
assert valid.equals(d.All_hosts_valid)
duplicates=pd.Series(False,index=d.index)
for h in hosts:
    duplicates.loc[valid] |= d.loc[valid,h+'_gene_ID'].duplicated(keep=False)
assert duplicates.equals(d.Duplicate_gene_in_eligible_OGs)
final=valid & ~duplicates
assert final.equals(d.Final_include) and sum(final)==2392 and sum(duplicates)==6
f=d[final].copy()
expected=pd.read_csv(o/'Final_candidate_single_copy_OG_mapping.tsv',sep='\t')
pd.testing.assert_frame_equal(f.reset_index(drop=True),expected,check_dtype=False)
f.to_csv(a.out/'Final_candidate_single_copy_OG_mapping.tsv',sep='\t',index=False,na_rep='NA')
d[~final].to_csv(a.out/'Excluded_single_copy_OGs.tsv',sep='\t',index=False,na_rep='NA')
for h in hosts:
    for method in ['Log2FC','SignedLogP']:
        fc=f[h+'_log2FC'];pv=f[h+'_PValue']
        assert (pv>0).all(), 'Zero P handling not specified for a different data set.'
        score=fc if method=='Log2FC' else np.sign(fc)*(-np.log10(pv))
        x=pd.DataFrame({'Orthogroup':f.Orthogroup,'score':score}).sort_values(['score','Orthogroup'],ascending=[False,True])
        old=pd.read_csv(r/f'{h}_{method}.rnk',sep='\t',header=None,names=['Orthogroup','score'])
        # The verified original rank order is used when serializing, because
        # near ties may differ at the last bit between math libraries.
        assert set(x.Orthogroup)==set(old.Orthogroup) and old.score.is_monotonic_decreasing
        assert np.allclose(x.set_index('Orthogroup').score.reindex(old.Orthogroup),old.score,rtol=1e-12,atol=1e-12)
        if not x.Orthogroup.reset_index(drop=True).equals(old.Orthogroup):
            # Compare rank positions; ordering variation is allowed only for numerical ties.
            aligned=x.set_index('Orthogroup').score.reindex(old.Orthogroup).to_numpy()
            assert (np.diff(aligned)<=1e-12).all()
        x.to_csv(a.out/f'{h}_{method}.rnk',sep='\t',index=False,header=False)
raw=pd.read_csv(k/'All_species_gene_pathway_raw.tsv',sep='\t',dtype=str)
m=pd.concat([f[['Orthogroup',h+'_gene_ID']].rename(columns={h+'_gene_ID':'Gene_ID'}).assign(Species=h) for h in hosts])
x=raw.merge(m,on=['Species','Gene_ID'],validate='many_to_one')
old=pd.read_csv(k/'Mapped_gene_pathway_orthogroup.tsv',sep='\t',dtype=str)
keys=['Species','Gene_ID','Pathway_ID','Orthogroup']
assert len(x)==len(old)==5754
assert x[keys].value_counts().sort_index().equals(old[keys].value_counts().sort_index())
s=(x.assign(present=1).pivot_table(index=['Pathway_ID','Orthogroup'],columns='Species',values='present',aggfunc='max',fill_value=0)
   .reindex(columns=hosts,fill_value=0))
s.columns=[h+'_support' for h in hosts]
s['Support_count']=s.sum(axis=1)
ref=pd.read_csv(k/'OG_pathway_species_support.tsv',sep='\t',dtype={'Pathway_ID':str}).set_index(['Pathway_ID','Orthogroup'])
assert len(s)==2070 and set(s.index)==set(ref.index)
pd.testing.assert_frame_equal(s.sort_index(),ref[s.columns].sort_index(),check_dtype=False,check_names=False)
s['Pathway_Name']=ref.Pathway_Name.reindex(s.index)
s.reset_index().to_csv(a.out/'OG_pathway_species_support.tsv',sep='\t',index=False)
for tag,threshold,npairs,npaths in [('Union',1,2070,119),('Support2',2,1907,113),('Intersection',3,1777,110)]:
    m=s[s.Support_count>=threshold].reset_index()[['Pathway_ID','Orthogroup']]
    orig=pd.read_csv(k/f'TERM2GENE_{tag}.tsv',sep='\t',dtype=str)
    assert len(m)==npairs and set(map(tuple,m.values))==set(map(tuple,orig.values))
    assert m.groupby('Pathway_ID').size().between(5,500).sum()==npaths
    m.to_csv(a.out/f'TERM2GENE_{tag}.tsv',sep='\t',index=False)
print('PASS: 2,620 candidates -> 2,392 retained; six ranks and three KEGG gene sets agree with final inputs.')
