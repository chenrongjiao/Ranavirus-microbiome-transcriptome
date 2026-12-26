#!/usr/bin/env python3
"""Extract primary historical DE statistics from validated full result workbooks."""
from pathlib import Path
from openpyxl import load_workbook
import argparse, hashlib, csv, gzip, math
from collections import Counter

p=argparse.ArgumentParser(description=__doc__)
for host in ("as","qs","ac"):p.add_argument("--"+host,required=True,type=Path)
p.add_argument("--out",default=Path("Inputs"),type=Path)
a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
expected={"AS":(56546,82,30),"QS":(64352,118,56),"AC":(10176,18,65)}
mapping={"AS":("Gene_ID","log2FC","pvalue","FDR"),"QS":("Gene_ID","log2FC","pvalue","FDR"),
         "AC":("gene_id","log2(fc)","pval","qval")}
audit=[]
for host in expected:
    path=getattr(a,host.lower());w=load_workbook(path,read_only=True,data_only=True);s=w.active
    s.reset_dimensions()
    rows=s.values;header=next(rows)
    # AC can also be the previously exported RC_chayifenxi table.
    names=mapping[host]
    if host=="AC" and "log2FC" in header:
        names=("gene_id","log2FC","pvalue","FDR")
    ix={x:header.index(x) for x in names+("regulation","significant")}
    records=[];ids=set();stats=Counter()
    for r in rows:
        if not r or r[ix[names[0]]] is None:continue
        gene=str(r[ix[names[0]]]).strip()
        if not gene or gene in ids:raise ValueError(f"{host}: blank or duplicated Gene_ID {gene}")
        ids.add(gene)
        def num(col):
            try:return float(r[ix[col]])
            except (TypeError,ValueError):return float("nan")
        fc,pv,q=num(names[1]),num(names[2]),num(names[3])
        reg=str(r[ix["regulation"]]).strip().lower()
        sig=str(r[ix["significant"]]).strip().lower()
        valid=math.isfinite(fc) and math.isfinite(q) and 0<=q<=1
        if valid: status="Up" if fc>=1 and q<.05 else "Down" if fc<=-1 and q<.05 else "Not significant"
        else: status="Not plottable"
        if (sig=="yes") != (status in ("Up","Down")):
            raise ValueError(f"{host}: source flag and recalculated significance disagree: {gene} {fc} {q} {sig}")
        if status in ("Up","Down") and reg != status.lower():
            raise ValueError(f"{host}: direction disagrees: {gene}")
        if not valid and math.isfinite(q) and 0<=q<.05:
            raise ValueError(f"{host}: non-plottable significant statistics: {gene}")
        stats[status]+=1
        records.append((gene,fc,pv,q,reg,sig,status))
    w.close()
    if (len(records),stats["Up"],stats["Down"])!=expected[host]:
        raise ValueError(f"{host}: wrong primary result {len(records)} {stats} ; expected {expected[host]}")
    with gzip.open(a.out/f"{host}_primary_DE.tsv.gz","wt",newline="") as f:
        writer=csv.writer(f,delimiter="\t");writer.writerow(["Gene_ID","log2FC","P_value","FDR","Source_regulation","Source_significant","Class"])
        writer.writerows(records)
    with path.open("rb") as f:
        sha=hashlib.file_digest(f,"sha256").hexdigest() if hasattr(hashlib,"file_digest") else hashlib.sha256(f.read()).hexdigest()
    audit.append([host,path.name,sha,len(records),stats["Up"],stats["Down"],stats["Not significant"],stats["Not plottable"],"PASS"])
    print(host,len(records),dict(stats),flush=True)
with (a.out/"Primary_DE_provenance.tsv").open("w",newline="") as f:
    t=csv.writer(f,delimiter="\t");t.writerow(["Host","Source_workbook","SHA256","Genes","Up","Down","Not_significant_plottable","Not_plottable","Source_flag_check"]);t.writerows(audit)
