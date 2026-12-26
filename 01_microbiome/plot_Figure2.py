#!/usr/bin/env python3
"""Reproduce Figure 2 from final December 12–13 inputs and original vendor taxonomy."""
import argparse
from pathlib import Path
import re
import hashlib
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

parser = argparse.ArgumentParser(description=__doc__)
for arg in ("as-tax", "qs-tax", "ac-tax", "unified", "genus"):
    parser.add_argument("--" + arg, required=True, type=Path)
parser.add_argument("--out", default=Path("Figure2_Final"), type=Path)
args = parser.parse_args()
out = args.out
for p in (out, out/"Tables", out/"QC"):
    p.mkdir(parents=True, exist_ok=True)

def read(path, sheet=0):
    return pd.read_excel(path, sheet_name=sheet, engine="openpyxl")

def require(cond, msg):
    if not cond:
        raise ValueError(msg)

def count_matrix(df):
    a = df.apply(pd.to_numeric, errors="raise")
    arr = a.to_numpy(dtype=float)
    require(np.isfinite(arr).all() and (arr >= 0).all()
            and (arr == np.floor(arr)).all(), "Invalid count entries")
    return a.astype("int64")

def sha256(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1024*1024), b""):
            h.update(chunk)
    return h.hexdigest()

u = args.unified
meta=read(u,"Analysis_Metadata").set_index("Sample_ID")
cross=read(u,"ASV_ID_Crosswalk")
unified=count_matrix(read(u,"ASV_Counts").set_index("Unified_ASV_ID"))
renaming=dict(read(u,"Sample_ID_Mapping").values)
genus_final=count_matrix(read(args.genus,"Genus_counts").set_index("Genus"))
require(unified.shape == (13496,28), "Unexpected unified matrix dimensions")
require(unified.index.is_unique and unified.columns.is_unique, "Duplicated unified IDs")
require(int(unified.to_numpy().sum())==1932926, "Unexpected unified total")
require(meta.index.is_unique and len(meta)==28 and meta.Simplified_ID.is_unique, "Invalid metadata")
require(set(meta.index)==set(unified.columns), "Metadata and unified sample mismatch")
require(set(genus_final.columns)==set(meta.Simplified_ID), "Metadata and genus sample mismatch")
require(genus_final.index.is_unique, "Duplicated genus labels")
rename_genus=dict(zip(meta.Simplified_ID,meta.index))
genus_final=genus_final.rename(columns=rename_genus).reindex(columns=unified.columns)
require(genus_final.sum().equals(unified.sum()), "Genus/ASV per-sample read mismatch")
meta["Host"]=meta["Simplified_ID"].str.split("_").str[0].replace({"RC":"AC"})
meta["Status"]=meta["MCP_status"].str.lower().map({"negative":"MCP-negative","positive":"MCP-positive"})
require(meta.Status.notna().all(), "Invalid MCP status")
hosts=["AS","QS","AC"]
statuses=["MCP-negative","MCP-positive"]
groups=[(h,s) for h in hosts for s in statuses]
require([int(((meta.Host==h)&(meta.Status==s)).sum()) for h,s in groups]==[4,4,5,5,5,5], "Invalid group sizes")
require(len(cross)==14501 and not cross.duplicated(["Host_code","Original_ASV_ID"]).any(), "Invalid crosswalk")

tax_files={"AS":args.as_tax,"QS":args.qs_tax,"AC":args.ac_tax}
expected={"AS":(5812,609060),"QS":(5763,695586),"AC":(2926,628280)}
phylum_parts=[]
genus_parts=[]
qc=[]
sample_qc=[]
annotation_rows=[]
organelles=[]
domain_rows=[]
for host, path in tax_files.items():
    raw=read(path).set_index("ASV ID")
    require(raw.index.is_unique,"Duplicate ASV IDs: "+host)
    if host=="AS":
        raw=raw.rename(columns=renaming)
    require(raw.columns.is_unique,"Duplicate sample columns: "+host)
    samples=[s for s in unified.columns if meta.loc[s,"Host"]==host]
    require(set(samples).issubset(raw.columns),"Missing sample columns: "+host)
    # In the combined AC source, retain only the ten selected AC specimens.
    c=count_matrix(raw[samples])
    c=c.loc[c.sum(axis=1)>0]
    cw=cross.loc[cross.Host_code==host].set_index("Original_ASV_ID")
    require(set(c.index)==set(cw.index),"Original ASV IDs differ from final crosswalk: "+host)
    require((len(c),int(c.to_numpy().sum()))==expected[host],"Unexpected original ASV count/read total: "+host)
    require(c.sum(axis=1).sort_index().equals(cw.Original_ASV_total_count.sort_index()),
            "Original ASV totals differ from crosswalk: "+host)
    uu=c.groupby(cw.loc[c.index,"Unified_ASV_ID"].to_numpy()).sum().reindex(unified.index,fill_value=0)
    require(uu.equals(unified[samples]), "Reconstructed unified ASV counts differ: "+host)
    tax=raw.loc[c.index,"Taxonomy"].astype("string")
    phylum=tax.str.extract(r"(?:^|;)\s*p__([^;]*)",expand=False).str.strip()
    genus=tax.str.extract(r"(?:^|;)\s*(g__[^;]*)",expand=False).str.strip()
    domain=tax.str.extract(r"(?:^|;)\s*d__([^;]*)",expand=False).str.strip()
    require(tax.notna().all() and phylum.notna().all() and genus.notna().all(),
            "Missing taxonomy / rank prefixes: "+host)
    ph=c.groupby(phylum).sum()
    ge=c.groupby(genus).sum()
    require((ge.subtract(genus_final[samples],fill_value=0)==0).all().all(),
            "Reconstructed original genus counts differ from final ANCOM-BC2 input: "+host)
    phylum_parts.append(ph)
    genus_parts.append(ge)
    qc.append(dict(Host=host,Samples=len(samples),Original_ASVs=len(c),Total_reads=int(c.to_numpy().sum()),
                   ASV_ID_match="PASS",Original_ASV_total_match="PASS",Unified_ASV_cell_match="PASS",
                   Genus_ANCOMBC2_cell_match="PASS",Missing_taxonomy=int(tax.isna().sum()),
                   Missing_phylum_prefix=int(phylum.isna().sum()),Missing_genus_prefix=int(genus.isna().sum())))
    for s in samples:
        sample_qc.append(dict(Sample_ID=s,Published_ID=meta.loc[s,"Simplified_ID"],Host=host,
                              Status=meta.loc[s,"Status"],Unified_ASV_reads=int(unified[s].sum()),
                              Original_taxonomy_reads=int(c[s].sum()),Genus_reads=int(genus_final[s].sum()),
                              Difference=0))
    organelle=tax.str.contains(r"(?:^|;)[a-z]__[^;]*(?:chloroplast|mitochondri)",case=False,regex=True,na=False)
    for s in samples:
        organelles.append(dict(Sample_ID=s,Host=host,Organelle_label_reads=int(c.loc[organelle,s].sum()),
                               Total_reads=int(c[s].sum())))
    for rank, vals in c.groupby(domain.fillna("Missing")).sum().iterrows():
        domain_rows.append(dict(Host=host,Domain=rank,Reads=int(vals.sum())))
    annotation_rows.append(pd.DataFrame({
        "Host":host,"Original_ASV_ID":c.index,"Unified_ASV_ID":cw.loc[c.index,"Unified_ASV_ID"].to_numpy(),
        "Taxonomy":tax.to_numpy(),"Phylum":phylum.to_numpy(),"Genus":genus.to_numpy(),
        "Total_reads":c.sum(axis=1).to_numpy()
    }))

phylum_counts=pd.concat(phylum_parts,axis=1).fillna(0).astype("int64").reindex(columns=unified.columns)
genus_recon=pd.concat(genus_parts,axis=1).fillna(0).astype("int64").reindex(columns=unified.columns)
require(phylum_counts.sum().equals(unified.sum()),"Phylum counts differ from final depths")
require((genus_recon.subtract(genus_final,fill_value=0)==0).all().all(),"Combined genus comparison failed")
pd.DataFrame(qc).to_csv(out/"QC"/"Host_validation.csv",index=False)
pd.DataFrame(sample_qc).to_csv(out/"QC"/"Sample_validation.csv",index=False)
pd.DataFrame(organelles).to_csv(out/"QC"/"Organelle_label_counts.csv",index=False)
pd.DataFrame(domain_rows).to_csv(out/"QC"/"Domain_counts.csv",index=False)
pd.concat(annotation_rows).to_csv(out/"QC"/"Original_ASV_taxonomy_crosswalk.csv",index=False)
pd.DataFrame([{"Role":k,"Filename":p.name,"SHA256":sha256(p)} for k,p in
              {**tax_files,"Unified_ASV":u,"Final_genus":args.genus}.items()]).to_csv(out/"QC"/"Source_files.csv",index=False)

unknown=re.compile(r"unclassified|unidentified|uncultured|unknown|unassigned|no[_ -]?rank|incertae[_ -]?sedis|ambiguous",re.I)
def display_label(v):
    v=re.sub(r"^[pg]__","",str(v)).strip()
    return "Unclassified" if not v or v.lower() in {"na","nan","none"} or unknown.search(v) else v

def prep(counts,rank,ntop):
    counts.index.name="Taxon"
    counts.to_csv(out/"Tables"/f"{rank}_full_counts.csv")
    # Normalize each sample separately; no pooling or rarefaction.
    full_rel=counts.div(counts.sum(axis=0),axis=1)*100
    full_rel.to_csv(out/"Tables"/f"{rank}_full_relative_abundance_pct.csv")
    label=[display_label(x) for x in counts.index]
    pd.DataFrame({"Original_label":counts.index,"Display_label":label}).to_csv(
        out/"Tables"/f"{rank}_display_label_mapping.csv",index=False)
    rel=full_rel.groupby(label).sum()
    named=rel.drop(index="Unclassified",errors="ignore")
    # Deterministic tie breaking by ascending taxon name.
    order=(named.mean(axis=1).rename("mean").rename_axis("Taxon").reset_index()
           .sort_values(["mean","Taxon"],ascending=[False,True]))
    top=order.head(ntop)["Taxon"].tolist()
    plot=rel.loc[top].copy()
    plot.loc["Others"]=rel.drop(index=top+["Unclassified"],errors="ignore").sum(axis=0)
    plot.loc["Unclassified"]=rel.loc["Unclassified"] if "Unclassified" in rel.index else 0.0
    require(np.allclose(plot.sum(axis=0),100,atol=1e-10),"Sample relative abundance does not sum to 100")
    mean=pd.DataFrame({f"{h} {s}":plot.loc[:,[i for i in plot.columns if meta.loc[i,"Host"]==h
                                  and meta.loc[i,"Status"]==s]].mean(axis=1) for h,s in groups})
    require(np.allclose(mean.sum(axis=0),100,atol=1e-10),"Group mean does not sum to 100")
    plot.to_csv(out/"Tables"/f"{rank}_plot_sample_relative_abundance_pct.csv")
    mean.to_csv(out/"Tables"/f"{rank}_plot_group_mean_pct.csv")
    order.to_csv(out/"Tables"/f"{rank}_named_taxa_ranking.csv",index=False)
    return mean

ph=prep(phylum_counts,"Phylum",10)
ge=prep(genus_final,"Genus",15)

# Style: two aligned panels, categorical colors consistent within each rank.
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":9,"axes.labelsize":9.5,
                     "axes.linewidth":0.8,"pdf.fonttype":42,"ps.fonttype":42,
                     "savefig.facecolor":"white"})
palette=["#4778A8","#F2A65A","#579968","#B55A65","#8773B7","#D7B54B","#479C9D",
         "#D579AA","#99643D","#82B4DB","#5F8A4C","#E6A8A1","#967F9D","#9BBF75","#C58045"]
fig=plt.figure(figsize=(7.55,7.55))
gs=fig.add_gridspec(2,2,width_ratios=[3.9,2.15],height_ratios=[1,1],
                   left=.105,right=.98,bottom=.07,top=.955,hspace=.41,wspace=.055)
x=np.array([0,1,2.65,3.65,5.30,6.30])
for row,(rank,mean,letter) in enumerate([("Phylum",ph,"A"),("Genus",ge,"B")]):
    ax=fig.add_subplot(gs[row,0]); lg=fig.add_subplot(gs[row,1]); lg.axis("off")
    labels=mean.index.tolist()
    colors=dict(zip(labels[:-2],palette[:len(labels)-2]))
    colors.update({"Others":"#D9D9D9","Unclassified":"#969696"})
    bottom=np.zeros(6)
    for lab in labels:
        vals=mean.loc[lab].to_numpy()
        ax.bar(x,vals,width=.79,bottom=bottom,color=colors[lab],linewidth=.20,edgecolor="white")
        bottom+=vals
    ax.set_ylim(0,100)
    ax.set_xlim(-.57,6.87)
    ax.set_yticks(np.arange(0,101,20))
    ax.set_ylabel("Relative abundance (%)")
    ax.set_xticks(x,["MCP−","MCP+","MCP−","MCP+","MCP−","MCP+"])
    ax.tick_params(axis="x",length=0,pad=5,labelsize=8.3)
    ax.tick_params(axis="y",length=3,pad=3,labelsize=8.5)
    ax.spines[["top","right"]].set_visible(False)
    for i,h in enumerate(hosts):
        ax.text((x[2*i]+x[2*i+1])/2,1.026,h,transform=ax.get_xaxis_transform(),
                ha="center",va="bottom",fontsize=10,fontweight="bold")
    ax.text(-.16,1.075,letter,transform=ax.transAxes,ha="left",va="top",
            fontsize=14,fontweight="bold")
    handles=[Patch(facecolor=colors[lab],edgecolor="none",label=lab) for lab in labels]
    leg=lg.legend(handles=handles,title=rank,loc="upper left",bbox_to_anchor=(0,1.02),
                  frameon=False,fontsize=8.0,title_fontsize=9.5,handlelength=1.25,
                  handleheight=.86,labelspacing=.38,borderaxespad=0,handletextpad=.55)
    leg.get_title().set_fontweight("bold")
    if rank=="Genus":
        for txt in leg.get_texts():
            if txt.get_text() not in {"Others", "Unclassified"}:
                txt.set_fontstyle("italic")
fig.savefig(out/"Figure2_Final.pdf")
fig.savefig(out/"Figure2_Final.png",dpi=600)
fig.savefig(out/"Figure2_Final.tiff",dpi=600,pil_kwargs={"compression":"tiff_lzw"})
plt.close(fig)
print(pd.DataFrame(qc).to_string(index=False))
print("\nPHYLUM GROUP MEANS (%)\n",ph.round(3).to_string())
print("\nGENUS GROUP MEANS (%)\n",ge.round(3).to_string())
print("\nAll 12 panel bars sum to 100%:",np.allclose(ph.sum(axis=0),100) and np.allclose(ge.sum(axis=0),100))
print("FIGURE2_COMPLETE")
