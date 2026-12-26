#!/usr/bin/env python3
"""Figure 3: validated existing PCA coordinates and primary differential expression statistics."""
from pathlib import Path
import argparse
import hashlib
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator
P=argparse.ArgumentParser(description=__doc__)
P.add_argument("--pca-dir",required=True,type=Path,help="Existing Stage02A Tables directory (preferred); PCA_reference also works)")
P.add_argument("--de-dir",default=Path("Inputs"),type=Path)
P.add_argument("--reference-pca-dir",default=Path(__file__).resolve().parent/"PCA_reference",type=Path)
P.add_argument("--out",required=True,type=Path)
A=P.parse_args()
A.out.mkdir(parents=True,exist_ok=True)
for x in ["QC","Tables"]:(A.out/x).mkdir(exist_ok=True)
hosts=["AS","QS","AC"]
spec={"AS":("AS7_original_reference",7,4,3,56546,82,30,697),
      "QS":("QS",6,3,3,64352,118,56,915),
      "AC":("AC",7,3,4,10176,18,65,0)}
pca={}
var={}
de={}
audit=[]
pc_tables=[]
input_hash=[]
def check(ok,msg):
    if not ok:raise ValueError(msg)
def sha(path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda:f.read(1024*1024),b""):h.update(b)
    return h.hexdigest()
for host in hosts:
    stem,n,nneg,npos,n_gene,nup,ndown,ninvalid=spec[host]
    score=A.pca_dir/f"{stem}_PCA_scores.tsv"
    variance=A.pca_dir/f"{stem}_PCA_variance.tsv"
    columns=["RNA_ID","Sample_ID_candidate","Group","PC1","PC2"]
    s=pd.read_csv(score,sep="\t")[columns]
    v=pd.read_csv(variance,sep="\t").set_index("PC").loc[["PC1","PC2"],"Variance_percent"]
    ref=pd.read_csv(A.reference_pca_dir/f"{stem}_PCA_scores.tsv",sep="\t")[columns]
    rv=pd.read_csv(A.reference_pca_dir/f"{stem}_PCA_variance.tsv",sep="\t").set_index("PC").loc[["PC1","PC2"],"Variance_percent"]
    check(len(s)==n and s.RNA_ID.is_unique and s.Sample_ID_candidate.is_unique,f"{host} PCA identity mismatch")
    check(s.Group.value_counts().to_dict()=={"C":nneg,"I":npos},f"{host}: PCA group mismatch")
    check(np.isfinite(s[["PC1","PC2"]].to_numpy()).all(),f"{host}: nonfinite PCA coordinates")
    ss=s.set_index("Sample_ID_candidate").sort_index()
    rr=ref.set_index("Sample_ID_candidate").sort_index()
    check(ss.index.equals(rr.index) and ss[["RNA_ID","Group"]].equals(rr[["RNA_ID","Group"]]),f"{host}: PCA reference sample/group mismatch")
    check(np.allclose(ss[["PC1","PC2"]],rr[["PC1","PC2"]],rtol=0,atol=1e-10) and np.allclose(v,rv,rtol=0,atol=1e-10),
          f"{host}: PCA values differ from audited primary reference.")
    pca[host]=s
    var[host]=v
    dd=A.de_dir/f"{host}_primary_DE.tsv.gz"
    d=pd.read_csv(dd,sep="\t")
    check(len(d)==n_gene and d.Gene_ID.notna().all() and d.Gene_ID.is_unique,f"{host}: incorrect primary gene set")
    valid=np.isfinite(d.log2FC)&np.isfinite(d.FDR)&d.FDR.between(0,1)
    cls=np.where(~valid,"Not plottable",np.where((d.FDR<.05)&(d.log2FC>=1),"Up",np.where((d.FDR<.05)&(d.log2FC<=-1),"Down","Not significant")))
    check(np.array_equal(d.Class.to_numpy(),cls),f"{host}: exported classification mismatch")
    check(np.array_equal(d.Source_significant.str.lower().eq("yes").to_numpy(),np.isin(cls,["Up","Down"])),f"{host}: source flags disagree")
    up=int(np.sum(cls=="Up")); down=int(np.sum(cls=="Down")); invalid=int(np.sum(~valid))
    check((up,down,invalid)==(nup,ndown,ninvalid),f"{host}: unexpected DEG or invalid coordinate counts")
    # The verified original inputs have nonzero FDRs. Refuse to silently floor zeros.
    check((d.loc[valid,"FDR"]>0).all(),f"{host}: zero FDR requires explicit plotting decision")
    d["Minus_log10_FDR"]=np.nan
    d.loc[valid,"Minus_log10_FDR"]=-np.log10(d.loc[valid,"FDR"])
    de[host]=d
    audit.append(dict(Host=host,N=n,MCP_negative=nneg,MCP_positive=npos,
                      PC1_percent=v["PC1"],PC2_percent=v["PC2"],Genes=n_gene,
                      Up=up,Down=down,Total_DEGs=up+down,Not_plottable=invalid,
                      Not_significant=int(np.sum(cls=="Not significant"))+invalid,
                      Plotted_genes=int(valid.sum()),PCA_reference_match="PASS",DE_source_flag_check="PASS"))
    pc_tables.append(s.assign(Host=host,PC1_percent=v["PC1"],PC2_percent=v["PC2"]))
    d.to_csv(A.out/"Tables"/f"{host}_volcano_data.tsv.gz",sep="\t",index=False,compression="gzip")
    for kind,path in [("PCA_scores",score),("PCA_variance",variance),("DE_statistics",dd)]:
        input_hash.append(dict(Host=host,Type=kind,Path=str(path.resolve()),SHA256=sha(path)))
audit=pd.DataFrame(audit)
audit.to_csv(A.out/"QC"/"Figure3_validation.tsv",sep="\t",index=False)
pd.DataFrame(input_hash).to_csv(A.out/"QC"/"Figure3_input_SHA256.tsv",sep="\t",index=False)
pd.concat(pc_tables).to_csv(A.out/"Tables"/"PCA_plot_data.tsv",sep="\t",index=False)
audit[["Host","Up","Down","Total_DEGs"]].to_csv(A.out/"Tables"/"DEG_counts.tsv",sep="\t",index=False)

# All coordinates and statistical results already exist; this is only a plotting step.
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":9,"axes.linewidth":.8,
 "axes.labelsize":9,"xtick.labelsize":8,"ytick.labelsize":8,"pdf.fonttype":42,
 "ps.fonttype":42,"savefig.facecolor":"white"})
group_palette={"C":"#4B88A9","I":"#D9983D"}
deg_palette={"Down":"#447CAD","Up":"#BE5963","Not significant":"#BEBEBE"}
fig=plt.figure(figsize=(8.3,8.3))
gs=fig.add_gridspec(3,3,height_ratios=[1,1,.78],left=.10,right=.975,
                    top=.925,bottom=.075,wspace=.45,hspace=.74)
axes_pca=[]
axes_vol=[]
def panel(ax,letter,host=None):
    ax.spines[["top","right"]].set_visible(False)
    ax.tick_params(length=3,pad=2)
    ax.text(-.20,1.12,letter,transform=ax.transAxes,ha="left",va="top",fontsize=13,fontweight="bold")
    if host:ax.set_title(host,fontweight="bold",pad=9,fontsize=10)
for i,host in enumerate(hosts):
    s=pca[host];v=var[host];ax=fig.add_subplot(gs[0,i]);axes_pca.append(ax)
    panel(ax,"ABC"[i],host)
    ax.axhline(0,color="#D4D4D4",lw=.7,zorder=0)
    ax.axvline(0,color="#D4D4D4",lw=.7,zorder=0)
    for g in ["C","I"]:
        q=s[s.Group==g]
        ax.scatter(q.PC1,q.PC2,s=43,c=group_palette[g],
                  marker="o" if g=="C" else "^",edgecolors="white",linewidths=.6,zorder=3)
    ax.margins(.16)
    ax.xaxis.set_major_locator(MaxNLocator(5))
    ax.yaxis.set_major_locator(MaxNLocator(5))
    ax.set_xlabel(f"PC1 ({v['PC1']:.2f}%)")
    ax.set_ylabel(f"PC2 ({v['PC2']:.2f}%)")
fig.legend(handles=[Line2D([],[],marker="o",linestyle="none",markerfacecolor=group_palette["C"],markeredgecolor="white",markersize=7,label="MCP-negative"),
                    Line2D([],[],marker="^",linestyle="none",markerfacecolor=group_palette["I"],markeredgecolor="white",markersize=7,label="MCP-positive")],
           loc="upper center",bbox_to_anchor=(.535,.993),ncol=2,frameon=False,handletextpad=.25,columnspacing=2.4)
# A common volcano axis range includes every finite point across all three hosts.
xmax=max(float(d.loc[d.Class!="Not plottable","log2FC"].abs().max()) for d in de.values())
ymax=max(float(d.Minus_log10_FDR.max()) for d in de.values())
xlim=max(5,int(np.ceil(xmax/5)*5));ylim=max(4,int(np.ceil(ymax/2)*2))
for i,host in enumerate(hosts):
    d=de[host];ax=fig.add_subplot(gs[1,i]);axes_vol.append(ax)
    panel(ax,"DEF"[i],host)
    ns=d[d.Class=="Not significant"]
    ax.scatter(ns.log2FC,ns.Minus_log10_FDR,s=3,c=deg_palette["Not significant"],alpha=.32,
               linewidths=0,rasterized=True,zorder=1)
    for c in ["Down","Up"]:
        q=d[d.Class==c]
        ax.scatter(q.log2FC,q.Minus_log10_FDR,s=8,c=deg_palette[c],alpha=.90,
                   linewidths=0,zorder=3)
    for x in [-1,1]:ax.axvline(x,color="#7D7D7D",ls=(0,(3,2)),lw=.7,zorder=2)
    ax.axhline(-np.log10(.05),color="#7D7D7D",ls=(0,(3,2)),lw=.7,zorder=2)
    ax.set_xlim(-xlim,xlim); ax.set_ylim(-.3,ylim)
    ax.set_xticks([-xlim,-xlim/2,0,xlim/2,xlim])
    ax.yaxis.set_major_locator(MaxNLocator(5,integer=True))
    ax.set_xlabel("log₂ fold change")
    ax.set_ylabel("−log₁₀(FDR)")
# Legend anchored between PCA and volcano rows.
gap=(axes_pca[0].get_position().y0+axes_vol[0].get_position().y1)/2-.012
fig.legend(handles=[Line2D([],[],marker="o",linestyle="none",markerfacecolor=deg_palette[c],markeredgecolor="none",markersize=5,label=c) for c in ["Up","Down","Not significant"]],
           loc="center",bbox_to_anchor=(.535,gap),ncol=3,frameon=False,handletextpad=.3,columnspacing=1.7)
ax=fig.add_subplot(gs[2,:]);panel(ax,"G")
# Align G at the left edge of the overall figure, rather than extending the letter outside the page.
ax.texts[0].set_x(-.06); ax.texts[0].set_y(1.20)
x=np.arange(3)
up=audit.Up.to_numpy();down=audit.Down.to_numpy()
bars_up=ax.bar(x-.16,up,.30,color=deg_palette["Up"])
bars_down=ax.bar(x+.16,down,.30,color=deg_palette["Down"])
ax.bar_label(bars_up,padding=3,fontsize=9)
ax.bar_label(bars_down,padding=3,fontsize=9)
ax.set_xticks(x,hosts)
ax.set_xlim(-.55,2.55)
ax.set_ylim(0,140)
ax.set_yticks([0,35,70,105,140])
ax.set_ylabel("Number of DEGs")
fig.savefig(A.out/"Figure3_Final.pdf",dpi=600)
fig.savefig(A.out/"Figure3_Final.png",dpi=600)
fig.savefig(A.out/"Figure3_Final.tiff",dpi=600,pil_kwargs={"compression":"tiff_lzw"})
plt.close(fig)
print(audit.to_string(index=False))
print("FIGURE3_COMPLETE")
