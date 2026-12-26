from pathlib import Path
import argparse
import matplotlib.pyplot as plt
from Bio import Phylo

# =========================
# 1. INPUT / OUTPUT
# =========================
parser = argparse.ArgumentParser(description="Reproduce the simple MCP supplementary phylogeny.")
parser.add_argument("--tree", required=True, type=Path)
parser.add_argument("--out", required=True, type=Path)
args = parser.parse_args()
TREE_FILE = args.tree
OUTDIR = args.out
OUTDIR.mkdir(parents=True, exist_ok=True)

PREFIX = OUTDIR / "Supplementary_MCP_compact_phylogeny_simple_v1"

# =========================
# 2. READ TREE
# =========================
tree = Phylo.read(str(TREE_FILE), "newick")
tree.ladderize(reverse=True)

# =========================
# 3. SIMPLE LABEL MAP
#    （按你现在最终 compact tree）
# =========================
label_map = {
    "QH01": "AC_I_1",
    "QH02": "AC_I_2",
    "QH03": "AC_I_3",
    "QH04": "AC_I_4 / AC_I_5 / QS_I_5",
    "QH05": "AS_I_4",
    "QH06": "QS_I_2",
    "QH07": "QS_I_3",

    "REF_PZ195142": "PZ195142/OQ632452 ref",
    "REF_AF389451": "AF389451 ref",
    "REF_AY548484": "AY548484 ref",
    "REF_HAP08_shared": "MF359927-cluster ref",
    "REF_HAP19_shared": "HQ684746-cluster ref",
}

for clade in tree.find_clades():
    if clade.is_terminal() and clade.name in label_map:
        clade.name = label_map[clade.name]

# =========================
# 4. SUPPORT LABELS
#    只显示 UFBoot >= 50
# =========================
def format_support(clade):
    if clade.is_terminal():
        return None

    raw = clade.name
    if raw is None:
        return None

    s = str(raw).strip()
    if "/" in s:
        s = s.split("/")[-1]   # 取 UFBoot
    try:
        v = float(s)
        if v >= 50:
            return str(int(round(v)))
    except:
        pass
    return None

def tip_label(clade):
    if clade.is_terminal():
        return clade.name
    return None

# =========================
# 5. PLOT
# =========================
plt.rcParams["font.family"] = "DejaVu Sans"
plt.rcParams["lines.linewidth"] = 1.2

n_tips = len(tree.get_terminals())
fig_h = max(7.0, 0.55 * n_tips + 2.0)

fig, ax = plt.subplots(figsize=(7.5, fig_h), dpi=300)

Phylo.draw(
    tree,
    axes=ax,
    do_show=False,
    label_func=tip_label,
    branch_labels=format_support,
    show_confidence=False
)

# 标题与说明：保持简洁
ax.set_title(
    "Maximum-likelihood phylogeny of selected MCP haplotypes",
    fontsize=14,
    fontweight="bold",
    pad=16
)

fig.text(
    0.02, 0.965,
    "469-bp alignment | compact supplementary version | support values = UFBoot (%) when >= 50",
    fontsize=9
)

fig.text(
    0.02, 0.943,
    "Identical haplotypes AC_I_4, AC_I_5 and QS_I_5 are shown as one merged tip.",
    fontsize=8,
    color="dimgray"
)

# 坐标轴简化
ax.set_ylabel("")
ax.set_xlabel("Substitutions/site", fontsize=10)
ax.set_yticks([])
ax.tick_params(axis="x", labelsize=9)

for spine in ["top", "right", "left"]:
    ax.spines[spine].set_visible(False)

# 文字样式
for txt in ax.texts:
    t = txt.get_text().strip()

    if t.endswith("ref") or "cluster ref" in t:
        txt.set_color("dimgray")
        txt.set_fontstyle("italic")
        txt.set_fontsize(10)
    elif t.startswith(("AC_", "AS_", "QS_")):
        txt.set_fontsize(10)
        txt.set_fontweight("bold")
        txt.set_color("black")
    elif "/" in t and ("AC_" in t or "QS_" in t):
        txt.set_fontsize(10)
        txt.set_fontweight("bold")
        txt.set_color("black")
    else:
        txt.set_fontsize(9)
        txt.set_color("black")

plt.tight_layout(rect=[0, 0, 1, 0.93])

# =========================
# 6. SAVE
# =========================
fig.savefig(str(PREFIX) + ".png", dpi=600, bbox_inches="tight")
fig.savefig(str(PREFIX) + ".pdf", bbox_inches="tight")
fig.savefig(str(PREFIX) + ".svg", bbox_inches="tight")
plt.close(fig)

# =========================
# 7. SIMPLE AUDIT
# =========================
with open(str(PREFIX) + ".summary.txt", "w", encoding="utf-8") as f:
    f.write("Simple supplementary MCP phylogeny\n")
    f.write("Tree file: " + str(TREE_FILE) + "\n")
    f.write("Number of tips: " + str(len(tree.get_terminals())) + "\n")
    f.write("Output prefix: " + str(PREFIX) + "\n")

print("DONE")
print("Tree:", TREE_FILE)
print("Output:", PREFIX)
