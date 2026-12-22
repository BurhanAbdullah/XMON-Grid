"""Common style for every manuscript figure (serif, one palette, vector fonts)."""
import os
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__)); RR = os.path.abspath(os.path.join(HERE, "..")); FIG = os.path.join(RR, "figures"); os.makedirs(FIG, exist_ok=True)
plt.rcParams.update({"font.family": "serif", "font.serif": ["Liberation Serif", "Times New Roman", "STIXGeneral"], "mathtext.fontset": "stix", "font.size": 9, "axes.labelsize": 9,
                     "axes.titlesize": 9, "legend.fontsize": 8, "xtick.labelsize": 8, "ytick.labelsize": 8, "axes.linewidth": 0.7, "axes.grid": True, "grid.color": "#dddddd",
                     "grid.linewidth": 0.5, "axes.axisbelow": True, "pdf.fonttype": 42, "svg.fonttype": "none", "svg.hashsalt": "xmon", "legend.frameon": False, "axes.spines.top": False, "axes.spines.right": False})
COL = {"NIS": "#7f7f7f", "CUSUM": "#1f4e9c", "EWMA": "#4aa3c7", "WINDOW": "#8cc5a2", "LEAKY": "#c8621b", "SCOMP": "#e0ab5a", "JIT": "#7b4ea3", "K2": "#111111", "K1": "#b3b3b3"}
MK = {"NIS": "s", "CUSUM": "o", "EWMA": "^", "WINDOW": "v", "LEAKY": "D", "SCOMP": "P", "JIT": "x", "K2": "*", "K1": "+"}
NAME = {"NIS": "NIS test", "CUSUM": "CUSUM $g_k$", "EWMA": "EWMA", "WINDOW": "Window sum", "LEAKY": r"Leaky accumulator $\Theta_k$", "SCOMP": "Composite score", "JIT": "Timing monitor", "K2": "Quorum $K=2$", "K1": "Quorum $K=1$"}
CASE = {"case9": "9-bus", "case14": "14-bus", "case30": "30-bus", "case118": "118-bus"}


def save(fig, name):
    fig.savefig(os.path.join(FIG, name + ".png"), dpi=600, bbox_inches="tight", facecolor="white")
    fig.savefig(os.path.join(FIG, name + ".pdf"), bbox_inches="tight", metadata={"CreationDate": None})
    fig.savefig(os.path.join(FIG, name + ".svg"), bbox_inches="tight", metadata={"Date": None})
    plt.close(fig)
