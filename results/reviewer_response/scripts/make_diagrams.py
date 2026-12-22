#!/usr/bin/env python3
"""Figures 1 and 3 from ONE specification: editable .drawio plus PNG/PDF/SVG. Figure 2 from the PYPOWER branch tables."""
import os, re, html
import numpy as np
from matplotlib.patches import FancyBboxPatch
from fig_style import plt, save, FIG



class Diagram:
    def __init__(self, w, h):
        self.w, self.h, self.it = w, h, []

    def box(self, key, x, y, w, h, lines, fill="#ffffff", dash=False, lw=1.0, size=8.5, bold=0):
        self.it.append(("box", key, x, y, w, h, lines, fill, dash, lw, size, bold))

    def text(self, x, y, s, size=8.5, bold=False, align="center", italic=False):
        self.it.append(("text", x, y, s, size, bold, align, italic))

    def arrow(self, pts, dash=False, head=True, lw=1.1):
        self.it.append(("arrow", pts, dash, head, lw))

    # y runs downward in the specification (as in draw.io)
    def render(self, name):
        f = plt.figure(figsize=(self.w, self.h)); a = f.add_axes([0, 0, 1, 1]); a.set_xlim(0, self.w); a.set_ylim(self.h, 0); a.axis("off")
        for t in self.it:
            if t[0] == "box":
                _, _, x, y, w, h, L, fill, dash, lw, size, bold = t
                a.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=0.05", fc=fill, ec="#222222", lw=lw, ls=(0, (4, 2.5)) if dash else "-", zorder=2))
                st = size * 1.32 / 72; y0 = y + h / 2 - (len(L) - 1) * st / 2
                for i, s in enumerate(L):
                    a.text(x + w / 2, y0 + i * st, s, ha="center", va="center", fontsize=size, fontweight="bold" if i < bold else "normal", zorder=3)
            elif t[0] == "text":
                _, x, y, s, size, b, al, it = t
                a.text(x, y, s, ha=al, va="center", fontsize=size, fontweight="bold" if b else "normal", style="italic" if it else "normal", zorder=4)
            else:
                _, P, dash, head, lw = t; P = np.array(P, float); ls = (0, (4, 2.5)) if dash else "-"
                a.plot(P[:, 0], P[:, 1], color="#222222", lw=lw, ls=ls, solid_joinstyle="miter", zorder=1.5, solid_capstyle="butt")
                if head:
                    a.annotate("", xy=P[-1], xytext=P[-1] - (P[-1] - P[-2]) / np.linalg.norm(P[-1] - P[-2]) * 0.14, arrowprops=dict(arrowstyle="-|>,head_width=0.2,head_length=0.45", color="#222222", lw=lw, shrinkA=0, shrinkB=0), zorder=2.5)
        save(f, name); self.drawio(name)

    def drawio(self, name):
        k = 100; c = []; n = [2]

        def nid():
            n[0] += 1; return f"c{n[0]}"
        for t in self.it:
            if t[0] == "box":
                _, _, x, y, w, h, L, fill, dash, lw, size, bold = t
                v = "<br>".join(("<b>%s</b>" if i < bold else "%s") % tex2html(s) for i, s in enumerate(L))
                st = f"rounded=1;arcSize=8;whiteSpace=wrap;html=1;fillColor={fill};strokeColor=#222222;strokeWidth={lw*1.3:.1f};fontFamily=Times New Roman;fontSize={size*100/72:.0f};" + ("dashed=1;" if dash else "")
                c.append(f'<mxCell id="{nid()}" value="{html.escape(v, quote=True)}" style="{st}" vertex="1" parent="1"><mxGeometry x="{x*k:.0f}" y="{y*k:.0f}" width="{w*k:.0f}" height="{h*k:.0f}" as="geometry"/></mxCell>')
            elif t[0] == "text":
                _, x, y, s, size, b, al, it = t; w = 420; X = {"center": x * k - w / 2, "left": x * k, "right": x * k - w}[al]
                st = f"text;html=1;strokeColor=none;fillColor=none;align={al};verticalAlign=middle;spacing=0;fontFamily=Times New Roman;fontSize={size*100/72:.0f};fontStyle={(1 if b else 0)+(2 if it else 0)};"
                c.append(f'<mxCell id="{nid()}" value="{html.escape(tex2html(s), quote=True)}" style="{st}" vertex="1" parent="1"><mxGeometry x="{X:.0f}" y="{y*k-12:.0f}" width="{w}" height="24" as="geometry"/></mxCell>')
            else:
                _, P, dash, head, lw = t
                st = f"endArrow={'block' if head else 'none'};endFill=1;html=1;rounded=0;strokeColor=#222222;strokeWidth={lw*1.3:.1f};" + ("dashed=1;" if dash else "")
                mid = "".join(f'<mxPoint x="{p[0]*k:.0f}" y="{p[1]*k:.0f}"/>' for p in P[1:-1])
                c.append(f'<mxCell id="{nid()}" style="{st}" edge="1" parent="1"><mxGeometry relative="1" as="geometry"><mxPoint x="{P[0][0]*k:.0f}" y="{P[0][1]*k:.0f}" as="sourcePoint"/><mxPoint x="{P[-1][0]*k:.0f}" y="{P[-1][1]*k:.0f}" as="targetPoint"/><Array as="points">{mid}</Array></mxGeometry></mxCell>')
        x = f'<mxfile host="app.diagrams.net"><diagram id="{name}" name="{name}"><mxGraphModel dx="800" dy="600" grid="1" gridSize="5" page="1" pageWidth="{self.w*k:.0f}" pageHeight="{self.h*k:.0f}" math="0"><root><mxCell id="0"/><mxCell id="1" parent="0"/>{"".join(c)}</root></mxGraphModel></diagram></mxfile>'
        open(os.path.join(FIG, name + ".drawio"), "w", encoding="utf-8").write(x)


GREEK = {r"\xi": "ξ", r"\Theta": "Θ", r"\mu": "μ", r"\sigma": "σ", r"\tau": "τ", r"\chi": "χ", r"\Delta": "Δ", r"\kappa": "κ", r"\geq": "≥", r"\times": "×", r"\in": "∈", r"\to": "→", r"\alpha": "α", r"\bar": "", r"\,": " ", r"\sim": "~", r"\{": "{", r"\}": "}"}


def tex2html(s):
    def m(t):
        t = t.group(1)
        t = re.sub(r"\\(?:mathrm|mathbf|mathit)\{([^{}]*)\}", r"\1", t); t = re.sub(r"\\bar\{?J\}?", "J̄", t); t = re.sub(r"\\hat\{?x\}?", "x̂", t)
        for a, b in GREEK.items():
            t = t.replace(a, b)
        t = re.sub(r"_\{([^{}]*)\}", r"<sub>\1</sub>", t); t = re.sub(r"\^\{([^{}]*)\}", r"<sup>\1</sup>", t); t = re.sub(r"_(\w)", r"<sub>\1</sub>", t); t = re.sub(r"\^(\w)", r"<sup>\1</sup>", t)
        return "<i>" + t + "</i>"
    return re.sub(r"\$([^$]*)\$", m, s)


GR, LG = "#e3e3e3", "#f4f4f4"


def figure1():
    """Layout of the submitted Figure 1 with larger type; only the calibration text changed."""
    d = Diagram(7.0, 5.6); z = 9.6
    d.box("cal", 0.05, 0.05, 3.55, 0.62, ["Calibration on 200 benign sequences per case", r"$\mu_0, \sigma_0, \mu_T, \sigma_T, \tau_{\Theta}, \tau_{comp}$ and matched thresholds"], dash=True, size=z)
    d.arrow([(4.05, 0.20), (4.45, 0.20)], head=False); d.text(4.55, 0.20, "decision path", size=z, align="left"); d.arrow([(4.05, 0.47), (4.45, 0.47)], dash=True, head=False); d.text(4.55, 0.47, "monitoring path", size=z, align="left")
    d.box("z", 0.05, 1.02, 1.32, 0.64, ["SCADA", r"measurement $\mathbf{z}_k$"], size=z); d.box("ekf", 1.72, 1.02, 1.85, 0.64, ["EKF-style AC estimator", r"$\mathbf{h}(x), \mathbf{H}(x), \mathbf{r}_k, \mathbf{S}_k$"], fill=GR, size=z)
    d.box("grp", 1.60, 1.96, 2.09, 2.68, [""], fill="none", dash=True, lw=0.7)
    d.box("nis", 1.72, 2.06, 1.85, 0.60, [r"NIS $\xi_k \to a_{nis}$"], size=z); d.box("cus", 1.72, 2.92, 1.85, 0.60, ["Sequential NIS monitor", r"$g_k \to a_{cusum}$"], size=z); d.box("jit", 1.72, 3.78, 1.85, 0.60, ["Timing-jitter monitor", r"$\bar{J}_k \to a_{jitter}$"], size=z)
    d.text(2.645, 4.51, r"scores $S_{NIS}, S_{CUSUM}, S_{JITTER}$", size=8.6)
    d.box("dt", 0.05, 3.76, 1.32, 0.64, ["SCADA inter-arrival", r"time $\Delta t_k$"], size=9.2)
    d.box("quo", 4.15, 2.76, 1.45, 0.92, ["Quorum", "votes $V(k)$", r"$V(k) \geq K$"], fill="#d6d6d6", lw=1.8, size=z); d.box("al", 5.97, 2.92, 0.98, 0.60, ["Alarm", "$a_K(k)$"], fill="#d6d6d6", lw=1.8, size=z)
    d.box("comp", 1.72, 4.94, 1.85, 0.60, [r"Composite score $S_{comp,k}$", "weights 0.5 / 0.3 / 0.2"], dash=True, size=9.2); d.box("leak", 4.15, 4.94, 2.10, 0.60, [r"$\Theta_k = 0.9\,\Theta_{k-1} + S_{comp,k}$", "monitor only, not a vote"], dash=True, size=9.2)
    d.arrow([(1.37, 1.34), (1.72, 1.34)]); d.arrow([(2.645, 1.66), (2.645, 2.06)]); d.arrow([(2.645, 2.66), (2.645, 2.92)]); d.arrow([(1.37, 4.08), (1.72, 4.08)])
    d.arrow([(3.57, 2.36), (4.15, 2.92)]); d.arrow([(3.57, 3.22), (4.15, 3.22)]); d.arrow([(3.57, 4.08), (4.15, 3.52)]); d.arrow([(5.60, 3.22), (5.97, 3.22)])
    d.arrow([(2.645, 4.64), (2.645, 4.94)], dash=True); d.arrow([(3.57, 5.24), (4.15, 5.24)], dash=True)
    d.render("figure1_architecture")


def figure3():
    """Layout of the submitted Figure 3 with larger type and the revised onset protocol in panel (b)."""
    d = Diagram(7.0, 2.95); z = 9.4; D2 = "#c4c4c4"
    d.text(0.05, 0.13, "(a) Flat-start protocol (start-up analysis only)", size=10.5, align="left"); y = 0.34
    d.box("a1", 0.05, y, 1.85, 0.86, ["Calibration", "200 benign cycles,", "flat start"], fill=GR, size=z); d.box("a2", 2.20, y, 1.50, 0.86, ["Reset", "flat-start estimator,", "all detectors"], dash=True, size=z)
    d.box("a3", 4.00, y, 2.95, 0.86, ["60 cycles, scored from $k=0$", "benign, or anomalous throughout", "severity tiers interleaved"], fill=D2, size=z)
    d.arrow([(1.90, y + .43), (2.20, y + .43)]); d.arrow([(3.70, y + .43), (4.00, y + .43)])
    d.text(0.05, 1.50, "(b) Onset protocol (all main results)", size=10.5, align="left"); y = 1.98
    d.box("b1", 0.05, y, 1.60, 0.90, ["Calibration", "200 benign sequences,", "thresholds frozen"], fill=GR, size=z); d.box("b2", 1.90, y, 1.35, 0.90, ["50-cycle warm-up", "estimator only,", "not scored"], dash=True, size=z)
    d.box("b3", 3.50, y, 1.45, 0.90, ["Benign cycles", "scored for", "false alarms"], fill=GR, size=z); d.box("b4", 5.15, y, 1.80, 0.90, ["Anomaly to cycle 200", "one class, one tier", "detection, delay, recall"], fill=D2, size=z)
    d.arrow([(1.65, y + .45), (1.90, y + .45)]); d.arrow([(3.25, y + .45), (3.50, y + .45)]); d.arrow([(5.05, 1.74), (5.05, 1.93)]); d.arrow([(5.05, 1.95), (5.05, 2.93)], dash=True, head=False); d.text(5.05, 1.60, "onset at cycle 40, 60 or 80", size=z)
    d.render("figure3_protocols")


def figure2():
    import networkx as nx, xmon_ext as X
    fig = plt.figure(figsize=(7.0, 8.6)); gs = fig.add_gridspec(2, 3, height_ratios=[1, 2.65], hspace=0.10, wspace=0.05)
    for case, slot, r, fs in (("case9", gs[0, 0], 95, 7.5), ("case14", gs[0, 1], 95, 7.5), ("case30", gs[0, 2], 62, 6.2), ("case118", gs[1, :], 78, 6.4)):
        cd = X.get_ieee_case_data(case); br = cd["branch"]; a = fig.add_subplot(slot); G = nx.Graph(); G.add_nodes_from(range(1, cd["num_buses"] + 1)); mult = {}
        for f, t in br[:, :2].astype(int):
            e = (min(f, t), max(f, t)); mult[e] = mult.get(e, 0) + 1; G.add_edge(*e)
        pos = layout(nx, G, case); gen = set(cd["gen"][:, 0].astype(int)); sl = int(cd["bus"][cd["bus"][:, 1] == 3, 0][0])
        for (f, t), k in mult.items():
            a.plot(*zip(pos[f], pos[t]), color="#444444", lw=1.9 if k > 1 else 0.8, zorder=1)
        for n, (x, y) in pos.items():
            a.scatter(x, y, s=r, c="#bcd0ea" if n in gen else "white", edgecolors="#111111", linewidths=1.7 if n == sl else 0.7, zorder=2); a.text(x, y, str(n), ha="center", va="center_baseline", fontsize=fs * (0.84 if n > 99 else 1), zorder=3)
        a.set_title(f"({'abcd'[X.CASE_ID[case]]}) {case[4:]}-bus: {G.number_of_nodes()} buses, {len(br)} branches", fontsize=9); a.axis("off"); a.margins(0.05)
    save(fig, "figure2_networks")


def layout(nx, G, case):
    """Force layout, then separation of nodes that are closer than one marker diameter or sit on a foreign edge."""
    p = nx.kamada_kawai_layout(G); W = 7.0 if case == "case118" else 2.2; H = 5.9 if case == "case118" else 2.2
    P = np.array([p[n] for n in G]); P = (P - P.min(0)) / np.ptp(P, 0) * [W, H]; idx = {n: i for i, n in enumerate(G)}; E = np.array([(idx[a], idx[b]) for a, b in G.edges])
    dmin = {"case118": 0.33, "case30": 0.30}.get(case, 0.40); emin = {"case118": 0.155, "case30": 0.17}.get(case, 0.2)
    for it in range(4000):
        F = np.zeros_like(P); D = P[:, None] - P[None]; r = np.hypot(D[..., 0], D[..., 1]) + np.eye(len(P)) * 9; q = np.clip(dmin - r, 0, None); F += (D / r[..., None] * q[..., None]).sum(1) * 0.5
        A, B = P[E[:, 0]], P[E[:, 1]]; AB = B - A; t = np.clip(((P[:, None] - A) * AB).sum(2) / (AB**2).sum(1), 0, 1); C = A + t[..., None] * AB; V = P[:, None] - C; s = np.hypot(V[..., 0], V[..., 1]) + 1e-9
        own = (np.arange(len(P))[:, None] == E[:, 0]) | (np.arange(len(P))[:, None] == E[:, 1]); q = np.where(own, 0, np.clip(emin - s, 0, None)); push = V / s[..., None] * q[..., None]; F += push.sum(1) * 0.5
        np.add.at(F, E[:, 0], -0.25 * push.sum(0)); np.add.at(F, E[:, 1], -0.25 * push.sum(0)); P = P + F
        P = np.clip(P, 0, [W, H])
        if np.abs(F).max() < 1e-4:
            break
    return {n: P[idx[n]] for n in G}


if __name__ == "__main__":
    figure1(); figure3()          # Figure 2 is unchanged from the submission; figure2() is an optional numbered variant
