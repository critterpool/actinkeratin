"""Render documentation schematics; no experimental data or model fitting is used."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch
import numpy as np


HERE = Path(__file__).resolve().parent
INK, ACTIN, KERATIN, BROKEN = "#202b30", "#007c83", "#765695", "#c43d35"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 12,
                     "mathtext.fontset": "dejavusans", "svg.fonttype": "path",
                     "svg.hashsalt": "actinkeratin-mechanics"})


def figure(width, height):
    fig, ax = plt.subplots(figsize=(width, height))
    ax.set(xlim=(0, width), ylim=(0, height))
    ax.set_aspect("equal")
    ax.axis("off")
    fig.subplots_adjust(left=0, right=1, bottom=0, top=1)
    return fig, ax


def line(ax, xs, ys, color=INK, lw=2):
    ax.plot(xs, ys, color=color, lw=lw, solid_capstyle="round")


def text(ax, x, y, value, size=12, color=INK, **kw):
    return ax.text(x, y, value, fontsize=size, color=color, ha=kw.pop("ha", "center"), va="center", **kw)


def arrow(ax, start, stop, color=INK, **kw):
    ax.add_patch(FancyArrowPatch(start, stop, arrowstyle="-|>", mutation_scale=13,
                                color=color, lw=1.5, **kw))


def spring(ax, x0, x1, y, color=INK, label=None):
    xs = np.r_[x0, x0+.18, np.linspace(x0+.27, x1-.27, 11), x1-.18, x1]
    ys = np.r_[y, y, y+.13*np.array([0,1,-1,1,-1,1,-1,1,-1,1,0]), y, y]
    line(ax, xs, ys, color)
    if label:
        text(ax, (x0+x1)/2, y+.39, label, color=color)


def dashpot(ax, x0, x1, y, color=INK, label=None):
    a, b, piston = x0+.25, x1-.35, x0+.67
    line(ax, [x0, a], [y, y], color)
    line(ax, [b, a, a, b], [y+.16, y+.16, y-.16, y-.16], color)
    line(ax, [piston, piston], [y-.13, y+.13], color)
    line(ax, [piston, x1], [y, y], color)
    if label:
        text(ax, (x0+x1)/2, y+.39, label, color=color)


def grips(ax, left, right, low, high):
    for x in (left, right):
        ax.add_patch(Rectangle((x-.035, low), .07, high-low, color=INK))


def maxwell(ax, left, right, y, color=INK, modulus=r"$K_j$", viscosity=r"$\eta_j$"):
    mid = (left+right)/2
    spring(ax, left, mid, y, color, modulus)
    dashpot(ax, mid, right, y, color, viscosity)


def save(fig, filename):
    fig.savefig(HERE / filename, facecolor="white", metadata={"Date": None, "Creator": "figures/Draw.py"})
    plt.close(fig)


def maxwell_figure():
    fig, ax = figure(11, 4.2)
    text(ax, 5.5, 3.85, "Maxwell element: spring and dashpot in series", 16, weight="bold")
    maxwell(ax, 2.0, 9.0, 2.3)
    arrow(ax, (2.0, 2.3), (.8, 2.3))
    arrow(ax, (9.0, 2.3), (10.2, 2.3))
    text(ax, 1.1, 2.7, r"$\sigma_{M,j}$")
    text(ax, 9.9, 2.7, r"$\sigma_{M,j}$")
    text(ax, 3.75, 1.6, r"$\sigma_{M,j}=K_j\varepsilon_{e,j}$", 15)
    text(ax, 7.25, 1.6, r"$\sigma_{M,j}=\eta_j\dot{\varepsilon}_{d,j}$", 15)
    text(ax, 5.5, .83, r"$\varepsilon-c_j=\varepsilon_{e,j}+\varepsilon_{d,j}$", 16)
    text(ax, 5.5, .3, "Equal element stress; total extension is the sum of spring and dashpot extensions.", 11)
    save(fig, "Maxwell.svg")


def parallel_figure():
    fig, ax = figure(11, 4.8)
    text(ax, 5.5, 4.43, "Standard linear solid: one spring parallel to one Maxwell branch", 15, weight="bold")
    grips(ax, 2.0, 9.0, 1.65, 3.55)
    spring(ax, 2.0, 9.0, 3.15, label=r"$K_a$")
    maxwell(ax, 2.0, 9.0, 2.05, modulus=r"$K_1$", viscosity=r"$\eta_1$")
    text(ax, 1, 2.65, "Fixed\ngrip", 11)
    text(ax, 10, 2.65, "Moving\ngrip", 11)
    arrow(ax, (9, 3.7), (10.3, 3.7))
    text(ax, 7.0, 3.81, r"$u(t)=\ell_0\varepsilon(t)$", 12)
    text(ax, 5.5, 1.05, r"$\varepsilon_a=\varepsilon_1=\varepsilon,\qquad\sigma=K_a\varepsilon+\sigma_{M,1}$", 15)
    text(ax, 5.5, .43, "This limiting model has zero slack and no rupture. Additional Maxwell rows give a generalized Maxwell model.", 10.4)
    save(fig, "Parallel.svg")


def network_figure():
    fig, ax = figure(12, 7.5)
    text(ax, 6, 7.1, "Fitted network: parallel load paths between the same rigid grips", 16, weight="bold")
    grips(ax, 3.4, 9.6, 2.2, 6.2)
    spring(ax, 3.4, 9.6, 5.85, label=r"$K_a$")
    text(ax, 1.75, 5.9, "Separate elastic path\n(no slack)", 11)
    text(ax, 10.65, 5.85, r"$b_a K_a\varepsilon$", 13)
    maxwell(ax, 3.4, 9.6, 4.45, ACTIN)
    text(ax, 1.75, 4.5, "Each actin-associated path\n"+r"$j\in\mathcal{A},\ c_j=0$", 11, ACTIN)
    text(ax, 10.7, 4.45, r"$b_j\sigma_{M,j}$", 13, ACTIN)
    maxwell(ax, 3.4, 9.6, 2.95, KERATIN)
    text(ax, 1.75, 3.0, "Each keratin-associated path\n"+r"$j\in\mathcal{K},\ c_j>0$", 11, KERATIN)
    text(ax, 10.7, 2.95, r"$b_j\sigma_{M,j}$", 13, KERATIN)
    text(ax, 6.5, 2.15, r"$\varepsilon-\varepsilon_{d,j}>c_j$"+" to carry tensile stress", 12, KERATIN)
    arrow(ax, (9.6, 6.45), (10.9, 6.45))
    text(ax, 6.4, 6.45, r"$u(t)=\ell_0\dot{\varepsilon}\,t$", 13)
    text(ax, 6, 1.4, r"$\sigma=b_aK_a\varepsilon+\sum_{j\in\mathcal{A}}b_j\sigma_{M,j}+\sum_{j\in\mathcal{K}}b_j\sigma_{M,j}$", 17)
    text(ax, 6, .81, r"$b=1$"+": intact path; "+r"$b=0$"+": ruptured path with zero transmitted stress.", 12)
    text(ax, 6, .33, "Each Maxwell row is repeated for its detected branch count. Slack is a kinematic condition, not another spring.", 11)
    save(fig, "Network.svg")


def rupture_figure():
    fig, ax = figure(12, 8.0)
    text(ax, 6, 7.6, "One Maxwell path: recruitment, viscous stress evolution, irreversible rupture", 15, weight="bold")
    entries = [(6.5, KERATIN, "1  Slack path", r"$c_j>0,\quad\varepsilon-\varepsilon_{d,j}\leq c_j$",
                r"$\sigma_{M,j}=0,\quad\Delta t_{a,j}=0,\quad H_j=0,\quad b_j=1$"),
               (4.45, ACTIN, "2  Recruited and intact", r"$b_j=1,\quad H_j<h_j$",
                r"$\dot{\sigma}_{M,j}+(K_j/\eta_j)\sigma_{M,j}=K_j\dot{\varepsilon}$"),
               (1.9, BROKEN, "3  Ruptured path", r"$H_j\geq h_j\ \Longrightarrow\ b_j:1\to0$",
                r"$b_j\sigma_{M,j}=0\quad\mathrm{at\ every\ subsequent\ step}$")]
    for y, color, title, condition, equation in entries:
        text(ax, .45, y, title, 13, color, ha="left")
        text(ax, 7.4, y+.3, condition, 15, color)
        text(ax, 7.4, y-.23, equation, 14, color)
    arrow(ax, (2.4, 5.95), (2.4, 5.0), KERATIN)
    text(ax, 6.9, 5.45, r"$\varepsilon-\varepsilon_{d,j}>c_j$"+"; integrate only the recruited part of the step", 12)
    text(ax, 7.4, 3.68, r"$H_j^{n+1}=H_j^n+k_{0,j}\exp(|\sigma_{M,j}^{n+1}|/\sigma_{c,j})\,\Delta t_{a,j}$", 14)
    arrow(ax, (2.4, 3.55), (2.4, 2.45), BROKEN)
    text(ax, 7.2, 2.93, r"$h_j=-\ln U_j,\quad U_j\sim\mathrm{Uniform}(0,1)$"+"; one draw per path", 12)
    text(ax, 6, .98, "The threshold is dimensionless accumulated rupture exposure, not a critical stress or strain.", 12, weight="bold")
    text(ax, 6, .45, "Zero-slack actin paths start at stage 2 with zero stress. The separate spring uses full-step exposure and no slack stage.", 10.4)
    save(fig, "Rupture.svg")


def loadsharing_figure():
    fig, ax = figure(12, 5.5)
    text(ax, 6, 5.1, "Rupture at fixed instantaneous strain: total stress loses the failed path contribution", 15, weight="bold")
    for left, title, broken in [(1.1, "Immediately before rupture", False), (7.1, "Immediately after rupture", True)]:
        right = left + 3.7
        grips(ax, left, right, 1.85, 4.0)
        text(ax, (left+right)/2, 4.4, title, 13)
        spring(ax, left, right, 3.65)
        maxwell(ax, left, right, 2.75, ACTIN, modulus=None, viscosity=None)
        maxwell(ax, left, left+2.3, 2.05, BROKEN, modulus=None, viscosity=None)
        line(ax, [left+2.3, left+2.5], [2.05, 2.05], BROKEN)
        line(ax, [left+3.3, right], [2.05, 2.05], BROKEN)
        if broken:
            line(ax, [left+2.5, left+3.2], [2.05, 2.45], BROKEN)
        else:
            line(ax, [left+2.5, left+3.3], [2.05, 2.05], BROKEN)
        text(ax, (left+right)/2, 1.45, r"$b_j=0$" if broken else r"$b_j=1$", 14, BROKEN)
    arrow(ax, (5.1, 3.0), (6.8, 3.0), BROKEN)
    text(ax, 6, 3.65, "Rupture\nof path j", 11, BROKEN)
    text(ax, 6, .87, r"$\varepsilon^+=\varepsilon^-,\qquad\sigma^+=\sigma^--\sigma_{M,j}^{-}$", 17)
    text(ax, 6, .32, "Other intact paths keep the same instantaneous strain and constitutive stress. The actuator reaction stress drops.", 10.6)
    save(fig, "LoadSharing.svg")


def secant_figure():
    fig, ax = figure(11, 5.3)
    text(ax, 5.5, 4.93, "Measured stress-strain secants: index offset L on each side", 15, weight="bold")
    arrow(ax, (1.2, 1.1), (10.3, 1.1))
    arrow(ax, (1.2, 1.1), (1.2, 4.4))
    text(ax, .55, 3.1, "Stress\n(kPa)", 11)
    text(ax, 9.5, .72, r"$\varepsilon$ (strain)", 12)
    xs, ys = [2.0, 5.2, 9.2], [1.65, 3.15, 3.8]
    line(ax, xs[:2], ys[:2], ACTIN)
    line(ax, xs[1:], ys[1:], KERATIN)
    ax.scatter(xs, ys, s=38, color=INK, zorder=3)
    for x, y, suffix in zip(xs, ys, ("k-L", "k", "k+L")):
        text(ax, x, y+.42, r"$(\varepsilon_{"+suffix+r"},\sigma_{"+suffix+r"})$", 13)
    text(ax, 3.3, 3.2, r"$S_k^-=\frac{\sigma_k-\sigma_{k-L}}{\varepsilon_k-\varepsilon_{k-L}}$", 15, ACTIN)
    text(ax, 7.5, 2.6, r"$S_k^+=\frac{\sigma_{k+L}-\sigma_k}{\varepsilon_{k+L}-\varepsilon_k}$", 15, KERATIN)
    text(ax, 5.5, .3, "Geometric illustration only, not experimental data. Equal index offsets need not span equal strain intervals.", 10.7)
    save(fig, "Secants.svg")


def flow_box(ax, x, y, width, height, title, lines, color=INK):
    ax.add_patch(Rectangle((x-width/2, y-height/2), width, height,
                           fill=False, edgecolor=color, lw=1.3))
    text(ax, x, y+height/2-.3, title, 13, color, weight="bold")
    for index, content in enumerate(lines):
        text(ax, x, y+height/2-.7-.35*index, content, 12, color)


def fitting_figure():
    fig, ax = figure(12, 11)
    text(ax, 6, 10.6, "From a measured curve to an accepted spring-Maxwell network", 16, weight="bold")
    flow_box(ax, 6, 9.15, 11, 2.1, "1  Identify measured slope increases and stress-loss targets", [
        r"$\Delta S_i=S_i^+-S_i^-,\qquad D_m=\sigma_m-\sigma_{m+1}$",
        "Recruitment: positive local maxima. Rupture slope minima: negative at two of three forward centers.",
        "Rupture drops must be at least 10% of local mean stress magnitude. Exclude events below strain 0.05.",
        "Retain events at least three median positive measured strain spacings apart."])
    arrow(ax, (6, 8.05), (6, 7.85))
    flow_box(ax, 6, 7.0, 10, 1.6, "2  Construct the parallel load paths; keep their counts and slack strains fixed", [
        r"$N_{\mathcal{K}}=N_{\mathrm{up}},\qquad N_{\mathcal{A}}=\max(1,N_{\mathrm{down}}-N_{\mathrm{up}}-1)$",
        r"One separate spring; $c_j=0$ for $j\in\mathcal{A}$; detected $c_j>0$ for $j\in\mathcal{K}$."])
    arrow(ax, (6, 6.15), (6, 5.9))
    flow_box(ax, 6, 5.1, 10, 1.5, "3  Optimize moduli, viscosities and each path's two rupture-rate parameters", [
        r"Calculate $\sigma(\varepsilon)$ using Figure 7; minimize $C=\frac{1}{2}\sum_i r_i^2$.",
        "Repeat with new trial parameters or a permitted starting guess; do not alter measurements."])
    arrow(ax, (6, 4.3), (6, 4.02))
    flow_box(ax, 6, 2.65, 10, 2.65, "4  After numerical termination, apply all applicable quantitative acceptance conditions", [
        "Peak stress and peak strain errors: each at most 10% of its stated experimental scale.",
        r"Separate spring broken; at most one intact Maxwell path; finite $R^2>0$.",
        "If all paths broke: complete-failure strain between 90% and 115% of measured peak strain;",
        "maximum sampled stress before complete failure within 10% of measured peak stress.",
        "Accept only if all applicable conditions pass; otherwise retain the rejection reasons."])
    text(ax, 6, .65, "Measured events set structure and comparison targets; only accumulated simulated exposure removes a model path.", 11)
    save(fig, "Fitting.svg")


def evaluation_figure():
    fig, ax = figure(12, 10.9)
    text(ax, 6, 10.5, "One trial parameter evaluation: imposed strain to transmitted stress and fitting cost", 15, weight="bold")
    steps = [
        (9.3, "1  Convert the prescribed strain increment to elapsed time", [
            r"$\Delta t=(\varepsilon_{n+1}-\varepsilon_n)/\dot{\varepsilon}$; for a newly recruited path, $\Delta t_{a,j}=\mathrm{clip}((\varepsilon_{n+1}-\varepsilon_{d,j}^{n}-c_j)/\dot\varepsilon,0,\Delta t)$.",
            "Already active paths use the full increment; paths remaining slack use zero recruited time."]),
        (7.5, "2  Advance spring-dashpot stresses over each branch's recruited interval", [
            r"$\sigma_{M,j}^{n+1}=\eta_j\dot{\varepsilon}+(\sigma_{M,j}^{n}-\eta_j\dot{\varepsilon})e^{-\Delta t_{a,j}/\tau_j}$",
            r"The separate spring stress is $K_a\varepsilon_{n+1}$; it has no dashpot or slack interval."]),
        (5.6, "3  Accumulate rupture exposure only for intact paths; remove paths that reach their draw", [
            r"$H_j^{n+1}=H_j^n+k_{0,j}e^{|\sigma_{M,j}^{n+1}|/\sigma_{c,j}}\Delta t_{a,j}$; $H_j^{n+1}\geq h_j\Rightarrow b_j=0$.",
            "For the separate spring use its own rate parameters, elastic stress, and the full time increment."]),
        (3.7, "4  Sum transmitted path stresses and continue to the end of the simulated strain range", [
            r"$\sigma_{n+1}=b_aK_a\varepsilon_{n+1}+\sum_j b_j\sigma_{M,j}^{n+1}$",
            "An already ruptured path remains excluded. Subsequent loading still acts on each intact path."]),
        (1.8, "5  Compare calculated stress and rupture history with the retained measurements", [
            "Interpolate total stress to measured strains; evaluate the explicitly defined residuals and weights.",
            r"Return the vector $\mathbf{r}$ to least squares, which minimizes $C=\frac{1}{2}\sum_i r_i^2$."]),
    ]
    for index, (y, title, lines) in enumerate(steps):
        flow_box(ax, 6, y, 11, 1.55, title, lines)
        if index < len(steps)-1:
            arrow(ax, (6, y-.8), (6, steps[index+1][0]+.81))
    text(ax, 6, .5, "The number of residual entries stays fixed for a given measured curve and fixed detected-event lists.", 11)
    save(fig, "Evaluation.svg")


def slope_loss_figure():
    fig, ax = figure(12, 7.3)
    text(ax, 6, 6.9, "Smooth slope-loss residual: exact conditions at measured center i", 16, weight="bold")
    flow_box(ax, 6, 5.05, 11, 2.7, "Evaluate all three measured-data conditions", [
        r"At centers $i-1,i,i+1$: at least two of the three $\Delta S$ values are negative.",
        r"Their arithmetic mean $\overline{\Delta S}_{\mathrm{exp},i}$ is strictly negative.",
        r"Every rupture target is farther than $d_{\mathrm{skip}}=3\,\mathrm{median}\{\Delta\varepsilon_m:\Delta\varepsilon_m>0\}$ from $\varepsilon_i$.",
        "Use the secants of Figure 8; the spacing scale is measured, not the simulation strain step."])
    arrow(ax, (4.0, 3.65), (3.0, 3.05))
    arrow(ax, (8.0, 3.65), (9.0, 3.05))
    flow_box(ax, 3, 2.0, 5.3, 1.9, "All three conditions satisfied", [
        r"$r_{\mathrm{smooth},i}=30\,\frac{\overline{\Delta S}_{\mathrm{sim},i}-\overline{\Delta S}_{\mathrm{exp},i}}{K_{\mathrm{scale}}}$",
        "Append this weighted discrepancy to the fit."] , ACTIN)
    flow_box(ax, 9, 2.0, 5.3, 1.9, "At least one condition not satisfied", [
        "Append no smooth slope-loss term at this center.",
        "Keep all other stress and event terms unchanged."])
    text(ax, 6, .6, r"$K_{\mathrm{scale}}=\max(\sigma_{\mathrm{scale}}/\varepsilon_{\mathrm{scale}},10^{-12}\ \mathrm{kPa})$; this penalty does not alter the Maxwell or rupture equations.", 11)
    save(fig, "SlopeLoss.svg")


if __name__ == "__main__":
    maxwell_figure()
    parallel_figure()
    network_figure()
    rupture_figure()
    loadsharing_figure()
    secant_figure()
    fitting_figure()
    evaluation_figure()
    slope_loss_figure()
