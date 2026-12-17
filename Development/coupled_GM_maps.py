#!/usr/bin/env python3
"""
Interactive ring of diffusively coupled Gumowski-Mira maps.

Model (Fatoyinbo & Ghosh, arXiv:2607.03686, Sec. II - https://arxiv.org/abs/2607.03686), N identical nodes on a ring:

    u_i     = y_i + a*y_i*(1 - b*y_i^2) + F(x_i)
    x_i'    = (1 - eps)*u_i + eps/2 * (x_{i-1} + x_{i+1})       <- coupling acts on x only
    y_i'    = -x_i + F(x_i')
    F(x)    = mu*x + 2*(1 - mu)*x^2 / (1 + x^2)

Neighbours enter with their *current* x (not their updated one), exactly as in the paper.
The slider "k" widens the coupling to the k nearest neighbours on each side; k = 1 is the
paper's model.

Diagnostics follow the paper's definitions:
  E    synchronization error = variance of the x_i about their mean
  N_c  cluster count: sort the x_i and start a new cluster wherever a gap exceeds eta = 0.05
  lam  largest Lyapunov exponent from two nearby trajectories (finite-time estimate,
       averaged after 1500 settling steps)
and the live state label uses the paper's Table IV thresholds
(lam_tol = 1e-3, E_tol = 1e-8, N_c* = 3).

Usage
    python coupled_gm_ring.py                  # interactive window
    python coupled_gm_ring.py --preset 5       # start from one of the 8 paper states (0-7; default 2)
    python coupled_gm_ring.py --n 100 --seed 3
    python coupled_gm_ring.py --check          # no window: classify every preset

Requires numpy and matplotlib (any interactive backend).
Space bar pauses / resumes.

Things to try
  * Preset "A: chaotic cluster", press Reset ICs: ~35 amplitude groups collapse to 2-3 within a
    few hundred steps while the nodes stay chaotic. Drag eps to 0 and the clusters disappear.
  * Preset "B: periodic cluster" is a control, not a coupling effect: eps = 0.006 is so weak that the
    3 groups are just the single map's own period-4 cycle (they persist at eps = 0).
  * Preset "A: periodic cluster" is multistable: Reset ICs a few times (most runs synchronize, some
    stay in 2-4 clusters), or press Kick.
"""
from __future__ import annotations

import argparse

import numpy as np

# ---------------------------------------------------------------- constants (paper)
LAM_TOL = 1e-3      # |lambda| below this counts as "neutral"
E_TOL = 1e-8        # synchronization error below this counts as complete synchronization
ETA = 0.05          # gap threshold for cluster detection
NC_STAR = 3         # more clusters than this = "incoherent"
N_SETTLE = 1500     # steps discarded before the Lyapunov average starts
DELTA0 = 1e-8       # size of the perturbation used for the Lyapunov estimate

# label, a, b, mu, eps  -- the eight representative states shown in the paper (Figs. 5 and 6)
PRESETS = [
    ("A: synchronized fixed point", 0.01, 0.05, 0.5760, 0.2940),
    ("A: periodic cluster (multistable)", 0.01, 0.05, 0.4918, 0.0174),
    ("A: chaotic cluster", 0.01, 0.05, -0.5760, 0.2928),
    ("A: chaotic incoherent", 0.01, 0.05, -0.4942, 0.0992),
    ("B: synchronized fixed point", 0.33, 0.10, 0.4100, 0.2940),
    ("B: periodic cluster", 0.33, 0.10, -0.1046, 0.0060),
    ("B: chaotic cluster", 0.33, 0.10, 0.5351, 0.2477),
    ("B: chaotic incoherent", 0.33, 0.10, -0.5735, 0.1756),
]


# ---------------------------------------------------------------- model
class CoupledGM:
    """Ring of coupled Gumowski-Mira maps plus a shadow trajectory for the Lyapunov estimate."""

    def __init__(self, n=50, seed=None):
        self.n = n
        self.rng = np.random.default_rng(seed)
        self.a, self.b, self.mu, self.eps, self.k = 0.01, 0.05, 0.0, 0.0, 1
        self.reset()

    # -- the map
    def F(self, x):
        mu = self.mu
        return mu * x + 2.0 * (1.0 - mu) * x * x / (1.0 + x * x)

    def _map(self, x, y):
        u = y + self.a * y * (1.0 - self.b * y * y) + self.F(x)
        nb = sum(np.roll(x, d) + np.roll(x, -d) for d in range(1, self.k + 1)) / (2.0 * self.k)
        xn = (1.0 - self.eps) * u + self.eps * nb
        yn = -x + self.F(xn)
        return xn, yn

    # -- state handling
    def reset(self):
        """Fresh random initial conditions, x_i, y_i ~ U[-1, 1] as in the paper."""
        self.x = self.rng.uniform(-1.0, 1.0, self.n)
        self.y = self.rng.uniform(-1.0, 1.0, self.n)
        self.total = 0
        self.restart_diagnostics()

    def restart_diagnostics(self):
        """Keep the state, restart the settling clock and the Lyapunov average."""
        v = self.rng.normal(size=2 * self.n)
        v *= DELTA0 / np.linalg.norm(v)
        self.xp = self.x + v[: self.n]
        self.yp = self.y + v[self.n:]
        self.t_since = 0
        self.lam_sum = 0.0
        self.lam_n = 0

    def kick(self, sigma=0.2):
        self.x = self.x + self.rng.normal(0.0, sigma, self.n)
        self.restart_diagnostics()

    @property
    def lam(self):
        return self.lam_sum / self.lam_n if self.lam_n >= 200 else None

    def step(self):
        """Advance one iteration. Returns False if the network diverged and was re-seeded."""
        self.x, self.y = self._map(self.x, self.y)
        self.xp, self.yp = self._map(self.xp, self.yp)
        self.total += 1
        self.t_since += 1
        if not (np.abs(self.x).max() < 1e6 and np.abs(self.y).max() < 1e6):
            self.reset()
            return False
        dx, dy = self.xp - self.x, self.yp - self.y
        d = float(np.sqrt(dx @ dx + dy @ dy))
        if not np.isfinite(d) or d == 0.0:
            self.restart_diagnostics()
            return True
        if self.t_since > N_SETTLE:
            self.lam_sum += np.log(d / DELTA0)
            self.lam_n += 1
        s = DELTA0 / d
        self.xp = self.x + dx * s
        self.yp = self.y + dy * s
        return True


def diagnostics(x):
    """Synchronization error E and cluster count N_c for one snapshot of the x_i."""
    xs = np.sort(x)
    nc = 1 + int(np.count_nonzero(np.diff(xs) > ETA))
    e = float(np.mean((x - x.mean()) ** 2))
    return e, nc


def classify(lam, e, nc):
    """State label from the paper's Table IV."""
    if lam is None:
        return "settling ..."
    tag = "periodic" if lam < -LAM_TOL else ("chaotic" if lam > LAM_TOL else "neutral")
    if nc > NC_STAR:
        return "chaotic incoherent" if lam > LAM_TOL else "incoherent (regular)"
    if nc == 1:
        return f"synchronized ({tag})" if e <= E_TOL else "one group, E above tolerance (not yet synchronized)"
    return f"{tag} cluster"


# ---------------------------------------------------------------- non-interactive check
def _measure(n, seed, a, b, mu, eps):
    s = CoupledGM(n, seed)
    s.a, s.b, s.mu, s.eps = a, b, mu, eps
    s.restart_diagnostics()
    es, ncl = [], []
    for i in range(N_SETTLE + 2000):
        s.step()
        if i >= N_SETTLE:
            e, nc = diagnostics(s.x)
            es.append(e)
            ncl.append(nc)
    nc_med = int(round(float(np.median(ncl))))
    e_mean = float(np.mean(es))
    return nc_med, e_mean, s.lam, classify(s.lam, e_mean, nc_med)


def run_check(n, seed, trials):
    print(f"N = {n}, {trials} random initial conditions per preset, "
          f"{N_SETTLE} settling steps + 2000 measured steps.")
    print("'uncoupled' repeats each run with eps = 0: if N_c is the same, the clusters come from\n"
          "the single map's own dynamics and not from the coupling.\n")
    for label, a, b, mu, eps in PRESETS:
        res = [_measure(n, seed + t, a, b, mu, eps) for t in range(trials)]
        ctl = [_measure(n, seed + t, a, b, mu, 0.0)[0] for t in range(trials)]
        counts = {}
        for r in res:
            counts[r[3]] = counts.get(r[3], 0) + 1
        summary = ", ".join(f"{v}x {k}" for k, v in sorted(counts.items(), key=lambda kv: -kv[1]))
        lams = [r[2] for r in res]
        print(f"{label:36s} mu={mu:+.4f} eps={eps:.4f}\n"
              f"    median N_c = {int(np.median([r[0] for r in res]))}   "
              f"uncoupled median N_c = {int(np.median(ctl))}   "
              f"lambda in [{min(lams):+.3f}, {max(lams):+.3f}]\n"
              f"    -> {summary}")


# ---------------------------------------------------------------- GUI
class App:
    H = 400     # rows of the space-time panel
    T = 120     # steps of trail in the phase portrait
    W = 1500    # steps shown in the diagnostics plot

    def __init__(self, n, seed, preset):
        import matplotlib.pyplot as plt
        self.plt = plt
        self.n = n
        self.sys = CoupledGM(n, seed)
        self.running = True
        self.steps_per_frame = 8
        self._suppress = False
        self._L = 1.0        # phase-portrait half-width
        self._Ls = 1.0       # snapshot half-height
        self.clear_buffers()
        self.build_figure()
        self.apply_preset(preset)

    # -- buffers (circular, oldest-first via _ordered)
    def clear_buffers(self):
        n = self.n
        self.hist = np.full((self.H, n), np.nan); self.hi = 0
        self.tx = np.full((self.T, n), np.nan); self.ty = np.full((self.T, n), np.nan); self.ti = 0
        self.E_s = np.full(self.W, np.nan); self.N_s = np.full(self.W, np.nan); self.si = 0

    @staticmethod
    def _ordered(buf, idx):
        return np.concatenate((buf[idx:], buf[:idx]))

    # -- layout
    def build_figure(self):
        from matplotlib.widgets import Button, RadioButtons, Slider
        plt, n = self.plt, self.n
        fig = plt.figure(figsize=(15.5, 9.2))
        try:
            fig.canvas.manager.set_window_title("Coupled Gumowski-Mira ring")
        except Exception:
            pass
        self.fig = fig
        fig.text(0.012, 0.965, "Ring of coupled Gumowski\u2013Mira maps, model of Fatoyinbo & Ghosh", fontsize=14, weight="bold")
        import webbrowser

        link = fig.text(
            0.49, 0.965,
            "(arXiv:2607.03686)",
            fontsize=14,
            color="blue",
        )

        def open_arxiv(event):
            if link.contains(event)[0]:
                webbrowser.open_new_tab("https://arxiv.org/abs/2607.03686")

        fig.canvas.mpl_connect("button_press_event", open_arxiv)

        # presets
        ax_r = fig.add_axes([0.012, 0.545, 0.225, 0.355])
        ax_r.set_title("states from the paper", fontsize=9, loc="left")
        labels = [p[0] for p in PRESETS] + ["custom"]
        self.radio = RadioButtons(ax_r, labels, active=0)
        for t in self.radio.labels:
            t.set_fontsize(8.5)
        self.radio.on_clicked(self._on_radio)

        # buttons
        self.btn_run = Button(fig.add_axes([0.012, 0.495, 0.07, 0.034]), "Pause")
        self.btn_reset = Button(fig.add_axes([0.09, 0.495, 0.07, 0.034]), "Reset ICs")
        self.btn_kick = Button(fig.add_axes([0.168, 0.495, 0.07, 0.034]), "Kick")
        for b_ in (self.btn_run, self.btn_reset, self.btn_kick):
            b_.label.set_fontsize(8.5)
        self.btn_run.on_clicked(lambda _e: self.toggle_run())
        self.btn_reset.on_clicked(lambda _e: self.reset_states())
        self.btn_kick.on_clicked(lambda _e: self.kick())

        # sliders
        def mk(y, label, lo, hi, init, fmt="%.4f", step=None):
            ax = fig.add_axes([0.075, y, 0.135, 0.022])
            sl = Slider(ax, label, lo, hi, valinit=init, valfmt=fmt, valstep=step)
            sl.label.set_fontsize(9)
            sl.valtext.set_fontsize(8.5)
            return sl
        kmax = max(1, min(10, n // 2 - 1))
        self.s_eps = mk(0.445, "\u03b5", 0.0, 0.5, 0.0)
        self.s_mu = mk(0.405, "\u03bc", -0.9, 0.9, 0.0)
        self.s_a = mk(0.365, "a", 0.0, 0.4, 0.01)
        self.s_b = mk(0.325, "b", 0.01, 0.2, 0.05)
        self.s_k = mk(0.285, "k", 1, kmax, 1, fmt="%d", step=1)
        self.s_speed = mk(0.245, "steps/frame", 1, 200, self.steps_per_frame, fmt="%d", step=1)
        for sl in (self.s_eps, self.s_mu, self.s_a, self.s_b, self.s_k):
            sl.on_changed(self._on_param)
        self.s_speed.on_changed(lambda v: setattr(self, "steps_per_frame", int(v)))
        fig.text(0.012, 0.035,
                 "\u03b5 = coupling strength, \u03bc and a, b = local map parameters.\n"
                 "k = 1 is the paper's nearest-neighbour ring (k > 1 is an extension).\n"
                 "Moving a slider keeps the current state (like continuation);\n"
                 "'Reset ICs' restarts from random states in [-1, 1].\n"
                 "'Kick' adds noise to every x_i to test multistability.",
                 fontsize=8, color="0.3", va="bottom", linespacing=1.35)

        # phase portrait
        self.ax_ph = fig.add_axes([0.30, 0.58, 0.19, 0.34])
        self.ax_ph.set_title("phase space  (x$_i$, y$_i$)", fontsize=10)
        self.sc_trail = self.ax_ph.scatter([], [], s=1.2, c="0.55", alpha=0.35, linewidths=0)
        self.sc_now = self.ax_ph.scatter(np.zeros(n), np.zeros(n), s=26, c=np.arange(n), cmap="hsv",
                                         vmin=0, vmax=n, edgecolors="k", linewidths=0.4, zorder=3)
        self.ax_ph.set_aspect("equal", adjustable="box")
        self.ax_ph.set_xlabel("x", fontsize=9); self.ax_ph.set_ylabel("y", fontsize=9)

        # snapshot
        self.ax_sn = fig.add_axes([0.555, 0.58, 0.19, 0.34])
        self.ax_sn.set_title("snapshot: x$_i$ by node  (clusters = groups)", fontsize=10)
        self.sc_sn = self.ax_sn.scatter(np.arange(n), np.zeros(n), s=34, c=np.arange(n), cmap="hsv",
                                        vmin=0, vmax=n, edgecolors="k", linewidths=0.4)
        self.ax_sn.set_xlim(-1, n); self.ax_sn.axhline(0, color="0.8", lw=0.8, zorder=0)
        self.ax_sn.set_xlabel("node i", fontsize=9); self.ax_sn.set_ylabel("x$_i$", fontsize=9)

        # space-time
        self.ax_st = fig.add_axes([0.805, 0.58, 0.175, 0.34])
        self.ax_st.set_title("space\u2013time  (colour = x$_i$)", fontsize=10)
        self.im = self.ax_st.imshow(np.full((self.H, n), np.nan), aspect="auto", origin="lower",
                                    cmap="coolwarm", interpolation="nearest", vmin=-1, vmax=1,
                                    extent=(0, n, -self.H, 0))
        self.ax_st.set_xlabel("node i", fontsize=9); self.ax_st.set_ylabel("steps ago", fontsize=9)

        # diagnostics
        self.ax_di = fig.add_axes([0.30, 0.09, 0.41, 0.36])
        self.ax_di.set_title("synchronization error E (left, log) and cluster count N$_c$ (right)", fontsize=10)
        xs = np.arange(-self.W + 1, 1)
        self.l_E, = self.ax_di.plot(xs, np.full(self.W, np.nan), color="tab:blue", lw=1.1, label="E")
        self.ax_di.set_yscale("log"); self.ax_di.set_ylim(1e-14, 10)
        self.ax_di.axhline(E_TOL, color="tab:blue", lw=0.7, ls=":")
        self.ax_di.set_xlim(-self.W + 1, 0)
        self.ax_di.set_xlabel("steps ago", fontsize=9)
        self.ax_di.set_ylabel("E", color="tab:blue", fontsize=9)
        self.ax_nc = self.ax_di.twinx()
        self.l_N, = self.ax_nc.plot(xs, np.full(self.W, np.nan), color="tab:red", lw=1.1, drawstyle="steps-post")
        self.ax_nc.axhline(NC_STAR + 0.5, color="tab:red", lw=0.7, ls=":")
        self.ax_nc.set_ylim(0, 6)
        self.ax_nc.set_ylabel("N$_c$", color="tab:red", fontsize=9)

        # read-out
        self.ax_tx = fig.add_axes([0.765, 0.09, 0.225, 0.36])
        self.ax_tx.axis("off")
        self.txt = self.ax_tx.text(0, 1, "", va="top", ha="left", family="monospace", fontsize=9, linespacing=1.5)

        fig.canvas.mpl_connect("key_press_event", lambda e: self.toggle_run() if e.key == " " else None)
        from matplotlib.animation import FuncAnimation
        self.anim = FuncAnimation(fig, self.update, interval=30, cache_frame_data=False)

    # -- controls
    def toggle_run(self):
        self.running = not self.running
        self.btn_run.label.set_text("Pause" if self.running else "Run")

    def reset_states(self):
        self.sys.reset(); self.clear_buffers()

    def kick(self):
        self.sys.kick(0.2); self.clear_buffers()

    def _select_custom(self):
        self._suppress = True
        try:
            self.radio.set_active(len(PRESETS))
        finally:
            self._suppress = False

    def _on_param(self, _val):
        if self._suppress:
            return
        s = self.sys
        s.eps, s.mu, s.a, s.b, s.k = (self.s_eps.val, self.s_mu.val, self.s_a.val,
                                      self.s_b.val, int(self.s_k.val))
        s.restart_diagnostics()
        self._select_custom()

    def _on_radio(self, label):
        if self._suppress:
            return
        if label == "custom":
            return
        self.apply_preset([p[0] for p in PRESETS].index(label))

    def apply_preset(self, idx):
        _, a, b, mu, eps = PRESETS[idx]
        self._suppress = True
        try:
            self.radio.set_active(idx)
            self.s_a.set_val(a); self.s_b.set_val(b); self.s_mu.set_val(mu)
            self.s_eps.set_val(eps); self.s_k.set_val(1)
        finally:
            self._suppress = False
        s = self.sys
        s.a, s.b, s.mu, s.eps, s.k = a, b, mu, eps, 1
        self.reset_states()

    # -- animation
    def _advance(self):
        s = self.sys
        if not s.step():
            self.clear_buffers()
            return
        self.hist[self.hi] = s.x; self.hi = (self.hi + 1) % self.H
        self.tx[self.ti] = s.x; self.ty[self.ti] = s.y; self.ti = (self.ti + 1) % self.T
        e, nc = diagnostics(s.x)
        self.E_s[self.si] = e; self.N_s[self.si] = nc; self.si = (self.si + 1) % self.W

    def update(self, _frame):
        if self.running:
            for _ in range(self.steps_per_frame):
                self._advance()
            self.redraw()
        return []

    def redraw(self):
        s, n = self.sys, self.n
        x, y = s.x, s.y

        self.sc_now.set_offsets(np.column_stack((x, y)))
        tx, ty = self._ordered(self.tx, self.ti), self._ordered(self.ty, self.ti)
        pts = np.column_stack((tx.ravel(), ty.ravel()))
        self.sc_trail.set_offsets(pts[np.isfinite(pts).all(axis=1)])
        target = max(0.6, 1.12 * float(np.nanmax(np.abs(np.concatenate((tx.ravel(), ty.ravel()))))))
        if target > self._L or target < 0.6 * self._L:
            self._L = target
            self.ax_ph.set_xlim(-target, target); self.ax_ph.set_ylim(-target, target)

        self.sc_sn.set_offsets(np.column_stack((np.arange(n), x)))
        t2 = max(0.6, 1.15 * float(np.max(np.abs(x))))
        if t2 > self._Ls or t2 < 0.6 * self._Ls:
            self._Ls = t2
            self.ax_sn.set_ylim(-t2, t2)

        view = self._ordered(self.hist, self.hi)
        self.im.set_data(view)
        vm = np.nanmax(np.abs(view)) if np.isfinite(view).any() else 1.0
        self.im.set_clim(-max(vm, 1e-6), max(vm, 1e-6))

        E_o, N_o = self._ordered(self.E_s, self.si), self._ordered(self.N_s, self.si)
        self.l_E.set_ydata(np.maximum(E_o, 1e-16))
        self.l_N.set_ydata(N_o)
        top = np.nanmax(E_o) if np.isfinite(E_o).any() else 1.0
        self.ax_di.set_ylim(1e-14, max(1e-6, 8 * top))
        ntop = np.nanmax(N_o) if np.isfinite(N_o).any() else 6
        self.ax_nc.set_ylim(0, max(6.0, 1.15 * ntop))

        recent_E, recent_N = E_o[-200:], N_o[-200:]
        if np.isfinite(recent_E).any():
            e_avg = float(np.nanmean(recent_E))
            nc_med = int(round(float(np.nanmedian(recent_N))))
            nc_now = int(N_o[-1])
        else:
            e_avg, nc_med, nc_now = float("nan"), 0, 0
        lam = s.lam
        state = classify(lam, e_avg, nc_med) if np.isfinite(e_avg) else "..."
        if lam is None:
            lam_line = f"settling {min(s.t_since, N_SETTLE)}/{N_SETTLE}"
        else:
            lam_line = f"{lam:+.4f}"
        self.txt.set_text(
            f"iteration            {s.total}\n"
            f"since slider change  {s.t_since}\n"
            f"nodes N = {n},  k = {s.k}\n"
            f"\n"
            f"E (mean, last 200)   {e_avg:.3g}\n"
            f"N_c  now / median    {nc_now} / {nc_med}\n"
            f"lambda_max           {lam_line}\n"
            f"\n"
            f"state: {state}\n"
            f"\n"
            f"thresholds: lam_tol={LAM_TOL:g}, E_tol={E_TOL:g},\n"
            f"eta={ETA:g}, N_c*={NC_STAR}"
        )


def main():
    ap = argparse.ArgumentParser(description="Interactive ring of coupled Gumowski-Mira maps")
    ap.add_argument("--n", type=int, default=50, help="number of nodes (paper: 50)")
    ap.add_argument("--seed", type=int, default=None, help="random seed")
    ap.add_argument("--preset", type=int, default=2, choices=range(len(PRESETS)),
                    help="paper state to start from, 0-7 (default 2 = A: chaotic cluster)")
    ap.add_argument("--check", action="store_true", help="print a classification of every preset and exit")
    ap.add_argument("--trials", type=int, default=10, help="initial conditions per preset for --check")
    args = ap.parse_args()
    if args.n < 4:
        ap.error("--n must be at least 4")

    if args.check:
        run_check(args.n, 0 if args.seed is None else args.seed, args.trials)
        return
    import matplotlib.pyplot as plt
    app = App(args.n, args.seed, args.preset)
    plt.show()
    return app


if __name__ == "__main__":
    main()
