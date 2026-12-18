"""Gumowski–Mira map explorer (pure Matplotlib, no Qt).

    pip install matplotlib numpy     # numba is optional but makes it much faster
    python gumowski_mira_mpl.py

Works with any interactive Matplotlib backend (TkAgg, QtAgg, GTK, macOS, WebAgg ...).
Force one with e.g.  MPLBACKEND=TkAgg python gumowski_mira_mpl.py
"""
import colorsys
import math
import time

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.widgets import Button, CheckButtons, RadioButtons, Slider

try:
    from numba import njit
    jit = njit(cache=True)
    FAST = True
except ImportError:                      # pure-Python fallback, fewer points
    jit = lambda f: f
    FAST = False

WARM = 2000
MAXN = 100_000 if FAST else 30_000      # points drawn in the reveal animation
SWN = 30_000 if FAST else 8_000         # points per frame while sweeping

# key: (min, max, step, decimals, label)
R = {'a':  (0.0, 0.02, 0.00001, 5, r'$a$'),
     'b':  (0.01, 0.2, 0.001, 3, r'$b$'),
     'mu': (-1.0, 1.0, 0.0001, 4, r'$\mu$'),
     'x0': (-10.0, 10.0, 0.1, 1, r'$x_0$'),
     'y0': (-10.0, 10.0, 0.1, 1, r'$y_0$')}

PRESETS = {
    'Original (a 0.009, μ −0.801)': dict(a=.009, b=.05, mu=-.801, x0=1, y0=1),
    'a 0.008, μ −0.496':            dict(a=.008, b=.05, mu=-.496, x0=1, y0=1),
    'a 0.008, μ −0.7':              dict(a=.008, b=.05, mu=-.7,   x0=1, y0=1),
}

LUT = np.array([[int(255 * c) for c in colorsys.hls_to_rgb(h / 360, .52, .85)]
                for h in range(0, 360, 6)], np.uint8)

BTN_IDLE, BTN_ON = '0.85', '#f0b4aa'


@jit
def mapf(x, mu):
    """f(x) = mu*x + 2(1-mu)x^2/(1+x^2), evaluated as w + mu*(x - w) with w = 2x^2/(1+x^2).
    Same function, but exactly 1 at x = 1 (the textbook form can be off by one rounding
    step), so the fixed point (1, 0) is not kicked off by floating-point noise."""
    w = 2 * x * x / (1 + x * x)
    return w + mu * (x - w)


@jit
def orbit(a, b, mu, x0, y0, n, warm, out):
    """Fill out[:n] with the orbit after `warm` skipped steps; return 0 if it escapes."""
    x = x0
    y = y0
    for i in range(warm + n):
        xn = y + a * (1 - b * y * y) * y + mapf(x, mu)
        y = -x + mapf(xn, mu)
        x = xn
        if not (abs(x) < 1e3 and abs(y) < 1e3):
            return 0
        if i >= warm:
            out[i - warm, 0] = x
            out[i - warm, 1] = y
    return n


class Explorer:
    """Draws points straight into a numpy RGB buffer shown with imshow, so big
    orbits stay fast (a scatter/plot call with 100k points would be far slower)."""

    def __init__(self):
        self.P = dict(next(iter(PRESETS.values())))
        self.sweeping, self.t, self.last = False, 0.0, time.perf_counter()
        self.sweep_key = 'mu'

        # orbit / canvas state
        self.nreq = MAXN
        self.pts = np.zeros((MAXN, 2))
        self.n = self.shown = 0
        self.size, self.colour, self.dark = 1.2, False, False
        self.sc = self.ox = self.oy = 0.0
        self.cols = None
        self.buf = None
        self.dpr = 1.0
        self.dirty = True
        self.bg = None                   # cached background for blitting
        self.last_status = None
        self.fixed = False               # orbit is a single point (exact fixed point)

        self.build_ui()
        self.compute(MAXN)
        self.rebuild_buffer()

        self.timer = self.fig.canvas.new_timer(interval=20)   # keep a reference!
        self.timer.add_callback(self.tick)
        self.timer.start()

    # ------------------------------------------------------------------ UI
    def build_ui(self):
        fig = self.fig = plt.figure('Gumowski–Mira map explorer', figsize=(12, 7.4))

        self.ax = fig.add_axes([0.005, 0.01, 0.675, 0.98])
        self.ax.set_axis_off()
        self.ax.set_navigate(False)                    # no pan/zoom on the pixel canvas
        self.im = self.ax.imshow(np.full((2, 2, 4), 255, np.uint8),
                                 interpolation='nearest', aspect='auto')

        def box(rect, title=None):
            a = fig.add_axes(rect)
            if title:
                a.set_title(title, fontsize=9, loc='left', pad=3)
            return a

        def slider(y, label, lo, hi, step, dec, val, fs=10):
            s = Slider(fig.add_axes([0.75, y, 0.18, 0.025]), label, lo, hi,
                       valinit=val, valstep=step, valfmt=f'%.{dec}f')
            s.label.set_fontsize(fs)
            s.valtext.set_fontsize(9)
            if getattr(s, 'vline', None) is not None:    # hide the red "initial value" tick
                s.vline.set_visible(False)
            return s

        # presets (replaces the QComboBox)
        self.pre = RadioButtons(box([0.70, 0.835, 0.285, 0.105], 'Presets'), list(PRESETS))
        for t in self.pre.labels:
            t.set_fontsize(9)
        self.pre.on_clicked(self.load_preset)

        # parameter sliders
        self.sl = {}
        for i, (k, (lo, hi, st, dec, lab)) in enumerate(R.items()):
            s = self.sl[k] = slider(0.775 - 0.044 * i, lab, lo, hi, st, dec, self.P[k])
            s.on_changed(lambda v, k=k: self.param(k, v))

        # sweep controls
        self.sweep_labels = {spec[4]: k for k, spec in R.items()}
        self.key = RadioButtons(box([0.70, 0.43, 0.12, 0.135], 'Sweep parameter'),
                                list(self.sweep_labels), active=list(R).index('mu'))
        for t in self.key.labels:
            t.set_fontsize(10)
        self.key.on_clicked(self.pick_sweep_key)

        self.btn_sweep = Button(box([0.84, 0.50, 0.14, 0.055]), 'Sweep', color=BTN_IDLE)
        self.btn_sweep.on_clicked(self.toggle_sweep)
        self.btn_replay = Button(box([0.84, 0.43, 0.14, 0.055]), 'Replay', color=BTN_IDLE)
        self.btn_replay.on_clicked(lambda _: self.restart())

        # speed / dots / draw
        self.speed = slider(0.375, 'speed', 0.1, 1.5, 0.05, 2, 0.4, 9)
        self.dots = slider(0.331, 'dots', 0.5, 4.0, 0.1, 1, 1.2, 9)
        self.per = slider(0.287, 'draw', 500, 20000, 500, 0, 3000, 9)
        self.dots.on_changed(self.set_dots)

        # check boxes
        self.chk = CheckButtons(box([0.70, 0.155, 0.285, 0.095]),
                                ['Colour by time along the orbit', 'Dark canvas'],
                                [False, False], useblit=False)
        for t in self.chk.labels:
            t.set_fontsize(9)
        self.chk.on_clicked(self.on_check)

        ax_st = fig.add_axes([0.70, 0.04, 0.285, 0.085])
        ax_st.set_axis_off()
        self.status = ax_st.text(0, 1, '', fontsize=9, va='top', animated=True)

        # Everything that changes every frame is "animated": a full figure draw skips
        # these, and flush() redraws just them on top of a cached background (blitting).
        self.animated = [(ax_st, self.status)]
        for s in self.sl.values():
            parts = [s.poly, s.valtext, getattr(s, '_handle', None)]
            for art in parts:
                if art is not None:
                    art.set_animated(True)
                    self.animated.append((s.ax, art))
        fig.canvas.mpl_connect('draw_event', self.on_draw)

    @staticmethod
    def set_slider(s, v, redraw=True):   # programmatic update, no callback
        s.eventson = False
        s.drawon = redraw
        s.set_val(v)
        s.eventson = s.drawon = True

    # ------------------------------------------------------------- blitting
    def on_draw(self, _):
        """After every full draw: cache it as background, then add the animated parts."""
        if self.fig.canvas.is_saving():  # savefig already draws animated artists itself
            return
        self.bg = self.fig.canvas.copy_from_bbox(self.fig.bbox)
        for ax, art in self.animated:
            ax.draw_artist(art)

    def flush(self):
        canvas = self.fig.canvas
        self.im.set_data(self.buf)
        if self.bg is None:              # first frame / after a resize: full draw
            canvas.draw_idle()
            return
        canvas.restore_region(self.bg)
        self.ax.draw_artist(self.im)
        for ax, art in self.animated:
            ax.draw_artist(art)
        canvas.blit(self.fig.bbox)

    # --------------------------------------------------------- orbit / canvas
    def compute(self, n=None):
        self.nreq = n or self.nreq
        P = self.P
        self.n = int(orbit(float(P['a']), float(P['b']), float(P['mu']),
                           float(P['x0']), float(P['y0']), self.nreq, WARM, self.pts))

    def rebuild_buffer(self):
        bb = self.ax.get_window_extent()
        self.dpr = self.fig.dpi / 100.0            # dot size scales with screen density
        w, h = max(2, int(round(bb.width))), max(2, int(round(bb.height)))
        self.buf = np.empty((h, w, 4), np.uint8)
        self.buf[..., 3] = 255
        self.bg = None                             # stale after a resize
        self.im.set_extent((0, w, h, 0))           # 1 data unit == 1 screen pixel
        self.ax.set_xlim(0, w)
        self.ax.set_ylim(h, 0)
        self.reset_view()

    def reset_view(self):
        if self.buf is None:
            return
        self.shown = 0
        self.fixed = False
        self.buf[..., :3] = (8, 9, 11) if self.dark else (255, 255, 255)
        if self.n:
            xs, ys = self.pts[:self.n, 0], self.pts[:self.n, 1]
            self.fixed = bool(xs.max() == xs.min() and ys.max() == ys.min())
            h, w = self.buf.shape[:2]
            sx, sy = max(xs.max() - xs.min(), 1e-3), max(ys.max() - ys.min(), 1e-3)
            self.sc = min(w * .94 / sx, h * .94 / sy)
            self.ox = w / 2 - (xs.max() + xs.min()) / 2 * self.sc
            self.oy = h / 2 + (ys.max() + ys.min()) / 2 * self.sc
            if self.colour:
                self.cols = LUT[(np.arange(self.n) / self.n * 60).astype(int)]
        self.dirty = True

    def restart(self):
        self.compute(SWN if self.sweeping else MAXN)
        self.reset_view()
        if self.sweeping:
            self.reveal(SWN)

    def reveal(self, count):
        if self.buf is not None and self.n and self.shown < self.n:
            end = min(self.n, self.shown + int(count))
            self.draw_chunk(self.shown, end)
            self.shown = end
            self.dirty = True

    def draw_chunk(self, i0, i1):
        h, w = self.buf.shape[:2]
        d = max(1, int(round(self.size * self.dpr)))
        lo = -(d // 2)
        px = (self.pts[i0:i1, 0] * self.sc + self.ox).astype(np.int32)
        py = (self.oy - self.pts[i0:i1, 1] * self.sc).astype(np.int32)
        col = self.cols[i0:i1] if self.colour else \
            np.array((242, 242, 242) if self.dark else (0, 0, 0), np.uint8)
        for dy in range(lo, lo + d):
            for dx in range(lo, lo + d):
                qx, qy = px + dx, py + dy
                m = (qx >= 0) & (qx < w) & (qy >= 0) & (qy < h)
                self.buf[qy[m], qx[m], :3] = col[m] if self.colour else col

    # --------------------------------------------------------- state changes
    def param(self, k, v):
        self.P[k] = v
        if not self.sweeping:
            self.restart()
        elif k == self.sweep_key:
            self.set_t()

    def load_preset(self, name):
        self.P.update(PRESETS[name])
        for k, s in self.sl.items():
            self.set_slider(s, self.P[k])
        if self.sweeping:
            self.set_t()
        else:
            self.restart()

    def set_dots(self, v):
        self.size = v
        self.restart()

    def on_check(self, _):
        self.colour, self.dark = self.chk.get_status()
        self.restart()

    def pick_sweep_key(self, label):
        self.sweep_key = self.sweep_labels[label]
        if self.sweeping:
            self.set_t()

    def set_t(self):                     # start the sweep from the current value
        lo, hi = R[self.sweep_key][:2]
        f = min(1.0, max(0.0, (self.P[self.sweep_key] - lo) / (hi - lo)))
        self.t = math.acos(1 - 2 * f)

    def toggle_sweep(self, _=None):
        self.sweeping = not self.sweeping
        self.btn_sweep.label.set_text('Stop' if self.sweeping else 'Sweep')
        colour = BTN_ON if self.sweeping else BTN_IDLE
        self.btn_sweep.color = colour
        self.btn_sweep.ax.set_facecolor(colour)
        self.bg = None                   # button changed: next frame needs a full draw
        self.dirty = True
        if self.sweeping:
            self.set_t()
        self.restart()

    # ------------------------------------------------------------- animation
    def tick(self):
        now = time.perf_counter()
        dt, self.last = min(now - self.last, 0.1), now

        bb = self.ax.get_window_extent()           # follow window resizes
        if self.buf is None or (max(2, int(round(bb.width))),
                                max(2, int(round(bb.height)))) != self.buf.shape[1::-1]:
            self.rebuild_buffer()

        if self.sweeping:
            self.t += dt * self.speed.val
            k = self.sweep_key
            lo, hi = R[k][:2]
            self.P[k] = lo + (hi - lo) * (0.5 - 0.5 * math.cos(self.t))
            self.set_slider(self.sl[k], self.P[k], redraw=False)
            self.restart()
        else:
            self.reveal(self.per.val)

        msg = ('The orbit escapes to infinity for these values.\nNudge a or μ.'
               if self.n == 0 else
               'Fixed point: the orbit never moves. For a > 0\nit is unstable, so any nearby start leaves it.'
               if self.fixed else f'{self.shown:,} points'
               + ('' if FAST else '\n(install numba for more points\nand a smoother sweep)'))
        if msg != self.last_status:
            self.status.set_text(msg)
            self.last_status = msg
            self.dirty = True

        if self.dirty:
            self.flush()
            self.dirty = False


def main():
    app = Explorer()                     # keep a reference: widgets die if it is collected
    plt.show()
    return app


if __name__ == '__main__':
    main()
