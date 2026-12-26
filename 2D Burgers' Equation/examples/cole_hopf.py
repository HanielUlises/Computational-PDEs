"""Accuracy of the finite-difference schemes against an exact Cole-Hopf solution.

The initial velocity is the gradient of the 2 pi-periodic potential

    Phi_0(x, y) = sin x sin y + (1/2) cos(x + 2y),

so the flow stays irrotational and the Cole-Hopf transform gives the exact
solution at every time (burgers2d/exact.py). Compressive regions steepen into
viscous shocks of width O(nu) by t ~ 0.5, which then merge into a network.
The schemes are run to t = 1, when the fronts are steepest, on grids of 32^2
to 256^2 nodes.

    python examples/cole_hopf.py        (about three minutes)
"""

import pathlib
import sys
import time

import numpy as np
import matplotlib

matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.ticker
from matplotlib.colors import LogNorm
from mpl_toolkits.axes_grid1 import make_axes_locatable

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from burgers2d import style
from burgers2d.exact import ColeHopf
from burgers2d.fd import Burgers2D

NU = 0.1
T_END = 1.0
GRIDS = [32, 64, 128, 256]
SCHEMES = [('upwind1', 'first-order upwind', style.RED, 'o'),
           ('central2', 'second-order central', style.BLUE, 's'),
           ('weno5', 'WENO5', 'black', 'D')]


def phi0(X, Y):
    return np.sin(X) * np.sin(Y) + 0.5 * np.cos(X + 2 * Y)


def main():
    style.use()
    exact = ColeHopf(phi0, NU, m=1024)
    print(f'Cole-Hopf reference: nu = {NU}, theta_0 dynamic range {exact.dynamic_range:.2e}')
    u0, v0 = exact.velocity(0.0)
    x = 2 * np.pi * np.arange(exact.m) / exact.m
    X, Y = np.meshgrid(x, x)
    print('check at t = 0: max |u - grad Phi_0| = '
          f'{max(np.abs(u0 - (np.cos(X) * np.sin(Y) - 0.5 * np.sin(X + 2 * Y))).max(), np.abs(v0 - (np.sin(X) * np.cos(Y) - np.sin(X + 2 * Y))).max()):.1e}\n')

    errors = {s: [] for s, *_ in SCHEMES}
    keep = {}
    print(f'{"scheme":>10} {"N":>5} {"steps":>6} {"RMS error":>11} {"rate":>6} {"max error":>11} {"rate":>6} {"time [s]":>9}')
    for scheme, *_ in SCHEMES:
        for n in GRIDS:
            u, v = exact.velocity(0.0, n)
            solver = Burgers2D(2 * np.pi / n, NU, scheme)
            t0 = time.time()
            u, v, steps = solver.advance(u, v, 0.0, T_END)
            ue, ve = exact.velocity(T_END, n)
            err = np.hypot(u - ue, v - ve)
            rms, mx = np.sqrt(np.mean(err**2)), err.max()
            errors[scheme].append((rms, mx))
            rate = '' if n == GRIDS[0] else f'{np.log2(errors[scheme][-2][0] / rms):6.2f}'
            rate_m = '' if n == GRIDS[0] else f'{np.log2(errors[scheme][-2][1] / mx):6.2f}'
            print(f'{scheme:>10} {n:>5} {steps:>6} {rms:>11.3e} {rate:>6} {mx:>11.3e} {rate_m:>6} {time.time() - t0:>9.1f}')
            if n == 64:
                keep[scheme] = (u, v, err)

    # ---------------------------------------------------------------- figure
    fig = plt.figure(figsize=(14.5, 6.9))
    gs = fig.add_gridspec(2, 4, hspace=0.32, wspace=0.55)
    ext = [0, 2 * np.pi, 0, 2 * np.pi]
    ticks = [0, np.pi, 2 * np.pi]
    tick_labels = ['0', r'$\pi$', r'$2\pi$']

    def square(ax, bar=None, label=None):
        cax = make_axes_locatable(ax).append_axes('right', size='5%', pad=0.06)
        if bar is None:
            cax.set_visible(False)
        else:
            fig.colorbar(bar, cax=cax, label=label)
        ax.set_xticks(ticks, tick_labels)
        ax.set_yticks(ticks, tick_labels)
        ax.minorticks_off()
        ax.set_xlabel('$x$')
        ax.set_ylabel('$y$', labelpad=-2)

    # (a)-(d) the exact solution: speed with velocity arrows.
    for k, t in enumerate([0.0, 0.5, 1.0, 2.0]):
        ax = fig.add_subplot(gs[0, k])
        u, v = exact.velocity(t, 256)
        im = ax.imshow(np.hypot(u, v), extent=ext, cmap=style.blues, vmin=0, vmax=1.6, interpolation='bilinear')
        s = 16
        xs = 2 * np.pi * np.arange(0, 256, s) / 256
        XS, YS = np.meshgrid(xs, xs)
        ax.quiver(XS, YS, u[::s, ::s], v[::s, ::s], color=style.RED, scale=22, width=0.006, headwidth=3.5)
        ax.set_title(f'$t = {t:g}$')
        square(ax, im if k == 3 else None, r'$|\mathbf{u}|$')
        style.panel(ax, 'abcd'[k])

    # (e), (f) pointwise error at t = 1 on the 64^2 grid.
    for k, scheme in enumerate(['upwind1', 'weno5']):
        ax = fig.add_subplot(gs[1, k])
        im = ax.imshow(np.clip(keep[scheme][2], 1e-5, 3e-1), extent=ext, cmap=style.heat,
                       norm=LogNorm(1e-5, 3e-1), interpolation='nearest')
        ax.set_title({'upwind1': 'upwind, $64^2$', 'weno5': 'WENO5, $64^2$'}[scheme])
        square(ax, im if k == 1 else None, r'$|\mathbf{u}_h - \mathbf{u}|$')
        style.panel(ax, 'ef'[k])

    # (g) a cut across the strongest shock at t = 1.
    ax = fig.add_subplot(gs[1, 2])
    u, v = exact.velocity(T_END, exact.m)
    i0 = exact.m // 8  # the line x = pi / 4
    y = 2 * np.pi * np.arange(exact.m) / exact.m
    ax.plot(y, v[:, i0], color='black', lw=1.3, label='exact')
    for scheme, label, color, marker in SCHEMES:
        vh = keep[scheme][1][:, 64 // 8]
        ax.plot(2 * np.pi * np.arange(64) / 64, vh, ls='none', marker=marker, ms=3.5, mfc='none', color=color,
                label=label)
    ax.set_xlim(1.2, 3.6)
    ax.set_xlabel('$y$')
    ax.set_title(r'$v$ along $x = \pi/4$, $64^2$ nodes')
    ax.legend(loc='upper right', fontsize=9)
    style.panel(ax, 'g')

    # (h) convergence.
    ax = fig.add_subplot(gs[1, 3])
    for scheme, label, color, marker in SCHEMES:
        ax.loglog(GRIDS, [e[0] for e in errors[scheme]], marker=marker, color=color, mfc='none', label=label)
    for order, y0, txt in [(1, 0.2, '1'), (2, 0.06, '2'), (5, 0.006, '5')]:
        xs = np.array([90, 230])
        ax.loglog(xs, y0 * (xs[0] / xs) ** order, color='#808080', lw=0.8, ls='--')
        ax.text(xs[1] * 1.05, y0 * (xs[0] / xs[1]) ** order, txt, fontsize=9, color='#606060', va='center')
    ax.set_xlabel('$N$ (nodes per direction)')
    ax.set_ylabel('RMS error at $t = 1$')
    ax.set_xlim(25, 330)
    ax.set_xticks(GRIDS, [str(g) for g in GRIDS])
    ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.legend(loc='lower left', fontsize=9)
    style.panel(ax, 'h')

    out = ROOT / 'figures' / 'cole_hopf.png'
    fig.savefig(out)
    print(f'\nwrote {out.relative_to(ROOT)}')


if __name__ == '__main__':
    main()
