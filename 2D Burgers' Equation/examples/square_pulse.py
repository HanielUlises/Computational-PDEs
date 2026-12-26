"""The square pulse of the original notebook, revisited with better schemes.

On [0, 2]^2 the velocity starts at u = v = 5 on the square [0.75, 1.25]^2 and
u = v = 1 elsewhere, with u = v = 1 held on the boundary. Because u and v start
equal and obey the same equation with the same boundary data, u = v for all
time, and each satisfies the scalar equation

    q_t + q (q_x + q_y) = nu (q_xx + q_yy),

which is also the conservation law q_t + (q^2/2)_x + (q^2/2)_y = nu Laplace(q).
With s = (x + y)/sqrt(2) along the diagonal it reads q_t + sqrt(2) q q_s =
nu Laplace(q): the pulse travels along the diagonal, with a shock at its leading
edge and a rarefaction fan at its trailing edge.

  1. nu = 0.1, t = 0.5, as in the notebook: forward Euler with first-order
     upwind differences on 51^2 nodes (dt = 0.001) against WENO5 with SSP-RK3,
     both compared with WENO5 on 201^2 nodes.
  2. nu = 0, t = 0.2. Without viscosity every line x - y = c evolves on its own
     as a 1D Burgers problem, so the exact entropy solution is known in closed
     form. The shock is now a discontinuity, and the form of the equation
     matters: the non-conservative discretizations of q q_x converge to a shock
     that moves at the wrong speed, while conservative WENO5 recovers the
     Rankine-Hugoniot speed.

    python examples/square_pulse.py        (about six minutes)
"""

import pathlib
import sys
import time

import numpy as np
import matplotlib

matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.ticker
from matplotlib.animation import FuncAnimation, PillowWriter

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from burgers2d import style
from burgers2d.fd import Burgers2D, ScalarBurgers2D


N_REF = 201


def initial(n):
    """Nodes 0 ... n-1 on [0, 2] (boundary included) and the pulse."""
    x = np.linspace(0.0, 2.0, n)
    X, Y = np.meshgrid(x, x)
    q = np.where((np.abs(X - 1.0) <= 0.25 + 1e-12) & (np.abs(Y - 1.0) <= 0.25 + 1e-12), 5.0, 1.0)
    return x, q


def run(n, nu, scheme, t_end, callback=None):
    x, q = initial(n)
    solver = Burgers2D(x[1] - x[0], nu, scheme, bc=1.0)
    u, v, steps = solver.advance(q.copy(), q.copy(), 0.0, t_end, callback)
    return x, u, v, steps


def run_notebook(nu=0.1, n=51, dt=0.001, nt=500):
    """The notebook's scheme: forward Euler, first-order upwind, fixed dt."""
    x, q = initial(n)
    solver = Burgers2D(x[1] - x[0], nu, 'upwind1', bc=1.0)
    u, v = q.copy(), q.copy()
    for _ in range(nt):
        ku, kv = solver.rhs(u, v)
        u, v = u + dt * ku, v + dt * kv
    return x, u, v


def diagonal(x, q):
    """q along y = x, against arc length s = sqrt(2) x."""
    return np.sqrt(2) * x, np.diag(q)


def sample(xf, qf, x):
    """Values of the fine-grid field qf at the nodes x of a coarser grid."""
    s = (len(xf) - 1) // (len(x) - 1)
    return qf[::s, ::s]


def exact_inviscid(X, Y, t):
    """Entropy solution of q_t + q (q_x + q_y) = 0 for the square pulse.

    On the line x - y = c the pulse occupies a <= s <= b, s = (x + y)/sqrt(2).
    The characteristic speed along s is w q with w = sqrt(2). A fan
    q = (s - a)/(w t) opens at a and a shock leaves b at speed w (5 + 1)/2;
    when the fan head catches the shock, at t* = (b - a)/(2w), the plateau is
    gone, and afterwards the shock position z = s - a obeys
    dz/dt = z/(2t) + w/2, so z = w t + C sqrt(t).
    """
    w = np.sqrt(2.0)
    c = X - Y
    s = (X + Y) / w
    q = np.ones_like(X)
    inside = np.abs(c) < 0.5
    ylo = np.maximum(0.75, 0.75 - c)
    yhi = np.minimum(1.25, 1.25 - c)
    a = (2 * ylo + c) / w
    b = (2 * yhi + c) / w
    if t == 0:
        return np.where(inside & (s >= a) & (s <= b), 5.0, 1.0)
    tstar = (b - a) / (2 * w)
    early = t <= tstar
    shock_early = b + 3 * w * t
    zstar = 2.5 * (b - a)
    C = (zstar - w * tstar) / np.sqrt(np.maximum(tstar, 1e-300))
    shock_late = a + w * t + C * np.sqrt(t)
    shock = np.where(early, shock_early, shock_late)
    fan = (s - a) / (w * t)
    q = np.where(inside & (s > a + w * t) & (s < shock), np.minimum(fan, 5.0), 1.0)
    return q


def main():
    style.use()

    # --- 1. the notebook's problem ------------------------------------------
    t0 = time.time()
    x_ref, q0 = initial(N_REF)
    solver_ref = Burgers2D(x_ref[1] - x_ref[0], 0.1, 'weno5', bc=1.0)
    snaps = {0.0: q0}
    u, v, steps = q0.copy(), q0.copy(), 0
    for a, b in [(0.0, 0.1), (0.1, 0.25), (0.25, 0.5)]:
        u, v, s = solver_ref.advance(u, v, a, b)
        snaps[b] = u.copy()
        steps += s
    u_ref = u
    print(f'reference WENO5 {N_REF}^2, nu = 0.1: {steps} steps, {time.time() - t0:.0f} s, max |u - v| = '
          f'{np.abs(u - v).max():.1e}')
    x_nb, u_nb, _ = run_notebook()
    x51, u_w51, _, _ = run(51, 0.1, 'weno5', 0.5)
    x101, u_up101, _, _ = run(101, 0.1, 'upwind1', 0.5)
    x101, u_w101, _, _ = run(101, 0.1, 'weno5', 0.5)
    print(f'\n{"nu = 0.1, t = 0.5":<34} {"RMS diff. to ref.":>18} {"max diff.":>10}')
    for label, x, u in [('notebook (Euler + upwind, 51^2)', x_nb, u_nb), ('WENO5 + RK3, 51^2', x51, u_w51),
                        ('upwind + RK3, 101^2', x101, u_up101), ('WENO5 + RK3, 101^2', x101, u_w101)]:
        d = u - sample(x_ref, u_ref, x)
        print(f'{label:<34} {np.sqrt(np.mean(d**2)):>18.3e} {np.abs(d).max():>10.3e}')

    # --- 2. inviscid: conservative versus non-conservative ------------------
    t_inv = 0.2
    runs = {}  # (label, n) -> (x, q)
    print(f'\n{"nu = 0, t = 0.2":<30} {"N":>4} {"L1 error":>10} {"mass error":>11} {"shock at":>9} {"time [s]":>9}')
    frames = []
    for n in (51, 101, 201):
        x, q0 = initial(n)
        X, Y = np.meshgrid(x, x)
        qe = exact_inviscid(X, Y, t_inv)
        h = x[1] - x[0]
        mass0 = q0.sum() * h * h
        for label, scheme in [('upwind, non-conservative', 'upwind1'), ('WENO5, non-conservative', 'weno5'),
                              ('WENO5, conservative', 'cons')]:
            t0 = time.time()
            if scheme == 'cons':
                rec = None
                if n == 201:
                    frames.append((0.0, q0.copy()))

                    def rec(t, q):
                        if t >= frames[-1][0] + 0.004 - 1e-12 or t >= t_inv - 1e-12:
                            frames.append((t, q.copy()))
                q, _ = ScalarBurgers2D(h, 0.0, bc=1.0).advance(q0.copy(), 0.0, t_inv, rec)
            else:
                q, _, _ = Burgers2D(h, 0.0, scheme, bc=1.0).advance(q0.copy(), q0.copy(), 0.0, t_inv)
            runs[label, n] = (x, q)
            l1 = np.sum(np.abs(q - qe)) * h * h
            sd, qd = diagonal(x, q)
            k = np.argmax(-np.diff(qd))
            print(f'{label:<30} {n:>4} {l1:>10.3e} {q.sum() * h * h - mass0:>+11.2e} {0.5 * (sd[k] + sd[k + 1]):>9.3f} '
                  f'{time.time() - t0:>9.1f}')
    w = np.sqrt(2.0)
    print(f'exact shock on the diagonal at s = {1.25 * w + 3 * w * t_inv:.3f}')

    # --- figure ---------------------------------------------------------------
    fig = plt.figure(figsize=(14.5, 7.6))
    gs = fig.add_gridspec(2, 4, height_ratios=[1.0, 1.0], hspace=0.22, wspace=0.32)
    X, Y = np.meshgrid(x_ref, x_ref)
    for k, t in enumerate([0.0, 0.1, 0.25, 0.5]):
        ax = fig.add_subplot(gs[0, k], projection='3d')
        q = snaps[t]
        ax.plot_surface(X, Y, q, cmap=style.blues, vmin=0.5, vmax=5.2, rstride=4, cstride=4, linewidth=0.15,
                        edgecolor=(0.2, 0.2, 0.2, 0.35), antialiased=True, shade=False)
        ax.set_zlim(0.8, 5.2)
        ax.view_init(elev=28, azim=-125)
        ax.set_xticks([0, 1, 2])
        ax.set_yticks([0, 1, 2])
        ax.set_zticks([1, 3, 5])
        ax.set_xlabel('$x$', labelpad=-6)
        ax.set_ylabel('$y$', labelpad=-6)
        ax.tick_params(pad=-2, labelsize=9)
        ax.set_title(f'$t = {t:g}$', pad=-2)
        ax.text2D(0.02, 0.95, f'({"abcd"[k]})', transform=ax.transAxes, fontsize=12)

    # (e) diagonal profiles, nu = 0.1.
    ax = fig.add_subplot(gs[1, 0:2])
    s, q = diagonal(x_ref, u_ref)
    ax.plot(s, q, color='black', lw=1.4, label=rf'WENO5, ${N_REF}^2$ (reference)')
    s, q = diagonal(x_nb, u_nb)
    ax.plot(s, q, ls='none', marker='o', ms=4, mfc='none', color=style.RED, label=r'notebook: Euler + upwind, $51^2$')
    s, q = diagonal(x51, u_w51)
    ax.plot(s, q, ls='none', marker='D', ms=3.5, mfc='none', color=style.BLUE, label=r'WENO5 + RK3, $51^2$')
    s, q = diagonal(*initial(N_REF))
    ax.plot(s, q, color='#909090', lw=0.9, ls='--', label='$t = 0$')
    ax.set_xlim(0, 2 * np.sqrt(2))
    ax.set_xlabel(r'distance along the diagonal $y = x$')
    ax.set_ylabel(r'$u = v$')
    ax.set_title(r'$\nu = 0.1$, $t = 0.5$')
    ax.legend(loc='upper left', fontsize=9)
    style.panel(ax, 'e')

    # (f) inviscid: diagonal profiles on 201^2 nodes against the exact solution.
    ax = fig.add_subplot(gs[1, 2])
    sf = np.linspace(0, 2 * np.sqrt(2), 4001)
    xf = sf / np.sqrt(2)
    ax.plot(sf, exact_inviscid(xf, xf, 0.0), color='#909090', lw=0.9, ls='--', label='$t = 0$')
    ax.plot(sf, exact_inviscid(xf, xf, t_inv), color='black', lw=1.3, label='exact')
    for label, color, marker in [('upwind, non-conservative', style.RED, 'o'),
                                 ('WENO5, non-conservative', style.BLUE, 's'),
                                 ('WENO5, conservative', 'black', 'D')]:
        sd, qd = diagonal(*runs[label, 201])
        ax.plot(sd, qd, ls='none', marker=marker, ms=2.6, mfc='none', mew=0.7, color=color, label=label)
    ax.set_xlim(1.55, 2.8)
    ax.set_ylim(0.6, 7.4)
    ax.set_yticks([1, 2, 3, 4, 5])
    ax.set_xlabel(r'distance along the diagonal $y = x$')
    ax.set_ylabel(r'$u = v$')
    ax.set_title(rf'$\nu = 0$, $t = {t_inv:g}$, $201^2$ nodes')
    ax.legend(loc='upper left', fontsize=8)
    style.panel(ax, 'f')

    # (g) L1 error against the exact solution.
    ax = fig.add_subplot(gs[1, 3])
    ns = [51, 101, 201]
    for label, color, marker in [('upwind, non-conservative', style.RED, 'o'),
                                 ('WENO5, non-conservative', style.BLUE, 's'),
                                 ('WENO5, conservative', 'black', 'D')]:
        errs = []
        for n in ns:
            x, q = runs[label, n]
            X, Y = np.meshgrid(x, x)
            errs.append(np.sum(np.abs(q - exact_inviscid(X, Y, t_inv))) * (x[1] - x[0]) ** 2)
        ax.loglog(ns, errs, marker=marker, mfc='none', color=color, label=label)
    xs = np.array([70, 190])
    ax.loglog(xs, 0.05 * (xs[0] / xs), color='#808080', lw=0.8, ls='--')
    ax.text(200, 0.05 * 70 / 190, '1', fontsize=9, color='#606060', va='center')
    ax.set_xticks(ns, [str(n) for n in ns])
    ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.set_xlabel('$N$ (nodes per direction)')
    ax.set_ylabel(r'$\Vert q_h - q\Vert_{L^1}$ at $t = 0.2$')
    ax.legend(loc='lower left', fontsize=8)
    style.panel(ax, 'g')

    out = ROOT / 'figures' / 'square_pulse.png'
    fig.savefig(out)
    plt.close(fig)
    print(f'\nwrote {out.relative_to(ROOT)}')

    # --- animation: the inviscid pulse, conservative WENO5 ----------------------
    fig, ax = plt.subplots(figsize=(4.6, 4.2))
    im = ax.imshow(frames[0][1], extent=[0, 2, 0, 2], cmap=style.blues, vmin=0.8, vmax=5.2,
                   interpolation='bilinear')
    ax.set_xlabel('$x$')
    ax.set_ylabel('$y$')
    ax.set_xticks([0, 0.5, 1, 1.5, 2])
    ax.set_yticks([0, 0.5, 1, 1.5, 2])
    fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04, label='$u = v$')
    title = ax.set_title('')
    fig.tight_layout()

    def draw(k):
        t, q = frames[k]
        im.set_data(q)
        title.set_text(rf'conservative WENO5, $\nu = 0$, $t = {t:.3f}$')
        return im, title

    seq = list(range(len(frames))) + [len(frames) - 1] * 12
    anim = FuncAnimation(fig, draw, frames=seq, blit=False)
    out = ROOT / 'figures' / 'square_pulse.gif'
    anim.save(out, writer=PillowWriter(fps=15), dpi=90)
    print(f'wrote {out.relative_to(ROOT)} ({len(frames)} frames)')


if __name__ == '__main__':
    main()
