"""Decaying Burgers turbulence and the adhesion model of the cosmic web.

A random irrotational velocity field, Gaussian with energy spectrum
E(k) ~ k^4 exp(-2 (k/k0)^2), k0 = 8, and unit RMS speed, evolves under the 2D
Burgers equations at nu = 0.01 on a 512^2 periodic grid (pseudo-spectral,
burgers2d/spectral.py). Compressive regions break into shocks within a time of
order 1/(k0 u_rms); the shocks then form a cellular network that coarsens as
shocks collide and merge, while the energy decays.

In cosmology the same equation, Zel'dovich's adhesion model, describes how
matter that starts almost uniform collects into walls, filaments and clusters:
particles follow the velocity field, are swept into the shocks, and then slide
along them into the nodes. 512^2 passive particles, initially on a uniform
lattice, are advected here with Heun's method on the bilinearly interpolated
velocity.

Checks: the energy budget dE/dt = (1/2) <(div u)|u|^2> - nu <|grad u|^2> is
monitored, and the spectrum must fall by many decades before the 2/3
dealiasing cutoff.

    python examples/burgulence.py        (about five minutes)
"""

import pathlib
import sys
import time

import numpy as np
import matplotlib

matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter
from matplotlib.colors import LogNorm, Normalize
from mpl_toolkits.axes_grid1 import make_axes_locatable

ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from burgers2d import style
from burgers2d.spectral import PotentialBurgers

N = 512
NU = 0.01
K0 = 8
T_END = 3.0
SNAPSHOTS = (0.15, 0.6, 3.0)
SPECTRA = (0.0, 0.15, 0.6, 1.5, 3.0)
N_PARTICLES = 512
DENSITY_BINS = 256
FRAME_EVERY = 0.03


def interpolate(f, xp, yp, h):
    """Bilinear interpolation of the periodic grid field f[j, i] at (xp, yp)."""
    n = f.shape[0]
    gx, gy = xp / h, yp / h
    i0, j0 = np.floor(gx).astype(int), np.floor(gy).astype(int)
    fx, fy = gx - i0, gy - j0
    i0 %= n
    j0 %= n
    i1, j1 = (i0 + 1) % n, (j0 + 1) % n
    return ((1 - fx) * (1 - fy) * f[j0, i0] + fx * (1 - fy) * f[j0, i1]
            + (1 - fx) * fy * f[j1, i0] + fx * fy * f[j1, i1])


def density(xp, yp):
    hist, _, _ = np.histogram2d(yp, xp, bins=DENSITY_BINS, range=[[0, 2 * np.pi], [0, 2 * np.pi]])
    return hist / hist.mean()


def main():
    style.use()
    solver = PotentialBurgers(N, NU)
    phat = solver.random_potential(K0, np.random.default_rng(2026))
    h = solver.h

    # Particles on a uniform lattice, each jittered within its lattice cell so
    # that the density histograms show no moire pattern.
    g = np.arange(N_PARTICLES) * 2 * np.pi / N_PARTICLES
    XP, YP = np.meshgrid(g, g)
    jitter = np.random.default_rng(7).random((2, XP.size)) * 2 * np.pi / N_PARTICLES
    xp, yp = XP.ravel() + jitter[0], YP.ravel() + jitter[1]

    t = 0.0
    u, v = solver.velocity(phat)
    hist = [(0.0, solver.energy(phat), *solver.budget(phat))]
    spectra = {0.0: solver.spectrum(phat)}
    snaps = {}
    frames = [(0.0, density(xp, yp))]
    worst_tail = 0.0
    targets = sorted(set(SNAPSHOTS) | set(SPECTRA))
    steps = 0
    t0 = time.time()
    while t < T_END - 1e-12:
        umax = max(np.abs(u).max(), np.abs(v).max())
        dt = min(0.35 * h / umax, 0.004)
        nxt = min(tt for tt in targets + [T_END] if tt > t + 1e-12)
        dt = min(dt, nxt - t)
        phat = solver.step(phat, dt)
        un, vn = solver.velocity(phat)
        # Heun's method for the particles.
        ku, kv = interpolate(u, xp, yp, h), interpolate(v, xp, yp, h)
        xs, ys = xp + dt * ku, yp + dt * kv
        xp = (xp + 0.5 * dt * (ku + interpolate(un, xs, ys, h))) % (2 * np.pi)
        yp = (yp + 0.5 * dt * (kv + interpolate(vn, xs, ys, h))) % (2 * np.pi)
        u, v = un, vn
        t += dt
        steps += 1
        hist.append((t, solver.energy(phat), *solver.budget(phat)))
        if steps % 25 == 0:
            k, sp = solver.spectrum(phat)
            worst_tail = max(worst_tail, sp[N // 3 - 10:N // 3 + 1].max() / sp.max())
        if t >= frames[-1][0] + FRAME_EVERY - 1e-9 or abs(t - T_END) < 1e-12:
            frames.append((t, density(xp, yp)))
        for ts in targets:
            if abs(t - ts) < 1e-12:
                if ts in SPECTRA:
                    spectra[ts] = solver.spectrum(phat)
                if ts in SNAPSHOTS:
                    snaps[ts] = (solver.divergence(phat), density(xp, yp), xp.copy(), yp.copy())
                E = solver.energy(phat)
                print(f't = {t:5.2f}  step {steps:5d}  E = {E:.5f}  u_max = {umax:.3f}  '
                      f'min div u = {solver.divergence(phat).min():8.2f}  ({time.time() - t0:.0f} s)', flush=True)

    hist = np.array(hist)
    tt, E, conv, diss = hist.T
    dEdt = np.gradient(E, tt)
    rhs = conv - diss
    inner = slice(2, -2)
    rel = np.abs(dEdt[inner] - rhs[inner]).max() / np.abs(rhs[inner]).max()
    print(f'\n{steps} steps. Energy budget: max |dE/dt - (conv - diss)| / max |conv - diss| = {rel:.1e} '
          '(second-order differences of E in time)')
    print(f'largest spectral energy near the dealiasing cutoff: {worst_tail:.1e} of the peak')
    print(f'energy: E(0) = {E[0]:.4f}, E({T_END:g}) = {E[-1]:.5f};  dissipated {np.trapezoid(diss, tt):.4f}, '
          f'convective transfer {np.trapezoid(conv, tt):+.4f}')
    skews = {}
    for ts in SNAPSHOTS:
        d = snaps[ts][0].ravel()
        s = d.std()
        skews[ts] = np.mean((d - d.mean()) ** 3) / s**3
        print(f'div u at t = {ts:g}: skewness {skews[ts]:.2f}, min {d.min() / s:.1f} sigma, max {d.max() / s:.1f} sigma')
    k, sp = spectra[0.15]
    sel = (k >= 20) & (k <= 80)
    slope = np.polyfit(np.log(k[sel]), np.log(sp[sel]), 1)[0]
    print(f'spectral slope over 20 <= k <= 80 at t = 0.15: {slope:.2f}')

    # ---------------------------------------------------------------- figure
    fig = plt.figure(figsize=(13.2, 13.0))
    gs = fig.add_gridspec(3, 3, hspace=0.3, wspace=0.3)
    ext = [0, 2 * np.pi, 0, 2 * np.pi]
    ticks = [0, np.pi, 2 * np.pi]
    labels = ['0', r'$\pi$', r'$2\pi$']

    def square(ax, bar=None, label=None):
        cax = make_axes_locatable(ax).append_axes('right', size='4%', pad=0.06)
        if bar is None:
            cax.set_visible(False)
        else:
            fig.colorbar(bar, cax=cax, label=label)
        ax.set_xticks(ticks, labels)
        ax.set_yticks(ticks, labels)
        ax.minorticks_off()
        ax.set_xlabel('$x$')
        ax.set_ylabel('$y$', labelpad=-2)

    for c, ts in enumerate(SNAPSHOTS):
        div, rho, _, _ = snaps[ts]
        ax = fig.add_subplot(gs[0, c])
        im = ax.imshow(div / div.std(), extent=ext, cmap=style.diverging, norm=Normalize(-4, 4),
                       interpolation='bilinear')
        ax.set_title(f'$t = {ts:g}$')
        square(ax, im if c == 2 else None, r'$\nabla\cdot\mathbf{u}\;/\;\sigma$')
        style.panel(ax, 'abc'[c])
        ax = fig.add_subplot(gs[1, c])
        im = ax.imshow(np.maximum(rho, 1e-2), extent=ext, cmap=style.heat, norm=LogNorm(1e-1, 1e2),
                       interpolation='nearest')
        square(ax, im if c == 2 else None, r'particle density $\rho/\bar\rho$')
        style.panel(ax, 'def'[c])

    # (g) energy spectra.
    ax = fig.add_subplot(gs[2, 0])
    shades = ['#a9bdd3', '#7f9cc0', '#5f82a8', '#2b4f7a', '#0b1f3a']
    for ts, col in zip(SPECTRA, shades):
        k, sp = spectra[ts]
        ax.loglog(k[1:], sp[1:], color=col, label=f'$t = {ts:g}$')
    kk = np.array([15.0, 110.0])
    ax.loglog(kk, 6e-2 * (kk / kk[0]) ** -2, color=style.RED, ls='--', lw=1)
    ax.text(45, 6e-2 * (45 / 15) ** -2 * 2.2, '$k^{-2}$', color=style.RED)
    ax.axvline(N // 3, color='#808080', lw=0.8, ls=':')
    ax.text(N // 3 * 0.92, 3e-1, 'dealiasing\ncutoff', ha='right', va='top', fontsize=9, color='#606060')
    ax.set_xlim(1, N // 2)
    ax.set_ylim(1e-14, 1)
    ax.set_xlabel('wavenumber $k$')
    ax.set_ylabel('$E(k)$')
    ax.legend(loc='lower left', fontsize=9)
    style.panel(ax, 'g')

    # (h) energy budget.
    ax = fig.add_subplot(gs[2, 1])
    ax.plot(tt, -dEdt, color='black', lw=1.4, label=r'$-\mathrm{d}E/\mathrm{d}t$')
    ax.plot(tt, diss, color=style.RED, lw=1.1, ls='--', label=r'$\nu\langle|\nabla\mathbf{u}|^2\rangle$')
    ax.plot(tt, conv, color=style.BLUE, lw=1.1, ls='-.',
            label=r'$\frac{1}{2}\langle(\nabla\cdot\mathbf{u})\,|\mathbf{u}|^2\rangle$')
    sub = slice(0, None, 12)
    ax.plot(tt[sub], (diss - conv)[sub], ls='none', marker='o', ms=3.5, mfc='none', color='black',
            label=r'$\nu\langle|\nabla\mathbf{u}|^2\rangle - \frac{1}{2}\langle(\nabla\cdot\mathbf{u})\,|\mathbf{u}|^2\rangle$')
    ax.set_xscale('log')
    ax.set_yscale('log')
    ax.set_xlim(5e-3, T_END)
    ax.set_ylim(3e-3, 60)
    ax.set_xlabel('$t$')
    ax.set_ylabel('rate')
    ax.legend(loc='upper left', fontsize=8.5, ncol=2, columnspacing=1.0, handlelength=1.8)
    axe = ax.inset_axes([0.1, 0.09, 0.3, 0.3])
    axe.loglog(tt[1:], E[1:], color='black', lw=1.1)
    axe.set_xlim(5e-3, T_END)
    axe.set_title('$E(t)$', fontsize=9, pad=2)
    axe.tick_params(labelsize=8)
    style.panel(ax, 'h')

    # (i) PDF of the divergence.
    ax = fig.add_subplot(gs[2, 2])
    bins = np.linspace(-14, 3, 86)
    mid = 0.5 * (bins[1:] + bins[:-1])
    for ts, col in zip(SNAPSHOTS, ['#a9bdd3', '#5f82a8', '#0b1f3a']):
        d = snaps[ts][0].ravel()
        hpdf, _ = np.histogram(d / d.std(), bins=bins, density=True)
        ok = hpdf > 0
        ax.semilogy(mid[ok], hpdf[ok], color=col, lw=1.2, label=f'$t = {ts:g}$ (skewness ${skews[ts]:.1f}$)')
    zz = np.linspace(-5, 5, 200)
    ax.semilogy(zz, np.exp(-zz**2 / 2) / np.sqrt(2 * np.pi), color=style.RED, ls='--', lw=1, label='Gaussian')
    ax.set_xlim(-14, 3)
    ax.set_ylim(1e-6, 3)
    ax.set_xlabel(r'$\nabla\cdot\mathbf{u}\;/\;\sigma$')
    ax.set_ylabel('probability density')
    ax.legend(loc='upper left', fontsize=8.5)
    style.panel(ax, 'i')

    out = ROOT / 'figures' / 'burgulence.png'
    fig.savefig(out)
    plt.close(fig)
    print(f'\nwrote {out.relative_to(ROOT)}')

    # ---------------------------------------------------------------- close-up
    # Particles themselves, in a quarter of the domain, at the three snapshot times.
    fig, axs = plt.subplots(1, 3, figsize=(13.2, 4.6))
    for c, ts in enumerate(SNAPSHOTS):
        _, _, px, py = snaps[ts]
        ax = axs[c]
        sel = (px < np.pi) & (py < np.pi)
        ax.scatter(px[sel], py[sel], s=0.5, color=style.BLUES[4], alpha=0.25, marker='.', linewidths=0,
                   rasterized=True)
        ax.set_xlim(0, np.pi)
        ax.set_ylim(0, np.pi)
        ax.set_aspect('equal')
        ax.set_xticks([0, np.pi / 2, np.pi], ['0', r'$\pi/2$', r'$\pi$'])
        ax.set_yticks([0, np.pi / 2, np.pi], ['0', r'$\pi/2$', r'$\pi$'])
        ax.minorticks_off()
        ax.set_xlabel('$x$')
        ax.set_ylabel('$y$', labelpad=4)
        ax.set_title(f'$t = {ts:g}$')
        style.panel(ax, 'abc'[c])
    out = ROOT / 'figures' / 'adhesion.png'
    fig.savefig(out, dpi=200)
    plt.close(fig)
    print(f'wrote {out.relative_to(ROOT)}')

    # --------------------------------------------------------------- animation
    fig, ax = plt.subplots(figsize=(4.8, 4.8))
    im = ax.imshow(np.maximum(frames[0][1], 1e-2), extent=ext, cmap=style.heat, norm=LogNorm(1e-1, 1e2),
                   interpolation='nearest')
    ax.set_xticks([])
    ax.set_yticks([])
    title = ax.set_title(r'adhesion model: particle density, $t = 0.00$')
    fig.tight_layout()

    def draw(i):
        tf, rho = frames[i]
        im.set_data(np.maximum(rho, 1e-2))
        title.set_text(rf'adhesion model: particle density, $t = {tf:.2f}$')
        return im, title

    seq = list(range(len(frames))) + [len(frames) - 1] * 15
    anim = FuncAnimation(fig, draw, frames=seq, blit=False)
    out = ROOT / 'figures' / 'adhesion.gif'
    anim.save(out, writer=PillowWriter(fps=15), dpi=80)
    print(f'wrote {out.relative_to(ROOT)} ({len(frames)} frames)')


if __name__ == '__main__':
    main()
