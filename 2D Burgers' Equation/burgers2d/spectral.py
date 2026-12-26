"""Pseudo-spectral solver for irrotational 2D Burgers flow on [0, 2 pi)^2.

For u = grad Phi the Burgers equations are equivalent to the single scalar
equation for the potential

    Phi_t + |grad Phi|^2 / 2 = nu Laplace(Phi)

(the deterministic Kardar-Parisi-Zhang equation with height h = -Phi). It is
solved in Fourier space: derivatives are exact multiplications by i k, the
quadratic term is formed on the grid with the 2/3 rule against aliasing, and
time integration is the integrating-factor fourth-order Runge-Kutta method, in
which viscous decay is integrated exactly and only the nonlinear term is
explicit. One step costs twelve real FFTs.
"""

import numpy as np


class PotentialBurgers:
    def __init__(self, n, nu):
        self.n = n
        self.nu = nu
        self.h = 2 * np.pi / n
        k = np.fft.fftfreq(n, 1.0 / n)
        kr = np.fft.rfftfreq(n, 1.0 / n)
        self.kx, self.ky = np.meshgrid(kr, k)  # rfft2 layout: axis 1 is x (half spectrum)
        self.k2 = self.kx**2 + self.ky**2
        kmax = n // 3
        self.dealias = (np.abs(self.kx) <= kmax) & (np.abs(self.ky) <= kmax)

    # Transforms between the potential and grid fields.
    def velocity(self, phat):
        u = np.fft.irfft2(1j * self.kx * phat, s=(self.n, self.n))
        v = np.fft.irfft2(1j * self.ky * phat, s=(self.n, self.n))
        return u, v

    def divergence(self, phat):
        return np.fft.irfft2(-self.k2 * phat, s=(self.n, self.n))

    def nonlinear(self, phat):
        u, v = self.velocity(phat)
        nl = -0.5 * np.fft.rfft2(u * u + v * v)
        nl *= self.dealias
        nl[0, 0] = 0.0  # the mean of Phi does not affect the velocity
        return nl

    def step(self, phat, dt):
        e = np.exp(-self.nu * self.k2 * dt)
        eh = np.exp(-self.nu * self.k2 * dt / 2)
        k1 = self.nonlinear(phat)
        k2 = self.nonlinear(eh * (phat + dt / 2 * k1))
        k3 = self.nonlinear(eh * phat + dt / 2 * k2)
        k4 = self.nonlinear(e * phat + dt * eh * k3)
        return e * phat + dt / 6 * (e * k1 + 2 * eh * (k2 + k3) + k4)

    # Diagnostics.
    def _weights(self, phat):
        """Multiplicities of the rfft2 half spectrum in Parseval sums."""
        w = np.full(phat.shape, 2.0)
        w[:, 0] = 1.0
        if self.n % 2 == 0:
            w[:, -1] = 1.0
        return w

    def energy(self, phat):
        """(1/2) <|u|^2>, from the spectrum by Parseval."""
        return 0.5 * np.sum(self._weights(phat) * self.k2 * np.abs(phat) ** 2) / self.n**4

    def budget(self, phat):
        """Terms of dE/dt = (1/2) <(div u) |u|^2> - nu <|grad u|^2>.

        Burgers flow is compressible, so the convective term does not conserve
        energy even before shocks form: expanding regions gain it and
        compressed ones lose it.
        """
        u, v = self.velocity(phat)
        div = self.divergence(phat)
        conv = 0.5 * np.mean(div * (u * u + v * v))
        # <|grad u|^2> = sum over modes of |k|^4 |Phi_k|^2 (Parseval).
        grad2 = np.sum(self._weights(phat) * self.k2**2 * np.abs(phat) ** 2) / self.n**4
        return conv, self.nu * grad2

    def spectrum(self, phat):
        """Shell-averaged energy spectrum E(k), sum_k E(k) = (1/2) <|u|^2>."""
        e = 0.5 * self._weights(phat) * self.k2 * np.abs(phat) ** 2 / self.n**4
        shell = np.rint(np.sqrt(self.k2)).astype(int)
        kmax = self.n // 2
        spec = np.bincount(shell.ravel(), weights=e.ravel(), minlength=kmax + 1)[:kmax + 1]
        return np.arange(kmax + 1), spec

    def random_potential(self, k0, rng, urms=1.0):
        """Gaussian random potential with energy spectrum E(k) ~ k^4 exp(-2 (k/k0)^2)."""
        k = np.sqrt(self.k2)
        amp = np.zeros_like(k)
        nz = k > 0
        # E(k) ~ 2 pi k |k|^2 |Phi_k|^2 in two dimensions.
        amp[nz] = np.sqrt(k[nz] ** 4 * np.exp(-2 * (k[nz] / k0) ** 2) / (2 * np.pi * k[nz] ** 3))
        phase = np.exp(2j * np.pi * rng.random(k.shape))
        phat = amp * phase * self.dealias
        phat[0, 0] = 0.0
        # Make the field exactly the transform of a real array, then normalize.
        phat = np.fft.rfft2(np.fft.irfft2(phat, s=(self.n, self.n)))
        u, v = self.velocity(phat)
        return phat * urms / np.sqrt(np.mean(u * u + v * v))
