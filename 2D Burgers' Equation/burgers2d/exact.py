"""Exact solutions of the viscous 2D Burgers equations by the Cole-Hopf transform.

If the velocity is a gradient, u = grad Phi, the two Burgers equations reduce
to one equation for the potential,

    Phi_t + |grad Phi|^2 / 2 = nu Laplace(Phi),

and the substitution Phi = -2 nu log(theta) turns this into the heat equation
theta_t = nu Laplace(theta). An irrotational initial velocity u_0 = grad Phi_0
therefore evolves as

    theta_0 = exp(-Phi_0 / (2 nu)),     theta(t) = heat flow of theta_0,
    u = -2 nu theta_x / theta,          v = -2 nu theta_y / theta.

On the periodic square [0, 2 pi)^2 the heat flow is diagonal in Fourier space,
theta_hat_k(t) = exp(-nu |k|^2 t) theta_hat_k(0), so the exact solution at any
time costs three FFTs. theta_0 is an entire function, its Fourier coefficients
decay faster than exponentially, and a modest grid resolves it to rounding
error. The one limitation is dynamic range: theta_0 spans
exp(range(Phi_0) / (2 nu)), so the relative accuracy is about 1e-16 times that
ratio, which is excellent for nu >= 0.05 with O(1) data.
"""

import numpy as np


class ColeHopf:
    def __init__(self, phi0, nu, m=1024):
        """phi0(X, Y): initial potential, 2 pi-periodic. m: reference grid size."""
        self.nu = nu
        self.m = m
        x = 2 * np.pi * np.arange(m) / m
        X, Y = np.meshgrid(x, x)
        p = phi0(X, Y)
        theta0 = np.exp(-(p - p.min()) / (2 * nu))
        self.hat0 = np.fft.fft2(theta0)
        k = np.fft.fftfreq(m, 1.0 / m)
        self.kx, self.ky = np.meshgrid(k, k)
        self.dynamic_range = theta0.max() / theta0.min()

    def velocity(self, t, n=None):
        """(u, v) at time t on the n-by-n periodic grid (n must divide m)."""
        h = self.hat0 * np.exp(-self.nu * (self.kx**2 + self.ky**2) * t)
        theta = np.fft.ifft2(h).real
        tx = np.fft.ifft2(1j * self.kx * h).real
        ty = np.fft.ifft2(1j * self.ky * h).real
        u = -2 * self.nu * tx / theta
        v = -2 * self.nu * ty / theta
        if n is None or n == self.m:
            return u, v
        if self.m % n:
            raise ValueError('n must divide the reference grid size')
        s = self.m // n
        return u[::s, ::s], v[::s, ::s]
