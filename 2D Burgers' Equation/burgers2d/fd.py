"""Finite differences for the viscous 2D Burgers equations

    u_t + u u_x + v u_y = nu (u_xx + u_yy),
    v_t + u v_x + v v_y = nu (v_xx + v_yy),

on a uniform grid. Fields are arrays indexed [j, i] = (y, x).

The convective terms are discretized in the non-conservative form above,
upwinded by the sign of the advecting velocity at each node:

    u q_x  ~  u * (D^- q  if u > 0  else  D^+ q),

with one-sided derivatives D^-, D^+ from one of

    'upwind1'   first-order one-sided differences (the classical scheme);
    'central2'  second-order central differences (no upwinding);
    'weno5'     fifth-order WENO reconstruction of the one-sided derivatives
                (Jiang and Peng, 2000), which is high order where the solution
                is smooth and falls back smoothly towards the least oscillatory
                stencil at steep fronts.

The viscous terms use the second-order five-point Laplacian, or the
fourth-order one with 'weno5'. Time integration is the three-stage strong
stability preserving Runge-Kutta method of Shu and Osher.

Boundary conditions are imposed through ghost nodes: 'periodic' wraps the
array (the grid then excludes the right and top end points); a number means
a constant Dirichlet value on the boundary nodes and in the ghost nodes beyond.
"""

from dataclasses import dataclass

import numpy as np

NG = 3  # ghost layers, enough for WENO5


def pad(q, bc):
    if bc == 'periodic':
        return np.pad(q, NG, mode='wrap')
    return np.pad(q, NG, mode='constant', constant_values=bc)


def _shift(qp, axis, s):
    """View of the padded array qp shifted by s nodes along axis, cropped to the interior."""
    n = qp.shape[axis] - 2 * NG
    sl = [slice(NG, qp.shape[0] - NG), slice(NG, qp.shape[1] - NG)]
    sl[axis] = slice(NG + s, NG + s + n)
    return qp[tuple(sl)]


def _weno5(v1, v2, v3, v4, v5):
    """Jiang-Peng WENO5 combination of five consecutive one-sided differences."""
    eps = 1e-6
    p1 = v1 / 3 - 7 * v2 / 6 + 11 * v3 / 6
    p2 = -v2 / 6 + 5 * v3 / 6 + v4 / 3
    p3 = v3 / 3 + 5 * v4 / 6 - v5 / 6
    s1 = 13 / 12 * (v1 - 2 * v2 + v3) ** 2 + 0.25 * (v1 - 4 * v2 + 3 * v3) ** 2
    s2 = 13 / 12 * (v2 - 2 * v3 + v4) ** 2 + 0.25 * (v2 - v4) ** 2
    s3 = 13 / 12 * (v3 - 2 * v4 + v5) ** 2 + 0.25 * (3 * v3 - 4 * v4 + v5) ** 2
    a1 = 0.1 / (eps + s1) ** 2
    a2 = 0.6 / (eps + s2) ** 2
    a3 = 0.3 / (eps + s3) ** 2
    return (a1 * p1 + a2 * p2 + a3 * p3) / (a1 + a2 + a3)


def one_sided(qp, axis, h, scheme):
    """(D^- q, D^+ q) at the interior nodes of the padded array qp."""
    if scheme == 'upwind1':
        q0 = _shift(qp, axis, 0)
        return (q0 - _shift(qp, axis, -1)) / h, (_shift(qp, axis, 1) - q0) / h
    if scheme == 'central2':
        d = (_shift(qp, axis, 1) - _shift(qp, axis, -1)) / (2 * h)
        return d, d
    if scheme == 'weno5':
        # d[k] = (q_k - q_{k-1}) / h for k = i-2 ... i+3.
        d = {k: (_shift(qp, axis, k) - _shift(qp, axis, k - 1)) / h for k in range(-2, 4)}
        minus = _weno5(d[-2], d[-1], d[0], d[1], d[2])
        plus = _weno5(d[3], d[2], d[1], d[0], d[-1])
        return minus, plus
    raise ValueError(f'unknown scheme {scheme!r}')


def laplacian(qp, h, order):
    out = 0.0
    for axis in (0, 1):
        q0 = _shift(qp, axis, 0)
        if order == 2:
            out = out + (_shift(qp, axis, 1) - 2 * q0 + _shift(qp, axis, -1)) / h**2
        else:
            out = out + (-_shift(qp, axis, 2) + 16 * _shift(qp, axis, 1) - 30 * q0
                         + 16 * _shift(qp, axis, -1) - _shift(qp, axis, -2)) / (12 * h**2)
    return out


@dataclass
class Burgers2D:
    """Semi-discrete Burgers system on a square grid with spacing h."""
    h: float
    nu: float
    scheme: str = 'weno5'
    bc: object = 'periodic'

    @property
    def lap_order(self):
        return 4 if self.scheme == 'weno5' else 2

    def rhs(self, u, v):
        up, vp = pad(u, self.bc), pad(v, self.bc)
        out = []
        for qp in (up, vp):
            dxm, dxp = one_sided(qp, 1, self.h, self.scheme)
            dym, dyp = one_sided(qp, 0, self.h, self.scheme)
            conv = u * np.where(u > 0, dxm, dxp) + v * np.where(v > 0, dym, dyp)
            out.append(-conv + self.nu * laplacian(qp, self.h, self.lap_order))
        if self.bc != 'periodic':
            for r in out:  # boundary nodes keep their Dirichlet value
                r[0, :] = r[-1, :] = r[:, 0] = r[:, -1] = 0.0
        return out

    def stable_dt(self, u, v, cfl=0.4):
        speed = np.max(np.abs(u)) + np.max(np.abs(v))
        dt_conv = cfl * self.h / max(speed, 1e-12)
        # RK3 is stable on the negative real axis up to about 2.5; the
        # Laplacian's largest eigenvalue is 8/h^2 (2nd order) or 32/(3h^2).
        lam = (8.0 if self.lap_order == 2 else 32.0 / 3.0) * self.nu / self.h**2
        dt_diff = 0.8 * 2.5 / lam if self.nu > 0 else np.inf
        return min(dt_conv, dt_diff)

    def step(self, u, v, dt):
        """One SSP-RK3 step."""
        k1u, k1v = self.rhs(u, v)
        u1, v1 = u + dt * k1u, v + dt * k1v
        k2u, k2v = self.rhs(u1, v1)
        u2, v2 = 0.75 * u + 0.25 * (u1 + dt * k2u), 0.75 * v + 0.25 * (v1 + dt * k2v)
        k3u, k3v = self.rhs(u2, v2)
        return (u / 3 + 2 / 3 * (u2 + dt * k3u), v / 3 + 2 / 3 * (v2 + dt * k3v))

    def advance(self, u, v, t0, t1, callback=None, cfl=0.4):
        """Integrates from t0 to exactly t1; callback(t, u, v) after every step."""
        t = t0
        steps = 0
        while t < t1 - 1e-14:
            dt = min(self.stable_dt(u, v, cfl), t1 - t)
            u, v = self.step(u, v, dt)
            t += dt
            steps += 1
            if callback is not None:
                callback(t, u, v)
        return u, v, steps


def weno5_flux_divergence(qp, axis, h, alpha):
    """d/dx of f(q) = q^2/2 along axis, conservative finite-difference WENO5.

    Lax-Friedrichs splitting f = f+ + f-, f+- = (f +- alpha q)/2 with
    alpha >= max |f'(q)|; f+ is reconstructed at the cell faces i+1/2 from the
    left-biased stencil and f- from the right-biased one (Shu and Osher, 1989;
    Jiang and Shu, 1996). The face fluxes telescope, so discrete conservation,
    and with it the Rankine-Hugoniot shock speed, holds exactly.
    """
    f = 0.5 * qp * qp
    fp = 0.5 * (f + alpha * qp)
    fm = 0.5 * (f - alpha * qp)
    # Faces i+1/2 for i = -1 ... n-1 (n+1 faces): shift k picks node i+k, i from -1.
    n = qp.shape[axis] - 2 * NG

    def node(a, k):
        sl = [slice(NG, qp.shape[0] - NG), slice(NG, qp.shape[1] - NG)]
        sl[axis] = slice(NG - 1 + k, NG - 1 + k + n + 1)
        return a[tuple(sl)]

    face = (_weno5(node(fp, -2), node(fp, -1), node(fp, 0), node(fp, 1), node(fp, 2))
            + _weno5(node(fm, 3), node(fm, 2), node(fm, 1), node(fm, 0), node(fm, -1)))
    hi = [slice(None), slice(None)]
    lo = [slice(None), slice(None)]
    hi[axis] = slice(1, None)
    lo[axis] = slice(0, -1)
    return (face[tuple(hi)] - face[tuple(lo)]) / h


@dataclass
class ScalarBurgers2D:
    """q_t + (q^2/2)_x + (q^2/2)_y = nu Laplace(q) in conservation form.

    This is the equation each of u and v obeys when u = v, written so that
    the scheme conserves q exactly: conservative WENO5 for the fluxes, the
    fourth-order Laplacian, SSP-RK3 in time.
    """
    h: float
    nu: float
    bc: object = 'periodic'

    def rhs(self, q):
        qp = pad(q, self.bc)
        alpha = np.max(np.abs(qp))
        r = (-weno5_flux_divergence(qp, 1, self.h, alpha) - weno5_flux_divergence(qp, 0, self.h, alpha)
             + self.nu * laplacian(qp, self.h, 4))
        if self.bc != 'periodic':
            r[0, :] = r[-1, :] = r[:, 0] = r[:, -1] = 0.0
        return r

    def stable_dt(self, q, cfl=0.4):
        dt_conv = cfl * self.h / max(2 * np.max(np.abs(q)), 1e-12)
        dt_diff = 0.8 * 2.5 / (32.0 / 3.0 * self.nu / self.h**2) if self.nu > 0 else np.inf
        return min(dt_conv, dt_diff)

    def advance(self, q, t0, t1, callback=None, cfl=0.4):
        t, steps = t0, 0
        while t < t1 - 1e-14:
            dt = min(self.stable_dt(q, cfl), t1 - t)
            q1 = q + dt * self.rhs(q)
            q2 = 0.75 * q + 0.25 * (q1 + dt * self.rhs(q1))
            q = q / 3 + 2 / 3 * (q2 + dt * self.rhs(q2))
            t += dt
            steps += 1
            if callback is not None:
                callback(t, q)
        return q, steps
