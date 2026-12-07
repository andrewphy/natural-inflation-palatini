"""Slow-roll observables (n_s, r) for a single parameter point.

Implements Appendix A of the paper, in units M_pl = 1. Lambda drops out of
every observable, so U is returned in units of Lambda^4.
"""
import numpy as np
from scipy.integrate import cumulative_trapezoid, quad
from scipy.optimize import brentq

from .couplings import COUPLINGS

DELTA = 1e-2        # distance kept from phi = f*pi and from gamma^2 = 0
N_GRID = 100_000    # grid for the finite-difference eta
N_SEARCH = 20_000   # grid used to bracket roots
OFFSET = 1e-10      # closest approach to the start of the inflationary branch


class NoInflation(ValueError):
    """The parameter point does not give (enough) slow-roll inflation."""


class Model:
    def __init__(self, coupling, alpha, f, formalism="metric"):
        if formalism not in ("metric", "palatini"):
            raise ValueError("formalism must be 'metric' or 'palatini'")
        self.c = COUPLINGS[coupling]
        self.alpha, self.f, self.formalism = alpha, f, formalism
        self.low = self.c.phi_low(alpha)
        self.high = min(self.c.phi_crit(alpha), np.pi * f) - DELTA

    # ---- background functions ------------------------------------------
    def _G(self, phi):
        args = (phi, self.alpha, self.f)
        return self.c.G(*args), self.c.dG(*args), self.c.d2G(*args)

    def U(self, phi):
        """Einstein-frame potential U / Lambda^4 = (1 + cos(phi/f)) / gamma^4."""
        return (1 + np.cos(phi / self.f)) / self._G(phi)[0]**2

    def K(self, phi):
        """Kinetic factor: 1/gamma^2 [+ 6 gamma'^2 / gamma^2 if metric] (Eq. A.1)."""
        G, dG, _ = self._G(phi)
        return 1 / G + (1.5 * (dG / G)**2 if self.formalism == "metric" else 0.0)

    def _dK(self, phi):
        G, dG, d2G = self._G(phi)
        out = -dG / G**2
        if self.formalism == "metric":
            out = out + 3 * dG * (d2G / G**2 - dG**2 / G**3)
        return out

    def dlnU(self, phi):
        """U_phi / U."""
        G, dG, _ = self._G(phi)
        return -np.tan(phi / (2 * self.f)) / self.f - 2 * dG / G

    def chi(self, phi):
        """Canonical field on a grid, with chi(phi[0]) = 0 (plots only)."""
        return cumulative_trapezoid(np.sqrt(self.K(phi)), phi, initial=0)

    # ---- slow roll -----------------------------------------------------
    def epsilon(self, phi):
        return self.dlnU(phi)**2 / (2 * self.K(phi))

    def eta(self, phi):
        """Closed-form eta."""
        G, dG, d2G = self._G(phi)
        L, K = self.dlnU(phi), self.K(phi)
        dL = (-1 / (2 * self.f**2 * np.cos(phi / (2 * self.f))**2)
              - 2 * (d2G / G - (dG / G)**2))
        return (dL + L**2) / K - self._dK(phi) * L / (2 * K**2)

    def eta_fd(self, phi, n_grid=N_GRID):
        """eta from centred differences of U and K on a grid, interpolated (Eq. A.2)."""
        g = np.linspace(self.low, self.high, n_grid)
        h = g[1] - g[0]
        U, K = self.U(g), self.K(g)
        Um, Km = U[1:-1], K[1:-1]
        dU = (U[2:] - U[:-2]) / (2 * h)
        dK = (K[2:] - K[:-2]) / (2 * h)
        d2U = (U[2:] - 2 * Um + U[:-2]) / h**2
        return np.interp(phi, g[1:-1], (d2U / Km - dK * dU / (2 * Km**2)) / Um)

    # ---- inflationary trajectory ---------------------------------------
    def trajectory(self):
        """(phi_0, phi_end): start and end of the branch rolling towards f*pi.

        phi_0 is the maximum of U if there is one inside the domain, otherwise
        the lower edge of the domain. phi_end is the first crossing of
        epsilon = 1 from below. Starting at the maximum is what discards the
        spurious epsilon = 1 roots discussed in Appendix A.6.
        """
        if np.pi * self.f > self.c.phi_crit(self.alpha):
            raise NoInflation("gamma^2 vanishes before the minimum of V")
        if self.high <= self.low:
            raise NoInflation("empty field domain")
        g = np.linspace(self.low, self.high, N_SEARCH)
        L = self.dlnU(g)
        tops = np.flatnonzero((L[:-1] > 0) & (L[1:] <= 0))
        start = brentq(self.dlnU, g[tops[-1]], g[tops[-1] + 1], xtol=1e-14) if tops.size else self.low

        g = np.linspace(start, self.high, N_SEARCH)
        eps = self.epsilon(g)
        up = np.flatnonzero((eps[:-1] < 1) & (eps[1:] >= 1))
        if not up.size:
            raise NoInflation("epsilon never grows through 1")
        i = up[0]
        end = brentq(lambda p: self.epsilon(p) - 1, g[i], g[i + 1])

        if not tops.size and eps[0] >= 1:   # fast roll at the edge (E, alpha < 0)
            j = np.flatnonzero(eps[:i + 1] < 1)[0]
            start = brentq(lambda p: self.epsilon(p) - 1, g[j - 1], g[j])
        return start, end

    def efolds(self, phi, start, end):
        """Number of e-folds between phi and end (Eq. A.3).

        Integrated in t = ln(phi - start), which removes the logarithmic
        divergence at a hilltop.
        """
        def integrand(t):
            d = np.exp(t)
            p = start + d
            return d * self.K(p) / abs(self.dlnU(p))
        return quad(integrand, np.log(phi - start), np.log(end - start), limit=500)[0]

    def phi_star(self, N):
        """Field value N e-folds before the end of inflation."""
        start, end = self.trajectory()
        t_hi, t_min = np.log((end - start) * (1 - 1e-9)), np.log(OFFSET * max(1.0, start))

        def g(t):
            return self.efolds(start + np.exp(t), start, end) - N

        # Bracket the root walking back from the end of inflation, so that the
        # ill-conditioned neighbourhood of the maximum is visited only if needed.
        t_lo = t_hi
        while True:
            if t_lo <= t_min:
                raise NoInflation(f"fewer than {N} e-folds available")
            t_hi, t_lo = t_lo, max(t_lo - 0.5, t_min)
            if g(t_lo) > 0:
                break
        return start + np.exp(brentq(g, t_lo, t_hi, xtol=1e-12, rtol=1e-12))

    def observables(self, N, eta="fd"):
        """(n_s, r) at N e-folds. eta: 'fd' (paper, Eq. A.2) or 'analytic'."""
        p = self.phi_star(N)
        e = self.epsilon(p)
        h = self.eta_fd(p) if eta == "fd" else self.eta(p)
        return 1 - 6 * e + 2 * h, 16 * e
