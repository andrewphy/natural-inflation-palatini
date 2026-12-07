import csv
from pathlib import Path

import numpy as np
import pytest

from natinf import COUPLINGS, Model, NoInflation

CASES = [(c, a, form) for c in COUPLINGS for a in (-0.05, 0.2) for form in ("metric", "palatini")]
F = 3.0


def phis(c, a):
    m = Model(c, a, F)
    return np.linspace(m.low + 0.5, m.high - 0.5, 9)


@pytest.mark.parametrize("c", COUPLINGS)
@pytest.mark.parametrize("a", (-0.05, 0.2))
def test_coupling_derivatives(c, a):
    k, p, h = COUPLINGS[c], phis(c, a), 1e-5
    assert np.allclose(k.dG(p, a, F), (k.G(p + h, a, F) - k.G(p - h, a, F)) / (2 * h), atol=1e-7)
    assert np.allclose(k.d2G(p, a, F), (k.dG(p + h, a, F) - k.dG(p - h, a, F)) / (2 * h), atol=1e-7)


@pytest.mark.parametrize("c,a,form", CASES)
def test_epsilon_matches_paper(c, a, form):
    """Eqs. (A.7)-(A.10) and (4.18), typed independently of the code."""
    m, p = Model(c, a, F, form), phis(c, a)
    x, K = p / F, m.K(p)
    t = np.tan(x / 2) / F
    cos, sin = np.cos(x), np.sin(x)
    expected = {
        "A": lambda: np.tan(x / 2)**2 * ((1 - a * (1 + cos)) / (1 + a * (1 + cos)))**2 / (2 * F**2 * K),
        "B": lambda: ((sin * (1 + a * sin) + 2 * a * (1 + cos) * cos)
                      / ((1 + cos) * (1 + a * sin)))**2 / (2 * F**2 * K),
        "C": lambda: (t + 2 * a / (1 + a * p))**2 / (2 * K),
        "D": lambda: (t + 4 * a * p / (1 + a * p**2))**2 / (2 * K),
        "E": lambda: (t - 4 * a / (p * (p**2 + a)))**2 / (2 * K),
    }[c]()
    assert np.allclose(m.epsilon(p), expected, rtol=1e-10)


@pytest.mark.parametrize("c", COUPLINGS)
@pytest.mark.parametrize("a", (-0.05, 0.2))
def test_J_matches_table_1(c, a):
    p = phis(c, a)
    J = Model(c, a, F).K(p) / Model(c, a, F, "palatini").K(p) - 1
    G = COUPLINGS[c].G(p, a, F)
    expected = {
        "A": 3 * a**2 * np.sin(p / F)**2 / (2 * F**2 * G),
        "B": 3 * a**2 * np.cos(p / F)**2 / (2 * F**2 * G),
        "C": 3 * a**2 / (2 * G),
        "D": 6 * a**2 * p**2 / G,
        "E": 6 * a**2 / (p**6 * G),
    }[c]
    assert np.allclose(J, expected, rtol=1e-8, atol=1e-14)


@pytest.mark.parametrize("c,a,form", CASES)
def test_eta_finite_differences_vs_closed_form(c, a, form):
    m, p = Model(c, a, F, form), phis(c, a)
    assert np.allclose(m.eta_fd(p), m.eta(p), rtol=1e-4, atol=1e-5)


@pytest.mark.parametrize("c", "ABCDE")
def test_alpha_zero_is_minimal_natural_inflation(c):
    """For alpha = 0: cos(phi_*/2f)-type closed form of minimally coupled Natural Inflation."""
    f, N = 10.0, 60
    s2 = 2 * f**2 / (1 + 2 * f**2) * np.exp(-N / f**2)     # sin^2(phi_*/2f)
    eps = s2 / (1 - s2) / (2 * f**2)
    eta = (2 * s2 - 1) / (1 - s2) / (2 * f**2)
    for form in ("metric", "palatini"):
        ns, r = Model(c, 0.0, f, form).observables(N, "analytic")
        assert r == pytest.approx(16 * eps, rel=1e-6)
        assert ns == pytest.approx(1 - 6 * eps + 2 * eta, abs=1e-8)


def test_efolds_are_recovered():
    m = Model("B", -0.1, 5.0)
    start, end = m.trajectory()
    assert m.efolds(m.phi_star(60), start, end) == pytest.approx(60, abs=1e-6)


def test_unphysical_domain_is_rejected():
    with pytest.raises(NoInflation):
        Model("C", -0.1, 5.0).observables(60)   # gamma^2 = 0 at phi = 10 < 5 pi


with open(Path(__file__).with_name("reference.csv")) as fh:
    REF = list(csv.DictReader(fh))


@pytest.mark.parametrize("coupling", "ABCDE")
def test_reproduces_original_data(coupling):
    """Values computed with the code originally used for the paper."""
    rows = [r for r in REF if r["coupling"] == coupling]
    assert rows
    for row in rows:
        m = Model(coupling, float(row["alpha"]), float(row["f"]), row["formalism"])
        for eta in ("fd", "analytic"):
            ns, r = m.observables(int(row["N"]), eta)
            assert ns == pytest.approx(float(row["ns"]), abs=1e-5), row
            assert r == pytest.approx(float(row["r"]), abs=1e-5), row
