import numpy as np

from hmfkin.model import S, SPECIES, K_REF_TRUE, EA_TRUE, T_REF, batch_profile, cstr_cascade_outlet, rate_constants
from hmfkin import data, fit

C0 = np.array([0.1, 0, 0, 0, 0, 0])


def test_stoichiometry_conserves_carbon_ring():
    # every reaction converts one furan unit into one furan unit (or humin lump)
    assert np.allclose(S.sum(axis=0), 0)


def test_batch_mass_balance():
    C = batch_profile(np.linspace(0, 500, 20), 353.15, K_REF_TRUE, EA_TRUE, C0)
    assert np.allclose(C.sum(axis=1), 0.1, atol=1e-8)


def test_arrhenius_reference_point():
    assert np.allclose(rate_constants(T_REF, K_REF_TRUE, EA_TRUE), K_REF_TRUE)


def test_single_cstr_analytic_hmf():
    tau, T = 30.0, 353.15
    k = rate_constants(T, K_REF_TRUE, EA_TRUE)
    C = cstr_cascade_outlet(tau, 1, T, K_REF_TRUE, EA_TRUE, C0)
    k_hmf = k[0] + k[1] + k[5]
    assert np.isclose(C[0], 0.1 / (1 + k_hmf * tau))


def test_cascade_approaches_pfr():
    T, tau = 353.15, 120.0
    pfr = batch_profile(np.array([0, tau]), T, K_REF_TRUE, EA_TRUE, C0)[-1]
    cas = cstr_cascade_outlet(tau, 2000, T, K_REF_TRUE, EA_TRUE, C0)
    assert np.allclose(pfr, cas, atol=2e-4)


def test_fit_recovers_parameters_from_noise_free_data():
    rows = data.generate(rel_noise=0.0, abs_noise=0.0)
    res = fit.fit(rows, C0, np.full(6, 0.05), np.full(6, 60e3))
    # HUM is unmeasured but identifiable through the carbon balance
    assert np.allclose(res.k_ref, K_REF_TRUE, rtol=0.02)
    assert np.allclose(res.Ea, EA_TRUE, rtol=0.02)
