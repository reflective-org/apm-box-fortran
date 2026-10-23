import ctypes as ct
from dataclasses import replace
import hashlib
import json

import numpy as np
import pytest

from les.cases.apm_intercomparison import initial_number
from les.config.apm_intercomparison import CONDITIONS, ROOT


def budget(apm, state):
    return state.acid_cm3 + state.volume_cm3_cm3.sum() / apm.molecular_volume_cm3


def test_pinned_upstream_sources():
    provenance = json.loads((ROOT / "inputs/apm-source.json").read_text())
    for filename, checksum in provenance["unchanged_files"].items():
        assert hashlib.sha256((ROOT / filename).read_bytes()).hexdigest() == checksum


def test_disabled_processes_are_identity(apm):
    n = initial_number(apm)
    result = apm.step(apm.state(n, 1e7), 100.0, processes=())
    np.testing.assert_array_equal(result.number_cm3, n)
    assert result.acid_cm3 == 1e7
    assert result.nucleated_cm3 == result.condensed_molecules_cm3 == 0


@pytest.mark.parametrize("process", ["coagulation", "condensation"])
@pytest.mark.parametrize("temperature,pressure,growth", [(220., 20000., 1.), (278., 101325., 1.), (300., 80000., 1.5)])
def test_matches_original_fortran(apm, reference, process, temperature, pressure, growth):
    n = initial_number(apm)
    conditions = replace(CONDITIONS, temperature_k=temperature, pressure_pa=pressure, wet_growth_factor=growth)
    result = apm.step(apm.state(n, 1e7), 1., conditions, (process,))
    original = n.copy()
    volume = original * apm.volume_cm3
    acid = ct.c_double(1e7)
    reference.reference_process(original, volume, ct.byref(acid), 1., temperature, pressure, growth,
                                1 if process == "coagulation" else 2)
    np.testing.assert_allclose(result.number_cm3, original, rtol=2e-14, atol=1e-28)
    np.testing.assert_allclose(result.volume_cm3_cm3, volume, rtol=2e-14, atol=1e-40)
    assert result.acid_cm3 == pytest.approx(acid.value, rel=2e-14)


def test_coagulation_conserves_mass_and_reduces_number(apm):
    n = initial_number(apm)
    original_mass, original_number = n @ apm.volume_cm3, n.sum()
    state = apm.state(n, 0.)
    for _ in range(100):
        result = apm.step(state, 1., processes=("coagulation",))
        assert np.isfinite(result.number_cm3).all()
        assert np.all(result.number_cm3 >= 0.)
        assert result.number_cm3.sum() <= n.sum()
        n = result.number_cm3
        state = result
    assert n.sum() < original_number
    assert state.volume_cm3_cm3.sum() == pytest.approx(original_mass, rel=2e-12)
    assert result.acid_cm3 == 0.


def test_monodisperse_coagulation_initial_number_loss(apm):
    n = np.zeros(40)
    n[15] = 1000.
    kernel = apm.kernel()
    np.testing.assert_array_equal(kernel, kernel.T)
    assert np.all(kernel > 0.)
    h = 0.01
    result = apm.step(apm.state(n, 0.), h, processes=("coagulation",))
    expected_loss_rate = .5 * kernel[15, 15] * n[15] ** 2
    assert (n.sum() - result.number_cm3.sum()) / h == pytest.approx(expected_loss_rate, rel=1e-4)


def test_condensation_conserves_gas_plus_particle_mass(apm):
    n = np.zeros(40)
    n[15] = 1000.
    acid = 1e8
    state = apm.state(n, acid)
    initial = budget(apm, state)
    initial_number, initial_volume = n.sum(), n @ apm.volume_cm3
    for _ in range(200):
        result = apm.step(state, 1., processes=("condensation",))
        assert 0. <= result.acid_cm3 < acid
        assert result.condensed_molecules_cm3 == pytest.approx(acid-result.acid_cm3, rel=1e-9)
        n, acid = result.number_cm3, result.acid_cm3
        state = result
    assert state.volume_cm3_cm3.sum() > initial_volume
    assert n.sum() == pytest.approx(initial_number, rel=1e-12)
    assert budget(apm, state) == pytest.approx(initial, rel=2e-12)


@pytest.mark.parametrize("mechanism", ["BHN", "BIMN", "THN", "TIMN"])
def test_nucleation_rate_selection_and_first_bin_budget(apm, mechanism):
    n = np.zeros(40)
    acid, dt = 1e7, 1e-5
    rates = apm.rates(acid, 0.)
    assert np.isfinite(list(rates.values())).all()
    assert min(rates.values()) > 0.
    result = apm.step(apm.state(n, acid), dt, processes=("nucleation",), mechanism=mechanism)
    assert result.nucleated_cm3 == pytest.approx(rates[mechanism] * dt, rel=1e-12)
    assert result.number_cm3[0] == result.nucleated_cm3
    assert np.count_nonzero(result.number_cm3[1:]) == 0
    assert budget(apm, result) == pytest.approx(acid, rel=2e-15)


def test_nucleation_subcycles_before_exhausting_vapor(apm):
    c = replace(CONDITIONS, temperature_k=220., ammonia_cm3=1e10)
    n = np.zeros(40)
    acid = 1e8
    result = apm.step(apm.state(n, acid), 60., c, ("nucleation",))
    assert result.nucleated_cm3 > 500.
    assert np.all(result.number_cm3 >= 0.) and result.acid_cm3 >= 0.
    assert budget(apm, result) == pytest.approx(acid, rel=2e-12)


def test_empty_and_low_vapor_boxes(apm):
    for acid in (0., 1e3, 5e5):
        result = apm.step(apm.state(np.zeros(40), acid), 10.)
        assert result.acid_cm3 == acid
        assert np.count_nonzero(result.number_cm3) == 0
        assert all(rate == 0. for rate in apm.rates(acid, 0.).values())


def test_source_budget_and_coupled_processes(apm):
    n = initial_number(apm)
    acid = 1e7
    state = apm.state(n, acid)
    initial = budget(apm, state)
    c = replace(CONDITIONS, acid_production_cm3_s=1e4)
    for _ in range(100):
        result = apm.step(state, 1., c)
        n, acid = result.number_cm3, result.acid_cm3
        state = result
        assert np.all(n >= 0.) and acid >= 0.
    assert budget(apm, state) == pytest.approx(initial + 1e6, rel=2e-12)


@pytest.mark.parametrize("process", ["coagulation", "condensation", "nucleation", "all"])
def test_time_step_refinement(apm, process):
    conditions = replace(CONDITIONS, temperature_k=250.)
    processes = ("coagulation", "condensation", "nucleation") if process == "all" else (process,)
    states = []
    for dt in (4., 2., 1., .5):
        state = apm.state(initial_number(apm), 1e8)
        for _ in range(round(40. / dt)):
            result = apm.step(state, dt, conditions, processes)
            state = result
        states.append(np.r_[state.number_cm3, state.acid_cm3 / 1e5])
    errors = [np.linalg.norm(state - states[-1]) for state in states[:-1]]
    assert errors[2] < errors[1] < errors[0], errors


@pytest.mark.parametrize("condition", [{"rh_percent": 0.}, {"temperature_k": float("nan")},
                                      {"pressure_pa": 0.}, {"wet_growth_factor": .9}])
def test_invalid_conditions_raise(apm, condition):
    with pytest.raises(ValueError):
        apm.step(apm.state(initial_number(apm), 1e7), 1., replace(CONDITIONS, **condition))
