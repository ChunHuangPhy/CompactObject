"""Run the real sampling engines on a small, analytically known posterior."""

from multiprocessing.pool import ThreadPool

import numpy as np
import pytest

from InferenceWorkflow import BayesianSampler as sampling


def normal_prior(cube):
    return -3 + 6 * cube


def normal_loglike(theta):
    return -0.5 * ((theta[0] - .4) / .3)**2


def _check_posterior(samples):
    assert samples.ndim == 2 and samples.shape[1] == 1
    assert np.all(np.isfinite(samples))
    assert np.all(np.abs(samples) <= 3)
    assert np.mean(samples[:, 0]) == pytest.approx(.4, abs=.2)
    assert np.std(samples[:, 0]) == pytest.approx(.3, abs=.15)


def test_ultranest_wrappers_sample_and_resume_saved_results(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    state = np.random.get_state()
    try:
        np.random.seed(137)
        first = sampling.UltranestSampler(["x"], normal_loglike, normal_prior, 2, 64, 1500)
        _check_posterior(first)
        assert list(tmp_path.glob("output/**/points.hdf5"))
        resumed = sampling.UltranestSamplerResume(["x"], normal_loglike, normal_prior, 2, 64, 2000)
        _check_posterior(resumed)
    finally:
        np.random.set_state(state)


@pytest.mark.parametrize("workers", [1, 2])
def test_dynesty_wrapper_samples_in_serial_and_with_a_pool(monkeypatch, workers):
    import dynesty
    import multiprocessing

    constructor = dynesty.NestedSampler
    monkeypatch.setattr(dynesty, "NestedSampler", lambda *args, **kwargs:
                        constructor(*args, **kwargs, rstate=np.random.default_rng(17)))
    # Exercise real parallel map calls without platform-specific process startup.
    monkeypatch.setattr(multiprocessing, "Pool", ThreadPool)
    samples = sampling.DynestySampler(["x"], normal_loglike, normal_prior, 2, 64, 2000,
                                      num_workers=workers)
    _check_posterior(samples)
