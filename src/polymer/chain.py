"""Placeholder model: freely-jointed chain. Replace with your polychrom wrapper.

The validation check only needs `sample_conformations(n_monomers, n_chains, seed)`
returning an array of shape (n_chains, n_monomers, 3). For polychrom, load the
saved blocks with polychrom.hdf5_format.load_URI and stack the 'pos' arrays.
"""
import numpy as np


def sample_conformations(n_monomers, n_chains, seed=0, bond=1.0):
    rng = np.random.default_rng(seed)
    v = rng.normal(size=(n_chains, n_monomers - 1, 3))
    v *= bond / np.linalg.norm(v, axis=-1, keepdims=True)
    start = np.zeros((n_chains, 1, 3))
    return np.concatenate([start, np.cumsum(v, axis=1)], axis=1)
