"""Step driver for direct time-dependent (dynamic) Monte Carlo.

A transient is run in fixed-source mode with ``Settings.dynamic`` set. Each
batch is one independent *replica* of the whole transient; within a replica
the C++ code advances one census interval [t_n, t_{n+1}] per call of
:func:`dynamic_step`. Between steps control returns to Python, so that the
model can be changed with the usual :mod:`openmc.lib` functions (material
densities and temperatures, cell densities, cell fills, translations...).

Example
-------
>>> import openmc.lib
>>> def perturb(step, t_start, t_end):
...     if step == 10:      # insert absorber at t_10
...         openmc.lib.cells[3].fill = openmc.lib.materials[4]
...     if step == 0:       # every replica must start from the initial model
...         openmc.lib.cells[3].fill = openmc.lib.materials[2]
>>> with openmc.lib.run_in_memory():
...     res = openmc.lib.run_dynamic(before_step=perturb)

Because the model is reset at the start of every replica only if the callback
does so, callbacks should set the state as a function of the step index (and
not apply increments).
"""

from ctypes import c_int, c_double, POINTER, byref

import numpy as np

from . import _dll
from .core import simulation_init, simulation_finalize
from .error import _error_handler
from .settings import settings as _lib_settings

__all__ = [
    'DYNAMIC_COLUMNS', 'dynamic_begin_replica', 'dynamic_step',
    'dynamic_end_replica', 'dynamic_state', 'dynamic_results', 'run_dynamic',
    'DynamicResults'
]

#: Names of the columns of the per-step result table (must match dynamic.cpp)
DYNAMIC_COLUMNS = [
    't_start', 't_end', 'n_source', 'source_weight', 'delayed_weight',
    'neutron_weight', 'precursor_weight', 'fission_rate', 'nu_fission_rate',
    'neutron_density', 'n_census', 'n_precursors', 'wall_time',
    'delayed_source_rate'
] + [f'precursor_weight_{g}' for g in range(1, 9)]

_dll.openmc_dynamic_begin_replica.restype = c_int
_dll.openmc_dynamic_begin_replica.errcheck = _error_handler
_dll.openmc_dynamic_step.argtypes = [POINTER(c_int)]
_dll.openmc_dynamic_step.restype = c_int
_dll.openmc_dynamic_step.errcheck = _error_handler
_dll.openmc_dynamic_end_replica.argtypes = [POINTER(c_int)]
_dll.openmc_dynamic_end_replica.restype = c_int
_dll.openmc_dynamic_end_replica.errcheck = _error_handler
_dll.openmc_dynamic_state.argtypes = [
    POINTER(c_int), POINTER(c_int), POINTER(c_int), POINTER(c_double),
    POINTER(c_double)]
_dll.openmc_dynamic_state.restype = c_int
_dll.openmc_dynamic_state.errcheck = _error_handler
_dll.openmc_dynamic_results.argtypes = [
    POINTER(POINTER(c_double)), POINTER(c_int), POINTER(c_int),
    POINTER(c_int)]
_dll.openmc_dynamic_results.restype = c_int
_dll.openmc_dynamic_results.errcheck = _error_handler
_dll.openmc_dynamic_initial.argtypes = [
    POINTER(POINTER(c_double)), POINTER(c_int)]
_dll.openmc_dynamic_initial.restype = c_int
_dll.openmc_dynamic_initial.errcheck = _error_handler


def dynamic_begin_replica():
    """Start a new replica (batch) of the transient at t_0."""
    _dll.openmc_dynamic_begin_replica()


def dynamic_step():
    """Advance the current replica by one census interval.

    Returns
    -------
    bool
        True if the last census time has been reached
    """
    done = c_int()
    _dll.openmc_dynamic_step(byref(done))
    return bool(done.value)


def dynamic_end_replica():
    """Finish the current replica (accumulates tallies like a batch).

    Returns
    -------
    int
        Status code (0: continue, 1: maximum number of batches reached,
        2: tally triggers satisfied)
    """
    status = c_int()
    _dll.openmc_dynamic_end_replica(byref(status))
    return status.value


def dynamic_state():
    """Current state of the step driver.

    Returns
    -------
    replica : int
        0-based index of the current replica
    step : int
        0-based index of the next step to run
    n_steps : int
        Number of census intervals
    t_start, t_end : float
        Bounds of the next step [s]
    """
    r, s, n = c_int(), c_int(), c_int()
    t0, t1 = c_double(), c_double()
    _dll.openmc_dynamic_state(byref(r), byref(s), byref(n), byref(t0),
                              byref(t1))
    return r.value, s.value, n.value, t0.value, t1.value


class DynamicResults:
    """Per-step results of a dynamic run.

    Attributes
    ----------
    data : numpy.ndarray
        Array of shape (n_replicas, n_steps, n_columns)
    initial : numpy.ndarray
        Array of shape (n_replicas, 3) with the neutron weight (=1), the
        precursor weight and the delayed-neutron source rate sum(lambda*C) at
        t_0, all per unit initial neutron weight.
    columns : list of str
        Column names
    """

    def __init__(self, data, initial, columns=DYNAMIC_COLUMNS):
        self.data = np.asarray(data)
        self.initial = np.asarray(initial)
        self.columns = list(columns)

    @classmethod
    def from_hdf5(cls, filename='dynamic.h5'):
        """Read results written by OpenMC at the end of a dynamic run."""
        import h5py
        with h5py.File(filename, 'r') as f:
            cols = f.attrs['columns']
            if isinstance(cols, bytes):
                cols = cols.decode()
            return cls(f['results'][()], f['initial'][()], cols.split())

    @property
    def n_replicas(self):
        return self.data.shape[0]

    @property
    def times(self):
        """End times t_1 ... t_N of the N steps [s].

        The array has one entry per step (length ``n_steps``) and does
        **not** include the start time t_0, so it is aligned with the
        per-step columns (``self['fission_rate']`` etc.) but ``np.diff``
        of it does not give the step lengths. The full set of N+1 census
        times is::

            t = np.concatenate([[res['t_start'][0, 0]], res['t_end'][0]])
            dt = np.diff(t)          # step lengths, length n_steps
        """
        return self.data[0, :, self.columns.index('t_end')]

    @property
    def midpoints(self):
        """Midpoints of the steps [s]"""
        i0 = self.columns.index('t_start')
        i1 = self.columns.index('t_end')
        return 0.5 * (self.data[0, :, i0] + self.data[0, :, i1])

    def __getitem__(self, name):
        """Values of a column, shape (n_replicas, n_steps)"""
        return self.data[:, :, self.columns.index(name)]

    def mean_std(self, name):
        """Replica mean and standard deviation of the mean of a column."""
        x = self[name]
        mean = x.mean(axis=0)
        if x.shape[0] > 1:
            std = x.std(axis=0, ddof=1) / np.sqrt(x.shape[0])
        else:
            std = np.full_like(mean, np.nan)
        return mean, std


def dynamic_results():
    """Return the per-step results of all replicas run so far.

    Returns
    -------
    DynamicResults
    """
    ptr = POINTER(c_double)()
    nr, ns, nc = c_int(), c_int(), c_int()
    _dll.openmc_dynamic_results(byref(ptr), byref(nr), byref(ns), byref(nc))
    if nr.value == 0:
        data = np.zeros((0, ns.value, nc.value))
    else:
        data = np.ctypeslib.as_array(
            ptr, (nr.value, ns.value, nc.value)).copy()
    ptr2 = POINTER(c_double)()
    nr2 = c_int()
    _dll.openmc_dynamic_initial(byref(ptr2), byref(nr2))
    if nr2.value == 0:
        initial = np.zeros((0, 3))
    else:
        initial = np.ctypeslib.as_array(ptr2, (nr2.value, 3)).copy()
    return DynamicResults(data, initial)


def run_dynamic(n_replicas=None, before_step=None, after_step=None,
                before_replica=None, finalize=True):
    """Run a dynamic (time-dependent) Monte Carlo transient.

    Must be called after :func:`openmc.lib.init` for a fixed-source model
    with ``Settings.dynamic`` defined.

    Parameters
    ----------
    n_replicas : int, optional
        Number of independent replicas (batches). Defaults to the number of
        batches in settings.xml.
    before_step : callable, optional
        Called as ``before_step(step, t_start, t_end)`` before each step;
        use it to modify the model.
    after_step : callable, optional
        Called as ``after_step(step, t_start, t_end)`` after each step.
    before_replica : callable, optional
        Called as ``before_replica(replica)`` before each replica, e.g. to
        reset the model to its initial state.
    finalize : bool
        Whether to call :func:`openmc.lib.simulation_finalize` at the end
        (writes tallies, the statepoint and the per-step result file).

    Returns
    -------
    DynamicResults
    """
    if n_replicas is None:
        n_replicas = _lib_settings.get_batches()
    simulation_init()
    for r in range(n_replicas):
        if before_replica is not None:
            before_replica(r)
        dynamic_begin_replica()
        done = False
        while not done:
            _, step, _, t0, t1 = dynamic_state()
            if before_step is not None:
                before_step(step, t0, t1)
            done = dynamic_step()
            if after_step is not None:
                after_step(step, t0, t1)
        status = dynamic_end_replica()
        if status == 2:  # triggers satisfied
            break
    results = dynamic_results()
    if finalize:
        simulation_finalize()
    return results
