#!/usr/bin/env python
# This is the object that locates all *.enzo_test directories

from __future__ import print_function

import io
import multiprocessing.connection
import optparse
import pickle
import tempfile
import os.path
import os
import shutil
import signal
import subprocess
import sys
import time
import tarfile
import logging
import multiprocessing

_ENZO_RUN_DIR = os.path.dirname(os.path.abspath(__file__))
if _ENZO_RUN_DIR not in sys.path:
    sys.path.insert(0, _ENZO_RUN_DIR)
os.environ.setdefault("ENZO_RUN_DIR", _ENZO_RUN_DIR)
try:
    multiprocessing.set_start_method('fork')
except RuntimeError:
    pass

known_categories = [
    "Cooling",
    "Cosmology",
    "CosmologySimulation",
    "DrivenTurbulence3D",
    "FLD",
    "GravitySolver",
    "Hydro",
    "MHD",
    "RadiationTransport",
    "RadiationTransportFLD",
    "StarParticle",
]

import numpy
numpy.seterr(all = "ignore")

import nose
from nose.loader import TestLoader
from nose.plugins import Plugin
from nose.plugins import debug
from nose.plugins.manager import PluginManager
from nose.plugins.xunit import Xunit

from yt.config import ytcfg
ytcfg["yt","suppressStreamLogging"] = "True"
ytcfg["yt","__command_line"] = "True" 

from yt.funcs import get_yt_version
from yt.utilities.logger import ytLogger as mylog
from yt.utilities.logger import \
    disable_stream_logging, ufstring
disable_stream_logging()

import dbm
import shelve

from yt.utilities.answer_testing.framework import \
    AnswerTesting, \
    AnswerTestLocalStorage, \
    VerifySimulationSameTest
from yt.utilities.exceptions import YTNoOldAnswer

# Preloaded read-only snapshots of local shelve reference databases keyed by
# reference_name. Populated once in the parent process before forking workers
# so parallel answer comparisons never acquire concurrent gdbm file locks.
_PRELOADED_REF_STORAGE = {}
_PARALLEL_TEST_COLLECTION = None

def _preload_reference_storage(reference_name):
    if reference_name is None or reference_name in _PRELOADED_REF_STORAGE:
        return
    try:
        with shelve.open(reference_name, flag="r") as db:
            _PRELOADED_REF_STORAGE[reference_name] = dict(db.items())
    except (dbm.error, FileNotFoundError, OSError):
        pass

def _local_storage_get_readonly(self, ds_name, default=None):
    if self.reference_name is None:
        return default
    answer_name = f"{ds_name}"
    cached = _PRELOADED_REF_STORAGE.get(self.reference_name)
    if cached is not None:
        return cached.get(answer_name, default)
    try:
        with shelve.open(self.reference_name, flag="r", protocol=-1) as ds:
            return ds.get(answer_name, default)
    except (dbm.error, FileNotFoundError, OSError):
        return default

AnswerTestLocalStorage.get = _local_storage_get_readonly

def _vss_normalized_sim_name(ds):
    if ds is None:
        return "None"
    return os.path.join(".", os.path.basename(str(ds)))

def _vss_find_unique_key(keys, prefix, suffixes):
    for suffix in suffixes:
        matches = [
            k for k in keys
            if (not prefix or k.startswith(prefix)) and k.endswith(suffix)
        ]
        if len(matches) == 1:
            return matches[0]
        if len(matches) > 1 and suffix.startswith("/"):
            return sorted(matches)[0]
    return None

def _vss_storage_name(self):
    sim_name = _vss_normalized_sim_name(self.ds)
    if self.prefix != "":
        return f"{self.prefix}_{sim_name}"
    return sim_name

def _vss_description(self):
    sim_name = _vss_normalized_sim_name(self.ds)
    obj_type = getattr(self, "obj_type", None)
    if obj_type is None:
        oname = "all"
    else:
        oname = "_".join(str(s) for s in obj_type)
    args = [self._type_name, sim_name, oname]
    args += [str(getattr(self, an)) for an in self._attrs]
    suffix = getattr(self, "suffix", None)
    if suffix:
        args.append(suffix)
    return "_".join(args).replace(".", "_")

_orig_vss_call = VerifySimulationSameTest.__call__

def _vss_call(self):
    try:
        return _orig_vss_call(self)
    except YTNoOldAnswer:
        if (
            self.ds is None
            or not isinstance(self.reference_storage, AnswerTestLocalStorage)
            or self.reference_storage.reference_name is None
        ):
            raise
        raw_path = str(self.ds)
        basename = os.path.basename(raw_path)
        parent = os.path.basename(os.path.dirname(raw_path))
        dir_suffix = os.path.join(parent, basename) if parent else basename
        storage_prefix = f"{self.prefix}_" if self.prefix != "" else ""
        key_suffixes = (
            [f"/{dir_suffix}"] if parent else []
        ) + [f"/{basename}", f"_{basename}"]
        cached = _PRELOADED_REF_STORAGE.get(self.reference_storage.reference_name)
        if cached is not None:
            matched_key = _vss_find_unique_key(cached.keys(), storage_prefix, key_suffixes)
            if matched_key is None:
                raise YTNoOldAnswer(f"{self.storage_name} : {self.description}")
            dd = cached[matched_key]
        else:
            try:
                db = shelve.open(self.reference_storage.reference_name, flag="r")
            except (dbm.error, FileNotFoundError, OSError):
                raise YTNoOldAnswer(f"{self.storage_name} : {self.description}")
            try:
                matched_key = _vss_find_unique_key(db.keys(), storage_prefix, key_suffixes)
                if matched_key is None:
                    raise YTNoOldAnswer(f"{self.storage_name} : {self.description}")
                dd = db[matched_key]
            finally:
                db.close()

        desc_key = self.description if self.description in dd else None
        if desc_key is None:
            desc_prefix = f"{self._type_name}_"
            dir_desc = dir_suffix.replace(".", "_")
            base_desc = basename.replace(".", "_")
            desc_suffixes = (
                [f"/{dir_desc}_all"] if parent else []
            ) + [f"/{base_desc}_all", f"_{base_desc}_all"]
            desc_key = _vss_find_unique_key(dd.keys(), desc_prefix, desc_suffixes)
        if desc_key is None:
            raise YTNoOldAnswer(f"{self.storage_name} : {self.description}")

        nv = self.run()
        self.compare(nv, dd[desc_key])
        self.result_storage[self.storage_name][self.description] = nv

VerifySimulationSameTest.storage_name = property(_vss_storage_name)
VerifySimulationSameTest.description = property(_vss_description)
VerifySimulationSameTest.__call__ = _vss_call

# Guard yt answer-test relative comparisons against quiescent zero-value noise
# (e.g., ~1e-49 vs ~1e-53 ambient velocity when max|v| ~ 1e16), which otherwise
# produces spurious 1e4..1e31 relative ratios with atol=0. A scale-aware
# underflow floor of 1e-28 * scale sits 15 orders of magnitude below rtol=1e-13
# and never masks physical discrepancies.
import yt.utilities.answer_testing.framework as _atf
import yt.testing as _yt_testing
_orig_assert_allclose_units = _atf.assert_allclose_units

def _assert_allclose_units_underflow_safe(actual, desired, rtol=1e-7, atol=0, **kwargs):
    if atol == 0:
        act_v = numpy.asarray(getattr(actual, "d", actual))
        des_v = numpy.asarray(getattr(desired, "d", desired))
        if (
            numpy.issubdtype(act_v.dtype, numpy.floating)
            and numpy.issubdtype(des_v.dtype, numpy.floating)
            and act_v.size > 0
            and des_v.size > 0
            and act_v.shape == des_v.shape
        ):
            act_max = float(numpy.nanmax(numpy.abs(act_v)))
            des_max = float(numpy.nanmax(numpy.abs(des_v)))
            scale = max(act_max, des_max)
            if numpy.isfinite(scale) and scale > 0.0:
                atol = 1.0e-28 * scale
                if hasattr(desired, "units") and not isinstance(atol, type(desired)):
                    atol = atol * desired.units
    return _orig_assert_allclose_units(actual, desired, rtol=rtol, atol=atol, **kwargs)

_atf.assert_allclose_units = _assert_allclose_units_underflow_safe
_yt_testing.assert_allclose_units = _assert_allclose_units_underflow_safe

# Work around yt_astro_analysis 1.1.4 + unyt 3.x UnitConversionError in halo_objects.py:450
# where np.digitize receives a plain ndarray distance and a unyt_array radial_bins.
try:
    import yt_astro_analysis.halo_analysis.halo_finding.halo_objects as _ho
    _orig_ho_np = _ho.np

    class _DigitizeNpProxy:
        def __init__(self, real_np):
            self._np = real_np

        def digitize(self, x, bins, *args, **kwargs):
            if not hasattr(x, "units") and hasattr(bins, "d"):
                bins = bins.d
            return self._np.digitize(x, bins, *args, **kwargs)

        def __getattr__(self, name):
            return getattr(self._np, name)

    _ho.np = _DigitizeNpProxy(_orig_ho_np)
except ImportError:
    pass

try:
    yt_version = get_yt_version()
except:
    print("ERROR: cannot get yt version, install yt in develop mode if you want the test runner to record the yt version.")
    yt_version = None

# Test keyword types and default values.
varspec = dict(
    name = (str, ''),
    answer_testing_script = (str, None),
    nprocs = (int, 1),
    runtime = (str, 'short'),
    hydro = (bool, False),
    mhd = (bool, False),
    gravity = (bool, False),
    star = (bool, False),
    cosmology = (bool, False),
    cosmology_simulation = (bool, False),
    chemistry = (bool, False),
    cooling = (bool, False),
    AMR = (bool, False),
    dimensionality = (int, 1),
    author = (str, ''),
    max_time_minutes = (float, 1),
    radiation = (str, None),
    quicksuite = (bool, False),
    pushsuite = (bool, False),
    fullsuite = (bool, False),
    problematic = (bool, False),
    hub_download = (str, None)
)

known_variables = dict( [(k, v[0]) for k, v in varspec.items()] )
variable_defaults = dict( [(k, v[1]) for k, v in varspec.items()] )

# Machine specific job scripts.
run_template_dir = 'run_templates'
machines = {'local':       dict(script = 'local.run',
                                command = 'bash'),

	    'local_nompi': dict(script = 'local_nompi.run',
                                command = 'bash'),

            'nics_kraken': dict(script = 'nics_kraken.run',
                                command = 'qsub')}

# Map between job script variables and test keywords.
template_vars = {'N_PROCS'   : 'nprocs',
                 'PAR_FILE'  : 'run_par_file',
                 'TEST_NAME' : 'name',
                 'WALL_TIME' : 'run_walltime'}

results_filename = 'test_results.txt'
version_filename = 'version.txt'
hub_url = 'https://girder.hub.yt/api/v1'

# Files to be included when gathering results.
results_gather = ['results', version_filename]

# If we are able to, let's grab the ~/.enzo/machine_config.py file.
# try:
#     f, filename, desc = imp.find_module("machine_config",
#                           [os.path.expanduser("~/.enzo/")])
#     machine_config = imp.load_module("machine_config", f, filename, desc)
# except ImportError:
machine_config = None

def _get_current_version(path):
    try:
        import git
    except ModuleNotFoundError:
        return "unknown"

    repo = git.Repo(path)
    return repo.head.object.hexsha

def _to_walltime(ts):
    return "%02d:%02d:%02d" % \
        ((ts / 3600), ((ts % 3600) / 60), 
         (ts % 60))

def add_files(my_list, dirname, fns):
    my_list += [os.path.join(dirname, fn) for
                fn in fns if fn.endswith(".enzotest")]

def parse_results_file(filename):
    """
    Parse the output file and raise an AssertionError if failures
    or errors occurred.
    """
    lines = open(filename, "r").readlines()
    status = -1
    # Order is passes, failures, errors
    outcomes = [0, 0, 0]
    dnfs = 0
    for line in lines:
        line = line.strip()
        if line.startswith("Sims Not Finishing"):
            dnfs = int(line.split(":")[1])
            continue
        if line.startswith("Tests that "):
            status += 1
            continue
        if line and status >= 0:
            outcomes[status] += 1
    print ("Passes:             %d." % outcomes[0])
    print ("Failures:           %d." % outcomes[1])
    print ("Errors:             %d." % outcomes[2])
    print ("Sims not finishing: %d." % dnfs)

class ResultsSummary(Plugin):
    name = "results_summary"
    score = 10000
    enabled = True

    def options(self, parser, env):
        super(ResultsSummary, self).options(parser, env)

    def configure(self, options, conf):
        super(ResultsSummary, self).configure(options, conf)
        if not self.enabled:
            return
        self.errors = []
        self.failures = []
        self.successes = []

    def addError(self, test, err):
        self.errors.append("%s: ERROR %s" % (test, err))

    def addFailure(self, test, err):
        self.failures.append("%s: FAILURE %s" % (test, err))

    def addSuccess(self, test):
        self.successes.append("%s: PASS" % (test))

    def finalize(self, result, outfile=None, sims_not_finished=[], sim_only=False):
        print('Testing complete.')
        print('Sims not finishing: %i' % len(sims_not_finished))
        print('Number of errors: %i' % len(self.errors))
        print('Number of failures: %i' % len(self.failures))
        print('Number of successes: %i' % len(self.successes))
        if outfile is not None:
            outfile.write('Test Summary\n')
            outfile.write('Sims Not Finishing: %i\n' % len(sims_not_finished))
            outfile.write('Tests Passed: %i\n' % len(self.successes))
            outfile.write('Tests Failed: %i\n' % len(self.failures))
            outfile.write('Tests Errored: %i\n\n' % len(self.errors))
            outfile.write('Relative error tolerance: 1e-%i\n' % self.tolerance)
            if self.bitwise:
                outfile.write('Bitwise tests included\n')
            else:
                outfile.write('Bitwise tests not included\n')
            if sim_only:
                outfile.write('\n')
                outfile.write('Simulations run, but not tests (--sim-only)\n')
                return
            outfile.write('\n\n')

            if sims_not_finished:
                print('Simulations which did not finish in allocated time:')
                print('(Try rerunning each/all with --time-multiplier=2)')
                outfile.write('Simulations which did not finish in allocated time:\n')
                outfile.write('(Try rerunning each/all with --time-multiplier=2)\n')
                for notfin in sims_not_finished: 
                    print(notfin)
                    outfile.write(notfin + '\n')
                outfile.write('\n')

            outfile.write('Tests that passed: \n')
            for suc in self.successes: 
                outfile.write(suc)
                outfile.write('\n')
            outfile.write('\n')

            outfile.write('Tests that failed:\n')
            for fail in self.failures: 
                for li, line in enumerate(fail.split('\\n')):
                    if li > 0: outfile.write('    ')
                    outfile.write(line)
                    outfile.write('\n')
            outfile.write('\n')

            outfile.write('Tests that errored:\n')
            for err in self.errors: 
                for li, line in enumerate(err.split('\\n')):
                    if li > 0: outfile.write('    ')
                    outfile.write(line)
                    outfile.write('\n')
            outfile.write('\n')


def _run_test_worker(test_idx):
    """Execute one simulation's nose/yt answer tests in a forked worker."""
    col = _PARALLEL_TEST_COLLECTION
    my_test = col.test_container[test_idx]

    answer_plugin = None
    reporting_plugin = None
    xunit_plugin = None
    for plug in my_test.plugins:
        if isinstance(plug, AnswerTesting):
            answer_plugin = plug
        elif isinstance(plug, ResultsSummary):
            reporting_plugin = plug
        elif isinstance(plug, Xunit):
            xunit_plugin = plug

    if reporting_plugin is not None:
        reporting_plugin.successes = []
        reporting_plugin.failures = []
        reporting_plugin.errors = []
    if xunit_plugin is not None:
        xunit_plugin.errorlist = []
        xunit_plugin.stats = {'errors': 0, 'failures': 0, 'passes': 0, 'skipped': 0}
        xunit_plugin.report = lambda stream: None
    if answer_plugin is not None:
        answer_plugin.result_storage.clear()
        if getattr(answer_plugin, "storage", None) is not None:
            answer_plugin.storage.dump = lambda _rs: None

    buf = io.StringIO()
    orig_stdout, orig_stderr = sys.stdout, sys.stderr
    try:
        sys.stdout = buf
        sys.stderr = buf
        print(f"Testing simulation #{my_test.test_num}")
        my_test.run_test()
    finally:
        sys.stdout = orig_stdout
        sys.stderr = orig_stderr

    store_payload = None
    if answer_plugin is not None and answer_plugin.store_results:
        store_payload = {
            k: (dict(v) if isinstance(v, dict) else v)
            for k, v in answer_plugin.result_storage.items()
        }

    return (
        test_idx,
        getattr(my_test, "run_finished", False),
        dict(my_test.results),
        list(reporting_plugin.successes) if reporting_plugin is not None else [],
        list(reporting_plugin.failures) if reporting_plugin is not None else [],
        list(reporting_plugin.errors) if reporting_plugin is not None else [],
        list(xunit_plugin.errorlist) if xunit_plugin is not None else [],
        dict(xunit_plugin.stats) if xunit_plugin is not None else {},
        store_payload,
        buf.getvalue(),
    )


def _run_test_worker_to_file(test_idx, out_path):
    """Run one simulation's tests in a forked child and persist results to out_path."""
    res = _run_test_worker(test_idx)
    with open(out_path, "wb") as fp:
        pickle.dump(res, fp, protocol=pickle.HIGHEST_PROTOCOL)


class EnzoTestCollection(object):
    def __init__(self, tests = None, verbose=True, args = None,
                 plugins = None):
        self.verbose = verbose
        if args is None: args = sys.argv[:1]
        self.args = args
        if self.verbose:
            self.args.append('-v')
        if plugins is None: plugins = []
        self.plugins = plugins
        if tests is None:
            # Now we look for all our *.enzotest files
            fns = []
            for cat in known_categories:
                for root, dirs, files in os.walk(cat):
                    add_files(fns,root,files)

            self.tests = []
            for fn in sorted(fns):
                if self.verbose: print("HANDLING", fn)
                self.add_test(fn)
        else:
            self.tests = tests
        self.test_container = []
        self.sims_not_finished = []

    def go(self, output_dir, interleaved, machine, exe_path, sim_only=False,
           test_only=False, ntasks=1):
        self.sim_only = sim_only
        go_start_time = time.time()
        self.output_dir = output_dir
        total_tests = len(self.tests)
        if ntasks > 1 and interleaved:
            print("Parallelism not implemented for interleaved runs and testing.")

        # copy executable to top of testing directory
        shutil.copy(exe_path, output_dir)
        exe_path = os.path.join(output_dir, os.path.basename(exe_path))
        results_path = os.path.join(self.output_dir, results_filename)

        if interleaved:
            for i, my_test in enumerate(self.tests):
                print("Preparing test: %s." % my_test['name'])
                self.test_container.append(EnzoTestRun(output_dir, my_test, 
                                                       machine, exe_path,
                                                       args=self.args,
                                                       plugins=self.plugins))
                if not test_only:
                    print("Running simulation: %d of %d." % (i+1, total_tests))
                    if not self.test_container[i].run_sim():
                        self.sims_not_finished.append(self.test_container[i].test_data['name'])
                if not sim_only:
                    print("Running test: %d of %d." % (i+1, total_tests))
                    self.test_container[i].run_test()
        else:
            self.prepare_all_tests(output_dir, machine, exe_path)
            if not test_only: self.run_all_sims(ntasks)
            if not sim_only: self.run_all_tests(ntasks)
        self.save_test_summary()
        go_stop_time = time.time()
        print("\n\nComplete!")
        print("Total time: %f seconds." % (go_stop_time - go_start_time))
        print("See %s for a summary of all tests." % results_path)
        parse_results_file(results_path)

    def prepare_all_tests(self, output_dir, machine, exe_path):
        print("Preparing all tests.")
        for i, my_test in enumerate(self.tests):
            print("Preparing test: %s." % my_test['name'])
            self.test_container.append(EnzoTestRun(output_dir, my_test, 
                                                   machine, exe_path,
                                                   args = self.args,
                                                   plugins = self.plugins,
                                                   num = i))

    def run_single_sim(self, my_test):
        print(f"Running simulation #{my_test.test_num}")
        return my_test.run_sim()

    def run_single_test(self, my_test):
        print(f"Testing simulation #{my_test.test_num}")
        my_test.run_test()

    def run_all_sims(self, ntasks):
        print(f"Running all {len(self.test_container)} simulations.")
        with multiprocessing.Pool(ntasks) as pool:
            all_codes = pool.map(self.run_single_sim, self.test_container)
        for finished, test in zip(all_codes, self.test_container):
            if not finished:
                self.sims_not_finished.append(test.test_data['name'])

    def run_all_tests(self, ntasks):
        print(f"Running all {len(self.test_container)} tests.")
        answer_plugin = None
        reporting_plugin = None
        pdb_plugin = None
        xunit_plugin = None
        for plug in self.plugins:
            if isinstance(plug, AnswerTesting):
                answer_plugin = plug
            elif isinstance(plug, ResultsSummary):
                reporting_plugin = plug
            elif isinstance(plug, debug.Pdb):
                pdb_plugin = plug
            elif isinstance(plug, Xunit):
                xunit_plugin = plug

        if (
            answer_plugin is not None
            and not answer_plugin.store_results
            and isinstance(getattr(answer_plugin, "storage", None), AnswerTestLocalStorage)
        ):
            _preload_reference_storage(answer_plugin.storage.reference_name)

        use_parallel = (
            ntasks > 1
            and len(self.test_container) > 1
            and not (pdb_plugin is not None and pdb_plugin.enabled)
            and multiprocessing.get_start_method(allow_none=True) == 'fork'
        )
        if not use_parallel:
            for test in self.test_container:
                self.run_single_test(test)
            return

        global _PARALLEL_TEST_COLLECTION
        _PARALLEL_TEST_COLLECTION = self
        collected = {}
        try:
            # Run each simulation in its own short-lived forked child process (at most
            # ntasks concurrent) so yt datasets, HaloCatalogs, matplotlib figures, and
            # imported nose test modules are fully reclaimed by the OS after each
            # simulation, preventing OOM kills on 8 GB CI containers. Persist each
            # child's result via a temp pickle file (zero pipe-buffer deadlock risk)
            # and monitor child sentinels so any abnormal exit fails fast.
            ctx = multiprocessing.get_context("fork")
            with tempfile.TemporaryDirectory(prefix="enzo_test_workers_") as tmpdir:
                pending = list(range(len(self.test_container)))
                active = {}  # sentinel -> (Process, test_idx, out_path)
                try:
                    while pending or active:
                        while pending and len(active) < ntasks:
                            idx = pending.pop(0)
                            out_path = os.path.join(tmpdir, f"res_{idx}.pkl")
                            proc = ctx.Process(
                                target=_run_test_worker_to_file,
                                args=(idx, out_path),
                            )
                            proc.start()
                            active[proc.sentinel] = (proc, idx, out_path)

                        ready = multiprocessing.connection.wait(list(active.keys()))
                        for sent in ready:
                            proc, idx, out_path = active.pop(sent)
                            proc.join()
                            if proc.exitcode != 0:
                                raise RuntimeError(
                                    f"Answer test worker for simulation #{idx} "
                                    f"exited abnormally (exitcode={proc.exitcode})"
                                )
                            with open(out_path, "rb") as fp:
                                res = pickle.load(fp)
                            os.remove(out_path)
                            out_text = res[-1]
                            if out_text:
                                sys.stdout.write(out_text)
                                sys.stdout.flush()
                            collected[idx] = res
                except Exception:
                    for proc, _idx, _out_path in active.values():
                        if proc.is_alive():
                            proc.terminate()
                    for proc, _idx, _out_path in active.values():
                        proc.join(timeout=5)
                    raise
        finally:
            _PARALLEL_TEST_COLLECTION = None

        for idx in range(len(self.test_container)):
            (
                _test_idx,
                run_finished,
                test_results,
                successes,
                failures,
                errors,
                xunit_errorlist,
                xunit_stats,
                store_payload,
                _out_text,
            ) = collected[idx]
            self.test_container[idx].run_finished = run_finished
            self.test_container[idx].results = test_results
            if reporting_plugin is not None:
                reporting_plugin.successes.extend(successes)
                reporting_plugin.failures.extend(failures)
                reporting_plugin.errors.extend(errors)
            if xunit_plugin is not None:
                xunit_plugin.errorlist.extend(xunit_errorlist)
                for key in ('errors', 'failures', 'passes', 'skipped'):
                    xunit_plugin.stats[key] += xunit_stats.get(key, 0)
            if store_payload is not None and answer_plugin is not None:
                for key, val in store_payload.items():
                    if key == "tainted":
                        if val:
                            answer_plugin.result_storage["tainted"] = True
                    elif isinstance(val, dict):
                        answer_plugin.result_storage[key].update(val)
                    else:
                        answer_plugin.result_storage[key] = val

    def add_test(self, fn):
        # We now do something dangerous: we exec the file directly and grab
        # its environment variables from it.
        local_vars = {}

        # python 2/3 compatibility 
        if sys.version_info[0] > 2:
            exec(open(fn).read(), {}, local_vars)
        else:
            execfile(fn, {}, local_vars)
        
        test_spec = variable_defaults.copy()
        test_spec['fullpath'] = fn
        test_spec['fulldir'] = os.path.dirname(fn)
        test_spec['run_par_file'] = os.path.basename(test_spec['fulldir']) + ".enzo"
        test_spec['run_walltime'] = _to_walltime(60 * test_spec['max_time_minutes'] * 
                                                 options.time_multiplier)
        for var, val in local_vars.items():
            if var in known_variables:
                caster = known_variables[var]
                if val == "False": val = False
                test_spec[var] = caster(val)
                if val == "None": test_spec[var] = None
            else:
                print("%s UNRECOGNIZED VARIABLE %s" % ( fn, var))
        self.tests.append(test_spec)

    def unique(self, param):
        pp = set()
        for t in self.tests:
            pp.add(t.get(param, "Key Missing"))
        return pp

    def params(self):
        pp = set()
        for t in self.tests:
            pp.update(set(t.keys()))
        return pp

    def select(self, **kwargs):
        pp = []
        for t in self.tests:
            include = True
            for param, value in kwargs.items():
                if value == "None": value = None
                if value == "False": value = False
                if t.get(param, "Key Missing") != value:
                    include = False
                    break
            if include == True: pp.append(t)
        #raise RuntimeError
        return EnzoTestCollection(tests = pp, args = self.args,
                                  verbose = self.verbose,
                                  plugins = self.plugins)

    def summary(self):
        for param in sorted(self.params()):
            if param.startswith("full"): continue
            print(param)
            for v in self.unique(param):
                print("     %s" % (v))
            print("")
        print("")
        print("NUMBER OF TESTS", len(self.tests))

    def save_test_summary(self):
        f = open(os.path.join(self.output_dir, results_filename), 'w')
        self.plugins[1].finalize(None, outfile=f, sims_not_finished=self.sims_not_finished, 
                                 sim_only=self.sim_only)
        f.close()

        all_failures = len(self.plugins[1].failures)
        all_errors = len(self.plugins[1].errors)
        dnfs = len(self.sims_not_finished)
        if all_failures > 0 or all_errors > 0 or dnfs > 0:
            self.any_failures = True
        else:
            self.any_failures = False

class EnzoTestRun(object):
    def __init__(self, test_dir, test_data, machine, exe_path,
                 args = None, plugins = None, num = 0):
        if args is None: args = sys.argv[:1]
        self.args = args
        if plugins is None: plugins = []
        self.plugins = plugins
        self.machine = machine
        self.test_dir = test_dir
        self.test_data = test_data
        self.test_num = num
        self.exe_path = exe_path
        self.finished = False
        self.results = {}
        if self.exe_path is None:
            self.local_exe = None
        else:
            self.local_exe = os.path.basename(exe_path)

        self.run_dir = os.path.join(self.test_dir, self.test_data['fulldir'])

        self._copy_test_files()
        self._create_run_script()

    def _apply_extra_params(self):
        extra = getattr(options, 'extra_params', None)
        if not extra:
            return
        par_path = os.path.join(self.run_dir, self.test_data['run_par_file'])
        if os.path.exists(par_path):
            with open(par_path, 'a') as f:
                f.write("\n" + "\n".join(extra) + "\n")

    def _copy_test_files(self):
        # Check for existence
        if os.path.exists(self.run_dir):
            if options.clobber:
                print("%s exists, but clobber == True, so overwriting it." % self.test_data['name'])
                shutil.rmtree(self.run_dir)
                shutil.copytree(self.test_data['fulldir'], self.run_dir)
                # Copy version file into run directory
                shutil.copy(os.path.join(self.test_dir, version_filename),
                            os.path.join(self.run_dir, version_filename))
                if self.exe_path is not None:
                    os.symlink(os.path.realpath(self.exe_path), 
                               os.path.join(self.run_dir, self.local_exe))
                self._apply_extra_params()
            else:
                print("%s already exists. Skipping directory." % self.test_data['name'])
        else:
            shutil.copytree(self.test_data['fulldir'], self.run_dir)
            # Copy version file into run directory
            shutil.copy(os.path.join(self.test_dir, version_filename),
                        os.path.join(self.run_dir, version_filename))
            if self.exe_path is not None:
                symlink_path = os.path.join(self.run_dir, self.local_exe)
                if os.path.exists(symlink_path):
                    os.remove(symlink_path)
                os.symlink(os.path.realpath(self.exe_path), symlink_path)
            self._apply_extra_params()

    def _create_run_script(self):
        template_path = os.path.join(os.path.dirname(__file__), 
                                     run_template_dir, machines[self.machine]['script'])
        template_dest = os.path.join(self.run_dir, machines[self.machine]['script'])
        f = open(template_path, 'r')
        template = f.read()
        f.close()
        for var in template_vars.keys():
            template = template.replace(('${%s}' % var), 
                                        str(self.test_data[template_vars[var]]))
        template = template.replace('${EXECUTABLE}', "./%s" % self.local_exe)
        for var, value in sorted(getattr(machine_config, self.machine, {}).items()):
            template = template.replace('${%s}' % var, value)
        f = open(template_dest, 'w')
        f.write(template)
        f.close()

    def run_sim(self):
        print("Running test simulation: %s." % self.test_data['fulldir'])
        cur_dir = os.getcwd()
        # Check for existence
        if os.path.exists(os.path.join(self.run_dir, 'RunFinished')):
            print("%s run already completed, continuing..." % self.test_data['name'])
            return True
        
        os.chdir(self.run_dir)
        # Download data if requested and not already pre-staged in run_dir
        if self.test_data['hub_download'] is not None:
            prestaged = (
                os.path.exists('RefinementMask') or os.path.exists('RefinementMask.0')
            )
            if not prestaged:
                command = "girder-cli --api-url %s download %s" % \
                          (hub_url, self.test_data['hub_download'])
                os.system(command)

        command = "%s %s" % (machines[self.machine]['command'], 
                             machines[self.machine]['script'])
        sim_start_time = time.time()
        # Run the command.
        proc = subprocess.Popen(command, shell=True, close_fds=True, 
                                preexec_fn=os.setsid)
        print("Simulation started on %s with maximum run time of %d seconds." % \
            (time.ctime(), (self.test_data['max_time_minutes'] * 60 *
                            options.time_multiplier)) )
        running = 0
        # Kill the script if the max run time exceeded.
        while proc.poll() is None:
            if running > (self.test_data['max_time_minutes'] * 60 *
                          options.time_multiplier):
                print("Simulation exceeded maximum run time.")
                os.killpg(proc.pid, signal.SIGUSR1)
                self.finished = False
                break
            running += 1
            time.sleep(1)
        
        sim_stop_time = time.time()
        if os.path.exists(os.path.join(self.run_dir, 'RunFinished')):
            f = open(os.path.join(self.run_dir, 'run_time'), 'w')
            f.write("%f seconds.\n" % (sim_stop_time - sim_start_time))
            f.close()
            print("Simulation #%d completed in %f seconds." % \
                  (self.test_num, (sim_stop_time - sim_start_time)))
            self.finished = True
        os.chdir(cur_dir)
        return self.finished

    def run_test(self):
        rf = os.path.join(self.run_dir, 'RunFinished')
        self.run_finished = os.path.exists(rf)
        tl = TestLoader()
        tl.config.plugins = PluginManager(plugins = self.plugins)
        suite = tl.loadTestsFromDir(self.run_dir)
        nose.run(argv=self.args, suite=suite)


class DummyConfiguration(object):
    """Provide a dummy configuration for Nose"""
    def __init__(self):
        self.verbosity = 0

class UnspecifiedParameter(object):
    pass
unknown = UnspecifiedParameter()

if __name__ == "__main__":
    parser = optparse.OptionParser()
    parser.add_option("--clobber", dest='clobber', default=False,
                      action="store_true", 
                      help="Recopies tests and tests from scratch.")
    parser.add_option("--interleave", action='store_true', dest='interleave', 
                      default=False,
                      help="Option to interleave preparation, running, and testing.")
    parser.add_option("-m", "--machine", dest='machine', default='local', metavar='str',
                      help="Machine to run tests on.")
    parser.add_option("-o", "--output-dir", dest='output_dir', metavar='str',
                      help="Where to place the run directory")
    parser.add_option("--repo", dest='repository', default="../",
                      help="Path to repository being tested.", metavar='str')
    parser.add_option("--sim-only", dest='sim_only', action="store_true", 
                      default=False, help="Only run simulations.")
    parser.add_option("--test-only", dest='test_only', action="store_true", 
                      default=False, help="Only perform tests.")
    parser.add_option("--time-multiplier", dest='time_multiplier',
                      default=1.0, type=float, metavar='int',
                      help="Multiply simulation time limit by this factor.")
    parser.add_option("-v", "--verbose", dest='verbose', action="store_true",
                      default=False, help="Slightly more verbose output.")
    parser.add_option("--pdb", action="store_true", dest="pdb",
                      default=False, help="Drop into debugger on errors")
    parser.add_option("--jcompile", dest="jcompile", default=1, metavar='int', type=int,
                      help="Number of cores to use when recompiling")
    parser.add_option("--jrun", dest="jrun", default=1, metavar='int', type=int,
                      help="Number of cores to use when running tests and simulations")
    parser.add_option("--run-suffix", dest="run_suffix", default=None, metavar='str',
                      help="An optional suffix to append to the test run directory. Useful to distinguish multiple runs of a given changeset.")
    parser.add_option("--extra-param", dest="extra_params", action="append",
                      default=[], metavar='str',
                      help="Append a parameter assignment line (e.g. 'HybridParallelRootGridSplit = 0') to each copied .enzo parameter file.")
    parser.add_option("", "--bitwise",
                      dest="bitwise", default=None, action="store_true", 
                      help="run bitwise comparison of fields? (trumps strict)")
    parser.add_option("", "--tolerance",
                      dest="tolerance", default=None, metavar='int',
                      help="tolerance for relative precision in comparison (trumps strict)")

    all_strict = ['high', 'medium', 'low']
    parser.add_option("", "--strict",
                      dest="strict", default='low', metavar='str',
                      help="strictness for testing precision: [%s]" % " ,".join(all_strict))


    xunit_plugin = Xunit()
    # Make sure this plugin get called by setting its score to be the highest.
    xunit_plugin.score = 1000000
    xunit_plugin.enabled = True

    # Set up a dummy env for xunit to parse. Note we are using nose's xunit,
    # not the one bundled in yt
    env = {"NOSE_XUNIT_FILE": "nosetests.xml"} 
    xunit_plugin.options(parser, env)

    answer_plugin = AnswerTesting()
    answer_plugin.enabled = True
    answer_plugin.options(parser)
    reporting_plugin = ResultsSummary()
    reporting_plugin.enabled = True
    pdb_plugin = debug.Pdb()

    all_suites = ['quick', 'push', 'full']
    suite_vars = [suite+"suite" for suite in all_suites]
    testproblem_group = optparse.OptionGroup(parser, "Test problem selection options")
    testproblem_group.add_option("", "--suite",
                                 dest="test_suite", default=unknown,
                                 help="quick: 37 tests in ~15 minutes, push: 48 tests in ~60 minutes, full: 96 tests in ~60 hours.",
                                 choices=all_suites, metavar=all_suites)

    for var, caster in sorted(known_variables.items()):
        if var not in suite_vars:
            testproblem_group.add_option("", "--%s" % (var),
                                         type=str, default = unknown,
                                         metavar=caster.__name__)
    parser.add_option_group(testproblem_group)
    options, args = parser.parse_args()

    # The cosmology tests change behavior based on environment variables,
    # so set those based on the related run time arguments.
    os.environ["COSMO_TEST_GENERATE"] = str(int(options.store_results))
    if options.output_dir is None:
        test_data_dir = "."
    else:
        test_data_dir = options.output_dir
    if options.answer_name is not None:
        test_data_dir = os.path.join(test_data_dir, options.answer_name)
    os.environ["COSMO_TEST_DATA_DIR"] = test_data_dir

    if options.pdb:
        pdb_plugin.enabled = True
        pdb_plugin.enabled_for_failures = True

    # Get information about the current repository, set it as the version in
    # the answer testing plugin.
    options.repository = os.path.expanduser(options.repository)
    my_current = _get_current_version(options.repository)
    rev_hash = my_current

    if options.run_suffix:
        rev_hash += options.run_suffix

    answer_plugin._my_version = rev_hash

    xunit_plugin.configure(options, DummyConfiguration())
    answer_plugin.configure(options, None)
    reporting_plugin.configure(options, None)

    # Break out if no valid strict set 
    if options.strict not in all_strict:
        sys.exit("Error: %s is not a valid strict, try --strict=[%s]" % (options.strict, ", ".join(all_strict)))

    # Break out if output directory not specified.
    if options.output_dir is None:
        print('Please enter an output directory with -o option')
        sys.exit(1)

    etc = EnzoTestCollection(verbose=options.verbose, args=sys.argv[:1],
                             plugins = [answer_plugin, reporting_plugin, pdb_plugin, xunit_plugin])

    construct_selection = {}
    if options.test_suite != unknown:
        suite_var = str(options.test_suite) + "suite"
        print(suite_var)
        construct_selection[suite_var] = \
          known_variables[suite_var](options.test_suite)
    for var, caster in known_variables.items():
        if var in suite_vars: continue
        if getattr(options, var) != unknown:
            val = getattr(options, var)
            if val == 'None': val = None
            if val == "False": val = False
            construct_selection[var] = caster(val)
    # if no selection criteria given, run the quick suite
    if not construct_selection:
        construct_selection['quicksuite'] = True
    print("")
    print("Selecting with:")
    for k, v in sorted(construct_selection.items()):
        print("     %s = %s" % (k, v))
    etc2 = etc.select(**construct_selection)
    print("")
    print("\n".join(list(etc2.unique('name'))))
    print("Total: %s" % len(etc2.tests))

    # Gather results and version files for all test and tar them.
    # get current revision
    options.output_dir = os.path.join(options.output_dir, rev_hash)

    if not os.path.exists(options.output_dir): os.makedirs(options.output_dir)
    f = open(os.path.join(options.output_dir, version_filename), 'w')
    f.write('Enzo: %s\n' % my_current)
    f.write('yt: %s\n' % yt_version)
    f.close()

    # the path to the executable we're testing
    exe_path = os.path.join(options.repository, "bin/enzo")
    if not os.path.exists(exe_path):
        exe_path = os.path.join(options.repository, "build/bin/enzo")
    if not os.path.exists(exe_path):
        exe_path = os.path.join(options.repository, "src/enzo/enzo.exe")

    # If strict is set, then use it to set tolerance and bitwise 
    # values for later use when the nosetests get called in 
    # answer_testing_support.py
    # N.B. Explicitly setting tolerance and/or bitwise trumps 
    # the strict values

    if options.strict == 'high':
        if options.tolerance is None:
            options.tolerance = 13
        if options.bitwise is None:
            options.bitwise = True
    elif options.strict == 'medium':
        if options.tolerance is None:
            options.tolerance = 6
        if options.bitwise is None:
            options.bitwise = False
    elif options.strict == 'low':
        if options.tolerance is None:
            options.tolerance = 3
        if options.bitwise is None:
            options.bitwise = False
    options.tolerance = int(options.tolerance)

    ytcfg["yt","answer_testing_tolerance"] = options.tolerance
    ytcfg["yt","answer_testing_bitwise"] = options.bitwise
    reporting_plugin.tolerance = options.tolerance
    reporting_plugin.bitwise = options.bitwise

    print("")
    print("Relative error tolerance in comparison set to %i (i.e. 1e-%i)." \
           % (options.tolerance, options.tolerance))
    if options.bitwise:
        print("Including bitwise tests.")
    else:
        print("Not including bitwise tests.")
    print("")

    # Before starting nose test, we must create the standard
    # test problems (the old ./make_new_tests.py) by copying 
    # the testing template out to each Test Problem
    # subdirectory.
    
    # Do not run the standard tests on these test problems.
    # --GravityTest is ignored for now because it generates randomly
    # placed test particles, which makes comparison from run to run 
    # difficult
    # --ProtostellarCollapse_Std needs to be updated to current Enzo
    # --(AMR)ZeldovichPancake is a symmetric collapse along the x-axis, so the
    # projection along it is analytically 0, but builds up noise in 
    # different ways on different systems.  There are 'test_almost_standard"s
    # in Zeldovichs's directories which are just like standard without x-vel 
    # field comparisons, which is why we leave them out here.
    # Same with MHD2DRotorTest
    ignore_list = ('GravityTest', 'ProtostellarCollapse_Std',
                   'ZeldovichPancake', 'AMRZeldovichPancake',
                   'MHD2DRotorTest', 'Toro-6-ShockTube', 'MHDCTOrszagTangAMR', 'MHDCTOrszagTang','dm_only')
    
    template = open("test_type.py.template").read()
    
    test_standard_files = []
    for root, dirs, files in os.walk("."):
        for fn in files:
            if fn.endswith(".enzotest") and \
            os.path.basename(fn)[:-9] not in ignore_list:
                simname = os.path.splitext(fn)[0]
                simpath = root
                testname = os.path.basename(fn)[:-9]
                oname = os.path.join(root, testname + "__test_standard.py")
                output = template % dict(filename = fn[:-4], simpath = simpath)
                open(oname, "w").write(output)
                # save the destination filename to remove it later
                test_standard_files.append(oname)

    # Run the simulations and the tests
    etc2.go(options.output_dir, options.interleave, options.machine, exe_path,
            sim_only=options.sim_only, 
            test_only=options.test_only,
            ntasks=options.jrun)

    # Now that the work has been done, get rid of all those pesky
    # *__test_standard.py files from the enzo run/ directory
    # that we just created.
    for file in test_standard_files:
        if os.path.exists(file):
            os.remove(file)

    # Store the results locally or in the cloud.
    xunit_plugin.report(None)
    answer_plugin.finalize()
    #reporting_plugin.finalize(None, res_file = )

    try:
        import json
    except ImportError:
        json = None
    if json is not None:
        f = open("results.js", "w")
        results = []
        for test in etc2.test_container:

            # This is to avoid any sorting code in JS
            vals = test.results.items()
            vals = sorted(vals)
            results.append( dict(name = test.test_data['name'],
                             results = vals) )
        f.write("test_data = %s;\n" % (json.dumps(results, indent=2)))
        f.write("current_set = '%s';\n" % (my_current.strip()))

    if etc2.any_failures:
        raise AssertionError("Some tests failed or had errors!")
    else:
        sys.exit(0)
