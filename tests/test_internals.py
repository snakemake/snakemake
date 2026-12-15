import asyncio
import concurrent.futures
from concurrent.futures import ThreadPoolExecutor
import os
import stat
import threading
import time
from collections import Counter, namedtuple
from functools import partial
from types import SimpleNamespace

from snakemake.cli import parse_set_resources
from io import StringIO
from snakemake.profiles import ProfileConfigFileParser
import textwrap
import pytest

from .conftest import ON_WINDOWS, skip_on_windows

import snakemake.common.misc as common
from snakemake.common.misc import is_local_file
from snakemake.exceptions import CacheMissException
from snakemake.executors.local import Executor as LocalExecutor
from snakemake.pathvars import Pathvars
from snakemake.ioutils import subpath
from snakemake.iocontainers import InputFiles, ParamStore, Wildcards
from snakemake.dag import DAG
from snakemake.io import IOCache, _IOFile
from snakemake.resources import Resource
from snakemake.scheduling import job_scheduler
from snakemake.scheduling.job_scheduler import JobRateLimiter, JobScheduler
from snakemake.settings.types import MaxJobsPerTimespan
from snakemake.workflow import Workflow
from snakemake_interface_common.exceptions import WorkflowError


def test_param_store_namedtuple_roundtrip():
    Sample = namedtuple("Sample", ["sample_name", "alias"])
    sample = Sample("tumor-1", "primary")

    unpacked = ParamStore.from_value(sample).unpack()

    assert unpacked.sample_name == "tumor-1"
    assert unpacked.alias == "primary"


def test_subpath():
    assert subpath("test.txt", strip_suffix=".txt") == "test"
    assert subpath("test.txt", basename=True) == "test.txt"
    assert subpath("test.txt", parent=True) == "."
    assert subpath("test.txt", ancestor=1) == "."
    assert subpath("test.txt", ancestor=2) == "."

    assert (
        subpath(lambda wildcards, input: "test.txt", strip_suffix=".txt")(
            Wildcards(), input=InputFiles()
        )
        == "test"
    )
    assert subpath("results/foo/test.txt", parent=True) == "results/foo"
    assert subpath("results/foo/test.txt", ancestor=1) == "results/foo"
    assert subpath("results/foo/test.txt", ancestor=2) == "results"
    assert subpath("results/foo/test.txt", ancestor=3) == "."


def test_is_local_file_detects_local_paths():
    assert is_local_file("Snakefile")
    assert is_local_file("/tmp/Snakefile")
    assert is_local_file("file:///tmp/Snakefile")
    assert is_local_file("file:Snakefile")


def test_is_local_file_detects_windows_drive_paths(monkeypatch):
    monkeypatch.setattr(common, "ON_WINDOWS", True)

    assert is_local_file("C:/workflow/Snakefile")
    assert is_local_file("C:\\workflow\\Snakefile")


def test_is_local_file_rejects_remote_and_shorthand_uris():
    assert not is_local_file("https://example.com/workflow/Snakefile")
    assert not is_local_file("gh:owner/repo@main")
    assert not is_local_file("gl:group/project@main")
    assert not is_local_file("s3://bucket/workflow/Snakefile")


def test_pathvars_missing():
    with pytest.raises(WorkflowError):
        Pathvars.from_config({"pathvars": {"results": "myresults"}}).apply(
            "<bar>/log.txt"
        )


def test_pathvars_level():
    # test that pathvars from different levels have the correct priority
    # rule > module_config > module > config > workflow > default

    # default
    pv = Pathvars.with_defaults()
    assert pv.get("results") == "results"
    assert pv.get("logs") == "logs"
    assert pv.get("resources") == "resources"
    assert pv.get("benchmarks") == "benchmarks"
    assert pv.apply("<results>/foo.txt") == "results/foo.txt"
    assert pv.apply("<logs>/foo.txt") == "logs/foo.txt"
    assert pv.apply("<resources>/foo.txt") == "resources/foo.txt"
    assert pv.apply("<benchmarks>/foo.txt") == "benchmarks/foo.txt"

    # workflow
    pv.update(Pathvars.from_workflow({"results": "wf_results"}))
    assert pv.get("results") == "wf_results"
    assert pv.get("logs") == "logs"

    # config
    pv.update(Pathvars.from_config({"pathvars": {"logs": "cfg_logs"}}))
    assert pv.get("results") == "wf_results"
    assert pv.get("logs") == "cfg_logs"

    # module
    pv.update(Pathvars.from_module({"results": "mod_results", "logs": "mod_logs"}))
    assert pv.get("results") == "mod_results"
    assert pv.get("logs") == "mod_logs"

    # module_config
    pv.update(
        Pathvars.from_config(
            {"pathvars": {"logs": "modcfg_logs", "benchmarks": "modcfg_benchmarks"}},
            module_level=True,
        )
    )
    assert pv.get("results") == "mod_results"
    assert pv.get("logs") == "modcfg_logs"
    assert pv.get("benchmarks") == "modcfg_benchmarks"

    # rule
    pv.update(
        Pathvars.from_rule({"logs": "rule_logs", "benchmarks": "rule_benchmarks"})
    )
    assert pv.get("results") == "mod_results"
    assert pv.get("logs") == "rule_logs"
    assert pv.get("benchmarks") == "rule_benchmarks"
    assert pv.apply("<results>/foo.txt") == "mod_results/foo.txt"
    assert pv.apply("<logs>/foo.txt") == "rule_logs/foo.txt"


def test_profile_parse():
    profile = textwrap.dedent("""
    set-resources:
        rule1:
            slurm_partition: "42"
    """)
    stream = StringIO(profile)
    stream.name = "foo/config.yaml"

    parsed_profile = ProfileConfigFileParser().parse(stream)
    assert parsed_profile == {"set-resources": ["rule1:slurm_partition='42'"]}

    parsed_resources = parse_set_resources(parsed_profile["set-resources"])
    # ensure that resource is still a string after evaluation
    assert (
        parsed_resources["rule1"]["slurm_partition"]
        .evaluate(None, None, None, None, None, None)
        .value
        == "42"
    )


@pytest.mark.parametrize(
    "name,key", [("runtime", "runtime"), ("mem", "mem_mb"), ("disk", "disk_mb")]
)
def test_set_resources_dict_expression(name, key):
    expr = "[{8: 1}.get(threads, 30), 10080][attempt - 1]"
    parsed = parse_set_resources([f"a:{name}={expr}"])
    resource = parsed["a"][key]
    for threads, attempt, expected in [(1, 1, 30), (8, 1, 1), (8, 2, 10080)]:
        value = resource.evaluate(
            wildcards=None,
            input=[],
            attempt=attempt,
            threads=threads,
            rulename="a",
            async_run=None,
        ).value
        assert value == expected


@pytest.mark.parametrize(
    "name,value,unit",
    [("runtime", "{invalid", "minutes"), ("mem", "{unit}", "size in MB")],
)
def test_invalid_resource_value_preserves_braces(name, value, unit):
    with pytest.raises(WorkflowError) as exc:
        Resource.parse_human_friendly(name, value)
    assert str(exc.value) == (
        f"Resource '{name}' with value {value!r} could not be parsed as {unit}"
    )


class _CountingIOFile(_IOFile):
    """_IOFile that counts the existence checks made while measuring its size."""

    calls = Counter()

    async def exists(self):
        _CountingIOFile.calls[str(self)] += 1
        return os.path.exists(self)

    async def size(self):
        return os.path.getsize(self)


def _scheduler(input_sizes, immediate_submit=False):
    """Minimal stand-in for a JobScheduler, as used by update_input_sizes."""
    return SimpleNamespace(
        _input_sizes=input_sizes,
        workflow=SimpleNamespace(
            remote_execution_settings=SimpleNamespace(immediate_submit=immediate_submit)
        ),
    )


def _update_input_sizes(scheduler, tmp_path, *job_inputs):
    """Run update_input_sizes for jobs with the given input files.

    Each job gets distinct _IOFile objects, even for shared paths, as
    different jobs hold their own.
    """
    jobs = [
        SimpleNamespace(input=[_CountingIOFile(str(tmp_path / f), None) for f in files])
        for files in job_inputs
    ]
    asyncio.run(JobScheduler.update_input_sizes(scheduler, jobs))


def test_update_input_sizes_measures_inputs_once(tmp_path):
    _CountingIOFile.calls = Counter()
    scheduler = _scheduler({})
    (tmp_path / "a").write_text("abc")
    (tmp_path / "empty").write_text("")

    _update_input_sizes(scheduler, tmp_path, ["a", "empty"], ["a", "missing"])
    _update_input_sizes(scheduler, tmp_path, ["a", "empty"], ["a", "missing"])

    # cached inputs are not measured again, even empty or missing ones
    assert _CountingIOFile.calls == {
        str(tmp_path / "a"): 1,
        str(tmp_path / "empty"): 1,
        str(tmp_path / "missing"): 1,
    }
    assert scheduler._input_sizes == {
        str(tmp_path / "a"): 3,
        str(tmp_path / "empty"): 0,
        str(tmp_path / "missing"): None,
    }


def test_update_input_sizes_immediate_submit_measures_every_round(tmp_path):
    _CountingIOFile.calls = Counter()
    scheduler = _scheduler({}, immediate_submit=True)
    (tmp_path / "a").write_text("abc")

    _update_input_sizes(scheduler, tmp_path, ["a", "missing"])
    # with immediate submit, the producer of an input is finished when
    # submitted, its output is only written afterwards
    (tmp_path / "missing").write_text("xy")
    _update_input_sizes(scheduler, tmp_path, ["a", "missing"])

    assert _CountingIOFile.calls == {
        str(tmp_path / "a"): 2,
        str(tmp_path / "missing"): 2,
    }
    assert scheduler._input_sizes == {
        str(tmp_path / "a"): 3,
        str(tmp_path / "missing"): 2,
    }


def test_update_input_sizes_eviction_keeps_current_inputs(tmp_path):
    _CountingIOFile.calls = Counter()
    scheduler = _scheduler({f"old{i}": 1 for i in range(9999)})
    (tmp_path / "a").write_text("abc")
    (tmp_path / "b").write_text("xy")

    _update_input_sizes(scheduler, tmp_path, ["a"])
    # exceeds the cache limit: only sizes of the current inputs are kept,
    # including the one that is not measured again
    _update_input_sizes(scheduler, tmp_path, ["a"], ["b"])

    assert scheduler._input_sizes == {str(tmp_path / "a"): 3, str(tmp_path / "b"): 2}
    assert _CountingIOFile.calls == {str(tmp_path / "a"): 1, str(tmp_path / "b"): 1}


class _FakeTimer:
    """Records timers instead of starting threads."""

    started = []

    def __init__(self, delay, function, args=()):
        self.delay, self.function, self.args = delay, function, args

    def start(self):
        _FakeTimer.started.append(self)


def test_schedule_reevaluation_keeps_one_pending_timer_per_reason(monkeypatch):
    monkeypatch.setattr(job_scheduler.threading, "Timer", _FakeTimer)
    _FakeTimer.started = []
    scheduler = SimpleNamespace(
        _lock=threading.Lock(),
        _open_jobs=threading.Semaphore(0),
        _pending_reevaluations=set(),
    )
    scheduler._reevaluate = partial(JobScheduler._reevaluate, scheduler)
    schedule = partial(JobScheduler._schedule_reevalutation, scheduler)

    schedule("rate_limit", 1)
    schedule("rate_limit", 1)
    schedule("queue_input", 10)
    assert [t.delay for t in _FakeTimer.started] == [1, 10]

    # once the timer fired, the woken up round can schedule the next one
    timer = _FakeTimer.started[0]
    timer.function(*timer.args)
    assert scheduler._open_jobs.acquire(blocking=False)
    assert not scheduler._open_jobs.acquire(blocking=False)
    schedule("rate_limit", 0.5)
    assert [t.delay for t in _FakeTimer.started] == [1, 10, 0.5]


def test_job_rate_limiter_time_until_free(monkeypatch):
    now = [100.0]
    monkeypatch.setattr(job_scheduler, "time", SimpleNamespace(time=lambda: now[0]))
    limiter = JobRateLimiter(MaxJobsPerTimespan(2, "10s"))
    assert limiter.time_until_free() == 10

    limiter.register_jobs(1)
    now[0] = 104.0
    limiter.register_jobs(1)
    assert limiter.get_free_jobs() == 0
    # the first job leaves the timespan at 110
    assert limiter.time_until_free() == 6
    now[0] = 110.0
    assert limiter.get_free_jobs() == 1
    assert limiter.time_until_free() == 4


def _stat_calls(monkeypatch, tmp_path):
    """Count the os.stat and os.lstat calls on the paths under tmp_path."""
    calls = Counter()
    for name in ("stat", "lstat"):

        def counting(path, *args, _orig=getattr(os, name), **kwargs):
            """Count the call if path is under tmp_path, then make it."""
            if isinstance(path, (str, os.PathLike)):
                path_str = os.fspath(path)
                if isinstance(path_str, str) and path_str.startswith(str(tmp_path)):
                    calls[os.path.relpath(path_str, tmp_path)] += 1
            return _orig(path, *args, **kwargs)

        monkeypatch.setattr(os, name, counting)
    return calls


def _rule_without_iocache():
    iocache = IOCache(0)
    iocache.deactivate()
    return SimpleNamespace(
        workflow=SimpleNamespace(iocache=iocache),
        pathvars=SimpleNamespace(apply=lambda path: path),
    )


def _check_output_mtime(tmp_path, inputs, outputs, iofile=_IOFile):
    rule = _rule_without_iocache()
    job = SimpleNamespace(
        input=[iofile(str(tmp_path / f), rule) for f in inputs], rule=None
    )
    expanded_output = [iofile(str(tmp_path / f), rule) for f in outputs]
    asyncio.run(DAG.check_output_mtime(None, job, expanded_output))


def test_check_output_mtime_without_output_reads_no_input(tmp_path, monkeypatch):
    (tmp_path / "a").write_text("a")
    (tmp_path / "b").write_text("b")
    calls = _stat_calls(monkeypatch, tmp_path)

    # e.g. a target rule aggregating many inputs: nothing to compare
    _check_output_mtime(tmp_path, ["a", "b"], [])

    assert not calls


def test_check_output_mtime_detects_older_output(tmp_path, monkeypatch):
    (tmp_path / "in").write_text("in")
    (tmp_path / "out").write_text("out")
    mtime = os.stat(tmp_path / "in").st_mtime
    os.utime(tmp_path / "out", (mtime - 10, mtime - 10))
    calls = _stat_calls(monkeypatch, tmp_path)

    with pytest.raises(WorkflowError, match="older modification time"):
        _check_output_mtime(tmp_path, ["in"], ["out"])
    # a single stat call per regular file
    assert calls == {"in": 1, "out": 1}


def _local_mtime_reference(f):
    """The existence and mtime checks that local_mtime_if_exists combines."""

    async def reference():
        """Check exists_local(), then read mtime_uncached(skip_storage=True)."""
        if not await f.exists_local():
            return None
        return (await f.mtime_uncached(skip_storage=True)).local()

    return reference()


def _outcome(coro):
    """Run coro and return its result, or the type and message of its exception."""
    try:
        return asyncio.run(coro)
    except Exception as e:
        return type(e), str(e)


@pytest.mark.skipif(
    ON_WINDOWS or os.geteuid() == 0,
    reason="needs symlinks, FIFOs and permissions that apply (not root)",
)
@pytest.mark.parametrize(
    "path,stat_calls",
    [
        ("file", 1),
        ("missing", 1),
        ("dir", 2),
        ("dir_with_timestamp", 2),
        ("link_to_file", 3),
        ("link_to_dir", 4),
        ("link_to_dir_with_timestamp", 4),
        # one more call than a missing file: the link itself exists
        ("broken_link", 2),
        ("link_loop", 2),
        ("fifo", 1),
        ("unsearchable/file", 1),
        ("file/child", 1),
        ("null\x00byte", 1),
        # error paths fall back to mtime_uncached for the error message
        ("unsearchable_dir_with_timestamp", 4),
        ("link_to_unsearchable_dir", 7),
    ],
)
def test_local_mtime_if_exists_matches_reference(tmp_path, path, stat_calls):
    """Same outcome as _local_mtime_reference, with the expected stat calls."""
    (tmp_path / "file").write_text("file")
    (tmp_path / "dir").mkdir()
    (tmp_path / "dir_with_timestamp").mkdir()
    (tmp_path / "dir_with_timestamp" / ".snakemake_timestamp").write_text("")
    os.utime(tmp_path / "dir_with_timestamp" / ".snakemake_timestamp", (1, 1))
    (tmp_path / "link_to_file").symlink_to("file")
    (tmp_path / "link_to_dir").symlink_to("dir")
    (tmp_path / "link_to_dir_with_timestamp").symlink_to("dir_with_timestamp")
    (tmp_path / "broken_link").symlink_to("missing")
    (tmp_path / "link_loop").symlink_to("link_loop")
    os.mkfifo(tmp_path / "fifo")
    (tmp_path / "unsearchable").mkdir()
    (tmp_path / "unsearchable" / "file").write_text("")
    (tmp_path / "unsearchable_dir_with_timestamp").mkdir()
    (tmp_path / "unsearchable_dir_with_timestamp" / ".snakemake_timestamp").write_text(
        ""
    )
    (tmp_path / "link_to_unsearchable_dir").symlink_to(
        "unsearchable_dir_with_timestamp"
    )
    os.chmod(tmp_path / "unsearchable", 0o600)
    os.chmod(tmp_path / "unsearchable_dir_with_timestamp", 0o600)
    f = _IOFile(str(tmp_path / path), _rule_without_iocache())
    try:
        expected = _outcome(_local_mtime_reference(f))
        with pytest.MonkeyPatch.context() as monkeypatch:
            calls = _stat_calls(monkeypatch, tmp_path)
            assert _outcome(f.local_mtime_if_exists()) == expected
        assert sum(calls.values()) == stat_calls
    finally:
        os.chmod(tmp_path / "unsearchable", 0o700)
        os.chmod(tmp_path / "unsearchable_dir_with_timestamp", 0o700)


@skip_on_windows
def test_check_output_mtime_reports_link_target_deleted_during_check(tmp_path):
    class _TargetDeletedIOFile(_IOFile):
        async def exists_local(self):
            exists = await super().exists_local()
            os.remove(tmp_path / "target")
            return exists

    (tmp_path / "target").write_text("target")
    (tmp_path / "in").symlink_to("target")
    (tmp_path / "out").write_text("out")

    with pytest.raises(WorkflowError, match="although it existed before"):
        _check_output_mtime(tmp_path, ["in"], ["out"], iofile=_TargetDeletedIOFile)


def test_local_mtime_if_exists_does_not_hide_unexpanded_file():
    f = _IOFile(lambda wildcards: "file", _rule_without_iocache())

    with pytest.raises(ValueError):
        asyncio.run(f.local_mtime_if_exists())


def test_local_mtime_if_exists_skips_broken_reparse_point(tmp_path, monkeypatch):
    # on Windows, os.lstat reports a junction as a directory with a reparse tag
    class _BrokenJunctionIOFile(_IOFile):
        async def exists_local(self):
            return False

    junction = SimpleNamespace(st_mode=stat.S_IFDIR, st_mtime=1.0, st_reparse_tag=1)
    monkeypatch.setattr(os, "stat", lambda path, follow_symlinks=True: junction)
    f = _BrokenJunctionIOFile(str(tmp_path / "junction"), _rule_without_iocache())

    assert asyncio.run(f.local_mtime_if_exists()) is None


def test_scheduler_shutdown_and_cancel_include_local_executor():
    class _RecordingExecutor:
        def __init__(self, fail_on=None):
            self.calls = []
            self.fail_on = fail_on

        def shutdown(self):
            self.calls.append("shutdown")
            if self.fail_on == "shutdown":
                raise RuntimeError("shutdown boom")

        def cancel(self):
            self.calls.append("cancel")
            if self.fail_on == "cancel":
                raise RuntimeError("cancel boom")

    primary = _RecordingExecutor()
    local = _RecordingExecutor()
    scheduler = SimpleNamespace(_executor=primary, _local_executor=local)

    JobScheduler._shutdown_executors(scheduler)
    JobScheduler._cancel_executors(scheduler)
    assert primary.calls == ["shutdown", "cancel"]
    assert local.calls == ["shutdown", "cancel"]

    primary_no_wait = _RecordingExecutor()
    local_no_wait = _RecordingExecutor()
    scheduler_no_wait = SimpleNamespace(
        _executor=primary_no_wait, _local_executor=local_no_wait
    )
    JobScheduler._shutdown_executors(scheduler_no_wait, wait_local=False)
    assert primary_no_wait.calls == ["shutdown"]
    assert local_no_wait.calls == ["cancel"]

    # Local executor is still cleaned up if primary raises, and None is tolerated
    failing_primary = _RecordingExecutor(fail_on="shutdown")
    local2 = _RecordingExecutor()
    scheduler2 = SimpleNamespace(_executor=failing_primary, _local_executor=local2)
    with pytest.raises(RuntimeError, match="shutdown boom"):
        JobScheduler._shutdown_executors(scheduler2)
    assert local2.calls == ["shutdown"]

    failing_cancel = _RecordingExecutor(fail_on="cancel")
    local3 = _RecordingExecutor()
    scheduler3 = SimpleNamespace(_executor=failing_cancel, _local_executor=local3)
    with pytest.raises(RuntimeError, match="cancel boom"):
        JobScheduler._cancel_executors(scheduler3)
    assert local3.calls == ["cancel"]

    none_local = _RecordingExecutor()
    scheduler_no_local = SimpleNamespace(_executor=none_local, _local_executor=None)
    JobScheduler._shutdown_executors(scheduler_no_local)
    JobScheduler._cancel_executors(scheduler_no_local)
    assert none_local.calls == ["shutdown", "cancel"]

    def _make_schedule_stub(finish_fn):
        stub = SimpleNamespace(
            workflow=SimpleNamespace(
                dag=SimpleNamespace(
                    queue_input_jobs=False,
                    has_unfinished_queue_input_jobs=lambda: False,
                ),
                remote_execution_settings=SimpleNamespace(immediate_submit=False),
                linemaps={},
            ),
            _open_jobs=threading.Semaphore(1),
            _lock=threading.Lock(),
            _finish_jobs=finish_fn,
            _error_jobs=lambda: None,
            open_jobs=[],
            running=set(),
            _errors=False,
            _executor_error=None,
            _user_kill=None,
            keepgoing=False,
            remaining_jobs=[],
            _executor=_RecordingExecutor(),
            _local_executor=_RecordingExecutor(),
        )
        stub._shutdown_executors = partial(JobScheduler._shutdown_executors, stub)
        stub._cancel_executors = partial(JobScheduler._cancel_executors, stub)
        return stub

    # Exception during schedule() cancels both executors and re-raises
    def _raise_boom():
        raise RuntimeError("schedule boom")

    failing_stub = _make_schedule_stub(_raise_boom)
    with pytest.raises(RuntimeError, match="schedule boom"):
        JobScheduler.schedule(failing_stub)
    assert failing_stub._executor.calls == ["cancel"]
    assert failing_stub._local_executor.calls == ["cancel"]

    # Normal exit from schedule() shuts down both executors
    ok_stub = _make_schedule_stub(lambda: None)
    assert JobScheduler.schedule(ok_stub) is True
    assert ok_stub._executor.calls == ["shutdown"]
    assert ok_stub._local_executor.calls == ["shutdown"]

    # executor_error while jobs are running shuts down primary and cancels local executor
    err_stub = _make_schedule_stub(lambda: None)
    err_stub._executor_error = RuntimeError("remote boom")
    err_stub.running = {object()}
    assert JobScheduler.schedule(err_stub) is False
    assert err_stub._executor.calls == ["shutdown"]
    assert err_stub._local_executor.calls == ["cancel"]


def test_workflow_tear_down_skips_running_event_loop():
    wf = SimpleNamespace(
        injected_conda_envs=[],
        _workdir_handler=None,
        _snakemake_tmp_dir=SimpleNamespace(cleanup=lambda: None),
        _async_lock=threading.Lock(),
        _async_runners={},
        _async_executor=ThreadPoolExecutor(max_workers=2),
    )

    async def _noop():
        return None

    Workflow.async_run(wf, _noop())
    main_loop = wf._async_runners[threading.get_ident()]._loop

    entered = threading.Event()
    release = threading.Event()
    bg_errors = []
    bg_tid = None

    def _bg_worker():
        nonlocal bg_tid
        bg_tid = threading.get_ident()

        async def _hold():
            entered.set()
            while not release.is_set():
                await asyncio.sleep(0.01)

        try:
            Workflow.async_run(wf, _hold())
        except Exception as exc:
            bg_errors.append(exc)

    thread = threading.Thread(target=_bg_worker, daemon=True)
    thread.start()
    try:
        assert entered.wait(timeout=5)
        bg_loop = wf._async_runners[bg_tid]._loop

        # Should not raise Cannot close a running event loop
        Workflow.tear_down(wf)

        assert main_loop.is_closed()
        assert bg_tid in wf._async_runners
        assert not bg_loop.is_closed()
    finally:
        release.set()
        thread.join(timeout=5)

    assert not thread.is_alive()
    assert bg_errors == []

    # Once the worker thread finishes, a subsequent tear_down closes its loop cleanly
    Workflow.tear_down(wf)
    assert bg_loop.is_closed()
    assert wf._async_runners == {}


def test_local_executor_cached_or_run_outside_event_loop():
    async_calls = []

    def _fake_async_run(coro):
        async_calls.append(coro)
        return asyncio.run(coro)

    def _make_executor():
        return SimpleNamespace(
            workflow=SimpleNamespace(
                workflow_settings=SimpleNamespace(cache=None),
                async_run=_fake_async_run,
            )
        )

    # 1. Caching disabled: run_func executes with no running event loop and no async_run calls
    run_calls = []

    def _record_run(arg):
        with pytest.raises(RuntimeError):
            asyncio.get_running_loop()
        run_calls.append(arg)

    executor = _make_executor()
    job_no_cache = SimpleNamespace(rule=SimpleNamespace(cache=None))
    LocalExecutor.cached_or_run(executor, job_no_cache, _record_run, "no_cache")
    assert run_calls == ["no_cache"]
    assert async_calls == []

    # 2. Caching enabled + cache miss: fetch awaited, run_func outside event loop, store awaited
    run_calls.clear()
    async_calls.clear()
    cache_events = []

    class _MissCache:
        output = True

        async def fetch(self, job):
            cache_events.append(("fetch", job))
            raise CacheMissException("miss")

        async def store(self, job):
            cache_events.append(("store", job))

    executor.workflow.workflow_settings.cache = object()
    job_miss = SimpleNamespace(rule=SimpleNamespace(cache=_MissCache()))
    LocalExecutor.cached_or_run(executor, job_miss, _record_run, "miss")
    assert run_calls == ["miss"]
    assert cache_events == [("fetch", job_miss), ("store", job_miss)]
    assert len(async_calls) == 2

    # 3. Caching enabled + cache hit: fetch awaited, run_func and store skipped
    run_calls.clear()
    async_calls.clear()
    cache_events.clear()

    class _HitCache:
        output = True

        async def fetch(self, job):
            cache_events.append(("fetch", job))

        async def store(self, job):
            cache_events.append(("store", job))

    job_hit = SimpleNamespace(rule=SimpleNamespace(cache=_HitCache()))
    LocalExecutor.cached_or_run(executor, job_hit, _record_run, "hit")
    assert run_calls == []
    assert cache_events == [("fetch", job_hit)]
    assert len(async_calls) == 1

    # 4. Cancelled during run_func: cache.store is skipped
    run_calls.clear()
    async_calls.clear()
    cache_events.clear()

    def _cancelling_run(arg):
        run_calls.append(arg)
        executor._cancelled = True

    job_cancelled = SimpleNamespace(rule=SimpleNamespace(cache=_MissCache()))
    LocalExecutor.cached_or_run(executor, job_cancelled, _cancelling_run, "cancelled")
    assert run_calls == ["cancelled"]
    assert cache_events == [("fetch", job_cancelled)]
    assert len(async_calls) == 1

    # 5. Already cancelled before cached_or_run starts: raises CancelledError immediately
    run_calls.clear()
    async_calls.clear()
    cache_events.clear()
    with pytest.raises(concurrent.futures.CancelledError):
        LocalExecutor.cached_or_run(executor, job_miss, _record_run, "pre_cancelled")
    assert run_calls == []
    assert cache_events == []
    assert async_calls == []


def test_local_executor_cancel_does_not_wait_and_cancels_queued():
    pool = ThreadPoolExecutor(max_workers=1)
    successes = []
    errors = []
    executor = SimpleNamespace(
        pool=pool,
        _cancelled=False,
        workflow=SimpleNamespace(linemaps={}),
        report_job_success=successes.append,
        report_job_error=errors.append,
        handle_job_error=lambda job: None,
    )
    executor._callback = partial(LocalExecutor._callback, executor)

    entered = threading.Event()
    release = threading.Event()
    queued_ran = threading.Event()

    def _blocking_job():
        entered.set()
        release.wait(timeout=5)

    def _queued_job():
        queued_ran.set()

    running_future = pool.submit(_blocking_job)
    running_future.add_done_callback(
        partial(executor._callback, SimpleNamespace(job="running"))
    )
    queued_future = pool.submit(_queued_job)
    queued_future.add_done_callback(
        partial(executor._callback, SimpleNamespace(job="queued"))
    )

    try:
        assert entered.wait(timeout=5)
        start = time.monotonic()
        LocalExecutor.cancel(executor)
        elapsed = time.monotonic() - start

        assert elapsed < 1.0
        assert not release.is_set()
        assert executor._cancelled is True
        assert queued_future.cancelled()
        assert not queued_ran.is_set()
        assert errors == []
    finally:
        release.set()
        running_future.result(timeout=5)
        pool.shutdown(wait=True)

    # Normal shutdown still waits for running jobs to finish
    pool2 = ThreadPoolExecutor(max_workers=1)
    finished = threading.Event()
    executor2 = SimpleNamespace(pool=pool2)

    def _short_job():
        time.sleep(0.05)
        finished.set()

    pool2.submit(_short_job)
    LocalExecutor.shutdown(executor2)
    assert finished.is_set()


def test_local_executor_run_group_job_terminates_service_on_cancel(monkeypatch):
    terminated = []
    killed = []
    monkeypatch.setattr(
        "snakemake.executors.local.shell",
        SimpleNamespace(terminate=terminated.append, kill=killed.append),
    )

    service_job = SimpleNamespace(is_service=True, jobid=1)
    consumer_job = SimpleNamespace(is_service=False, jobid=2)
    group = [service_job, consumer_job]

    # Case A: queued consumer future is cancelled while service future is still pending
    terminated.clear()
    killed.clear()
    service_future = concurrent.futures.Future()
    consumer_future = concurrent.futures.Future()
    assert consumer_future.cancel()
    executor = SimpleNamespace(
        _cancelled=False,
        run_single_job=lambda j: service_future if j.is_service else consumer_future,
        workflow=SimpleNamespace(linemaps={}),
        report_job_success=lambda info: (_ for _ in ()).throw(
            AssertionError("should not report success")
        ),
        report_job_error=lambda info: (_ for _ in ()).throw(
            AssertionError("should not report error")
        ),
        handle_job_error=lambda job: None,
    )
    with pytest.raises(concurrent.futures.CancelledError):
        LocalExecutor.run_group_job(executor, group)
    assert terminated == [1]
    assert killed == [2]
    assert service_future.cancelled()

    group_future = concurrent.futures.Future()
    group_future.set_exception(concurrent.futures.CancelledError())
    LocalExecutor._callback(executor, SimpleNamespace(job=group), group_future)

    # Case B: consumer raises CancelledError inside cached_or_run before starting
    terminated.clear()
    killed.clear()
    service_future2 = concurrent.futures.Future()
    consumer_future2 = concurrent.futures.Future()
    consumer_future2.set_exception(concurrent.futures.CancelledError())
    executor2 = SimpleNamespace(
        _cancelled=True,
        run_single_job=lambda j: service_future2 if j.is_service else consumer_future2,
    )
    # _cancelled is checked before/during submission, so flip it only after consumer returns
    executor2._cancelled = False
    with pytest.raises(concurrent.futures.CancelledError):
        LocalExecutor.run_group_job(executor2, group)
    assert terminated == [1]
    assert killed == [2]

    # Case C: pool shuts down mid-submission while _cancelled becomes True
    terminated.clear()
    killed.clear()
    service_future3 = concurrent.futures.Future()

    def _submit_mid_cancel(j):
        if j.is_service:
            return service_future3
        executor3._cancelled = True
        raise RuntimeError("cannot schedule new futures after shutdown")

    executor3 = SimpleNamespace(_cancelled=False, run_single_job=_submit_mid_cancel)
    with pytest.raises(concurrent.futures.CancelledError):
        LocalExecutor.run_group_job(executor3, group)
    assert terminated == [1]
    assert killed == [2]
