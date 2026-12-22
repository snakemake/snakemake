__authors__ = ["Yun Jiang"]
__copyright__ = "Copyright 2026, Yun Jiang"
__license__ = "MIT"

import tempfile
import os
import sys
import asyncio
import tempfile
import time
import sqlite3
from pathlib import Path
from unittest.mock import MagicMock

sys.path.insert(0, os.path.dirname(__file__))

from snakemake.persistence import RECORD_FORMAT_VERSION, ParamsChange

import pytest

from snakemake.exceptions import LockException
from snakemake.io import IOFile
from snakemake.iocontainers import Params
from snakemake.persistence import MetadataRecord
from snakemake.persistence.db import DbPersistence
from snakemake.persistence.file import FilePersistence
from sqlalchemy import event
from sqlalchemy.exc import OperationalError

"""Tests for snakemake.persistence — backup/restore, code caching,
locking, and record format."""


def _make_persistence(tmp_path, nolock=False):
    mock_dag = MagicMock()
    mock_dag.workflow.dag_settings.max_checksum_file_size = 100000
    mock_dag.output_files = []
    return FilePersistence(
        nolock=nolock,
        dag=mock_dag,
        path=tmp_path / ".snakemake",
    )


class TestBackupRestore:
    """Tests for output backup and restore."""

    def test_backup_and_restore(self, tmp_path):
        p = _make_persistence(tmp_path)
        output_file = tmp_path / "result.txt"
        output_file.write_text("hello world")

        p.backup_output(output_file)
        assert output_file.exists()

        output_file.unlink()
        success = p.restore_output(output_file)
        assert success
        assert output_file.read_text() == "hello world"

    def test_restore_nonexistent_backup(self, tmp_path):
        p = _make_persistence(tmp_path)
        output_file = tmp_path / "missing.txt"
        assert not p.restore_output(output_file)

    def test_cleanup_backup(self, tmp_path):
        p = _make_persistence(tmp_path)
        output_file = tmp_path / "result.txt"
        output_file.write_text("data")
        p.backup_output(output_file)
        p.cleanup_backup(output_file)
        assert not p._get_backup_path(output_file).exists()

    def test_backup_directory(self, tmp_path):
        p = _make_persistence(tmp_path)
        output_dir = tmp_path / "result_dir"
        output_dir.mkdir()
        (output_dir / "file.txt").write_text("content")

        p.backup_output(output_dir)
        assert output_dir.exists()

        import shutil

        shutil.rmtree(output_dir)
        assert not output_dir.exists()

        success = p.restore_output(output_dir)
        assert success
        assert (output_dir / "file.txt").read_text() == "content"


class TestCodeCaching:
    """Tests for _code() method — rule source code hashing."""

    def test_code_for_shell_rule(self, tmp_path):
        p = _make_persistence(tmp_path)
        mock_rule = MagicMock()
        mock_rule.shellcmd = "echo hello"
        mock_rule.run_func_src = None
        assert p._code(mock_rule) == "echo hello"

    def test_code_for_run_rule(self, tmp_path):
        p = _make_persistence(tmp_path)
        mock_rule = MagicMock()
        mock_rule.shellcmd = None
        mock_rule.run_func_src = "def run(input, output): pass"
        assert p._code(mock_rule) == "def run(input, output): pass"

    def test_code_for_script_rule_returns_none(self, tmp_path):
        p = _make_persistence(tmp_path)
        mock_rule = MagicMock()
        mock_rule.shellcmd = None
        mock_rule.run_func_src = None
        assert p._code(mock_rule) is None

    def test_code_is_cached(self, tmp_path):
        p = _make_persistence(tmp_path)
        mock_rule = MagicMock()
        mock_rule.shellcmd = "bwa mem"
        mock_rule.run_func_src = None
        # Call twice — lru_cache should return same object
        assert p._code(mock_rule) is p._code(mock_rule)


class TestInputLogParams:
    """Tests for _input(), _log(), _params() helpers."""

    def test_log_sorted(self, tmp_path):
        p = _make_persistence(tmp_path)
        mock_job = MagicMock()
        mock_job.log = ["b.log", "a.log", "c.log"]
        assert p._log(mock_job) == ["a.log", "b.log", "c.log"]

    def test_output_sorted(self, tmp_path):
        p = _make_persistence(tmp_path)
        mock_job = MagicMock()
        mock_job.output = ["z.out", "a.out"]
        assert p._output(mock_job) == ["a.out", "z.out"]


class TestLocking:
    """Tests for lock/unlock mechanism."""

    def test_lock_and_unlock(self, tmp_path):
        mock_dag = MagicMock()
        mock_dag.workflow.dag_settings.max_checksum_file_size = 100000
        mock_dag.output_files = []
        mock_dag.jobs = []
        mock_dag.needrun_jobs = lambda: []

        p = FilePersistence(
            dag=mock_dag,
            path=tmp_path / ".snakemake",
        )

        with p.lock():
            # Lock files are created during lock, but with empty jobs
            # p.locked checks for pre-existing lock files from other processes
            pass
        # After unlock, lockfile should be cleaned up
        lockdir = tmp_path / ".snakemake" / "locks"
        lock_files = list(lockdir.glob("*.lock"))
        assert len(lock_files) == 0

    @staticmethod
    def _make_locking_persistence(tmp_path, outputs):
        p = _make_persistence(tmp_path)
        p.all_inputfiles = lambda: []
        p.all_outputfiles = lambda: outputs
        return p

    def test_unlock_keeps_locks_of_other_instances(self, tmp_path):
        # Regression test for issue #4413: a finishing instance must only
        # remove its own lock files, not those of other running instances.
        running = self._make_locking_persistence(tmp_path, ["a.txt"])
        finishing = self._make_locking_persistence(tmp_path, ["b.txt"])
        newcomer = self._make_locking_persistence(tmp_path, ["a.txt"])
        lockdir = tmp_path / ".snakemake" / "locks"

        with running.lock():
            running_locks = sorted(lockdir.glob("*.lock"))
            assert running_locks
            with finishing.lock():
                pass
            assert sorted(lockdir.glob("*.lock")) == running_locks
            assert newcomer.locked
            with pytest.raises(LockException):
                with newcomer.lock():
                    pass
        assert not list(lockdir.glob("*.lock"))
        assert not newcomer.locked

    def test_cleanup_locks_removes_all_locks(self, tmp_path):
        # --unlock must still remove the locks of all instances.
        running = self._make_locking_persistence(tmp_path, ["a.txt"])
        unlocker = self._make_locking_persistence(tmp_path, [])
        lockdir = tmp_path / ".snakemake" / "locks"

        with running.lock():
            assert list(lockdir.glob("*.lock"))
            unlocker.cleanup_locks()
            assert not lockdir.exists() or not list(lockdir.glob("*.lock"))
            assert not running.locked

    def test_nolock_is_noop(self, tmp_path):
        p = _make_persistence(tmp_path, nolock=True)
        with p.lock():
            pass  # should not raise

    def test_warn_only_lock(self, tmp_path):
        mock_dag = MagicMock()
        mock_dag.workflow.dag_settings.max_checksum_file_size = 100000
        mock_dag.output_files = []
        mock_dag.jobs = []
        mock_dag.needrun_jobs = lambda: []

        p = FilePersistence(
            warn_only=True,
            dag=mock_dag,
            path=tmp_path / ".snakemake",
        )
        with p.lock():
            pass  # should not raise even if locked


class TestB64Encoding:
    """Tests for _b64id base64 encoding."""

    def test_b64id_deterministic(self, tmp_path):
        p = _make_persistence(tmp_path)
        assert p._b64id("test.txt") == p._b64id("test.txt")

    def test_b64id_different_for_different_paths(self, tmp_path):
        p = _make_persistence(tmp_path)
        assert p._b64id("a.txt") != p._b64id("b.txt")


class TestParamsChange:
    """Tests for ParamsChange dataclass."""

    def test_empty_params_change_is_falsy(self):
        pc = ParamsChange()
        assert not pc

    def test_nonempty_params_change_is_truthy(self):
        pc = ParamsChange(only_old={"x"}, only_new=set(), files={"out.txt"})
        assert pc

    def test_or_combines_changes(self):
        a = ParamsChange(only_old={"x"}, only_new=set(), files={"f1.txt"})
        b = ParamsChange(only_old=set(), only_new={"y"}, files={"f2.txt"})
        combined = a | b
        assert combined.only_old == {"x"}
        assert combined.only_new == {"y"}
        assert combined.files == {"f1.txt", "f2.txt"}

    def test_or_with_empty(self):
        empty = ParamsChange()
        real = ParamsChange(only_old={"x"}, only_new=set(), files={"f.txt"})
        assert (empty | real) == real
        assert (real | empty) == real

    def test_iter_yields_files(self):
        pc = ParamsChange(only_old={"x"}, only_new=set(), files={"f1.txt", "f2.txt"})
        assert set(pc) == {"f1.txt", "f2.txt"}

    def test_str_empty(self):
        pc = ParamsChange()
        assert "No params change" in str(pc)

    def test_str_nonempty(self):
        pc = ParamsChange(
            only_old={"old_param"}, only_new={"new_param"}, files={"f.txt"}
        )
        s = str(pc)
        assert "old_param" in s
        assert "new_param" in s


class TestRecordFormatVersion:
    """Ensure RECORD_FORMAT_VERSION is current."""

    def test_version_is_non_decreasing(self):
        assert isinstance(RECORD_FORMAT_VERSION, int)
        assert RECORD_FORMAT_VERSION >= 6


class TestDirectoryStructure:
    """Tests that Persistence creates expected directory structure."""

    def test_creates_dot_snakemake_dirs(self, tmp_path):
        p = _make_persistence(tmp_path)
        base = tmp_path / ".snakemake"
        # These are auto-created in __init__
        assert (base / "metadata").is_dir()
        assert (base / "incomplete").is_dir()
        assert (base / "shadow").is_dir()
        assert (base / "auxiliary").is_dir()
        assert (base / "iocache").is_dir()
        assert (base / "locks").is_dir()

    def test_path_property(self, tmp_path):
        p = _make_persistence(tmp_path)
        assert p.path == tmp_path / ".snakemake"

    def test_aux_path_property(self, tmp_path):
        p = _make_persistence(tmp_path)
        assert p.aux_path == tmp_path / ".snakemake" / "auxiliary"


class TestDeactivateCache:
    """Tests for cache deactivation."""

    def test_deactivate_cache(self, tmp_path):
        p = _make_persistence(tmp_path)
        # Should not raise
        p.deactivate_cache()
        # After deactivation, _read_record should be uncached
        assert p._read_record == p._read_record_uncached
        assert p._incomplete_cache is False


class TestDropIOCache:
    def test_drop_iocache_missing_file_is_noop(self):
        """Regression for race when parallel workers concurrently drop the iocache.

        The previous check-then-remove pattern raised FileNotFoundError if a
        sibling worker deleted the file between os.path.exists() and os.remove().
        drop_iocache() must tolerate the file already being gone.
        """
        with tempfile.TemporaryDirectory() as tmpdirname:
            persistence = FilePersistence(
                dag=MagicMock(), path=Path(tmpdirname) / ".snakemake"
            )
            # iocache file does not exist; drop_iocache must not raise.
            assert not Path(persistence._iocache_filename).exists()
            persistence.drop_iocache()

    def test_drop_iocache_removes_existing_file(self):
        with tempfile.TemporaryDirectory() as tmpdirname:
            persistence = FilePersistence(
                dag=MagicMock(), path=Path(tmpdirname) / ".snakemake"
            )
            iocache_file = Path(persistence._iocache_filename)
            iocache_file.write_bytes(b"placeholder")
            assert iocache_file.exists()

            persistence.drop_iocache()
            assert not iocache_file.exists()


def _make_dag_mock():
    dag = MagicMock()
    dag.workflow.execution_settings.latency_wait = 5
    return dag


class TestDbContention:
    def test_setup_retries_after_database_lock(self, tmp_path, monkeypatch):
        import snakemake.persistence.db as db

        monkeypatch.setattr(DbPersistence, "_get_busy_timeout", lambda self: 10)
        db_file = tmp_path / "metadata.db"
        DbPersistence(path=tmp_path / "first", db_url=f"sqlite:///{db_file}")
        blocker = sqlite3.connect(db_file)
        blocker.execute("BEGIN IMMEDIATE")
        retries = []

        def release_lock(delay):
            retries.append(delay)
            blocker.rollback()

        monkeypatch.setattr(db.time, "sleep", release_lock)
        try:
            p = DbPersistence(path=tmp_path / "second", db_url=f"sqlite:///{db_file}")
        finally:
            blocker.close()
        assert len(retries) == 1
        p._write_record("out", MetadataRecord(rule="new"))
        assert p._read_record("out").rule == "new"

    def test_write_retries_after_database_lock(self, tmp_path, monkeypatch):
        monkeypatch.setattr(DbPersistence, "_get_busy_timeout", lambda self: 10)
        p = DbPersistence(path=tmp_path)
        p._write_record("out", MetadataRecord(rule="old"))
        blocker = sqlite3.connect(tmp_path / "metadata.db")
        blocker.execute("BEGIN IMMEDIATE")
        errors = []

        @event.listens_for(p.engine, "handle_error")
        def release_lock(context):
            if isinstance(context.original_exception, sqlite3.OperationalError):
                errors.append(context.original_exception)
                blocker.rollback()

        try:
            p._write_record("out", MetadataRecord(rule="new"))
        finally:
            blocker.close()
        assert len(errors) == 1
        assert p._read_record("out").rule == "new"

    def test_write_propagates_lock_after_retry_deadline(self, tmp_path, monkeypatch):
        import snakemake.persistence.db as db

        monkeypatch.setattr(DbPersistence, "_get_busy_timeout", lambda self: 10)
        monkeypatch.setattr(db, "SQLITE_RETRY_TIMEOUT", 0.03)
        p = DbPersistence(path=tmp_path)
        errors = []

        @event.listens_for(p.engine, "handle_error")
        def count_errors(context):
            errors.append(context.original_exception)

        with sqlite3.connect(tmp_path / "metadata.db") as blocker:
            blocker.execute("BEGIN IMMEDIATE")
            with pytest.raises(OperationalError, match="database is locked"):
                p._write_record("out", MetadataRecord(rule="new"))
        assert len(errors) >= 2
        assert p._read_record("out") is None

    def test_commit_lock_rolls_back_before_retry(self, tmp_path, monkeypatch):
        monkeypatch.setattr(DbPersistence, "_get_busy_timeout", lambda self: 10)
        p = DbPersistence(path=tmp_path)
        p._write_record("out", MetadataRecord(rule="old"))
        blocker = sqlite3.connect(tmp_path / "metadata.db")
        blocker.execute("BEGIN")
        blocker.execute("SELECT * FROM snakemake_metadata").fetchall()
        errors = []

        @event.listens_for(p.engine, "handle_error")
        def release_lock(context):
            if isinstance(context.original_exception, sqlite3.OperationalError):
                errors.append(context.original_exception)
                blocker.rollback()

        try:
            p._write_record("out", MetadataRecord(rule="new"))
        finally:
            blocker.close()
        assert len(errors) == 1
        assert p._read_record("out").rule == "new"

    def test_unrelated_sql_errors_are_not_retried(self, tmp_path, monkeypatch):
        import snakemake.persistence.db as db

        p = DbPersistence(path=tmp_path)
        with p.engine.begin() as conn:
            conn.exec_driver_sql("DROP TABLE snakemake_metadata")
        errors = []

        @event.listens_for(p.engine, "handle_error")
        def count_errors(context):
            errors.append(context.original_exception)

        monkeypatch.setattr(db.time, "sleep", lambda delay: pytest.fail("retried"))
        with pytest.raises(OperationalError, match="no such table"):
            p._write_record("out", MetadataRecord(rule="new"))
        assert len(errors) == 1

    def test_lock_write_retries_with_generator(self, tmp_path, monkeypatch):
        monkeypatch.setattr(DbPersistence, "_get_busy_timeout", lambda self: 10)
        p = DbPersistence(path=tmp_path)
        blocker = sqlite3.connect(tmp_path / "metadata.db")
        blocker.execute("BEGIN IMMEDIATE")
        errors = []

        @event.listens_for(p.engine, "handle_error")
        def release_lock(context):
            if isinstance(context.original_exception, sqlite3.OperationalError):
                errors.append(context.original_exception)
                blocker.rollback()

        try:
            p._write_locks("output", (key for key in ["a", "b"]))
        finally:
            blocker.close()
        assert len(errors) == 1
        assert set(p._read_locks()) == {("output", "a"), ("output", "b")}


def _patch_get_key(persistence):
    persistence._get_key = lambda f: f


class _MockOutput(str):
    """str subclass that also supports ``await f.mtime()`` and ``await f.exists()``."""

    def __new__(cls, name, mtime=None):
        instance = super().__new__(cls, name)
        instance._mtime = mtime
        return instance

    async def mtime(self):
        result = MagicMock()
        result.local_or_storage.return_value = self._mtime or time.time()
        return result

    async def exists(self):
        return True


def _make_mock_job(outputs):
    job = MagicMock()
    job.output = outputs
    return job


def _make_finished_job(outputs):
    job = MagicMock()
    job.output = [_MockOutput(name) for name in outputs]
    job.input = []
    job.rule.name = "test_rule"
    job.rule.shellcmd = "echo test"
    job.rule.run_func_src = None
    job.shellcmd = "echo test"
    job.container_img_url = None
    job.conda_env = None
    job.log = []
    job.non_derived_params = Params()
    job.env_modules = None
    return job


@pytest.fixture(params=["file", "db"])
def persistence(request, tmp_path):
    if request.param == "file":
        p = FilePersistence(dag=MagicMock(), path=tmp_path / ".snakemake")
    else:
        p = DbPersistence(dag=_make_dag_mock(), path=tmp_path / ".snakemake")
    _patch_get_key(p)
    p._code = lambda rule: "test_code"
    p._input = lambda job: []
    p._log = lambda job: []
    p._params = lambda job: []
    p._conda_env = lambda job: None
    p._software_stack_hash = lambda job: "hash"
    return p


def tick() -> float:
    """Sleep briefly to guarantee a clock tick, then return current time."""
    time.sleep(0.002)
    return time.time()


class TestStarttimeRecording:
    def test_incomplete_marker_after_started(self, persistence):
        before = tick()
        persistence.started(_make_mock_job(["out.txt"]))
        after = tick()

        st = persistence._get_recorded_starttime("out.txt")
        assert st is not None
        assert before <= st <= after

    def test_rerun_replaces_stale_starttime(self, persistence):
        rec = MetadataRecord(rule="foo", starttime=1000.0, endtime=2000.0)
        persistence._write_record("out.txt", rec)
        assert persistence._read_record("out.txt").starttime == 1000.0

        before = tick()
        persistence.started(_make_mock_job(["out.txt"]))
        after = tick()

        st = persistence._get_recorded_starttime("out.txt")
        assert st is not None
        assert st > 1000.0
        assert before <= st <= after

    def test_normal_completion(self, persistence):
        before = tick()
        persistence.started(_make_mock_job(["out.txt"]))
        asyncio.run(persistence.finished(_make_finished_job(["out.txt"])))
        after = tick()

        persistence._clear_cache()
        rec = persistence._read_record("out.txt")
        assert rec is not None
        assert rec.starttime is not None
        assert before <= rec.starttime <= after
        assert rec.endtime >= rec.starttime
        assert rec.incomplete is False

    def test_finished_twice_preserves_starttime(self, persistence):
        persistence.started(_make_mock_job(["out.txt"]))
        asyncio.run(persistence.finished(_make_finished_job(["out.txt"])))
        persistence._clear_cache()
        rec1 = persistence._read_record("out.txt")
        first_starttime = rec1.starttime

        asyncio.run(persistence.finished(_make_finished_job(["out.txt"])))
        persistence._clear_cache()
        rec2 = persistence._read_record("out.txt")
        assert rec2.starttime == first_starttime

    def test_finished_without_started_fallback(self, persistence):
        # call finished directly without calling started first, should have fallback time for starttime
        asyncio.run(persistence.finished(_make_finished_job(["out.txt"])))
        persistence._clear_cache()

        rec = persistence._read_record("out.txt")
        assert rec is not None
        assert rec.starttime is not None


def _make_params_job(*args, **kwargs):
    """Return a job with the given non-derived params and one output file."""
    params = Params()
    params.extend(args)
    params.update(kwargs)
    job = MagicMock()
    job.non_derived_params = params
    job.output = [IOFile("out.txt")]
    return job


def _record_params(persistence, job, with_names=True):
    """Store the params of the job as Persistence.finished() does."""
    record = MetadataRecord(
        record_format_version=RECORD_FORMAT_VERSION,
        params=persistence._params(job),
        params_names=persistence._params_names(job) if with_names else None,
    )
    for f in job.output:
        persistence._write_record(persistence._get_key(f), record)
    persistence._clear_cache()


@pytest.fixture(params=["file", "db"])
def params_persistence(request, tmp_path):
    if request.param == "file":
        return FilePersistence(dag=MagicMock(), path=tmp_path / ".snakemake")
    return DbPersistence(dag=_make_dag_mock(), path=tmp_path / ".snakemake")


class TestParamsChanged:
    """Tests for the detection of params changes."""

    def test_unchanged_params(self, params_persistence):
        _record_params(params_persistence, _make_params_job("-f", a=1, b=2))
        assert not params_persistence.params_changed(_make_params_job("-f", a=1, b=2))

    def test_changed_value(self, params_persistence):
        _record_params(params_persistence, _make_params_job(a=1, b=2))
        change = params_persistence.params_changed(_make_params_job(a=1, b=3))
        assert change.only_old == {"b=2"}
        assert change.only_new == {"b=3"}
        assert change.files == {"out.txt"}

    def test_swapped_values(self, params_persistence):
        # issue #4447: the set of values stays the same
        _record_params(params_persistence, _make_params_job(a=1, b=2))
        change = params_persistence.params_changed(_make_params_job(a=2, b=1))
        assert change.only_old == {"a=1", "b=2"}
        assert change.only_new == {"a=2", "b=1"}

    def test_new_param_with_value_of_other_param(self, params_persistence):
        # issue #4447: the set of values stays the same
        _record_params(params_persistence, _make_params_job(a=1, b=2))
        change = params_persistence.params_changed(_make_params_job(a=1, b=2, c=1))
        assert change.only_old == set()
        assert change.only_new == {"c=1"}

    def test_removed_param_with_value_of_other_param(self, params_persistence):
        _record_params(params_persistence, _make_params_job(a=1, b=1))
        change = params_persistence.params_changed(_make_params_job(a=1))
        assert change.only_old == {"b=1"}
        assert change.only_new == set()

    def test_swapped_values_without_names(self, params_persistence):
        _record_params(params_persistence, _make_params_job("x", "y"))
        change = params_persistence.params_changed(_make_params_job("y", "x"))
        assert change.only_old == {"0='x'", "1='y'"}
        assert change.only_new == {"0='y'", "1='x'"}

    def test_order_of_named_params_is_ignored(self, params_persistence):
        _record_params(params_persistence, _make_params_job(a=1, b=2))
        assert not params_persistence.params_changed(_make_params_job(b=2, a=1))

    def test_record_without_names(self, params_persistence):
        # Records of older Snakemake versions have no param names. They must
        # not trigger a rerun for unchanged params, and they still show a
        # changed value.
        _record_params(
            params_persistence, _make_params_job("-f", a=1, b=2), with_names=False
        )
        assert not params_persistence.params_changed(_make_params_job("-f", a=1, b=2))
        change = params_persistence.params_changed(_make_params_job("-f", a=1, b=3))
        assert change.only_old == {"2"}
        assert change.only_new == {"3"}
