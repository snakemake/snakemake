"""Regression tests for benchmarks on macOS.

There, psutil.Process.memory_full_info() raises AccessDenied for the processes of the
job, and psutil.Process.io_counters() does not exist. Statistics that can still be
read must be recorded, and only the others reported as NA.

See: https://github.com/snakemake/snakemake/issues/4441
"""

from types import SimpleNamespace
from unittest.mock import MagicMock

import psutil

import snakemake.benchmark
from snakemake.benchmark import BenchmarkRecord, BenchmarkTimer

MIB = 1024 * 1024
PID = 12345


def _macos_proc():
    """Return a mock psutil.Process that behaves like a job process on macOS."""
    proc = MagicMock()
    proc.pid = PID
    proc.name.return_value = "bash"
    proc.children.return_value = []
    proc.memory_full_info.side_effect = psutil.AccessDenied(PID)
    proc.memory_info.return_value = SimpleNamespace(rss=100 * MIB, vms=200 * MIB)
    proc.cpu_percent.return_value = 50.0
    proc.cpu_times.return_value = SimpleNamespace(user=1.0, system=0.5)
    del proc.io_counters
    return proc


def _sample(proc, times=1):
    """Return the benchmark record after sampling proc the given number of times."""
    timer = BenchmarkTimer.__new__(BenchmarkTimer)
    timer.main = proc
    timer.bench_record = BenchmarkRecord(running_time=10.0)
    timer.procs = {}
    for _ in range(times):
        timer.work()
    return timer.bench_record


def _stats(record):
    return dict(zip(record.get_header(), record.to_tsv(extended_fmt=False).split("\t")))


def _warning(record, monkeypatch):
    """Return the only warning logged when reporting the record."""
    logger = MagicMock()
    monkeypatch.setattr(snakemake.benchmark, "logger", logger)
    record.get_benchmarks()
    logger.warning.assert_called_once()
    return logger.warning.call_args.args[0]


def test_only_unavailable_statistics_are_na():
    stats = _stats(_sample(_macos_proc()))

    assert stats["max_rss"] == "100.00"
    assert stats["max_vms"] == "200.00"
    assert stats["cpu_time"] == "1.50"
    assert stats["mean_load"] == "0.00"
    unavailable = {name for name, value in stats.items() if value == "NA"}
    assert unavailable == {"max_uss", "max_pss", "io_in", "io_out"}


def test_missing_io_counters_does_not_discard_full_memory_info():
    """memory_full_info() works for the Snakemake process itself, but has no pss."""
    proc = _macos_proc()
    proc.memory_full_info.side_effect = None
    proc.memory_full_info.return_value = SimpleNamespace(
        rss=100 * MIB, vms=200 * MIB, uss=80 * MIB
    )

    stats = _stats(_sample(proc))

    assert stats["max_rss"] == "100.00"
    assert stats["max_uss"] == "80.00"
    assert stats["max_pss"] == "NA"


def test_warning_states_why_memory_could_not_be_read(monkeypatch):
    proc = _macos_proc()
    proc.memory_info.side_effect = psutil.AccessDenied(PID)

    warning = _warning(_sample(proc, times=2), monkeypatch)

    assert warning.count("AccessDenied") == 1


def test_warning_states_unexpected_attribute_error(monkeypatch):
    proc = _macos_proc()
    proc.cpu_times.side_effect = AttributeError("no cpu times")

    assert "no cpu times" in _warning(_sample(proc), monkeypatch)
