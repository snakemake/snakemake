import asyncio
from collections import defaultdict
from unittest.mock import AsyncMock, MagicMock

import pytest
from snakemake_interface_executor_plugins.settings import ExecMode

# Import api first to resolve the dag <-> workflow circular import.
import snakemake.api  # noqa: F401
from snakemake.dag import DAG
from snakemake.io import AnnotatedString, IOFile, flag
from snakemake.io.flags.access_patterns import AccessPattern
from snakemake.jobs import GroupJob
from snakemake.scheduling.job_scheduler import JobScheduler


def _make_tempfile(name):
    return IOFile(flag(name, "temp"))


class StorageFile(AnnotatedString):
    def __init__(self, name):
        super().__init__(name)
        self.is_storage = True
        self.storage_object = MagicMock()
        self.storage_object.print_query = name
        self.exists_in_storage = AsyncMock(return_value=True)
        self.retrieve_from_storage = AsyncMock()

    def access_pattern(self):
        return AccessPattern.SEQUENTIAL


@pytest.fixture()
def mock_dag():
    """Create a minimal mock DAG with remote_exec=True to test is_needed_tempfile."""
    dag = object.__new__(DAG)

    dag.workflow = MagicMock()
    dag.workflow.subprocess_exec = False
    dag.workflow.remote_exec = True
    dag.workflow.storage_settings = MagicMock()
    dag.workflow.storage_settings.unneeded_temp_files = frozenset()

    dag._finished = set()
    dag._needrun = set()
    dag.depending = defaultdict(lambda: defaultdict(set))
    dag._derived_targetfiles = set()

    return dag


def test_unneeded_temp_files_preserves_explicit_target(mock_dag):
    producer = MagicMock()
    requested = _make_tempfile("requested.tmp")
    unused = _make_tempfile("unused.tmp")
    producer.output = [requested, unused]
    mock_dag.workflow.remote_exec = False
    mock_dag.workflow.storage_settings.notemp = False
    mock_dag._checkpoint_jobs = set()
    mock_dag.targetjobs = set()
    mock_dag.targetfiles = {requested}
    mock_dag._derived_targetfiles = None

    assert list(mock_dag.get_unneeded_temp_files(producer)) == [unused.key()]


def test_temp_file_unneeded_when_no_downstream(mock_dag):
    """A temp file with no downstream consumers should be marked unneeded."""
    producer = MagicMock()
    tempfile = _make_tempfile("output.tmp")
    mock_dag.workflow.remote_exec = False  # assume main process
    mock_dag.depending[producer] = {}

    assert not mock_dag.is_needed_tempfile(producer, tempfile)


def test_temp_file_needed_when_downstream_unfinished(mock_dag):
    """A temp file is still needed if a consuming job has not finished."""
    producer = MagicMock()
    consumer = MagicMock()
    tempfile = _make_tempfile("output.tmp")

    mock_dag.depending[producer] = {consumer: {tempfile}}
    mock_dag._needrun.add(consumer)

    assert mock_dag.is_needed_tempfile(producer, tempfile)


def test_temp_file_unneeded_when_downstream_finished(mock_dag):
    """A temp file becomes unneeded once all consuming jobs have finished."""
    producer = MagicMock()
    consumer = MagicMock()
    tempfile = _make_tempfile("output.tmp")
    mock_dag.workflow.remote_exec = False  # assume main process

    mock_dag.depending[producer] = {consumer: {tempfile}}
    mock_dag._finished.add(consumer)

    assert not mock_dag.is_needed_tempfile(producer, tempfile)


def test_temp_file_needed_remote_exec_empty_unneeded_set(mock_dag):
    """remote_exec with empty unneeded_temp_files  must prevent cleanup.
    Because unneeded_temp_files being emtpy means that all temp files are still
    needed by other subsequent jobs the remote job does not know about.
    """
    producer = MagicMock()
    tempfile = _make_tempfile("output.tmp")

    assert mock_dag.workflow.storage_settings.unneeded_temp_files == frozenset()
    mock_dag.depending[producer] = {}

    assert mock_dag.is_needed_tempfile(producer, tempfile)


def test_temp_file_unneeded_remote_exec_nonempty_unneeded_set(mock_dag):
    """remote_exec with the temp file being unneeded must cleanup."""
    producer = MagicMock()
    tempfile = _make_tempfile("output.tmp")

    mock_dag.workflow.storage_settings.unneeded_temp_files = {tempfile.key()}
    mock_dag.depending[producer] = {}

    assert not mock_dag.is_needed_tempfile(producer, tempfile)


def test_subprocess_exec_always_returns_needed(mock_dag):
    """In subprocess_exec mode, all temp files are reported as needed (no cleanup)."""
    mock_dag.workflow.subprocess_exec = True

    producer = MagicMock()
    tempfile = _make_tempfile("output.tmp")
    mock_dag.depending[producer] = {}

    assert mock_dag.is_needed_tempfile(producer, tempfile)


def test_handle_temp_yields_output_iofile_with_temp_flag(mock_dag):
    """Regression: set intersection in handle_temp must yield the output _IOFile.

    _dependencies stores input _IOFile objects (no temp flag). job_.output has
    output _IOFile objects (with temp flag). The set intersection must preserve
    the output objects so that remove() sees is_flagged(file, "temp") == True.
    """
    from snakemake.io import AnnotatedString, flag as io_flag

    mock_dag.workflow.remote_exec = False  # assume main process

    # Simulate output _IOFile with temp flag
    output_file = AnnotatedString("shared.tmp")
    output_file.flags = {"temp": True, "storage_object": MagicMock()}

    # Simulate input _IOFile without temp flag (as stored in _dependencies)
    input_file = AnnotatedString("shared.tmp")
    input_file.flags = {"storage_object": MagicMock()}

    producer = MagicMock()
    producer.output = [output_file]
    producer.is_checkpoint = False

    consumer = MagicMock()

    mock_dag._dependencies = defaultdict(lambda: defaultdict(set))
    mock_dag._dependencies[consumer] = {producer: {input_file}}
    mock_dag.depending[producer] = {consumer: {input_file}}
    mock_dag._finished.add(consumer)
    mock_dag._needrun = set()

    mock_dag.workflow.storage_settings.notemp = False
    mock_dag.workflow.dryrun = False

    # Collect unneeded files via the same logic as handle_temp
    from functools import partial
    from itertools import filterfalse

    def is_temp(f):
        """Check whether a file object has the temp flag set."""
        return f.flags.get("temp", False)

    results = []
    for job_, files in mock_dag._dependencies[consumer].items():
        tempfiles = set(f for f in job_.output if is_temp(f))
        results.extend(
            filterfalse(
                partial(mock_dag.is_needed_tempfile, job_),
                {f for f in tempfiles if f in files},
            )
        )

    assert len(results) == 1
    # The yielded file must be the OUTPUT object (has temp flag)
    assert results[0] is output_file
    assert results[0].flags.get("temp") is True


@pytest.mark.parametrize("also_missing_internal", [False, True])
def test_retrieve_storage_inputs_skips_batch_outputs(mock_dag, also_missing_internal):
    internal = StorageFile("internal")
    other_batch_output = StorageFile("other-batch-output")
    external = StorageFile("external")
    before_update = StorageFile("before-update")
    before_update.flags["before_update"] = True
    norun_output = StorageFile("norun-output")
    producer = MagicMock(is_norun=False, input=[], output=[StorageFile("internal")])
    consumer = MagicMock(
        is_norun=False,
        input=[internal, other_batch_output, external, before_update, norun_output],
        output=[],
    )
    group = MagicMock(spec=GroupJob)
    group.jobs = [consumer, producer]
    updated_output = StorageFile("before-update")
    updated_output.flags["update"] = True
    other_producer = MagicMock(
        is_norun=False, input=[], output=[other_batch_output, updated_output]
    )
    norun = MagicMock(is_norun=True, input=[], output=[norun_output])
    mock_dag.is_external_input = MagicMock(return_value=True)

    asyncio.run(
        mock_dag.retrieve_storage_inputs(
            [group, other_producer, norun], also_missing_internal=also_missing_internal
        )
    )

    internal.retrieve_from_storage.assert_not_awaited()
    other_batch_output.retrieve_from_storage.assert_not_awaited()
    external.retrieve_from_storage.assert_awaited_once()
    norun_output.retrieve_from_storage.assert_awaited_once()
    before_update.retrieve_from_storage.assert_awaited_once()
    assert before_update.storage_object.is_ondemand_eligible is False
    assert external.storage_object.is_ondemand_eligible is True


@pytest.mark.parametrize("also_missing_internal", [False, True])
def test_retrieve_storage_inputs_keeps_existing_internal_inputs(
    mock_dag, also_missing_internal
):
    previous_output = StorageFile("previous-output")
    consumer = MagicMock(is_norun=False, input=[previous_output], output=[])
    mock_dag.is_external_input = MagicMock(return_value=False)

    asyncio.run(
        mock_dag.retrieve_storage_inputs(
            [consumer], also_missing_internal=also_missing_internal
        )
    )

    assert previous_output.retrieve_from_storage.await_count == int(
        also_missing_internal
    )


@pytest.mark.parametrize("file_flag", ["pipe", "service", "nodelocal"])
def test_store_storage_outputs_skips_special_outputs(mock_dag, file_flag):
    class StorageFile(AnnotatedString):
        def __init__(self, name):
            super().__init__(name)
            self.is_storage = True
            self.stored = False

        async def exists_local(self):
            return True

        async def store_in_storage(self):
            self.stored = True

        async def exists_in_storage(self):
            return False

    special = StorageFile("special")
    special.flags[file_flag] = True
    output = StorageFile("output")
    log = StorageFile("log")
    job = MagicMock()
    job.output = [special, output]
    job.benchmark = None
    job.log = [log]
    mock_dag.needrun_jobs = lambda exclude_finished: [job]
    mock_dag.toposorted = lambda jobs: [jobs]
    mock_dag.finished = lambda job: True

    asyncio.run(mock_dag.store_storage_outputs())

    assert not special.stored
    assert output.stored
    assert log.stored


def _make_scheduler(mode):
    scheduler = object.__new__(JobScheduler)
    scheduler.workflow = MagicMock()
    scheduler.workflow.exec_mode = mode
    scheduler.workflow.dryrun = False
    scheduler.workflow.remote_execution_settings.immediate_submit = False
    scheduler.workflow.async_run.side_effect = asyncio.run
    scheduler.workflow.dag.finish = AsyncMock()
    scheduler.touch = False
    scheduler.handle_job_success = False
    scheduler.update_resources = False
    scheduler.print_progress = False
    scheduler.update_checkpoint_dependencies = False
    scheduler._input_sizes = {}
    scheduler.running = set()
    scheduler.failed = set()
    scheduler._free_resources = MagicMock()
    scheduler.get_executor = MagicMock()
    return scheduler


@pytest.mark.parametrize(
    "mode,is_local,expected",
    [
        (ExecMode.DEFAULT, True, True),
        (ExecMode.DEFAULT, False, False),
        (ExecMode.REMOTE, True, False),
        (ExecMode.SUBPROCESS, True, False),
    ],
)
@pytest.mark.parametrize("outcome", ["success", "execution_error", "postprocess_error"])
def test_scheduler_stores_only_local_main_process_jobs(
    mode, is_local, expected, outcome
):
    scheduler = _make_scheduler(mode)

    job = MagicMock()
    job.is_local = is_local
    job.is_group.return_value = False
    job.output = []
    job.restart_times = 0
    job.attempt = 1
    job.postprocess = AsyncMock()
    scheduler.running.add(job)
    scheduler._tofinish = [job]

    if outcome == "execution_error":
        scheduler._handle_error(job)
        call = job.postprocess.await_args
    else:
        if outcome == "postprocess_error":
            from snakemake.exceptions import WorkflowError

            job.postprocess.side_effect = [WorkflowError("test"), None]
        scheduler._finish_jobs()
        call = job.postprocess.await_args

    assert call.kwargs["store_in_storage"] is expected


@pytest.mark.parametrize("failed", [False, True])
def test_remote_group_stores_each_file_once(mock_dag, failed):
    class StorageFile(AnnotatedString):
        def __init__(self, name):
            super().__init__(name)
            self.is_storage = True
            self.should_not_be_retrieved_from_storage = False
            self.store_in_storage = AsyncMock()
            self.exists_local = AsyncMock(return_value=True)
            self.exists_in_storage = AsyncMock(return_value=True)
            self.mtime = AsyncMock(return_value=MagicMock(storage=lambda: 1))
            self.touch = MagicMock()

    mock_dag.workflow.keep_storage_local_at_runtime = True
    jobs = []
    for i in range(2):
        job = MagicMock()
        job.output = [StorageFile(f"output{i}")]
        job.log = [StorageFile(f"log{i}")]
        job.benchmark = StorageFile(f"benchmark{i}")
        job.input = []
        job.is_local = True

        async def postprocess(
            *, store_in_storage=True, error=False, _job=job, **kwargs
        ):
            await mock_dag.handle_storage(
                _job, store_in_storage=store_in_storage, store_only_log=error
            )

        job.postprocess = AsyncMock(side_effect=postprocess)
        jobs.append(job)

    mock_dag.needrun_jobs = lambda exclude_finished: jobs
    mock_dag.toposorted = lambda jobs: [jobs]
    mock_dag.finished = lambda job: not failed or job is jobs[0]

    remote = _make_scheduler(ExecMode.REMOTE)
    remote._tofinish = [jobs[0]] if failed else jobs
    remote._finish_jobs()
    if failed:
        remote.running.add(jobs[1])
        jobs[1].restart_times = 0
        jobs[1].attempt = 1
        remote._handle_error(jobs[1])
    asyncio.run(mock_dag.store_storage_outputs())

    async def postprocess_group(**kwargs):
        for job in jobs:
            await job.postprocess(**kwargs)

    group = MagicMock()
    group.is_local = False
    group.is_group.return_value = True
    group.jobs = jobs
    group.postprocess = AsyncMock(side_effect=postprocess_group)
    group.restart_times = 0
    group.attempt = 1
    main = _make_scheduler(ExecMode.DEFAULT)
    if failed:
        main.running.add(group)
        main._handle_error(group)
    else:
        main._tofinish = [group]
        main._finish_jobs()

    for job in jobs:
        job.log[0].store_in_storage.assert_awaited_once()
        if not failed or job is jobs[0]:
            job.output[0].store_in_storage.assert_awaited_once()
            job.benchmark.store_in_storage.assert_awaited_once()
        else:
            job.output[0].store_in_storage.assert_not_awaited()
            job.benchmark.store_in_storage.assert_not_awaited()
