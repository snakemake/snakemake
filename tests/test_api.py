import sys, os, subprocess
from types import SimpleNamespace
from unittest.mock import MagicMock, patch

from snakemake.executors import local

sys.path.insert(0, os.path.dirname(__file__))

from .common import *
import pytest

from snakemake import api
from snakemake.api import ApiError
from snakemake.settings import types as settings
from snakemake.spawn_jobs import SpawnedJobArgsFactory
from snakemake_interface_executor_plugins.registry import ExecutorPluginRegistry
from snakemake_interface_executor_plugins.settings import CommonSettings, SharedFSUsage
import copy
import pytest


def _make_common_settings(auto_deploy_default_storage_provider: bool) -> CommonSettings:
    """Create a minimal CommonSettings with auto_deploy_default_storage_provider set."""
    return CommonSettings(
        non_local_exec=True,
        implies_no_shared_fs=False,
        job_deploy_sources=False,
        auto_deploy_default_storage_provider=auto_deploy_default_storage_provider,
    )


def _general_args(tmp_path, auto_deploy, **deployment_kwargs):
    """Return SpawnedJobArgsFactory.general_args() of a real workflow."""
    snakefile = tmp_path / "Snakefile"
    snakefile.write_text("rule a:\n    output: 'a.txt'\n    shell: 'touch {output}'\n")
    # from_cli=True avoids actually deploying the requested packages
    with api.SnakemakeApi(settings.OutputSettings(), from_cli=True) as snakemake_api:
        workflow_api = snakemake_api.workflow(
            resource_settings=settings.ResourceSettings(cores=1),
            deployment_settings=settings.DeploymentSettings(**deployment_kwargs),
            snakefile=snakefile,
            workdir=tmp_path,
        )
        workflow = workflow_api.dag().workflow_api._workflow
        workflow.execution_settings = settings.ExecutionSettings()
        workflow.remote_execution_settings = settings.RemoteExecutionSettings()
        workflow.scheduling_settings = settings.SchedulingSettings()
        workflow.group_settings = settings.GroupSettings()
        workflow._prepare_dag(
            forceall=False,
            ignore_incomplete=False,
            lock_warn_only=False,
        )
        return workflow.spawned_job_args_factory.general_args(
            _make_common_settings(auto_deploy_default_storage_provider=auto_deploy)
        )


def test_general_args_auto_deploy_with_default_provider(tmp_path):
    """--workflow-with-pkgs includes the storage plugin packages."""
    args = _general_args(tmp_path, auto_deploy=True)
    assert "--workflow-with-pkgs" in args
    assert "snakemake-storage-plugin-s3" in args


def test_general_args_auto_deploy_disabled(tmp_path):
    """No package args are passed when auto_deploy is disabled and no pkgs given."""
    args = _general_args(tmp_path, auto_deploy=False)
    assert "--with-pkgs" not in args
    assert "--workflow-with-pkgs" not in args


def test_general_args_with_pkgs(tmp_path):
    """User-specified packages are passed to spawned jobs."""
    args = _general_args(
        tmp_path,
        auto_deploy=False,
        with_pkgs=frozenset({"foo-pkg"}),
        workflow_with_pkgs=frozenset({"bar-pkg"}),
    )
    assert "--with-pkgs foo-pkg" in args
    assert "--workflow-with-pkgs" in args
    assert "bar-pkg" in args


def test_deploy_sources(s3_storage):
    s3_prefix, s3_settings = s3_storage

    with api.SnakemakeApi(
        settings.OutputSettings(
            verbose=True,
            show_failed_logs=True,
        ),
    ) as snakemake_api:
        workflow_api = snakemake_api.workflow(
            storage_settings=settings.StorageSettings(
                default_storage_prefix=s3_prefix,
                default_storage_provider="s3",
                shared_fs_usage=frozenset(),
            ),
            resource_settings=settings.ResourceSettings(
                cores=1,
            ),
            storage_provider_settings=s3_settings,
            snakefile=Path(dpath("test_deploy_sources/Snakefile")),
        )
        dag_api = workflow_api.dag()

        workflow = dag_api.workflow_api._workflow
        # add dummy remote execution settings as we do not actually execute here
        # (in reality they are present)
        workflow.remote_execution_settings = settings.RemoteExecutionSettings()
        workflow._prepare_dag(
            forceall=False,
            ignore_incomplete=False,
            lock_warn_only=False,
        )
        workflow._build_dag()
        workflow.upload_sources()

        cmd = workflow.spawned_job_args_factory.precommand(local.common_settings)
        assert cmd

        origdir = os.getcwd()
        env = copy.copy(os.environ)
        env.update(workflow.spawned_job_args_factory.envvars())
        with tempfile.TemporaryDirectory() as tmpdir:
            os.chdir(tmpdir)
            try:
                subprocess.run(cmd, shell=True, check=True, env=env)
            finally:
                os.chdir(origdir)


# ---------------------------------------------------------------------------
# Helpers for TestDryrunExecutorValidation
# ---------------------------------------------------------------------------

# A minimal CommonSettings that represents a *remote* executor which handles
# its own file staging (can_transfer_local_files=True).
_FAKE_REMOTE_COMMON_SETTINGS = CommonSettings(
    non_local_exec=True,  # local_exec == False
    implies_no_shared_fs=False,
    job_deploy_sources=False,
    can_transfer_local_files=True,  # lets shared_fs_usage=frozenset() pass validation
)


def _make_fake_remote_plugin() -> MagicMock:
    """Return a mock executor plugin whose CommonSettings represents a remote
    executor that handles its own file staging (can_transfer_local_files=True)."""
    plugin = MagicMock()
    plugin.common_settings = _FAKE_REMOTE_COMMON_SETTINGS
    return plugin


@pytest.fixture()
def patch_registry_with_fake_remote():
    """Patch ExecutorPluginRegistry.get_plugin so that the sentinel name
    ``"fake_remote"`` resolves to the mock plugin, while all other names
    (e.g. ``"dryrun"``, ``"touch"``, ``"local"``) fall through to the real
    registry.

    This allows tests to inject a controlled CommonSettings without relying on
    any particular third-party executor plugin being installed.
    """
    fake_plugin = _make_fake_remote_plugin()

    # Capture the real function object before patch replaces it on the class.
    _real_get_plugin = ExecutorPluginRegistry.get_plugin
    _registry = ExecutorPluginRegistry()

    def _get_plugin(name: str):
        if name == "fake_remote":
            return fake_plugin
        # Call the real implementation directly, bypassing the patch.
        return _real_get_plugin(_registry, name)

    with patch.object(ExecutorPluginRegistry, "get_plugin", side_effect=_get_plugin):
        yield


def test_remote_snakefile_via_api():
    source_dir = dpath("test_multiple_includes")
    expected_results = source_dir / "expected-results"

    with tempfile.TemporaryDirectory(
        prefix="snakemake-remote-snakefile-api-"
    ) as workdir:
        workdir = Path(workdir)

        with serve_directory(source_dir) as server_url:
            with api.SnakemakeApi(
                settings.OutputSettings(
                    verbose=True,
                    show_failed_logs=True,
                ),
            ) as snakemake_api:
                workflow_api = snakemake_api.workflow(
                    resource_settings=settings.ResourceSettings(cores=1),
                    snakefile=f"{server_url}/Snakefile",
                    workdir=workdir,
                )
                dag_api = workflow_api.dag()
                dag_api.execute_workflow()

        for relpath in get_expected_files(expected_results):
            output = workdir / relpath
            expected = expected_results / relpath
            assert output.exists(), f"Missing output {relpath}"
            assert md5sum(output) == md5sum(expected)


def test_resolve_snakefile_keeps_shorthand_uri():
    path = "gh:snakemake/snakemake@main"

    assert api.resolve_snakefile(path) == path


def test_gui_register_keeps_remote_snakefile():
    pytest.importorskip("flask")
    from snakemake import gui

    def run_snakemake(**kwargs):
        handler = kwargs["log_handler"][0]
        if kwargs.get("list_target_rules"):
            handler({"level": "rule_info", "name": "all"})
        elif kwargs.get("list_resources"):
            handler({"level": "info", "msg": "cores"})

    args = SimpleNamespace(
        target=["all"],
        cluster=None,
        directory=None,
        touch=False,
        force=False,
        forceall=False,
        forcerun=[],
        prioritize=[],
        stats=None,
        keep_going=False,
        jobname="job",
        immediate_submit=False,
        allow_ambiguity=False,
        nolock=False,
        rerun_incomplete=False,
        ignore_incomplete=False,
        jobscript=None,
        notemp=False,
        latency_wait=3,
        snakefile="gh:snakemake/snakemake@main",
    )

    gui.register(run_snakemake, args)

    assert gui.app.extensions["snakefilepath"] == args.snakefile


class TestDryrunExecutorValidation:
    """Regression tests for issue #3973.

    When ``--dry-run`` or ``--touch`` is used, the ``pseudo_executor``
    parameter is set to ``"dryrun"`` or ``"touch"`` to control *how* jobs are
    executed (i.e. not at all, or by just touching outputs). However,
    workflow validation must still run against the *intended* executor
    (``executor``) so that its CommonSettings are checked — not those of the
    dryrun/touch stand-in.

    The key point is that the validation executor and the execution executor
    can have different CommonSettings. For example, an executor that handles
    its own file staging (``can_transfer_local_files=True``) should pass
    ``shared_fs_usage=frozenset()`` validation regardless of whether
    ``--dry-run`` is active. The dryrun and touch executors themselves have
    ``can_transfer_local_files=False``, so if they were mistakenly used for
    validation the check would fail.

    The ``patch_registry_with_fake_remote`` fixture injects a controlled
    CommonSettings under the sentinel name ``"fake_remote"``, so the tests do
    not depend on any specific third-party executor plugin being installed.
    """

    @staticmethod
    def _snakefile():
        return Path(dpath("test_dryrun_executor_validation/Snakefile"))

    def test_dryrun_with_remote_executor_no_shared_fs(
        self, patch_registry_with_fake_remote
    ):
        """Dry-run with an executor whose CommonSettings has
        can_transfer_local_files=True should accept shared_fs_usage=frozenset()
        without requiring a default storage provider.

        Before the fix this raised ApiError because validation ran against the
        dryrun executor's CommonSettings (can_transfer_local_files=False)
        instead of the intended executor's CommonSettings
        (can_transfer_local_files=True).
        """
        with api.SnakemakeApi(
            settings.OutputSettings(verbose=True, show_failed_logs=True),
        ) as snakemake_api:
            workflow_api = snakemake_api.workflow(
                resource_settings=settings.ResourceSettings(cores=1, nodes=3),
                storage_settings=settings.StorageSettings(
                    shared_fs_usage=frozenset(),
                ),
                snakefile=self._snakefile(),
            )
            dag_api = workflow_api.dag()
            # Mock workflow.execute to avoid downstream dryrun-execution side
            # effects; we only care that execute_workflow() validation passes
            # (i.e. does NOT raise) using fake_remote's CommonSettings
            # (can_transfer_local_files=True) instead of the dryrun stand-in's.
            with patch.object(
                dag_api.workflow_api._workflow, "execute"
            ) as mock_execute:
                dag_api.execute_workflow(
                    executor="fake_remote",
                    pseudo_executor="dryrun",
                )
                mock_execute.assert_called_once()
                # Validation and execution use different executors by design:
                # validation runs against the intended executor (fake_remote:
                # non-local, can_transfer_local_files=True), while the actual
                # (non-)execution is handed the dryrun stand-in. Assert on the
                # call that execution received the dryrun plugin and none of the
                # validation executor's settings.
                run_kwargs = mock_execute.call_args.kwargs
                assert run_kwargs["executor_plugin"].common_settings.dryrun_exec
                assert run_kwargs["executor_plugin"].common_settings.local_exec
                # executor_settings belong to the validation executor and must
                # not be carried over to the swapped execution plugin.
                assert run_kwargs["executor_settings"] is None

    def test_touch_with_remote_executor_no_shared_fs(
        self, patch_registry_with_fake_remote
    ):
        """Touch with an executor whose CommonSettings has
        can_transfer_local_files=True should accept shared_fs_usage=frozenset(),
        for the same reason as the dry-run case above.

        workflow.execute is mocked to avoid downstream touch-execution side
        effects; only the validation block in execute_workflow() is under test.
        """
        with api.SnakemakeApi(
            settings.OutputSettings(verbose=True, show_failed_logs=True),
        ) as snakemake_api:
            workflow_api = snakemake_api.workflow(
                resource_settings=settings.ResourceSettings(cores=1, nodes=3),
                storage_settings=settings.StorageSettings(
                    shared_fs_usage=frozenset(),
                ),
                snakefile=self._snakefile(),
            )
            dag_api = workflow_api.dag()
            # Mock workflow.execute to avoid downstream touch-execution side
            # effects; we only care that execute_workflow() validation passes.
            with patch.object(
                dag_api.workflow_api._workflow, "execute"
            ) as mock_execute:
                dag_api.execute_workflow(
                    executor="fake_remote",
                    pseudo_executor="touch",
                )
                mock_execute.assert_called_once()
                # As in the dry-run case, execution must be handed the touch
                # stand-in rather than the fake_remote validation plugin.
                run_kwargs = mock_execute.call_args.kwargs
                assert run_kwargs["executor_plugin"].common_settings.touch_exec
                assert run_kwargs["executor_plugin"].common_settings.local_exec
                assert run_kwargs["executor_settings"] is None

    def test_dryrun_without_pseudo_executor_rejects_no_shared_fs(self):
        """When the dryrun executor is passed as executor= without a
        pseudo_executor override, its own CommonSettings govern validation.
        Because the dryrun executor has can_transfer_local_files=False,
        shared_fs_usage=frozenset() must still be rejected.

        This also verifies the greedy-scheduler fix: because the execution
        executor falls back to executor when no pseudo_executor is supplied, the
        scheduler optimisation fires correctly for direct executor="dryrun" API
        calls too.
        """
        with api.SnakemakeApi(
            settings.OutputSettings(verbose=True, show_failed_logs=True),
        ) as snakemake_api:
            workflow_api = snakemake_api.workflow(
                resource_settings=settings.ResourceSettings(cores=1),
                storage_settings=settings.StorageSettings(
                    shared_fs_usage=frozenset(),
                ),
                snakefile=self._snakefile(),
            )
            dag_api = workflow_api.dag()
            with pytest.raises(ApiError, match="default storage provider"):
                dag_api.execute_workflow(executor="dryrun")

    def test_invalid_pseudo_executor_rejected(self):
        """pseudo_executor only accepts None, "dryrun", or "touch"; any other
        value is rejected with an ApiError before validation/execution begins.
        """
        with api.SnakemakeApi(
            settings.OutputSettings(verbose=True, show_failed_logs=True),
        ) as snakemake_api:
            workflow_api = snakemake_api.workflow(
                resource_settings=settings.ResourceSettings(cores=1),
                storage_settings=settings.StorageSettings(),
                snakefile=self._snakefile(),
            )
            dag_api = workflow_api.dag()
            with pytest.raises(ApiError, match="pseudo_executor must be one of"):
                dag_api.execute_workflow(
                    executor="local",
                    pseudo_executor="htcondor",
                )


def test_deploy_packages_without_packages_does_not_need_uv(tmp_path, monkeypatch):
    from snakemake import runtime_dependencies

    def fail(*args, **kwargs):
        pytest.fail("uv must not be run when no package is requested")

    monkeypatch.setattr(runtime_dependencies.sp, "run", fail)
    monkeypatch.setattr(runtime_dependencies.shutil, "which", lambda name: None)

    runtime_dependencies.RuntimeDependencyManager(tmp_path).deploy_packages()


def test_workdir_directive_logfile_placement(tmp_path):
    """The ``workdir:`` directive must control where ``.snakemake/log`` is created.

    Regression test for https://github.com/snakemake/snakemake/issues/4188: the
    log file used to be set up before the Snakefile was parsed, so it was
    created in the directory Snakemake was launched from, ignoring the
    directive.
    """
    launchdir = tmp_path / "launchdir"
    workdir = tmp_path / "workdir"
    launchdir.mkdir()
    workdir.mkdir()

    snakefile = tmp_path / "Snakefile"
    snakefile.write_text(
        f"workdir: {str(workdir)!r}\n"
        "\n"
        "rule all:\n"
        "    output: 'out.txt'\n"
        "    shell: 'echo hi > {output}'\n"
    )

    # File logging is skipped on dry runs, so this has to be a real run.
    subprocess.run(
        [sys.executable, "-m", "snakemake", "-s", str(snakefile), "--cores", "1"],
        cwd=launchdir,
        check=True,
        capture_output=True,
        text=True,
    )

    # The directive took effect for the outputs ...
    assert (workdir / "out.txt").exists()
    # ... and the log file follows it instead of staying in the launch directory.
    assert list((workdir / ".snakemake" / "log").glob("*.snakemake.log"))
    assert not (launchdir / ".snakemake" / "log").exists()


def test_directory_flag_logfile_placement(tmp_path):
    """``--directory`` keeps controlling where ``.snakemake/log`` is created."""
    launchdir = tmp_path / "launchdir"
    workdir = tmp_path / "workdir"
    launchdir.mkdir()
    workdir.mkdir()

    snakefile = tmp_path / "Snakefile"
    snakefile.write_text(
        "rule all:\n    output: 'out.txt'\n    shell: 'echo hi > {output}'\n"
    )

    subprocess.run(
        [
            sys.executable,
            "-m",
            "snakemake",
            "-s",
            str(snakefile),
            "--directory",
            str(workdir),
            "--cores",
            "1",
        ],
        cwd=launchdir,
        check=True,
        capture_output=True,
        text=True,
    )

    assert (workdir / "out.txt").exists()
    assert list((workdir / ".snakemake" / "log").glob("*.snakemake.log"))
    assert not (launchdir / ".snakemake" / "log").exists()


def test_module_hook_receives_logfile(tmp_path):
    """A module's hook must receive the log file, not an empty list.

    The hooks bind ``log`` when they are registered, which happens while the
    Snakefile is parsed -- before the log file is set up. Resolving it eagerly
    there would hand the hook an empty list and make ``log[0]`` raise.
    """
    module_dir = tmp_path / "mod"
    module_dir.mkdir()
    (module_dir / "Snakefile").write_text(
        "rule a:\n"
        "    output: 'out.txt'\n"
        "    shell: 'echo hi > {output}'\n"
        "\n"
        "onsuccess:\n"
        "    with open('hook_log.txt', 'w') as f:\n"
        "        f.write(log[0])\n"
    )

    snakefile = tmp_path / "Snakefile"
    snakefile.write_text(
        "module mod:\n"
        "    snakefile: 'mod/Snakefile'\n"
        "\n"
        "use rule * from mod as mod_*\n"
        "\n"
        "rule all:\n"
        "    input: 'out.txt'\n"
        "\n"
        "onsuccess:\n"
        "    mod.onsuccess()\n"
    )

    subprocess.run(
        [sys.executable, "-m", "snakemake", "-s", str(snakefile), "--cores", "1"],
        cwd=tmp_path,
        check=True,
        capture_output=True,
        text=True,
    )

    # log[0] did not raise, and the path it wrote is a real log file.
    hook_log = tmp_path / "hook_log.txt"
    assert hook_log.exists(), "the module onsuccess hook did not run"
    assert hook_log.read_text().strip().endswith(".snakemake.log")
