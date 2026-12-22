from snakemake.runtime_dependencies import RuntimeDependencyManager
from snakemake.settings.enums import ChangeType

__author__ = "Johannes Köster"
__copyright__ = "Copyright 2022, Johannes Köster"
__email__ = "johannes.koester@uni-due.de"
__license__ = "MIT"

from abc import ABC
from dataclasses import dataclass, field
import functools
import hashlib
from pathlib import Path
import sys
from typing import Dict, List, Mapping, Optional
import os
import tarfile
from snakemake.common.constants import MIN_PY_VERSION, SNAKEFILE_CHOICES
from snakemake.common.misc import async_run
from snakemake.settings.types import (
    GroupSettings,
    SchedulingSettings,
    WorkflowSettings,
    GlobalReportSettings,
)

if sys.version_info < MIN_PY_VERSION:
    raise ValueError(
        f"Snakemake requires at least Python {'.'.join(map(str, MIN_PY_VERSION))}."
    )

from snakemake.common.workdir_handler import WorkdirHandler
from snakemake.settings.types import (
    DAGSettings,
    DeploymentSettings,
    ExecutionSettings,
    OutputSettings,
    ConfigSettings,
    RemoteExecutionSettings,
    ResourceSettings,
    StorageSettings,
    SharedFSUsage,
)
from snakemake.scheduling.greedy import SchedulerSettings as GreedySchedulerSettings
from snakemake.scheduling.milp import SchedulerSettings as IlpSchedulerSettings

from snakemake_interface_executor_plugins.settings import ExecMode, ExecutorSettingsBase
from snakemake_interface_executor_plugins.registry import ExecutorPluginRegistry
from snakemake_interface_common.exceptions import ApiError
from snakemake_interface_storage_plugins.registry import StoragePluginRegistry
from snakemake_interface_common.plugin_registry.plugin import TaggedSettings
from snakemake_interface_report_plugins.settings import ReportSettingsBase
from snakemake_interface_report_plugins.registry import ReportPluginRegistry
from snakemake_interface_logger_plugins.base import LogHandlerBase
from snakemake_interface_scheduler_plugins.settings import SchedulerSettingsBase
from snakemake_interface_scheduler_plugins.registry import SchedulerPluginRegistry
from snakemake_interface_software_deployment_plugins.settings import (
    SoftwareDeploymentSettingsBase,
)

from snakemake.workflow import Workflow
from snakemake.exceptions import print_exception
from snakemake.logging import LoggerManager, logger
from snakemake.shell import shell
from snakemake.common.misc import (
    is_local_file,
)
from snakemake.resources import Resources


class ApiBase(ABC):
    def __post_init__(self):
        self._check()

    def _check(self):
        # nothing to check by default
        # override in subclasses if needed
        pass


def resolve_snakefile(path: Optional[Path | str], allow_missing: bool = False):
    """Get path or URI to the snakefile.

    Arguments
    ---------
    path: Optional[Path | str] -- The path or URI to the snakefile. If not provided,
    default locations will be tried.
    """
    if path is None:
        for p in SNAKEFILE_CHOICES:
            if p.exists():
                return p
        if not allow_missing:
            raise ApiError(
                f"No Snakefile found, tried {', '.join(map(str, SNAKEFILE_CHOICES))}."
            )

    if isinstance(path, str) and is_local_file(path):
        return Path(path)

    return path


@dataclass
class SnakemakeApi(ApiBase):
    """The Snakemake API.

    Arguments
    ---------

    output_settings: OutputSettings -- The output settings for the Snakemake API.
    """

    output_settings: OutputSettings = field(default_factory=OutputSettings)
    logger_manager: LoggerManager = field(init=False)
    from_cli: bool = False
    _workflow_api: Optional["WorkflowApi"] = field(init=False, default=None)
    _is_in_context: bool = field(init=False, default=False)

    def __post_init__(self):
        self.logger_manager = LoggerManager(logger, self.output_settings)

    def workflow(
        self,
        resource_settings: ResourceSettings,
        config_settings: Optional[ConfigSettings] = None,
        storage_settings: Optional[StorageSettings] = None,
        workflow_settings: Optional[WorkflowSettings] = None,
        deployment_settings: Optional[DeploymentSettings] = None,
        storage_provider_settings: Optional[Mapping[str, TaggedSettings]] = None,
        software_deployment_provider_settings: Optional[
            Mapping[str, SoftwareDeploymentSettingsBase]
        ] = None,
        snakefile: Optional[Path | str] = None,
        workdir: Optional[Path] = None,
    ):
        """Create the workflow API.

        Note that if provided, this also changes to the provided workdir.
        It will change back to the previous working directory when the workflow API object is deleted.

        Arguments
        ---------
        config_settings: ConfigSettings -- The config settings for the workflow.
        resource_settings: ResourceSettings -- The resource settings for the workflow.
        storage_settings: StorageSettings -- The storage settings for the workflow.
        snakefile: Optional[Path | str] -- The path or URI to the snakefile. If not provided, default locations will be tried.
        workdir: Optional[Path] -- The path to the working directory. If not provided, the current working directory will be used.
        """

        if config_settings is None:
            config_settings = ConfigSettings()
        if storage_settings is None:
            storage_settings = StorageSettings()
        if workflow_settings is None:
            workflow_settings = WorkflowSettings()
        if deployment_settings is None:
            deployment_settings = DeploymentSettings()
        if storage_provider_settings is None:
            storage_provider_settings = {}

        if not self.from_cli:
            # this is only needed if the API is called directly, without going through the CLI
            self._deploy_runtime_dependencies(deployment_settings, update=False)

        self._check_is_in_context()

        self._check_default_storage_provider(storage_settings=storage_settings)

        snakefile = resolve_snakefile(snakefile)
        # NOTE: the log file is deliberately not set up here. A `workdir:`
        # directive in the Snakefile only takes effect while the Snakefile is
        # parsed, which happens later, so it is set up in
        # `WorkflowApi._include_snakefile()` instead.
        self._workflow_api = WorkflowApi(
            snakemake_api=self,
            snakefile=snakefile,
            workdir=workdir,
            config_settings=config_settings,
            resource_settings=resource_settings,
            storage_settings=storage_settings,
            workflow_settings=workflow_settings,
            deployment_settings=deployment_settings,
            storage_provider_settings=storage_provider_settings,
            software_deployment_provider_settings=software_deployment_provider_settings,
        )

        return self._workflow_api

    def _deploy_runtime_dependencies(
        self, deployment_settings: DeploymentSettings, update: bool
    ):
        runtime_dep_manager = RuntimeDependencyManager(
            deployment_settings.deployment_prefix
        )
        runtime_dep_manager.add_global_packages(*deployment_settings.with_pkgs)
        runtime_dep_manager.add_workflow_packages(
            *deployment_settings.workflow_with_pkgs
        )
        runtime_dep_manager.deploy_packages(update)

    def _cleanup(self):
        """Cleanup the workflow."""
        if self.output_settings.keep_logger:
            import warnings

            warnings.warn(
                "OutputSettings.keep_logger is deprecated and will be removed in v10.0. "
                "If you rely on this behavior, please open an issue describing your use case.",
                FutureWarning,
                stacklevel=2,
            )
        else:
            self.logger_manager.stop()

        if self._workflow_api is not None:
            self._workflow_api._workdir_handler.change_back()
            if self._workflow_api._workflow_store is not None:
                self._workflow_api._workflow_store.tear_down()

    def update_with_pkgs(self, deployment_settings: DeploymentSettings):
        """Update the with_pkgs and workflow_with_pkgs dependencies to the latest compatible versions."""
        self._deploy_runtime_dependencies(deployment_settings, update=True)

    def deploy_sources(
        self,
        query: str,
        checksum: str,
        storage_settings: StorageSettings,
        storage_provider_settings: Dict[str, TaggedSettings],
    ):
        """Deploy workflow sources from the default storage provider."""
        if (
            storage_settings.default_storage_provider is None
            or storage_settings.default_storage_prefix is None
        ):
            raise ApiError(
                "A default storage provider and prefix has to be set for deployment of "
                "sources."
            )

        self._check_default_storage_provider(storage_settings=storage_settings)

        plugin = StoragePluginRegistry().get_plugin(
            storage_settings.default_storage_provider
        )
        if not plugin.is_read_write():
            raise ApiError(
                f"Default storage provider {storage_settings.default_storage_provider} "
                "is not a read-write storage provider."
            )

        plugin_settings = storage_provider_settings.get(
            storage_settings.default_storage_provider
        ).get_settings(None)

        if plugin_settings is not None:
            plugin.validate_settings(plugin_settings)

        provider_instance = plugin.storage_provider(
            logger=logger,
            local_prefix=storage_settings.local_storage_prefix,
            settings=plugin_settings,
            is_default=True,
            wait_for_free_local_storage=storage_settings.wait_for_free_local_storage,
        )
        query_validity = provider_instance.is_valid_query(query)
        if not query_validity:
            raise ApiError(
                f"Error when applying default storage provider "
                f"{storage_settings.default_storage_provider} to upload workflow "
                f"sources. {query_validity}"
            )
        storage_object = provider_instance.object(query)
        async_run(storage_object.managed_retrieve())
        with open(storage_object.local_path(), "rb") as f:
            obtained_checksum = hashlib.file_digest(f, "sha256").hexdigest()
        if obtained_checksum != checksum:
            raise ApiError(
                f"Checksum of retrieved sources ({obtained_checksum}) does not match "
                f"expected checksum ({checksum})."
            )
        with tarfile.open(storage_object.local_path(), "r") as tar:
            tar.extractall()

    def print_exception(self, ex: Exception):
        """Print an exception during workflow execution in a human readable way
        (with adjusted line numbers for exceptions raised in Snakefiles and stack
        traces that hide Snakemake internals for better readability).

        Arguments
        ---------
        ex: Exception -- The exception to print.
        """
        linemaps = dict()
        if (
            self._workflow_api is not None
            and self._workflow_api._workflow_store is not None
        ):
            linemaps = self._workflow_api._workflow_store.linemaps
        print_exception(ex, linemaps)

    def get_log_handlers(self) -> List[LogHandlerBase]:
        """Return the list of instantiated plugin log handlers.

        This method provides access to the :class:`LogHandlerBase` objects that were
        instantiated during logger setup. This is useful for testing utilities
        that need to inspect logger state after workflow execution.

        Returns
        -------
        List[LogHandlerBase]
            List of instantiated log handler objects from logger plugins.
            Returns an empty list if no plugin handlers were set up.
        """
        return self.logger_manager.get_log_handlers()

    def _check_is_in_context(self):
        if not self._is_in_context:
            raise ApiError(
                "This method can only be called when SnakemakeApi is used within a with "
                "statement."
            )

    def _check_default_storage_provider(self, storage_settings: StorageSettings):
        if storage_settings.default_storage_provider is not None:
            plugin = StoragePluginRegistry().get_plugin(
                storage_settings.default_storage_provider
            )
            if not plugin.is_read_write():
                raise ApiError(
                    f"Default storage provider {storage_settings.default_storage_provider} "
                    "is not a read-write storage provider."
                )

    def __enter__(self):
        self._is_in_context = True
        return self

    def __exit__(self, exc_type, exc_value, traceback):
        self._is_in_context = False
        self._cleanup()


def _no_dag(method):
    @functools.wraps(method)
    def _handle_no_dag(self: "WorkflowApi", *args, **kwargs):
        self.resource_settings.cores = 1
        return method(self, *args, **kwargs)

    return _handle_no_dag


@dataclass
class WorkflowApi(ApiBase):
    """The workflow API.

    Arguments
    ---------
    snakemake_api: SnakemakeApi -- The Snakemake API.
    snakefile: Path -- The path to the snakefile.
    config_settings: ConfigSettings -- The config settings for the workflow.
    resource_settings: ResourceSettings -- The resource settings for the workflow.
    """

    snakemake_api: SnakemakeApi
    snakefile: Path | str
    workdir: Optional[Path]
    config_settings: ConfigSettings
    resource_settings: ResourceSettings
    storage_settings: StorageSettings
    workflow_settings: WorkflowSettings
    deployment_settings: DeploymentSettings
    storage_provider_settings: Mapping[str, TaggedSettings]
    software_deployment_provider_settings: Mapping[str, SoftwareDeploymentSettingsBase]

    _workflow_store: Optional[Workflow] = field(init=False, default=None)
    _workdir_handler: Optional[WorkdirHandler] = field(init=False)
    _dag_settings: Optional[DAGSettings] = field(init=False, default=None)

    def _include_snakefile(self, workflow, **kwargs) -> None:
        """Parse the Snakefile and only then set up the log file.

        A `workdir:` directive changes the working directory while the Snakefile
        is parsed. Setting up the log file before that would create
        `.snakemake/log` in the directory Snakemake was launched from, ignoring
        the directive -- and fail outright when that directory is not writable.

        Once parsing is done, the current working directory is the workflow's
        working directory, whether it was set by `--directory` or by the
        directive, so no explicit workdir has to be passed on.
        """
        try:
            workflow.include(self.snakefile, **kwargs)
        finally:
            # Also set up the log file when parsing failed, so that the
            # diagnostics buffered until now are still written somewhere. The
            # directory is then whatever the parse reached -- possibly the
            # launch directory, if the directive had not run yet.
            self.snakemake_api.logger_manager.setup_logfile()

    def dag(
        self,
        dag_settings: Optional[DAGSettings] = None,
    ):
        """Create a DAG API.

        Arguments
        ---------
        dag_settings: DAGSettings -- The DAG settings for the DAG API.
        """
        if dag_settings is None:
            dag_settings = DAGSettings()

        return DAGApi(
            self.snakemake_api,
            self,
            dag_settings=dag_settings,
        )

    @_no_dag
    def lint(self, json: bool = False):
        """Lint the workflow.

        Arguments
        ---------
        json: bool -- Whether to print the linting results as JSON.

        Returns
        -------
        True if any lints were printed
        """
        workflow = self._get_workflow(check_envvars=False)
        self._workflow_store = workflow
        self._include_snakefile(
            workflow, overwrite_default_target=True, print_compilation=False
        )
        workflow.check()
        return workflow.lint(json=json)

    @_no_dag
    def list_rules(self, only_targets: bool = False):
        """List the rules of the workflow.

        Arguments
        ---------
        only_targets: bool -- Whether to only list target rules.
        """
        self._workflow.list_rules(only_targets=only_targets)

    @_no_dag
    def list_resources(self):
        """List the resources of the workflow."""
        self._workflow.list_resources()

    @_no_dag
    def print_compilation(self):
        """Print the pure python compilation of the workflow."""
        workflow = self._get_workflow()
        self._include_snakefile(workflow, print_compilation=True)

    @property
    def _workflow(self):
        if self._workflow_store is None:
            workflow = self._get_workflow()
            if self._dag_settings is not None:
                workflow.dag_settings = self._dag_settings
            self._workflow_store = workflow
            self._include_snakefile(
                workflow, overwrite_default_target=True, print_compilation=False
            )
            workflow.check()
        return self._workflow_store

    def _get_workflow(self, **kwargs):
        from snakemake.workflow import Workflow

        if "group_settings" not in kwargs:
            # just init with defaults, can be overwritten later
            kwargs["group_settings"] = GroupSettings()

        return Workflow(
            config_settings=self.config_settings,
            resource_settings=self.resource_settings,
            workflow_settings=self.workflow_settings,
            logger_manager=self.snakemake_api.logger_manager,
            deployment_settings=self.deployment_settings,
            storage_settings=self.storage_settings,
            output_settings=self.snakemake_api.output_settings,
            overwrite_workdir=self.workdir,
            storage_provider_settings=self.storage_provider_settings,
            software_deployment_provider_settings=self.software_deployment_provider_settings,
            **kwargs,
        )

    def __post_init__(self):
        self._workdir_handler = None
        super().__post_init__()
        if isinstance(self.snakefile, Path):
            self.snakefile = self.snakefile.absolute()
        self._workdir_handler = WorkdirHandler(self.workdir)
        self._workdir_handler.change_to()

    def _check(self):
        if isinstance(self.snakefile, Path) and not self.snakefile.exists():
            raise ApiError(f'Snakefile "{self.snakefile}" not found.')


@dataclass
class DAGApi(ApiBase):
    """The DAG API.

    Arguments
    ---------
    snakemake_api: SnakemakeApi -- The Snakemake API.
    workflow_api: WorkflowApi -- The workflow API.
    dag_settings: DAGSettings -- The DAG settings for the DAG API.
    """

    snakemake_api: SnakemakeApi
    workflow_api: WorkflowApi
    dag_settings: DAGSettings

    def __post_init__(self):
        # Hand the settings over without touching workflow_api._workflow: that
        # property builds the Workflow and parses the Snakefile, and doing so
        # here means it happens before the no-execution modes below have
        # supplied their defaults (see _no_exec). The Workflow snapshots
        # resource_settings.cores when it is constructed, so a Snakefile using
        # `threads: workflow.cores` would then fail for --summary, --dag and
        # friends even though those never run a job.
        self.workflow_api._dag_settings = self.dag_settings
        if self.workflow_api._workflow_store is not None:
            # Already built, e.g. because lint() ran first: apply directly.
            self.workflow_api._workflow_store.dag_settings = self.dag_settings

    def execute_workflow(
        self,
        executor: str = "local",
        pseudo_executor: Optional[str] = None,
        execution_settings: Optional[ExecutionSettings] = None,
        remote_execution_settings: Optional[RemoteExecutionSettings] = None,
        scheduling_settings: Optional[SchedulingSettings] = None,
        group_settings: Optional[GroupSettings] = None,
        executor_settings: Optional[ExecutorSettingsBase] = None,
        updated_files: Optional[List[str]] = None,
        scheduler_settings: Optional[SchedulerSettingsBase] = None,
        greedy_scheduler_settings: Optional[GreedySchedulerSettings] = None,
    ):
        """Execute the workflow.

        Arguments
        ---------
        executor: str -- The executor to use for workflow/args validation, e.g. whatever a workflow
            passes via '--executor'.
        pseudo_executor: Optional[str] -- An optional pseudo-executor that overrides the
            actual execution while validation is still performed against the intended
            'executor'. This is used for "dryrun" and "touch", which need to execute the
            jobs themselves (i.e. not at all, or by merely touching outputs) rather than
            via the intended executor. Validating against 'executor' ensures that dry-run
            and touch accurately reflect the real execution environment. Must be one of
            None, "dryrun", or "touch". If None, execution uses 'executor'.
        execution_settings: ExecutionSettings -- The execution settings for the workflow.
        resource_settings: ResourceSettings -- The resource settings for the workflow.
        remote_execution_settings: RemoteExecutionSettings -- The remote execution settings for the workflow.
        executor_settings: Optional[ExecutorSettingsBase] -- The executor settings for the workflow.
        updated_files: Optional[List[str]] -- An optional list where Snakemake will put all updated files.
        """

        if pseudo_executor is not None and pseudo_executor not in ("dryrun", "touch"):
            raise ApiError(
                "pseudo_executor must be one of None, 'dryrun', or 'touch', "
                f"got {pseudo_executor!r}."
            )

        if execution_settings is None:
            execution_settings = ExecutionSettings()
        if remote_execution_settings is None:
            remote_execution_settings = RemoteExecutionSettings()
        if scheduling_settings is None:
            scheduling_settings = SchedulingSettings()
        if group_settings is None:
            group_settings = GroupSettings()

        # Parse the Snakefile before the checks below. DAGApi used to do this
        # while it was being constructed, so a Snakefile that does not even
        # parse reported its syntax error rather than, say, the missing --cores
        # (see tests/tests.py::test_issue3875). Execution needs the workflow in
        # any case, so there is nothing to defer here.
        workflow = self.workflow_api._workflow

        if (
            remote_execution_settings.immediate_submit
            and not self.workflow_api.storage_settings.notemp
        ):
            raise ApiError(
                "immediate_submit has to be combined with notemp (it does not support temp file handling)"
            )

        # Resolve the executor used for actual (non-)execution. A pseudo-executor
        # ("dryrun"/"touch") overrides the intended executor; otherwise execution
        # uses the intended executor itself. Falling back to 'executor' ensures
        # that direct API calls using executor="dryrun" or executor="touch"
        # (without a pseudo_executor) still trigger the greedy-scheduler
        # optimisation below.
        actual_executor = pseudo_executor or executor

        executor_plugin_registry = ExecutorPluginRegistry()
        executor_plugin = executor_plugin_registry.get_plugin(executor)

        if executor_settings is not None:
            executor_plugin.validate_settings(executor_settings)

        if executor_plugin.common_settings.implies_no_shared_fs:
            # no shared FS at all
            self.workflow_api.storage_settings.shared_fs_usage = frozenset()

        if (
            executor_plugin.common_settings.local_exec
            and not executor_plugin.common_settings.dryrun_exec
            and self.workflow_api.workflow_settings.exec_mode == ExecMode.DEFAULT
        ):
            logger.info("Assuming unrestricted shared filesystem usage.")
            self.workflow_api.storage_settings.shared_fs_usage = SharedFSUsage.all()
        if executor_plugin.common_settings.job_deploy_sources:
            remote_execution_settings.job_deploy_sources = True

        if (
            self.workflow_api.workflow_settings.exec_mode == ExecMode.DEFAULT
            and SharedFSUsage.INPUT_OUTPUT
            not in self.workflow_api.storage_settings.shared_fs_usage
            and (
                not self.workflow_api.storage_settings.default_storage_provider
                or self.workflow_api.storage_settings.default_storage_prefix is None
            )
            and executor_plugin.common_settings.can_transfer_local_files is False
        ):
            raise ApiError(
                "If no shared filesystem is assumed for input and output files, a "
                "default storage provider (--default-storage-provider) and "
                "default storage prefix (--default-storage-prefix) has to be set. "
                "See https://snakemake.github.io/snakemake-plugin-catalog for possible "
                "storage provider plugins."
            )
        if (
            executor_plugin.common_settings.local_exec
            and not executor_plugin.common_settings.dryrun_exec
            and self.workflow_api.workflow_settings.exec_mode == ExecMode.DEFAULT
            and self.workflow_api.storage_settings.shared_fs_usage
            != SharedFSUsage.all()
        ):
            raise ApiError(
                "For local execution, --shared-fs-usage has to be unrestricted."
            )

        if executor_plugin.common_settings.local_exec:
            if (
                not executor_plugin.common_settings.dryrun_exec
                and not executor_plugin.common_settings.touch_exec
            ):
                if self.workflow_api.resource_settings.cores is None:
                    raise ApiError(
                        "cores have to be specified for local execution "
                        "(use --cores N with N being a number >= 1 or 'all')"
                    )
                # clean up all previously recorded jobids.
                shell.cleanup()
            else:
                # set cores if that is not done yet
                if self.workflow_api.resource_settings.cores is None:
                    self.workflow_api.resource_settings.cores = 1
            if (
                execution_settings.debug
                and self.workflow_api.resource_settings.cores > 1
            ):
                raise ApiError(
                    "debug mode cannot be used with multi-core execution, "
                    "please enforce a single core by setting --cores 1"
                )
        else:
            if self.workflow_api.resource_settings.nodes is None:
                raise ApiError(
                    "maximum number of parallel jobs/used nodes has to be specified for remote execution "
                    "(use --jobs N with N being a number >= 1)"
                )
            # non local execution
            if self.workflow_api.resource_settings.default_resources is None:
                # use full default resources if in cluster or cloud mode
                self.workflow_api.resource_settings.default_resources = (
                    Resources.default("full")
                )
            if execution_settings.edit_notebook is not None:
                raise ApiError(
                    "notebook edit mode is only allowed with local execution."
                )
            if execution_settings.debug:
                raise ApiError("debug mode cannot be used with non-local execution")

        # Note: use_threads is derived from the validation executor's
        # CommonSettings (executor_plugin), not from the actual executor
        # (run_executor_plugin, resolved later below). When executor is a
        # remote plugin (local_exec=False) but actual_executor is "dryrun"
        # or "touch" (local_exec=True), use_threads will be forced True even
        # though no real work is done. This is semantically imprecise but
        # harmless in practice: threading overhead is irrelevant when
        # dryrun/touch jobs complete near-instantly.
        execution_settings.use_threads = (
            execution_settings.use_threads
            or (os.name not in ["posix"])
            or not executor_plugin.common_settings.local_exec
        )

        scheduler = scheduling_settings.scheduler

        if greedy_scheduler_settings is None:
            greedy_scheduler_settings = GreedySchedulerSettings()

        if (
            actual_executor in ("touch", "dryrun")
            or remote_execution_settings.immediate_submit
        ):
            greedy_scheduler_settings.omit_prioritize_by_temp_and_input = True
            scheduler = "greedy"
            scheduler_settings = greedy_scheduler_settings
        if scheduling_settings.greediness is not None:
            greedy_scheduler_settings.greediness = scheduling_settings.greediness

        if scheduler == "ilp":
            if scheduler_settings is None:
                scheduler_settings = IlpSchedulerSettings()

            if not scheduler_settings.lp_solver_available:
                logger.warning(
                    "Falling back to greedy scheduler because no ILP solver "
                    "is found (you have to install pulp and either coincbc "
                    "or glpk)."
                )
                scheduler = "greedy"
                scheduler_settings = greedy_scheduler_settings

        scheduler_plugin = SchedulerPluginRegistry().get_plugin(scheduler)

        workflow.execution_settings = execution_settings
        workflow.remote_execution_settings = remote_execution_settings
        workflow.scheduling_settings = scheduling_settings
        workflow.group_settings = group_settings
        # If the execution executor differs from the validation executor (e.g.
        # the caller passed executor="htcondor" + pseudo_executor="dryrun"),
        # swap to the execution plugin for actual execution. All validation
        # above was performed against the intended executor so that dry-run
        # and touch accurately reflect the real execution environment.
        if actual_executor != executor:
            run_executor_plugin = executor_plugin_registry.get_plugin(actual_executor)
            run_executor_settings = None
        else:
            run_executor_plugin = executor_plugin
            run_executor_settings = executor_settings

        workflow.execute(
            executor_plugin=run_executor_plugin,
            executor_settings=run_executor_settings,
            scheduler_plugin=scheduler_plugin,
            scheduler_settings=scheduler_settings,
            greedy_scheduler_settings=greedy_scheduler_settings,
            updated_files=updated_files,
        )

    def _no_exec(method):
        @functools.wraps(method)
        def _handle_no_exec(self, *args, **kwargs):
            # Nothing is executed, so a core count is not meaningful; supply one
            # for workflows that read workflow.cores. Only when unset, so that
            # an explicit --cores N still reaches the workflow unchanged.
            if self.workflow_api.resource_settings.cores is None:
                self.workflow_api.resource_settings.cores = 1
            return method(self, *args, **kwargs)

        return _handle_no_exec

    @_no_exec
    def generate_unit_tests(self, path: Path):
        """Generate unit tests for the workflow.

        Arguments
        ---------
        path: Path -- The path to store the unit tests.
        """
        self.workflow_api._workflow.generate_unit_tests(path=path)

    @_no_exec
    def containerize(self, fmt="dockerfile"):
        """Containerize the workflow."""
        self.workflow_api._workflow.containerize(fmt=fmt)

    @_no_exec
    def create_report(
        self,
        reporter: str = "html",
        report_settings: Optional[ReportSettingsBase] = None,
        global_report_settings: Optional[GlobalReportSettings] = None,
    ):
        """Create a report for the workflow.

        Arguments
        ---------
        report: Path -- The path to the report.
        report_settings: Optional[ReportSettingsBase] -- Report settings for the html report.
        global_report_settings: Optional[GlobalReportSettings] -- Report settings that apply to all report plugins.
        reporter: str -- report plugin to use (default: html)
        """

        report_plugin_registry = ReportPluginRegistry()
        report_plugin = report_plugin_registry.get_plugin(reporter)

        if report_settings is not None:
            report_plugin.validate_settings(report_settings)

        if global_report_settings is None:
            global_report_settings = GlobalReportSettings()

        self.workflow_api._workflow.create_report(
            report_plugin=report_plugin,
            report_settings=report_settings,
            global_report_settings=global_report_settings,
        )

    @_no_exec
    def printdag(self):
        """Print the DAG of the workflow."""
        self.workflow_api._workflow.printdag()

    @_no_exec
    def printrulegraph(self):
        """Print the rule graph of the workflow."""
        self.workflow_api._workflow.printrulegraph()

    @_no_exec
    def printfilegraph(self):
        """Print the file graph of the workflow."""
        self.workflow_api._workflow.printfilegraph()

    @_no_exec
    def printd3dag(self):
        """Print the DAG of the workflow in D3.js compatible JSON."""
        self.workflow_api._workflow.printd3dag()

    @_no_exec
    def unlock(self):
        """Unlock the workflow."""
        self.workflow_api._workflow.unlock()

    @_no_exec
    def cleanup_metadata(self, paths: List[Path]):
        """Cleanup the metadata of the workflow."""
        self.workflow_api._workflow.cleanup_metadata(paths)

    @_no_exec
    def cleanup_software_envs(self):
        """Cleanup the software environments of the workflow."""
        self.workflow_api._workflow.cleanup_software_envs()

    @_no_exec
    def cache_or_deploy_software_envs(self):
        """Only deploy or cache the software environments of the workflow."""
        self.workflow_api._workflow.cache_or_deploy_software_envs()

    @_no_exec
    def list_software_envs(self):
        """List the software environments of the workflow."""
        self.workflow_api._workflow.list_software_envs()

    @_no_exec
    def cleanup_shadow(self):
        """Cleanup the shadow directories of the workflow."""
        self.workflow_api._workflow.cleanup_shadow()

    @_no_exec
    def list_changes(self, change_type: ChangeType):
        """List the changes of the workflow.

        Arguments
        ---------
        change_type: ChangeType -- The type of changes to list.
        """
        self.workflow_api._workflow.list_changes(change_type=change_type)

    @_no_exec
    def list_untracked(self):
        """List the untracked files of the workflow."""
        self.workflow_api._workflow.list_untracked()

    @_no_exec
    def summary(self, detailed: bool = False):
        """Summarize the workflow.

        Arguments
        ---------
        detailed: bool -- Whether to print a detailed summary.
        """
        self.workflow_api._workflow.summary(detailed=detailed)

    @_no_exec
    def archive(self, path: Path):
        """Archive the workflow.

        Arguments
        ---------
        path: Path -- The path to the archive.
        """
        self.workflow_api._workflow.archive(path=path)

    @_no_exec
    def delete_output(self, only_temp: bool = False, dryrun: bool = False):
        """Delete the output of the workflow.

        Arguments
        ---------
        only_temp: bool -- Whether to only delete temporary output.
        dryrun: bool -- Whether to only dry-run the deletion.
        """
        self.workflow_api._workflow.delete_output(only_temp=only_temp, dryrun=dryrun)

    @_no_exec
    def export_to_cwl(self, path: Path):
        """Export the workflow to CWL.

        Arguments
        ---------
        path: Path -- The path to the CWL file.
        """
        self.workflow_api._workflow.export_to_cwl(path=path)
