from typing import TYPE_CHECKING

__author__ = "Johannes Köster"
__copyright__ = "Copyright 2022, Johannes Köster"
__email__ = "johannes.koester@uni-due.de"
__license__ = "MIT"

import re
from typing import Optional, Dict
from snakemake.exceptions import WorkflowError
from snakemake.script import script
from snakemake.logging import logger
from snakemake.sourcecache import (
    GithubFile,
    LocalSourceFile,
    SourceCache,
    SourceFile,
    infer_source_file,
)
from snakemake.executors.local import RunArgs
from snakemake_interface_software_deployment_plugins import EnvSpecSourceFile

if TYPE_CHECKING:
    from snakemake_software_deployment_plugin_conda import EnvSpec as CondaEnvSpec

EXTENSIONS = [".py", ".R", ".Rmd", ".jl"]

DEFAULT_WRAPPER_PREFIX = "https://github.com/snakemake/snakemake-wrappers/raw/"


ver_regex = re.compile(r"v?(?P<ver>[0-9]+\.[0-9]+\.[0-9]+)")


def is_script(source_file):
    filename = source_file.get_filename()
    return (
        filename.endswith("wrapper.py")
        or filename.endswith("wrapper.R")
        or filename.endswith("wrapper.jl")
    )


def get_path(path: str, prefix: Optional[str] = None, basedir=None):
    if not is_url(path):
        if prefix is not None and prefix.startswith("git+file"):
            parts = path.split("/")
            path = "/" + "/".join(parts[1:]) + "@" + parts[0]
        if prefix is None:
            ref, path_tail = path.split("/", 1)
            if ver_regex.match(ref):
                # Best case, we have a github file with tag, so that we can
                # persistently cache it in the sourcecache.
                return GithubFile(
                    repo="snakemake/snakemake-wrappers", tag=ref, path=path_tail
                )
            else:
                # Otherwise, use a plain url and store it in runtime cache only.
                path = DEFAULT_WRAPPER_PREFIX + path
        else:
            path = prefix + path
    return infer_source_file(path, basedir)


def is_url(path):
    return (
        path.startswith("http")
        or path.startswith("file:")
        or path.startswith("git+file")
    )


def find_extension(
    source_file, sourcecache: SourceCache
) -> SourceFile | Dict[str, str]:
    for ext in EXTENSIONS:
        if source_file.get_filename().endswith(f"wrapper{ext}"):
            return source_file

    errors = {}
    for ext in EXTENSIONS:
        script_name = f"wrapper{ext}"
        script = source_file.join(script_name)

        try:
            sourcecache.try_access(script)
            return script
        except WorkflowError as e:
            errors[script_name] = str(e)
        except Exception as e:
            msg = e.__class__.__name__
            if str(e):
                msg += f": {e!s}"
            errors[script_name] = msg
    return errors


def resolve_local_wrapper(
    path: str, sourcecache: SourceCache, basedir: SourceFile
) -> str:
    """Pin a legacy workdir-relative wrapper before the job changes directory."""
    if not path.startswith("file:"):
        return path
    source = infer_source_file(path)
    if not isinstance(source, LocalSourceFile) or source.isabs():
        return path

    workdir_source = source.abspath()
    candidate = find_extension(workdir_source, sourcecache)
    if isinstance(candidate, SourceFile) and sourcecache.exists(candidate):
        if isinstance(basedir, LocalSourceFile):
            import os

            rule_source = basedir.join(source)
            if os.path.realpath(workdir_source) == os.path.realpath(rule_source):
                return path
        logger.warning(
            f"Local wrapper {path!r} was found relative to the working directory. "
            "Specify its path relative to the Snakefile that declares the rule."
        )
        return f"file://{workdir_source.path}"
    return path


def get_script(
    path, sourcecache: SourceCache, prefix=None, basedir=None
) -> SourceFile | Dict[str, str]:
    path = get_path(path, prefix=prefix, basedir=basedir)
    return find_extension(path, sourcecache)


def get_conda_env(
    path, sourcecache: SourceCache, prefix=None, basedir=None
) -> "CondaEnvSpec":
    from snakemake_software_deployment_plugin_conda import EnvSpec as CondaEnvSpec

    path = get_path(path, prefix=prefix, basedir=basedir)
    if is_script(path):
        # URLs and posixpaths share the same separator. Hence use posixpath here.
        path = path.get_basedir()
    path = path.join("environment.yaml")
    if not sourcecache.exists(path):
        raise WorkflowError(
            f"Conda environment {path.get_path_or_uri(secret_free=True)} not "
            "accessible. Please check the name of the wrapper and your wrapper prefix."
        )
    cached_path = sourcecache.cache(path)
    spec = CondaEnvSpec(
        envfile=EnvSpecSourceFile(
            path_or_uri=path.get_path_or_uri(secret_free=True), cached=cached_path
        )
    )
    spec.technical_init()
    return spec


def wrapper(
    path,
    run_args: RunArgs,
    config: Dict,
) -> None:
    """
    Load a wrapper from https://github.com/snakemake/snakemake-wrappers under
    the given path + wrapper.(py|R|Rmd) and execute it.
    """
    assert path is not None
    if path.startswith("file:"):
        # Rule registration has already selected the local wrapper for this job.
        path = run_args.job_rule.wrapper
    script_source = get_script(
        path,
        SourceCache(
            run_args.cache_path, runtime_cache_path=run_args.runtime_cache_path
        ),
        prefix=run_args.wrapper_prefix,
        basedir=run_args.basedir,
    )
    if not isinstance(script_source, SourceFile):
        raise WorkflowError(
            f"Unable to locate wrapper script at {run_args.wrapper_prefix}{path}. "
            "This can be a network issue or a mistake in the wrapper URL. Encountered errors:\n"
            + "\n".join(f"{script}: {error}" for script, error in script_source.items())
        )
    script(
        script_source,
        run_args,
        config,
    )
