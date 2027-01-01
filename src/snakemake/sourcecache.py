__authors__ = "Johannes Köster"
__copyright__ = "Copyright 2022, Johannes Köster"
__email__ = "johannes.koester@uni-due.de"
__license__ = "MIT"

import errno
from pathlib import Path
import posixpath
import re
import os
import shutil
import stat
import threading
import typing
from typing import TYPE_CHECKING, Any, ClassVar, Dict, List, Optional

import tempfile
import io
from abc import ABC, abstractmethod
from urllib.parse import quote, unquote

from snakemake import utils
from snakemake.utils import format
from snakemake.common.misc import (
    ON_WINDOWS,
    LockFreeWritableFile,
    is_local_file,
    parse_uri,
    smart_join,
)
from snakemake.exceptions import WorkflowError, SourceFileError
from snakemake.common.git import split_git_path
from snakemake.common.urls import redact_url_secrets
from snakemake.logging import logger
from snakemake.io import check

if TYPE_CHECKING:
    import git


def _format_or_none(pattern: Optional[str], **kwargs: Any):
    return format(pattern, **kwargs) if pattern is not None else None


def _check_git_args(
    tag: Optional[str] = None,
    branch: Optional[str] = None,
    commit: Optional[str] = None,
):
    n_refs = sum(1 for ref in (tag, branch, commit) if ref is not None)
    if n_refs != 1:
        raise SourceFileError(
            "exactly one of tag, branch, or commit must be specified."
        )


def _replace_suffix(path: str, suffix: List[str], replacement: str) -> Optional[str]:
    for suff in suffix:
        if path.endswith(suff):
            return path[: -len(suff)] + replacement
    return None


class SourceFile(ABC):
    @abstractmethod
    def check(self) -> None: ...

    @abstractmethod
    def get_path_or_uri(self, secret_free: bool) -> str: ...

    @abstractmethod
    def is_persistently_cacheable(self) -> bool: ...

    def get_cache_path(self):
        uri = parse_uri(self.get_path_or_uri(secret_free=True))
        return os.path.join(uri.scheme, unquote(uri.uri_path.lstrip("/")))

    def get_basedir(self):
        path = os.path.dirname(self.get_path_or_uri(secret_free=False))
        return self.__class__(path)

    @abstractmethod
    def format(self, **kwargs: Any) -> "typing.Self": ...

    @abstractmethod
    def get_filename(self) -> str: ...

    @abstractmethod
    def endswith(self, suffix: str) -> bool: ...

    @abstractmethod
    def replace_suffix(
        self, suffix: List[str], replacement: str
    ) -> Optional["typing.Self"]: ...

    def join(self, path):
        if isinstance(path, SourceFile):
            path = path.get_path_or_uri(secret_free=False)
        return self.__class__(
            smart_join(base=self.get_path_or_uri(secret_free=False), path=path)
        )

    def mtime(self) -> Optional[float]:
        """If possible, return mtime of the file. Otherwise, return None."""
        return None

    @property
    @abstractmethod
    def is_local(self) -> bool: ...

    def __hash__(self):
        return self.get_path_or_uri(secret_free=True).__hash__()

    def __eq__(self, other):
        if isinstance(other, SourceFile):
            return self.get_path_or_uri(secret_free=True) == other.get_path_or_uri(
                secret_free=True
            )
        return False

    def __str__(self):
        return self.get_path_or_uri(secret_free=True)

    def simplify_path(self):
        return self.get_path_or_uri(secret_free=True)


class GenericSourceFile(SourceFile):
    def __init__(self, path_or_uri):
        self.path_or_uri = path_or_uri

    def endswith(self, suffix: str) -> bool:
        return self.path_or_uri.endswith(suffix)

    def replace_suffix(
        self, suffix: List[str], replacement: str
    ) -> Optional["typing.Self"]:
        repl = _replace_suffix(self.path_or_uri, suffix, replacement)
        if repl is None:
            return None
        else:
            return self.__class__(repl)

    def check(self) -> None:
        pass

    def format(self, **kwargs: Any) -> "typing.Self":
        return self.__class__(format(self.path_or_uri, **kwargs))

    def get_path_or_uri(self, secret_free: bool) -> str:
        return self.path_or_uri

    def get_cache_path(self):
        scheme, sep, remainder = self.path_or_uri.partition("://")
        if not sep:
            return quote(self.path_or_uri, safe="")

        # Encode URI components so host:port and similar segments remain
        # filesystem-safe while preserving the original path structure.
        parts = [quote(unquote(part), safe="") for part in remainder.split("/")]
        return os.path.join(scheme, *parts)

    def get_filename(self) -> str:
        return os.path.basename(self.path_or_uri)

    def is_persistently_cacheable(self) -> bool:
        return False

    @property
    def is_local(self) -> bool:
        return False


class LocalSourceFile(SourceFile):
    def __init__(self, path):
        self.path = path

    def endswith(self, suffix: str) -> bool:
        return self.path.endswith(suffix)

    def replace_suffix(
        self, suffix: List[str], replacement: str
    ) -> Optional["typing.Self"]:
        repl = _replace_suffix(self.path, suffix, replacement)
        if repl is None:
            return None
        else:
            return self.__class__(repl)

    def check(self) -> None:
        check(self.path)

    def format(self, **kwargs: Any) -> "typing.Self":
        return self.__class__(format(self.path, **kwargs))

    def get_path_or_uri(self, secret_free: bool) -> str:
        return self.path

    def is_persistently_cacheable(self):
        return False

    def get_filename(self) -> str:
        return os.path.basename(self.path)

    def abspath(self):
        return LocalSourceFile(os.path.abspath(self.path))

    def isabs(self):
        return os.path.isabs(self.path)

    def simplify_path(self):
        return utils.simplify_path(self.path)

    def mtime(self) -> Optional[float]:
        return os.stat(self.path).st_mtime

    def __fspath__(self):
        return self.path

    @property
    def is_local(self) -> bool:
        return True


class LocalGitFile(SourceFile):
    def __init__(
        self,
        repo_path,
        path: str,
        tag: Optional[str] = None,
        ref: Optional[str] = None,
        commit: Optional[str] = None,
    ):
        _check_git_args(tag, ref, commit)
        self.tag = tag
        self.commit = commit
        self._ref = ref
        self.repo_path = repo_path
        self.path = path

    def endswith(self, suffix: str) -> bool:
        return self.path.endswith(suffix)

    def replace_suffix(
        self, suffix: List[str], replacement: str
    ) -> Optional["typing.Self"]:
        repl = _replace_suffix(self.path, suffix, replacement)
        if repl is None:
            return None
        else:
            return self.__class__(
                self.repo_path,
                path=repl,
                tag=self.tag,
                ref=self._ref,
                commit=self.commit,
            )

    def check(self) -> None:
        check(self.path)

    def format(self, **kwargs: Any) -> "typing.Self":
        return self.__class__(
            repo_path=format(self.repo_path, **kwargs),
            path=format(self.path, **kwargs),
            tag=_format_or_none(self.tag, **kwargs),
            ref=_format_or_none(self._ref, **kwargs),
            commit=_format_or_none(self.commit, **kwargs),
        )

    def get_path_or_uri(self, secret_free: bool) -> str:
        return f"git+file://{os.path.abspath(self.repo_path)}/{self.path}@{self.ref}"

    def join(self, path):
        assert isinstance(
            path, str
        ), f"LocalGitFile.join expects a str path, got {type(path).__name__}"
        path = os.path.normpath("/".join((self.path, path)))
        if ON_WINDOWS:
            # convert back to URL separators
            # (win specific separators are introduced by normpath above)
            path = path.replace("\\", "/")
        return LocalGitFile(
            self.repo_path, path, tag=self.tag, ref=self._ref, commit=self.commit
        )

    def get_basedir(self):
        return self.__class__(
            repo_path=self.repo_path,
            path=os.path.dirname(self.path),
            tag=self.tag,
            commit=self.commit,
            ref=self._ref,
        )

    def is_persistently_cacheable(self) -> bool:
        return False

    def get_filename(self) -> str:
        return posixpath.basename(self.path)

    @property
    def ref(self):
        return self.tag or self.commit or self._ref

    @property
    def is_local(self):
        return True


class HostedGitRepo:
    from tenacity import retry, stop_after_attempt, wait_exponential

    def __init__(
        self,
        repo: str,
        cache_path: Path,
        auth: str,
        host: str,
    ):
        from git import Repo, InvalidGitRepositoryError

        self.repo_url = f"https://{auth}{host}/{repo}"
        self.auth = auth

        self.host: str = host
        self.repo_name: str = repo

        self.repo_clone = cache_path / host / repo
        self._fetched = False

        if self.repo_clone.exists():
            try:
                self._repo = Repo(self.repo_clone)
            except InvalidGitRepositoryError:
                # atomic move
                tmpdir = Path(tempfile.mkdtemp(dir=self.repo_clone.parent))
                do_rmtree = True
                try:
                    os.rename(self.repo_clone, tmpdir / "repo")
                except FileNotFoundError:
                    # another process won the race to move the repo, so we can ignore this error
                    do_rmtree = False
                if do_rmtree:
                    shutil.rmtree(
                        tmpdir,
                        onerror=lambda _, path, exc: logger.warning(  # maintain py3.11 compat
                            f"Failed to remove broken git repo file {path}: {exc}"
                        ),
                    )
                self._init_repo()
        else:
            self._init_repo()

    def _init_repo(self) -> None:
        from git import Repo

        # lock-free cloning of the repository
        logger.info(f"Cloning {self.host}/{self.repo_name} to {self.repo_clone}")
        self.repo_clone.parent.mkdir(parents=True, exist_ok=True)
        self._clone(self.repo_url, self.auth)
        self._fetched = True
        self._repo = Repo(self.repo_clone)

    @retry(
        wait=wait_exponential(multiplier=2, min=3),
        stop=stop_after_attempt(3),
        reraise=True,
    )
    def _clone(self, repo_url: str, auth: str) -> None:
        from git import Repo

        if self.repo_clone.exists():
            # another process has cloned the repository during an earlier attempt
            return
        # the clone is not atomic, hence we do that in a temporary directory
        tmpdir = tempfile.mkdtemp(prefix=f"{self.repo_clone}.")
        try:
            # We only want the database, thus we create a bare clone
            Repo.clone_from(repo_url, to_path=tmpdir, bare=True)
        except Exception as e:
            # clean up on any exception
            shutil.rmtree(tmpdir)
            # The error message contains the URL, thus remove the credentials.
            msg = str(e).replace(auth, "") if auth else str(e)
            raise WorkflowError(
                f"Failed to clone {self.host}/{self.repo_name}: {msg}"
            ) from None
        try:
            # move is atomic if repo_clone does not exist, so we can safely move
            # the directory to the final location
            os.rename(tmpdir, self.repo_clone)
        except OSError as e:
            # cleanup, then ignore the error if another process won the race
            shutil.rmtree(tmpdir, ignore_errors=True)
            if e.errno not in (errno.EEXIST, errno.ENOTEMPTY):
                raise

    def ref_exists(self, commit: Optional[str], branch_or_tag: Optional[str]):
        import git

        if branch_or_tag:
            try:
                self.repo.git.rev_parse("--verify", branch_or_tag)
                return True
            except git.GitCommandError:
                return False
        else:
            try:
                self.repo.commit(commit)
                return True
            except git.BadName:
                raise WorkflowError(f"Invalid commit id: {commit}")
            except ValueError:
                return False

    def file_exists(self, path: str, ref: str):
        try:
            # Get the tree for the specific revision
            tree = self.repo.commit(ref).tree
            # Attempt to access the file by path
            tree[path]
            return True
        except KeyError:
            return False
        except IndexError:
            return False

    @retry(wait=wait_exponential(multiplier=2, min=3), stop=stop_after_attempt(3))
    def fetch(self) -> Optional[str]:
        import git

        if self._fetched:
            # up to date, nothing to do
            return

        logger.info(
            f"Fetching latest changes of {self.host}/{self.repo_name} to {self.repo_clone}"
        )
        try:
            # arg is needed in order to have a refspec, associated issue with
            # workaround is here: https://github.com/gitpython-developers/GitPython/issues/296
            self.repo.remotes.origin.fetch("+refs/heads/*:refs/heads/*")
        except git.GitCommandError as e:
            return str(e)
        self._fetched = True

    @property
    def repo(self) -> "git.Repo":
        return self._repo


class HostingProviderFile(SourceFile):
    """Marker for denoting github source files from releases."""

    valid_repo: ClassVar[re.Pattern] = re.compile("^.+/.+$")
    _hosted_repos: ClassVar[Dict[tuple[type, str, str], HostedGitRepo]] = {}
    _lock: ClassVar[threading.Lock] = threading.Lock()

    def __init__(
        self,
        repo: Optional[str] = None,
        path: Optional[str] = None,
        tag: Optional[str] = None,
        branch: Optional[str] = None,
        commit: Optional[str] = None,
        host: Optional[str] = None,
        cache_path: Optional[Path] = None,
    ):
        if repo is None:
            raise SourceFileError("repo must be given")
        if not self.__class__.valid_repo.match(repo):
            raise SourceFileError(
                "repo {} is not a valid repo specification (must be given as owner/name)."
            )

        _check_git_args(tag, branch, commit)

        if path is None:
            raise SourceFileError("path must be given")

        if not all(
            isinstance(item, str)
            for item in (repo, path, tag, branch, commit)
            if item is not None
        ):
            raise SourceFileError("arguments must be given as str.")

        self.repo = repo
        self.tag = tag
        self.commit = commit
        self.branch = branch
        self.path = path.strip("/")
        self.host = host

        self._cache_path: Optional[Path] = cache_path

        # Via __post_init__ implementing subclasses can do additional things without
        # replicating the constructor args.
        self.__post_init__()

    def __post_init__(self):
        pass

    def endswith(self, suffix: str) -> bool:
        return self.path.endswith(suffix)

    def replace_suffix(
        self, suffix: List[str], replacement: str
    ) -> Optional["typing.Self"]:
        repl = _replace_suffix(self.path, suffix, replacement)
        if repl is None:
            return None
        else:
            return self.__class__(
                repo=self.repo,
                path=repl,
                tag=self.tag,
                branch=self.branch,
                commit=self.commit,
                host=self.host,
                cache_path=self._cache_path,
            )

    def check(self) -> None:
        check(self.path)

    def format(self, **kwargs: Any) -> "typing.Self":
        return self.__class__(
            repo=_format_or_none(self.repo, **kwargs),
            path=_format_or_none(self.path, **kwargs),
            tag=_format_or_none(self.tag, **kwargs),
            branch=_format_or_none(self.branch, **kwargs),
            commit=_format_or_none(self.commit, **kwargs),
            host=_format_or_none(self.host, **kwargs),
            cache_path=self._cache_path,
        )

    @property
    def auth(self) -> str:
        return ""

    @property
    def cache_path(self) -> Path:
        assert (
            self._cache_path
        ), "bug: cache_path not set, should be done by SourceCache"

        return self._cache_path

    @cache_path.setter
    def cache_path(self, cache_path: Path):
        self._cache_path = cache_path / "snakemake-git-cache"

    @property
    def hosted_repo(self) -> HostedGitRepo:
        assert self.host is not None
        cache_key = (self.__class__, self.host, self.repo)
        try:
            return self._hosted_repos[cache_key]
        except KeyError:
            if self.host.startswith("https://") or self.host.startswith("http://"):
                raise WorkflowError(
                    "host must be given as domain name without protocol prefix "
                    f"(e.g. github.com, but found {self.host})  for git-hosted source "
                    f"file {self.path} in repo {self.repo}."
                )

            # Ensure that multiple threads don't concurrently create the same instance
            with self._lock:
                hosted_repo = self._hosted_repos.get(cache_key)
                if hosted_repo is None:
                    hosted_repo = HostedGitRepo(
                        self.repo, self.cache_path, self.auth, self.host
                    )
                    self._hosted_repos[cache_key] = hosted_repo
                return hosted_repo

    def is_persistently_cacheable(self):
        return bool(self.tag or self.commit)

    def get_filename(self):
        return os.path.basename(self.path)

    def get_cache_path(self):
        assert self.host is not None
        return os.path.join(
            "hosted-git",
            self.__class__.__name__.lower(),
            self.host,
            quote(self.repo, safe="/"),
            quote(self.ref, safe=""),
            quote(self.path, safe="/"),
        )

    def fetch_if_required(self) -> Optional[str]:
        # always fetch if this points to a branch
        if (
            self.branch is not None
            or not self.hosted_repo.ref_exists(
                commit=self.commit,
                branch_or_tag=self.tag or self.branch,
            )
            or not self.hosted_repo.file_exists(path=self.path, ref=self.ref)
        ):
            return self.hosted_repo.fetch()

    def mtime(self) -> float:
        import git

        fetch_error = self.fetch_if_required()
        try:
            last_commit = next(
                self.hosted_repo.repo.iter_commits(
                    rev=self.ref, paths=self.path, max_count=1
                )
            )
            return last_commit.committed_date
        except git.GitCommandError as e:
            msg = f"Failed to get mtime of git source file {self.ref}:{self.path}"
            if fetch_error:
                msg += f" Unable to fetch from remote: {fetch_error}."
            raise WorkflowError(msg) from e
        except StopIteration as e:
            msg = (
                f"Failed to get mtime of git source file {self.ref}:{self.path}. "
                "File does not occur in the repository."
            )
            if fetch_error:
                msg += f" Unable to fetch from remote: {fetch_error}."
            raise WorkflowError(msg) from e

    def open(self) -> io.BytesIO:
        import git

        fetch_error = self.fetch_if_required()

        try:
            return io.BytesIO(
                self.hosted_repo.repo.git.show(
                    f"{self.ref}:{self.path}",
                    stdout_as_string=False,
                    strip_newline_in_stdout=False,
                )
            )
        except git.GitCommandError as e:
            msg = f"Failed to get git source file {self.repo}:{self.path}: {e}. "
            if fetch_error:
                msg += f" Unable to fetch from remote: {fetch_error}."
            raise WorkflowError(msg) from e

    @property
    def ref(self) -> str:
        ref = self.tag or self.commit or self.branch
        assert ref is not None
        return ref

    def get_basedir(self):
        return self.__class__(
            repo=self.repo,
            path=os.path.dirname(self.path),
            tag=self.tag,
            commit=self.commit,
            branch=self.branch,
            host=self.host,
            cache_path=self._cache_path,
        )

    def join(self, path):
        path = os.path.normpath(f"{self.path}/{path}")
        if ON_WINDOWS:
            # convert back to URL separators
            # (win specific separators are introduced by normpath above)
            path = path.replace("\\", "/")
        return self.__class__(
            repo=self.repo,
            path=path,
            tag=self.tag,
            commit=self.commit,
            branch=self.branch,
            host=self.host,
            cache_path=self._cache_path,
        )

    @property
    def is_local(self):
        return False

    def __str__(self) -> str:
        return f"{self.host}/{self.repo}/{self.path}@{self.ref}"


class GithubFile(HostingProviderFile):
    def __post_init__(self):
        if self.host is None:
            self.host = "github.com"
        self.token = os.environ.get("GITHUB_TOKEN", "")

    @property
    def auth(self) -> str:
        if self.token:
            return f"{self.token}@"
        return ""

    def get_path_or_uri(self, secret_free: bool) -> str:
        auth = f":{self.token}@" if self.token and not secret_free else ""
        ref = quote(self.ref, safe="")
        path = quote(self.path, safe="/")

        if self.host == "github.com":
            return f"https://{auth}raw.githubusercontent.com/{self.repo}/{ref}/{path}"

        return f"https://{auth}{self.host}/{self.repo}/raw/{ref}/{path}"


class GitlabFile(HostingProviderFile):
    def __post_init__(self):
        if self.host is None:
            self.host = "gitlab.com"
        self.token = os.environ.get("GITLAB_TOKEN", "")

    @property
    def auth(self) -> str:
        if self.token:
            return f"{self.token}@"
        return ""

    def get_path_or_uri(self, secret_free: bool) -> str:
        auth = f"&private_token={self.token}" if self.token and not secret_free else ""
        return "https://{}/api/v4/projects/{}/repository/files/{}/raw?ref={}{}".format(
            self.host,
            quote(self.repo, safe=""),
            quote(self.path, safe=""),
            self.ref,
            auth,
        )


def _infer_hosting_provider_file_shorthand(
    path_or_uri: str,
) -> Optional[HostingProviderFile]:
    if "://" in path_or_uri:
        return None

    provider, sep, remainder = path_or_uri.partition(":")
    if provider not in {"gh", "gl"} or not sep:
        return None

    # Check for optional host (before the first slash)
    first_slash = remainder.find("/")
    if first_slash == -1:
        return None

    first_colon = remainder.find(":")
    if first_colon != -1 and first_colon < first_slash:
        host = remainder[:first_colon]
        if not host:
            return None
        remainder = remainder[first_colon + 1 :]
    else:
        host = None

    # Now we have repo@ref[:path]
    repo, sep, ref_path = remainder.partition("@")
    if not sep or not repo or not ref_path:
        return None

    if "/" not in repo:
        return None

    # Check for optional path (after a colon)
    # We use rpartition to stay consistent with the previous logic for ref vs path
    ref_cand, sep, path_cand = ref_path.rpartition(":")
    if not sep:
        ref = ref_path
        path = "workflow/Snakefile"
    else:
        ref = ref_cand
        path = path_cand or "workflow/Snakefile"

    if not ref:
        return None

    repo = unquote(repo)
    ref = unquote(ref)
    path = unquote(path)

    if provider == "gh":
        return GithubFile(repo=repo, path=path, branch=ref, host=host)
    else:
        return GitlabFile(repo=repo, path=path, branch=ref, host=host)


def infer_source_file(path_or_uri, basedir: Optional[SourceFile] = None) -> SourceFile:
    if isinstance(path_or_uri, SourceFile):
        if basedir is None or isinstance(path_or_uri, HostingProviderFile):
            return path_or_uri
        else:
            path_or_uri = path_or_uri.get_path_or_uri(secret_free=True)
    if isinstance(path_or_uri, Path):
        path_or_uri = str(path_or_uri)
    if not isinstance(path_or_uri, str):
        raise SourceFileError(
            "must be given as Python string or one of the predefined source file marker types (see docs)"
        )
    if hosting_provider_file := _infer_hosting_provider_file_shorthand(path_or_uri):
        return hosting_provider_file
    if is_local_file(path_or_uri):
        # either local file or relative to some remote basedir
        for schema in ("file://", "file:"):
            if path_or_uri.startswith(schema):
                path_or_uri = path_or_uri[len(schema) :]
                break
        if not os.path.isabs(path_or_uri) and basedir is not None:
            return basedir.join(path_or_uri)
        return LocalSourceFile(path_or_uri)
    if path_or_uri.startswith("git+file:"):
        try:
            root_path, file_path, ref = split_git_path(path_or_uri)
        except Exception as e:
            raise WorkflowError(
                f"Failed to read source {path_or_uri} from git repo.", e
            )
        return LocalGitFile(root_path, file_path, ref=ref)
    # something else
    return GenericSourceFile(path_or_uri)


class SourceCache:
    import logging
    from tenacity import retry, stop_after_attempt, wait_exponential, after_log

    cache_whitelist = [
        r"https://raw.githubusercontent.com/snakemake/snakemake-wrappers/\d+\.\d+.\d+"
    ]  # TODO add more prefixes for uris that are save to be cached

    def __init__(self, cache_path: Path, runtime_cache_path: Optional[Path] = None):
        self.runtime_cache: Optional[tempfile.TemporaryDirectory]
        self.cache_path: Path = cache_path
        os.makedirs(self.cache_path, exist_ok=True)
        if runtime_cache_path is None:
            runtime_cache_parent = self.cache_path / "snakemake-runtime-cache"
            os.makedirs(runtime_cache_parent, exist_ok=True)
            self.runtime_cache = tempfile.TemporaryDirectory(
                dir=runtime_cache_parent, ignore_cleanup_errors=True
            )
            self._runtime_cache_path = None
        else:
            self._runtime_cache_path = runtime_cache_path
            self.runtime_cache = None
        self.cacheable_prefixes = re.compile("|".join(self.cache_whitelist))

    @property
    def runtime_cache_path(self):
        return self._runtime_cache_path or self.runtime_cache.name

    def open(self, source_file, mode="r"):
        cache_entry = self.cache(source_file)
        return self._open(LocalSourceFile(cache_entry), mode, encoding="utf-8")

    def exists(self, source_file) -> bool:
        # TODO we should have a dedicated FileNotFound exception in the different source
        # files in order to be able to distinguish the whether the item really does
        # not exist or is just temporarily not readable.
        try:
            self.cache(source_file)
        except Exception as e:
            # Log only the type of the exception, since its message can contain
            # secrets that are not in a URL (e.g. from a header).
            url = redact_url_secrets(source_file.get_path_or_uri(secret_free=True))
            logger.debug(f"Source file {url} is not accessible ({type(e).__name__}).")
            return False
        return True

    def try_access(self, source_file):
        self.cache(source_file)

    def get_path(self, source_file):
        cache_entry = self.cache(source_file)
        return str(cache_entry)

    def cache_entry(self, source_file: SourceFile) -> Path:
        if isinstance(source_file, HostingProviderFile):
            source_file.cache_path = self.cache_path

        file_cache_path = source_file.get_cache_path()
        assert file_cache_path

        if source_file.is_persistently_cacheable():
            # check cache
            return self.cache_path / file_cache_path
        else:
            # check runtime cache
            return Path(self.runtime_cache_path) / file_cache_path

    def cache(self, source_file: SourceFile):
        cache_entry = self.cache_entry(source_file)
        if not cache_entry.exists():
            self._do_cache(source_file, cache_entry)
        return cache_entry

    def _do_cache(self, source_file, cache_entry: Path):
        mtime = source_file.mtime()
        # open from origin
        with self._open(source_file, "rb", encoding=None) as source:
            cache_entry.parent.mkdir(parents=True, exist_ok=True)
            with LockFreeWritableFile(cache_entry, binary=True) as entryfile:
                entryfile.chmod(
                    stat.S_IRUSR | stat.S_IWUSR | stat.S_IRGRP | stat.S_IWGRP
                )
                if mtime is not None:
                    # Set to mtime of original file
                    # In case we don't have that mtime, it is fine
                    # to just keep the time at the time of caching
                    # as mtime.
                    entryfile.utime((mtime, mtime))
                entryfile.write_from_fileobj(source)

    @retry(
        wait=wait_exponential(multiplier=2, min=3),
        stop=stop_after_attempt(1),
        after=after_log(logger, logging.DEBUG, sec_format="%0.1f"),
        reraise=True,
    )
    def _open(self, source_file: SourceFile, mode, encoding=None):
        from smart_open import open

        log_path = source_file.get_path_or_uri(secret_free=True)

        if isinstance(source_file, LocalGitFile):
            import git

            try:
                return io.BytesIO(
                    git.Repo(source_file.repo_path).git.show(
                        f"{source_file.ref}:{source_file.path}",
                        stdout_as_string=False,
                        strip_newline_in_stdout=False,
                    )
                )
            except git.GitCommandError as e:
                raise WorkflowError(
                    f"Failed to get local git source file {log_path}: {e}. "
                    "Is the local git clone up to date?"
                )
        elif isinstance(source_file, HostingProviderFile):
            return source_file.open()

        path_or_uri = source_file.get_path_or_uri(secret_free=False)

        try:
            return open(
                path_or_uri,
                mode,
                encoding=None if "b" in mode else encoding,
                compression="disable",
            )
        except Exception as e:
            raise WorkflowError(
                f"Failed to open source file {log_path}",
                e,
            )
