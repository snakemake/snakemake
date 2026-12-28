__author__ = "Johannes Köster"
__copyright__ = "Copyright 2022, Johannes Köster"
__email__ = "johannes.koester@uni-due.de"
__license__ = "MIT"

import asyncio
import collections
import collections.abc
import copy
import functools
import hashlib
import os
import queue
import re
import shutil
import stat
import string
import time
from contextlib import contextmanager
from dataclasses import dataclass, field
from inspect import isfunction, ismethod
from io import BytesIO
from itertools import chain, product
from pathlib import Path
import pickle
from typing import (
    Any,
    Callable,
    Dict,
    Iterable,
    List,
    Optional,
    Set,
    Union,
    TYPE_CHECKING,
    Coroutine,
    TypeVar,
)

from snakemake_interface_common.utils import lchmod
from snakemake_interface_common.utils import lutime as lutime_raw
from snakemake_interface_common.utils import not_iterable
from snakemake_interface_common.io import AnnotatedStringInterface, AccessPattern
from snakemake_interface_storage_plugins.io import (
    WILDCARD_REGEX,
    IOCacheStorageInterface,
    Mtime,
    get_constant_prefix,
)
from snakemake_interface_storage_plugins.exceptions import FileOrDirectoryNotFoundError
from snakemake.common.constants import ON_WINDOWS
from snakemake.common.misc import (
    get_input_function_aux_params,
    is_namedtuple_instance,
)
from snakemake.exceptions import (
    InputOpenException,
    MissingOutputException,
    UndefinedPathvarException,
    WildcardError,
    WorkflowError,
)
from snakemake.logging import logger

if TYPE_CHECKING:
    import snakemake.rules
    import snakemake.jobs
    from snakemake.iocontainers import Namedlist


def lutime(file, times):
    success = lutime_raw(file, times)
    if not success:
        logger.warning(
            "Unable to set mtime without following symlink because it seems "
            "unsupported by your system. Proceeding without."
        )


class ExistsDict(dict):
    def __init__(self, cache):
        super().__init__()
        self.cache = cache
        self.has_inventory = set()

    def __getitem__(self, path):
        # Always return False if not in dict.
        # The reason is that this is only called if the method contains below has returned True.
        # Hence, we already know that either path is in dict, or inventory has never
        # seen it, and hence it does not exist.
        return self.get(path, False)

    def __contains__(self, path):
        # if already in inventory, always return True.
        if isinstance(path, _IOFile):
            parent = path.get_inventory_parent()
            return parent in self.has_inventory or super().__contains__(path)
        else:
            return super().__contains__(path)


class IOCacheLoadError(Exception):
    pass


class IOCache(IOCacheStorageInterface):
    # Increment this when the class interface changes to invalidated previously
    # persisted versions.
    IOCACHE_VERSION = 1

    def __init__(self, max_wait_time):
        self._mtime = dict()
        self._exists_local = ExistsDict(self)
        self._exists_in_storage = ExistsDict(self)
        self._size = dict()
        self._checksum = dict()
        self.active = True
        self.remaining_wait_time = max_wait_time
        self.max_wait_time = max_wait_time

    def _simple_copy(self):
        """Identical copy except dictionary keys are downcast to str."""
        simplified = type(self)(self.max_wait_time)

        # Copy non-dictionary attributes the same.
        for name in ["remaining_wait_time", "active"]:
            old_attr = getattr(self, name)
            setattr(simplified, name, old_attr)

        # Copy dictionary attributes, casting keys to str.
        for name in [
            "_mtime",
            "_exists_local",
            "_exists_in_storage",
            "_size",
            "_checksum",
        ]:
            old_dict = getattr(self, name)
            if isinstance(old_dict, ExistsDict):
                setattr(simplified, name, ExistsDict(simplified))
            else:
                setattr(simplified, name, {})
            new_dict = getattr(simplified, name)
            for key in old_dict:
                new_dict[str(key)] = old_dict[key]

        return simplified

    def save(self, handle):
        """Dump IOCache to file."""
        simplified = self._simple_copy()
        pickle.dump(simplified, handle)

    @classmethod
    def load(cls, handle):
        """Load an IOCache from file."""
        loaded = pickle.load(handle)
        if loaded.IOCACHE_VERSION != cls.IOCACHE_VERSION:
            raise IOCacheLoadError(
                (
                    f"Trying to load IOCache object with a mismatched version: "
                    f"{loaded.IOCACHE_VERSION} (loaded) != {cls.IOCACHE_VERSION} (current)"
                )
            )
        else:
            return loaded

    @property
    def mtime(self):
        return self._mtime

    @property
    def exists_local(self):
        return self._exists_local

    @property
    def exists_in_storage(self):
        return self._exists_in_storage

    @property
    def size(self):
        return self._size

    @property
    def checksum(self):
        return self._checksum

    async def mtime_inventory(
        self, jobs: "collections.abc.Iterable[snakemake.jobs.Job]", n_workers=8
    ):
        queue: asyncio.Queue = asyncio.Queue()
        stop_item = object()

        async def worker(queue: asyncio.Queue):
            while True:
                item = await queue.get()
                if item is stop_item:
                    queue.task_done()
                    return
                # Avoid superfluously checking mtime as the same file might be
                # added multiple times to the queue.
                if item not in self.mtime:
                    try:
                        self.mtime[item] = await self.collect_mtime(item)
                    except Exception as e:
                        queue.task_done()

                        raise e
                queue.task_done()

        tasks = [
            asyncio.get_event_loop().create_task(worker(queue))
            for _ in range(n_workers)
        ]

        for job in jobs:
            f: "_IOFile"
            for f in chain(job.input, job.output):
                if not f.is_storage and await f.exists():
                    queue.put_nowait(f)
            if (
                job.benchmark
                and not job.benchmark.is_storage
                and await job.benchmark.exists()
            ):
                queue.put_nowait(job.benchmark)

        # Send a stop item to each worker.
        for _ in range(n_workers):
            queue.put_nowait(stop_item)

        await asyncio.gather(*tasks)

    async def collect_mtime(self, path: "_IOFile"):
        return await path.mtime_uncached()

    def clear(self):
        self.mtime.clear()
        self.size.clear()
        self.checksum.clear()
        self.exists_local.clear()
        self.exists_in_storage.clear()
        self.remaining_wait_time = self.max_wait_time

    def deactivate(self):
        self.clear()
        self.active = False


def IOFile(file, rule: Union["snakemake.rules.Rule", None] = None):
    f = _IOFile(file, rule=rule)
    return f


T = TypeVar("T")


def iocache(
    func: Callable[..., Coroutine[Any, Any, T]],
) -> Callable[..., Coroutine[Any, Any, T]]:
    @functools.wraps(func)
    async def wrapper(self: "_IOFile", *args, **kwargs):
        assert self.rule is not None
        if self.rule.workflow.iocache.active:
            cache = getattr(self.rule.workflow.iocache, func.__name__)
            if self in cache:
                return cache[self]
            v = await func(self, *args, **kwargs)
            cache[self] = v
            return v
        else:
            return await func(self, *args, **kwargs)

    return wrapper


class AnnotatedStringFormatMixin(AnnotatedStringInterface):
    """Mixin for str subclasses that carry flags (e.g. temp(), directory()) via
    AnnotatedStringInterface. Overrides str.format() to carry those flags over to the
    formatted result, instead of silently dropping them as plain str.format() would.

    Must precede str in the MRO of the concrete class (i.e. `class Foo(Mixin, str)`,
    not `class Foo(str, Mixin)`), otherwise str.format() would shadow this override.
    """

    def _storage_format_error_msg(self) -> str:
        return (
            f"Cannot call .format() on storage-flagged value '{self}': str.format() "
            "has no notion of storage.s3() and similar flags, and would leave the "
            "storage query out of sync with the substituted wildcards."
        )

    def format(self, *args, **kwargs):
        if self.is_flagged("storage_object"):
            raise WorkflowError(self._storage_format_error_msg())
        # narrows self for the type checker: this mixin is only valid on str subclasses
        assert isinstance(self, str)
        formatted = str.format(self, *args, **kwargs)
        if self.flags:
            formatted = AnnotatedString(formatted)
            formatted.flags = self.flags.copy()
        return formatted


class _IOFile(AnnotatedStringFormatMixin, str):
    """
    A file that is either input or output of a rule.
    """

    __slots__ = ["_is_callable", "_file", "rule", "_regex", "_wildcard_constraints"]

    if TYPE_CHECKING:

        def __init__(self, file, rule: Optional["snakemake.rules.Rule"]):
            self._is_callable: bool
            self._file: str | AnnotatedString | Callable[["Namedlist"], str]
            self.rule: snakemake.rules.Rule | None
            self._regex: re.Pattern | None
            self._wildcard_constraints: Dict[str, re.Pattern] | None

    def __new__(
        cls,
        file: Union[str, Path, "AnnotatedString", Callable],
        rule: Optional["snakemake.rules.Rule"],
    ):
        is_annotated = isinstance(file, AnnotatedString)
        is_callable = (
            isfunction(file) or ismethod(file) or (is_annotated and bool(file.callable))  # type: ignore[union-attr]
        )
        if isinstance(file, Path):
            file = str(file.as_posix())
        if not is_callable and isinstance(file, str):
            modified = file
            if file.endswith("/"):
                # remove trailing slashes
                modified = file.rstrip("/")
            if rule is not None:
                try:
                    modified = rule.pathvars.apply(modified)
                except UndefinedPathvarException as e:
                    raise WorkflowError(e, rule=rule) from e
            if is_annotated:
                modified = AnnotatedString(modified)
                modified.flags = file.flags  # type: ignore[attr-defined]
            file = modified
        obj = str.__new__(cls, file)
        obj._is_callable = is_callable
        obj._file = file
        obj.rule = rule
        obj._regex = None
        obj._wildcard_constraints = None

        if obj.is_storage:
            obj.storage_object._iofile = obj

        return obj

    def new_from(self, new_value):
        new = str.__new__(self.__class__, new_value)
        new._is_callable = self._is_callable
        new._file = self._file
        new.rule = self.rule
        new._regex = None
        new._wildcard_constraints = None
        if new.is_storage:
            new.storage_object._iofile = new
        return new

    def __copy__(self) -> "_IOFile":
        """Return a copy with its own flags, which can change without changing
        the flags of self."""
        new = self.new_from(self)
        # The flags live in _file. A plain str there cannot hold flags.
        if isinstance(self._file, AnnotatedStringInterface):
            new._file = copy.copy(self._file)
        else:
            new._file = AnnotatedString(self._file)
        return new

    def is_callable(self) -> bool:
        return self._is_callable

    def access_pattern(self) -> Optional[AccessPattern]:
        from snakemake.io.flags.access_patterns import STORE_KEY

        return self.flags.get(STORE_KEY)

    async def inventory(self):
        """Starting from the given file, try to cache as much existence and
        modification date information of this and other files as possible.
        """
        assert self.rule is not None
        cache: IOCache = self.rule.workflow.iocache
        if cache.active:
            tasks = []
            if self.is_storage and self not in cache.exists_in_storage:
                # info not yet in inventory, let's discover as much as we can
                tasks.append(self.storage_object.inventory(cache))
            elif not ON_WINDOWS and self not in cache.exists_local:
                # we don't want to mess with different path representations on windows
                tasks.append(self._local_inventory(cache))
            await asyncio.gather(*tasks)

    async def _local_inventory(self, cache: IOCache):
        # for local files, perform BFS via os.scandir to determine existence of files
        if cache.remaining_wait_time <= 0:
            # No more time to create inventory.
            return

        start_time = time.time()

        folders = self.split("/")[:-1]
        if not folders:
            return

        if os.path.isabs(self):
            # For absolute paths, only use scan the immediate parent
            ancestors = [os.path.dirname(self)]
        else:
            ancestors = ["/".join(folders[:i]) for i in range(1, len(folders) + 1)]

        for i, path in enumerate(ancestors):
            if path in cache.exists_local.has_inventory:
                # This path was already scanned before, hence we can stop.
                break
            try:
                with os.scandir(path) as scan:
                    for entry in scan:
                        cache.exists_local[entry.path] = True
                cache.exists_local[path] = True
                cache.exists_local.has_inventory.add(path)
            except FileNotFoundError:
                # Not found, hence, all subfolders cannot be present as well
                for path in ancestors[i:]:
                    cache.exists_local[path] = False
                    cache.exists_local.has_inventory.add(path)
                break
            except PermissionError:
                raise WorkflowError(
                    f"Insufficient permissions to access {self}. "
                    "Please make sure that all accessed files and directories "
                    "are readable and writable for you."
                )

        cache.remaining_wait_time -= time.time() - start_time

    def get_inventory_parent(self):
        """If eligible for inventory, get the parent of a given path.

        This code does not work on local Windows paths,
        but inventory is disabled on Windows.
        """
        if self.is_storage:
            return self.storage_object.get_inventory_parent()
        else:
            parent = os.path.dirname(self)
            if parent and parent != "..":
                return parent

    @contextmanager
    def open(self, mode="r", buffering=-1, encoding=None, errors=None, newline=None):
        """Open this file.

        This can (and should) be used in a `with`-statement.
        If the file is a remote storage file, retrieve it first if necessary.
        """
        if not os.path.exists(self):
            raise InputOpenException(self)
        f = open(
            self,
            mode=mode,
            buffering=buffering,
            encoding=encoding,
            errors=errors,
            newline=newline,
        )
        try:
            yield f
        finally:
            f.close()

    def contains_wildcard(self):
        return contains_wildcard(self.file)

    @property
    def is_storage(self):
        return is_flagged(self._file, "storage_object")

    @property
    def is_ancient(self):
        return is_flagged(self._file, "ancient")

    @property
    def is_directory(self):
        return is_flagged(self._file, "directory")

    @property
    def is_temp(self):
        return is_flagged(self._file, "temp")

    @property
    def is_multiext(self):
        return is_flagged(self._file, "multiext")

    @property
    def multiext_prefix(self):
        multiext_value = get_flag_value(self._file, "multiext")
        if multiext_value is None:
            return None
        prefix = multiext_value.prefix
        if self.rule is not None:
            # Match the pathvar expansion applied to the output filename.
            return self.rule.pathvars.apply(prefix)
        return prefix

    @property
    def should_keep_local(self):
        return self.storage_object.keep_local

    @property
    def should_not_be_retrieved_from_storage(self):
        return not self.storage_object.retrieve

    @property
    def storage_object(self) -> Any:
        # assume that all .storage_object is called after .is_storage check, hence it is safe to silence type checker
        return get_flag_value(self._file, "storage_object")

    @property
    def file(self) -> "str | AnnotatedString":
        if not self.is_callable():
            return self._file  # type: ignore[return-value]
        else:
            raise ValueError(
                "This IOFile is specified as a function and may not be used directly."
            )

    def check(self):
        if callable(self._file):
            return
        check(self._file, rule=self.rule, is_storage=self.is_storage)

    async def exists(self):
        if self.is_storage:
            return await self.exists_in_storage()
        else:
            return await self.exists_local()

    def parents(self, omit=0):
        """Yield all parent paths, omitting the given number of ancestors."""
        for p in list(Path(self.file).parents)[::-1][omit:]:
            p1 = IOFile(str(p), rule=self.rule)
            p1.clone_flags(self)
            yield p1

    @iocache
    async def exists_local(self):
        return os.path.exists(self.file)

    @iocache
    async def exists_in_storage(self):
        if not self.is_storage:
            return False
        return await self.storage_object.managed_exists()

    async def protected(self):
        """Returns True if the file is protected. Always False for symlinks."""
        # symlinks are never regarded as protected
        return (
            await self.exists_local()
            and not os.access(self.file, os.W_OK)
            and not os.path.islink(self.file)
        )

    async def mtime(self):
        assert self.rule is not None
        if self.rule.workflow.iocache.active:
            cache: IOCache = self.rule.workflow.iocache
            if self in cache.mtime:
                mtime = cache.mtime[self]
                # if inventory is filled by storage plugin, mtime.local() will be None and
                # needs update
                if mtime.local() is None and await self.exists_local():
                    mtime_local = await self.mtime_uncached(skip_storage=True)
                    mtime._local_target = mtime_local._local_target
                    mtime._local = mtime_local._local
            else:
                cache.mtime[self] = mtime = await self.mtime_uncached()
            return mtime
        else:
            return await self.mtime_uncached()

    async def mtime_uncached(self, skip_storage: bool = False):
        """Obtain mtime.

        Usually, this will be one stat call only. For symlinks and directories
        it will be two, for symlinked directories it will be three,
        for storage files it will additionally query the storage
        location.
        """
        mtime_in_storage = (
            (await self.storage_object.managed_mtime())  # type: ignore[reportOptionalMemberAccess]
            if self.is_storage and not skip_storage
            else None
        )

        # We first do a normal stat.
        file = str(self.file)
        try:
            return self._mtime_from_lstat(
                os.stat(file, follow_symlinks=False), mtime_in_storage
            )

        except FileNotFoundError:
            if self.is_storage:
                return Mtime(storage=mtime_in_storage)
            raise WorkflowError(
                f"Unable to obtain modification time of file {file} although it existed before. "
                "It could be that a concurrent process has deleted it while Snakemake "
                "was running."
            )
        except PermissionError:
            raise WorkflowError(
                f"Unable to obtain modification time of file {file} because of missing "
                "read permissions."
            )

    async def local_mtime_if_exists(self) -> Optional[float]:
        """Return the local mtime, or None if the file does not exist locally.

        Same result as checking exists_local() before reading
        mtime_uncached(skip_storage=True).local(), but a regular file needs a single
        stat call. Except for links, this does not consult the IOCache, which is
        inactive once jobs run.
        """
        path = self.file
        try:
            lstat_result = os.stat(path, follow_symlinks=False)
        except (OSError, ValueError):
            # os.path.exists returns False in these cases as well
            return None
        if (
            stat.S_ISLNK(lstat_result.st_mode)
            # other reparse points on Windows, e.g. junctions
            or getattr(lstat_result, "st_reparse_tag", 0)
        ) and not await self.exists_local():
            # broken link
            return None
        try:
            return self._mtime_from_lstat(lstat_result).local()
        except (FileNotFoundError, PermissionError):
            # let mtime_uncached report the error
            return (await self.mtime_uncached(skip_storage=True)).local()

    def _mtime_from_lstat(
        self, lstat_result: os.stat_result, mtime_in_storage: Optional[float] = None
    ) -> Mtime:
        """Obtain mtime from the result of os.stat(self.file, follow_symlinks=False).

        Directories and symlinks need further stat calls (see mtime_uncached),
        whose errors are raised to the caller.
        """
        file = str(self.file)
        is_symlink = stat.S_ISLNK(lstat_result.st_mode)
        is_dir = stat.S_ISDIR(lstat_result.st_mode)
        mtime = lstat_result.st_mtime

        def get_dir_mtime():
            # Try whether we have a timestamp file for it.
            return os.stat(
                os.path.join(file, ".snakemake_timestamp"),
                follow_symlinks=True,
            ).st_mtime

        if not is_symlink:
            if is_dir:
                try:
                    mtime = get_dir_mtime()
                except FileNotFoundError:
                    # No timestamp, hence go on as if it is a file.
                    pass

            # In the usual case, not a dir, not a symlink.
            # We need just a single stat call.
            return Mtime(local=mtime, storage=mtime_in_storage)

        else:
            # In case of a symlink, we need the stats for the target file/dir.
            target_stat = os.stat(file, follow_symlinks=True)
            # Further, we need to check again if this is a directory.
            is_dir = stat.S_ISDIR(target_stat.st_mode)
            mtime_target = target_stat.st_mtime

            if is_dir:
                try:
                    mtime_target = get_dir_mtime()
                except FileNotFoundError:
                    # No timestamp, hence go on as if it is a file.
                    pass

            return Mtime(
                local=mtime, local_target=mtime_target, storage=mtime_in_storage
            )

    @property
    def flags(self):
        return getattr(self._file, "flags", {})

    def is_fifo(self):
        """Return True if file is a FIFO according to the filesystem."""
        return stat.S_ISFIFO(os.stat(self).st_mode)

    @iocache
    async def size(self) -> int:
        if self.is_storage:
            return await self.storage_object.managed_size()
        else:
            return await self.size_local()

    async def size_local(self):
        # follow symlinks but throw error if invalid
        await self.check_broken_symlink()
        try:
            return os.path.getsize(self.file)
        except FileNotFoundError:
            raise FileOrDirectoryNotFoundError(Path(self.file))

    async def is_checksum_eligible(self, threshold):
        return (
            await self.exists_local()
            and not os.path.isdir(self.file)
            and await self.size() <= threshold
            and not self.is_fifo()
        )

    async def checksum(
        self,
        threshold: Optional[int] = None,
        force: bool = False,
        algorithm: None | str | Callable = None,
    ) -> Optional[str]:
        """Return checksum as "{algorithm}:{hexdigest}", or None.

        Returns None if the file does not exist or exceeds the size threshold.
        If force is True, the eligibility check is skipped (threshold may be None).

        If algorithm is None, local files are returned as sha256, storage files may
        use different algorithms.

        A cached result is returned if available and the algorithm matches."""

        wrong_algorithm_or_empty = False

        algorithm_name = (
            None
            if algorithm is None
            else algorithm if isinstance(algorithm, str) else algorithm().name
        )

        def check_algorithm(checksum):
            if algorithm_name is None:
                return True
            used_algorithm, _ = checksum.split(":", maxsplit=1)
            return algorithm_name == used_algorithm

        assert self.rule is not None
        iocache = self.rule.workflow.iocache
        if iocache.active:
            if self in iocache.checksum:
                checksum = iocache.checksum[self]
                # make sure the algorithm matches
                if checksum is not None and check_algorithm(checksum):
                    return checksum

                wrong_algorithm_or_empty = True

        if algorithm is None:
            algorithm = hashlib.sha256

        if self.is_storage:
            if not wrong_algorithm_or_empty:
                checksum = await self.storage_object.managed_checksum()
                if iocache.active:
                    iocache.checksum[self] = checksum
                if checksum is not None and check_algorithm(checksum):
                    return checksum

            if force:
                await self.retrieve_from_storage()

        assert force or threshold is not None

        if force or await self.is_checksum_eligible(threshold):
            if await self.size_local() > 0:
                # only read if file is bigger than zero
                # otherwise the checksum is the same as taking hexdigest
                # from the empty sha256 as initialized above
                # This helps endless reading in case the input
                # is a named pipe or a socket or a symlink to a device like
                # /dev/random.
                with open(self.file, "rb") as f:
                    checksum = hashlib.file_digest(f, algorithm)
            else:
                checksum = hashlib.file_digest(BytesIO(b""), algorithm)

            checksum = f"{checksum.name}:{checksum.hexdigest()}"
            if iocache.active and not wrong_algorithm_or_empty:
                # add the computed checksum, only if a different one was not already there
                iocache.checksum[self] = checksum
            return checksum
        else:
            return None

    async def is_same_checksum(
        self,
        other_checksum: Optional[str],
        threshold: Optional[int],
        force: bool = False,
    ) -> bool:
        """Return True if this file's checksum matches other_checksum.

        other_checksum must be in "{algorithm}:{hexdigest}" format.
        Returns False if either checksum is unavailable (file too large or missing)."""

        if other_checksum is None:
            return False

        pos = other_checksum.find(":")
        if pos == -1:
            raise ValueError(
                "other_checksum needs to specify an algorithm prefix, like sha512:xxxx"
            )
        algorithm = other_checksum[:pos]

        checksum = await self.checksum(threshold, force=force, algorithm=algorithm)
        if checksum is None:
            # if no checksum available or files too large, not the same
            return False
        else:
            return checksum == other_checksum

    async def check_broken_symlink(self):
        """Raise WorkflowError if file is a broken symlink."""
        if not await self.exists_local():
            try:
                if os.lstat(self.file):
                    raise WorkflowError(
                        f"File {self.file} seems to be a broken symlink."
                    )
            except FileNotFoundError as e:
                # there is no broken symlink present, hence all fine
                return

    async def is_newer(self, time):
        """Returns true of the file (which is an input file) is newer than time, or if it is
        a symlink that points to a file newer than time."""
        if self.is_ancient:
            return False

        return (await self.mtime()).local_or_storage(follow_symlinks=True) > time

    async def retrieve_from_storage(self):
        assert self.is_storage

        if not self.should_not_be_retrieved_from_storage:

            async def is_newer_in_storage():
                mtime = await self.mtime()
                return mtime.local() < mtime.storage()

            if not await self.exists_local() or await is_newer_in_storage():
                logger.info(
                    f"Retrieving from storage: {self.storage_object.print_query}"
                )
                await self.storage_object.managed_retrieve()
                logger.info("Finished retrieval.")

    async def store_in_storage(self):
        if self.is_storage:
            logger.info(f"Storing in storage: {self.storage_object.print_query}")
            await self.storage_object.managed_store()
            logger.info("Finished upload.")

    def prepare(self):
        dirpath = os.path.dirname(self.file)
        if len(dirpath) > 0:
            try:
                os.makedirs(dirpath, exist_ok=True)
            except OSError as e:
                # ignore Errno 17 "File exists" (reason: multiprocessing)
                if e.errno != 17:
                    raise WorkflowError(
                        f"Failed to create output directory {dirpath}.", e
                    )

        if is_flagged(self._file, "pipe"):
            assert isinstance(self._file, AnnotatedString)
            try:
                os.mkfifo(self._file)
            except Exception as e:
                raise WorkflowError(
                    f"Failed to create FIFO for pipe output {self._file}.", e
                )

    def protect(self):
        mode = (
            os.lstat(self.file).st_mode & ~stat.S_IWUSR & ~stat.S_IWGRP & ~stat.S_IWOTH
        )
        # iterate over content if output is a directory
        if os.path.isdir(self.file):
            # topdown=False ensures we chmod first the content, then the dir itself
            for dirpath, dirnames, filenames in os.walk(self.file, topdown=False):
                # no need to treat differently directories or files
                for content in dirnames + filenames:
                    lchmod(os.path.join(dirpath, content), mode)
        # protect explicit output itself
        lchmod(self.file, mode)

    async def remove(self, remove_non_empty_dir=False, only_local=False):
        if self.is_directory:
            await remove(self, remove_non_empty_dir=True, only_local=only_local)
        else:
            await remove(
                self, remove_non_empty_dir=remove_non_empty_dir, only_local=only_local
            )

    async def touch_storage_and_local(self):
        from snakemake_interface_storage_plugins.storage_object import (
            StorageObjectTouch,
        )

        if self.is_storage:
            if isinstance(self.storage_object, StorageObjectTouch):
                if await self.exists_local():
                    self.touch()
                await self.storage_object.managed_touch()
            else:
                raise WorkflowError(
                    f"Storage does not support touch operation. Consider contributing to the used storage provider."
                )
        else:
            self.touch()

    def touch(self, times=None):
        """times must be 2-tuple: (atime, mtime)"""
        try:
            if self.is_directory and not os.path.islink(self.file):  # type: ignore[reportArgumentType]
                # real directory: use .snakemake_timestamp as the mtime carrier
                file = os.path.join(self.file, ".snakemake_timestamp")  # type: ignore[reportArgumentType]
                # Create the flag file if it doesn't exist
                if not os.path.exists(file):
                    with open(file, "w"):
                        pass
                lutime(file, times)
            else:
                # non-directory: update mtime directly
                # For symlink file or symlink directory, only the link itself is updated, not the target.
                lutime(self.file, times)
        except OSError as e:
            if e.errno == 2:
                assert self.rule is not None
                raise MissingOutputException(
                    f"Output file {self.file} of rule {self.rule.name} "
                    "shall be touched but does not exist.",
                    lineno=self.rule.lineno,
                    snakefile=self.rule.snakefile,
                )
            else:
                raise e

    def touch_or_create(self):
        try:
            self.touch()
        except MissingOutputException:
            # first create directory if it does not yet exist
            dir = self.file if self.is_directory else os.path.dirname(self.file)
            if dir:
                os.makedirs(dir, exist_ok=True)
            # create empty file
            file = (
                os.path.join(self.file, ".snakemake_timestamp")
                if self.is_directory
                else self.file
            )
            with open(file, "w") as f:
                pass

    def _storage_format_error_msg(self) -> str:
        # storage_object is excluded from format(): it embeds its own query string,
        # which apply_wildcards() rebuilds consistently with the substituted wildcards.
        # str.format() has no notion of that, so a storage-flagged file cannot be
        # formatted this way and must go through apply_wildcards() instead.
        return (
            super()._storage_format_error_msg()
            + " Use .apply_wildcards(wildcards_dict) instead, which rebuilds the "
            "storage query correctly."
        )

    def apply_wildcards(self, wildcards):
        f = self._file

        if self.is_callable():
            from snakemake.iocontainers import Namedlist

            assert callable(self._file)
            f = self._file(Namedlist(fromdict=wildcards))

        # this bit ensures flags are transferred over to files after
        # wildcards are applied

        file_with_wildcards_applied = None

        if self.is_storage:
            query = apply_wildcards(self.storage_object.query, wildcards)
            storage_object = self.storage_object.__class__(
                query=query,
                provider=self.storage_object.provider,
                keep_local=self.storage_object.keep_local,
                retrieve=self.storage_object.retrieve,
            )

            validation_res = storage_object.is_valid_query()
            if not validation_res:
                raise WorkflowError(
                    str(validation_res),
                    rule=self.rule,
                )

            file_with_wildcards_applied = IOFile(
                storage_object.local_path(), rule=self.rule
            )
            file_with_wildcards_applied.clone_flags(self, skip_storage_object=True)
            file_with_wildcards_applied.flags["storage_object"] = storage_object
        else:
            file_with_wildcards_applied = IOFile(
                apply_wildcards(f, wildcards),
                rule=self.rule,
            )
            file_with_wildcards_applied.clone_flags(self)

        return file_with_wildcards_applied

    def get_wildcard_names(self):
        return get_wildcard_names(self.file)

    def regex(self):
        if self._regex is None:
            # compile a regular expression
            self._regex = re.compile(regex_from_filepattern(self.file))
        return self._regex

    def wildcard_constraints(self):
        if self._wildcard_constraints is None:
            self._wildcard_constraints = get_wildcard_constraints(self.file)
        return self._wildcard_constraints

    def constant_prefix(self):
        return get_constant_prefix(self.file)

    def constant_suffix(self):
        m = None
        for m in WILDCARD_REGEX.finditer(self.file):
            pass
        last_wildcard = m
        if last_wildcard:
            return self.file[last_wildcard.end() :]
        return self.file

    def match(self, target):
        return self.regex().match(target) or None

    def clone_flags(self, other: "_IOFile", skip_storage_object=False):
        if isinstance(self._file, str):
            self._file = AnnotatedString(self._file)
        assert isinstance(self._file, AnnotatedString)
        if isinstance(other._file, AnnotatedString) or isinstance(other._file, _IOFile):
            self._file.flags = getattr(other._file, "flags", {}).copy()
            if skip_storage_object and self.is_storage:
                del self._file.flags["storage_object"]
            else:
                assert "storage_object" not in self._file.flags, (
                    "bug: storage object cannot be safely cloned as the query might have "
                    "to change"
                )

    def clone_storage_object(self, other: "_IOFile"):
        if (
            isinstance(other._file, AnnotatedString)
            and "storage_object" in other._file.flags
        ):
            assert isinstance(self._file, AnnotatedString)
            self._file.flags["storage_object"] = copy.copy(
                other._file.flags["storage_object"]
            )

    def set_flags(self, flags):
        if isinstance(self._file, str):
            self._file = AnnotatedString(self._file)
        assert isinstance(self._file, AnnotatedString)
        self._file.flags = flags

    def __eq__(self, other):
        f = other._file if isinstance(other, _IOFile) else other
        return self._file == f

    def __hash__(self):
        return self._file.__hash__()


class AnnotatedString(AnnotatedStringFormatMixin, str):
    def __init__(self, value):
        self._flags = {}
        self.callable = value if is_callable(value) else None

    def new_from(self, new_value):
        new = str.__new__(self.__class__, new_value)
        new.flags = self.flags
        new.callable = self.callable
        return new

    def __copy__(self) -> "AnnotatedString":
        """Return a copy with its own flags, which can change without changing
        the flags of self."""
        new = self.new_from(self)
        new.flags = self.flags.copy()
        return new

    def is_callable(self) -> bool:
        return self.callable is not None

    @property
    def flags(self) -> Dict[str, Any]:
        return self._flags

    @flags.setter
    def flags(self, value):
        self._flags = value

    def access_pattern(self) -> Optional[AccessPattern]:
        from snakemake.io.flags.access_patterns import STORE_KEY

        return self.flags.get(STORE_KEY)


MaybeAnnotated = Union[AnnotatedStringInterface, str, Callable]


def is_flagged(value: MaybeAnnotated, flag: str) -> bool:
    if not isinstance(value, AnnotatedStringInterface):
        return False
    return value.is_flagged(flag)


def flag(value, flag_type, flag_value: Any = True):
    if isinstance(value, AnnotatedStringInterface):
        # Flag a copy, not value itself: value can be in use elsewhere and has
        # to keep its flags there. E.g. ancient(rules.a.output) must not make
        # the output of rule a ancient (#4166).
        value = copy.copy(value)
        value.flags[flag_type] = flag_value
        return value
    if not_iterable(value):
        if isinstance(value, Path):
            value = str(value.as_posix())
        value = AnnotatedString(value)
        value.flags[flag_type] = flag_value
        return value
    return [flag(v, flag_type, flag_value=flag_value) for v in value]


def is_excluded_from_storage(f: _IOFile) -> bool:
    return (
        is_flagged(f, "pipe") or is_flagged(f, "service") or is_flagged(f, "nodelocal")
    )


def check(
    iofile: str, rule: Optional["snakemake.rules.Rule"] = None, is_storage: bool = False
) -> None:
    if rule is not None:
        spec = f"rule {rule.name}, line {rule.lineno}, {rule.snakefile}: "
    else:
        spec = ""

    if iofile == "":
        logger.warning(
            f"{spec}Empty file path encountered. Snakemake cannot understand this. "
            "If you want to indicate 'no file', please use an empty list ([]) instead of an empty string ('')."
        )
    hint = (
        "It can also lead to inconsistent results of the file-matching "
        "approach used by Snakemake."
    )
    if iofile.startswith("./"):
        logger.warning(
            f"{spec}Relative file path '{iofile}' starts with './'. This is redundant "
            f"and strongly discouraged. {hint} You can simply omit the './' "
            "for relative file paths."
        )
    if iofile.startswith(" "):
        logger.warning(
            f"File path '{iofile}' starts with whitespace. "
            f"This is likely unintended. {hint}"
        )
    if iofile.endswith(" "):
        logger.warning(
            f"File path '{iofile}' ends with whitespace. "
            f"This is likely unintended. {hint}"
        )
    if "\n" in iofile:
        logger.warning(
            f"File path '{iofile}' contains line break. "
            f"This is likely unintended. {hint}"
        )
    if _double_slash_regex.search(iofile) is not None and not is_storage:
        logger.warning(
            f"File path {iofile} contains double '{os.path.sep}'. "
            f"This is likely unintended. {hint}"
        )
    if _illegal_wildcard_name_regex.search(iofile) is not None:
        logger.warning(
            f"File path '{iofile}' contains illegal characters in a wildcard "
            f"name (only alphanumerics and underscores are allowed)."
        )


def get_flag_store_keys(flag_func: Callable) -> Set[str]:
    return set(flag_func("dummy").flags.keys())


def remove_flag(value: MaybeAnnotated, flag: str) -> MaybeAnnotated:
    """Remove a flag from given str or IOFile."""
    if isinstance(value, AnnotatedStringInterface):
        if flag in value.flags:
            del value.flags[flag]
        return value
    else:
        return value


_double_slash_regex = (
    re.compile(r"([^:]//|^//)") if os.path.sep == "/" else re.compile(r"\\\\")
)

_illegal_wildcard_name_regex = re.compile(
    r"""
    \{(?!\{) # Start matching from the second {, otherwise \W will match the second {
        \s*
        (?P<name>
            .*?\W[^,\{\}]*
        ),?[^,\{\}]*? # Do we see any non-word character before comma?
    \}
    """,
)


async def wait_for_files(
    files,
    latency_wait=3,
    wait_for_local=False,
    ignore_pipe_or_service=False,
    consider_local: Set[_IOFile] = frozenset(),  # type: ignore[assignment]
):
    """Wait for given files to be present in the filesystem."""

    from snakemake.io.fmt import fmt_iofile

    files = list(files)

    async def get_missing(list_parent=False):
        async def eval_file(f):
            if (
                is_flagged(f, "pipe") or is_flagged(f, "service")
            ) and ignore_pipe_or_service:
                return None
            if (
                isinstance(f, _IOFile)
                and f not in consider_local
                and f.is_storage
                and (not wait_for_local or f.should_not_be_retrieved_from_storage)
            ):
                if not await f.exists_in_storage():
                    return f"{f.storage_object.print_query} (missing in storage)"
            elif not os.path.exists(f):
                parent_dir = os.path.dirname(f)
                if list_parent:
                    parent_msg = (
                        f" contents: {', '.join(os.listdir(parent_dir))}"
                        if os.path.exists(parent_dir)
                        else " not present"
                    )
                    return f"{fmt_iofile(f)} (missing locally, parent dir{parent_msg})"
                else:
                    return f"{fmt_iofile(f)} (missing locally)"
            return None

        return list(filter(None, [await eval_file(f) for f in files]))

    missing = await get_missing()
    if missing:
        fmt_missing = "\n".join

        sleep = max(latency_wait / 10, 1)
        before_time = time.time()
        logger.info(
            f"Waiting at most {latency_wait} seconds for missing files:\n{fmt_missing(missing)}"
        )
        while time.time() - before_time < latency_wait:
            missing = await get_missing()
            logger.debug("still missing files, waiting...")
            if not missing:
                return
            time.sleep(sleep)
        missing = fmt_missing(await get_missing(list_parent=True))
        raise IOError(
            f"Missing files after {latency_wait} seconds. This might be due to "
            "filesystem latency. If that is the case, consider to increase the "
            "wait time with --latency-wait:\n"
            f"{missing}"
        )


def get_wildcard_names(pattern):
    return set(match.group("name") for match in WILDCARD_REGEX.finditer(pattern))


def contains_wildcard(path):
    return WILDCARD_REGEX.search(str(path)) is not None


def contains_wildcard_constraints(pattern):
    return any(match.group("constraint") for match in WILDCARD_REGEX.finditer(pattern))


async def remove(file, remove_non_empty_dir=False, only_local=False):
    if not only_local and file.is_storage:
        if await file.exists_in_storage():
            await file.storage_object.managed_remove()
    elif os.path.isdir(file) and not os.path.islink(file):
        if remove_non_empty_dir:
            shutil.rmtree(file)
        else:
            try:
                os.removedirs(file)
            except OSError as e:
                # skip non empty directories
                if e.errno == 39:
                    logger.info(f"Skipped removing non-empty directory {e.filename}")
                else:
                    logger.warning(str(e))
    # Remember that dangling symlinks fail the os.path.exists() test, but
    # we definitely still want to zap them. try/except is the safest way.
    # Also, we don't want to remove the null device if it is an output.
    elif os.devnull != str(file):
        try:
            os.remove(file)
        except FileNotFoundError:
            pass


def get_wildcard_constraints(pattern):
    constraints = {}
    for match in WILDCARD_REGEX.finditer(pattern):
        if match.group("constraint"):
            constraints[match.group("name")] = re.compile(match.group("constraint"))
    return constraints


def regex_from_filepattern(filepattern):
    f = []
    last = 0
    wildcards = set()
    for match in WILDCARD_REGEX.finditer(filepattern):
        f.append(re.escape(filepattern[last : match.start()]))
        wildcard = match.group("name")
        if wildcard in wildcards:
            if match.group("constraint"):
                raise ValueError(
                    "Constraint regex must be defined only in the first "
                    "occurrence of the wildcard in a string."
                )
            f.append(f"(?P={wildcard})")
        else:
            wildcards.add(wildcard)
            f.append(
                "(?P<{}>{})".format(
                    wildcard,
                    match.group("constraint") if match.group("constraint") else ".+",
                )
            )
        last = match.end()
    f.append(re.escape(filepattern[last:]))
    f.append("$")  # ensure that the match spans the whole file
    return "".join(f)


def apply_wildcards(pattern, wildcards):
    def format_match(match):
        name = match.group("name")
        try:
            value = wildcards[name]
            return str(value)  # convert anything into a str
        except KeyError as ex:
            raise WildcardError(str(ex))

    return WILDCARD_REGEX.sub(format_match, pattern)


def is_callable(value):
    return (
        callable(value)
        or (isinstance(value, _IOFile) and value.is_callable())
        or (isinstance(value, AnnotatedString) and value.callable is not None)
    )


def get_flag_value(value, flag_type):
    if isinstance(value, AnnotatedString) or isinstance(value, _IOFile):
        if flag_type in value.flags:
            return value.flags[flag_type]
        else:
            return None


def ancient(value):
    """
    A flag for an input file that shall be considered ancient; i.e. its timestamp shall have no effect on which jobs to run.
    """
    return flag(value, "ancient")


def directory(value):
    """
    A flag to specify that output is a directory, rather than a file or named pipe.
    """
    if is_flagged(value, "pipe"):
        raise SyntaxError("Pipe and directory flags are mutually exclusive.")
    if is_flagged(value, "storage_object"):
        raise SyntaxError("Storage and directory flags are mutually exclusive.")
    return flag(value, "directory")


def temp(value, group_jobs=False):
    """
    A flag for an input or output file that shall be removed after usage.

    When set to true, the extra flag "group_jobs" causes the file to also be flagged as "nodelocal":
    A flag for an intermediate file that only lives on the compute node executing the group jobs and not accessible from the main snakemake job.
    e.g. for what some HPC call "local scratch". This will cause snakemake to automatically group rules on the same compute note.
    """

    if is_flagged(value, "protected"):
        raise SyntaxError("Protected and temporary flags are mutually exclusive.")
    if is_flagged(value, "storage_object"):
        raise SyntaxError("Storage and temporary flags are mutually exclusive.")

    if group_jobs:
        value = flag(value, "nodelocal")
    return flag(value, "temp")


@dataclass
class QueueInfo:
    queue: queue.Queue
    finish_sentinel: Any
    last_checked: Optional[float] = None
    finished: bool = False
    items: List[Any] = field(default_factory=list, init=False)

    def consume(self, wildcards):
        assert (
            self.finished is False
        ), "bug: queue marked as finished but consume method called again"

        if wildcards:
            raise WorkflowError("from_queue() may not be used in rules with wildcards.")

        while True:
            try:
                item = self.queue.get_nowait()
            except queue.Empty:
                self.update_last_checked()
                return self.items
            self.queue.task_done()
            if item is self.finish_sentinel:
                logger.debug("finish sentinel found, stopping queue consumption")
                self.finished = True
                self.update_last_checked()
                return self.items
            self.items.append(item)

    def update_last_checked(self):
        self.last_checked = time.time()

    def __hash__(self):
        return hash(self.queue)


def from_queue(queue, finish_sentinel=None):
    if finish_sentinel is None:
        raise WorkflowError("Please provide a finish sentinel to from_queue.")

    queue_info = QueueInfo(queue, finish_sentinel)
    return flag(queue_info.consume, "from_queue", queue_info)


def pipe(value):
    if is_flagged(value, "protected"):
        raise SyntaxError("Pipes may not be protected.")
    if is_flagged(value, "storage_object"):
        raise SyntaxError("Pipes may not be in storage.")
    if ON_WINDOWS:
        logger.warning("Pipes are not yet supported on Windows.")
        return value
    else:
        return flag(value, "pipe")


def service(value):
    if is_flagged(value, "protected"):
        raise SyntaxError("Service may not be protected.")
    if is_flagged(value, "storage_object"):
        raise SyntaxError("Service may not be storage files.")
    return flag(value, "service")


def temporary(value):
    """An alias for temp."""
    return temp(value)


def protected(value):
    """A flag for a file that shall be write-protected after creation."""
    if is_flagged(value, "temp"):
        raise SyntaxError("Protected and temporary flags are mutually exclusive.")
    if is_flagged(value, "storage_object"):
        raise SyntaxError("Storage and protected flags are mutually exclusive.")
    if is_flagged(value, "nodelocal"):
        raise SyntaxError("Protected and nodelocal flags are mutually exclusive.")
    return flag(value, "protected")


def touch(value):
    return flag(value, "touch")


def ensure(value, non_empty=False, sha256=None, md5=None, sha1=None):
    if sum(1 for x in (sha256, md5, sha1) if x is not None) > 1:
        raise SyntaxError(
            "Only one checksum type (sha256, md5, or sha1) can be specified."
        )
    checksum = sha256 or md5 or sha1
    checksum_algorithm = None
    if sha256 is not None:
        checksum_algorithm = "sha256"
    elif md5 is not None:
        checksum_algorithm = "md5"
    elif sha1 is not None:
        checksum_algorithm = "sha1"
    return flag(
        value,
        "ensure",
        {
            "non_empty": non_empty,
            "checksum": checksum,
            "checksum_algorithm": checksum_algorithm,
        },
    )


def unpack(value):
    return flag(value, "unpack")


def repeat(value, n_repeat):
    """Flag benchmark records with the number of repeats."""
    return flag(value, "repeat", n_repeat)


def checkpoint_target(value):
    return flag(value, "checkpoint_target")


def sourcecache_entry(value, orig_path_or_uri):
    from snakemake.sourcecache import SourceFile

    assert not isinstance(
        orig_path_or_uri, SourceFile
    ), "bug: sourcecache_entry should receive a path or uri, not a SourceFile"
    return flag(value, "sourcecache_entry", orig_path_or_uri)


ReportObject = collections.namedtuple(
    "ReportObject",
    ["caption", "category", "subcategory", "labels", "patterns", "htmlindex"],
)


def report(
    value,
    caption=None,
    category=None,
    subcategory=None,
    labels=None,
    patterns=[],
    htmlindex=None,
):
    """Flag output file or directory as to be included into reports.

    In the case of a directory, files to include can be specified via a glob pattern (default: *).

    Arguments
    value -- File or directory.
    caption -- Path to a .rst file with a textual description of the result.
    category -- Name of the (optional) category in which the result should be displayed in the report.
    subcategory -- Name of the (optional) subcategory
    columns  -- Dict of strings (may contain wildcard expressions) that will be used as columns when displaying result tables
    patterns -- Wildcard patterns for selecting files if a directory is given (this is used as
               input for snakemake.io.glob_wildcards). Pattern shall not include the path to the
               directory itself.
    """
    return flag(
        value,
        "report",
        ReportObject(caption, category, subcategory, labels, patterns, htmlindex),
    )


def local(value):
    """Mark a file as a local file. This disables the application of a default storage
    provider.
    """
    if is_flagged(value, "storage_object"):
        raise SyntaxError("Storage and local flags are mutually exclusive.")
    return flag(value, "local")


def expand(*args, **wildcard_values):
    """
    Expand wildcards in given filepatterns.

    Arguments
    *args -- first arg: filepatterns as list or one single filepattern,
        second arg (optional): a function to combine wildcard values
        (itertools.product per default)
    **wildcard_values -- the wildcards as keyword arguments
        with their values as lists. If allow_missing=True is included
        wildcards in filepattern without values will stay unformatted.
    """
    from snakemake.path_modifier import PATH_MODIFIER_FLAG

    filepatterns = args[0]
    if len(args) == 1:
        combinator = product
    elif len(args) == 2:
        combinator = args[1]
    if isinstance(filepatterns, str) or isinstance(filepatterns, Path):
        filepatterns = [filepatterns]

    def path_to_str(f):
        if isinstance(f, Path):
            return str(f)
        return f

    filepatterns = list(map(path_to_str, filepatterns))

    # check if there are any flags defined
    for filepattern in filepatterns:
        filepattern_flags = {
            key: value
            for key, value in getattr(filepattern, "flags", {}).items()
            if key != PATH_MODIFIER_FLAG
        }
        if filepattern_flags:
            raise WorkflowError(
                f"Flags ({filepattern_flags}) in file pattern '{filepattern}' given to expand() are invalid. "
                "Flags (e.g. temp(), directory()) have to be applied outside "
                "of expand (e.g. 'temp(expand(\"plots/{sample}.pdf\", sample=SAMPLES))')."
            )

    # check if remove missing is provided
    format_dict = dict
    if "allow_missing" in wildcard_values and wildcard_values["allow_missing"] is True:

        class FormatDict(dict):
            def __missing__(self, key):
                return "{" + key + "}"

        format_dict = FormatDict
        # check that remove missing is not a wildcard in the filepatterns
        for filepattern in filepatterns:
            if "allow_missing" in re.findall(r"{([^}\.[!:]+)", filepattern):
                format_dict = dict
                break

    callables = {
        key: value
        for key, value in wildcard_values.items()
        if callable(value)
        or (isinstance(value, List) and any(callable(v) for v in value))
    }

    # remove unused wildcards to avoid duplicate filepatterns
    wildcard_values = {
        filepattern: {
            k: v
            for k, v in wildcard_values.items()
            if k in re.findall(r"{([^}\.[!:]+)", filepattern)
        }
        for filepattern in filepatterns
    }

    def do_expand(
        wildcard_values: Dict[
            str, Dict[str, Union[str, collections.abc.Iterable[str]]]
        ],
    ):
        # A one-shot iterator may supply the same wildcard in several patterns.
        # Keep its pairs only for this expansion, as deferred values can change.
        iterator_pairs = {}

        def flatten(
            wildcard_values: Dict[str, Union[str, collections.abc.Iterable[str]]],
        ):
            for wildcard, value in wildcard_values.items():
                if (
                    isinstance(value, str)
                    or not isinstance(value, collections.abc.Iterable)
                    or is_namedtuple_instance(value)
                ):
                    values: collections.abc.Iterable = [value]
                else:
                    values = value
                if wildcard in iterator_pairs:
                    yield iterator_pairs[wildcard]
                    continue
                pairs = [(wildcard, v) for v in values]
                if isinstance(values, collections.abc.Iterator):
                    iterator_pairs[wildcard] = pairs
                yield pairs

        # string.Formatter does not fully support AnnotatedString (flags are discarded)
        # so, if they exist, need to be copied
        def copy_flags(from_path, dest_path):
            if hasattr(from_path, "flags"):
                dest_path = AnnotatedString(dest_path)
                dest_path.flags.update(from_path.flags)
            return dest_path

        formatter = string.Formatter()
        try:
            return [
                copy_flags(filepattern, formatter.vformat(filepattern, (), comb))
                for filepattern in filepatterns
                for comb in map(
                    format_dict, combinator(*flatten(wildcard_values[filepattern]))
                )
            ]
        except KeyError as e:
            raise WildcardError(f"No values given for wildcard {e}.")

    if callables:
        # defer expansion and return a function that does the expansion once it is called with
        # the usual arguments (wildcards, [input, ])
        def inner(wildcards, **aux_params):
            for wildcard, func_or_list_of_func in callables.items():

                def get_func_ret(func):
                    func_aux_params = get_input_function_aux_params(func, aux_params)
                    return func(wildcards, **func_aux_params)

                if callable(func_or_list_of_func):
                    ret = get_func_ret(func_or_list_of_func)
                else:
                    ret = []
                    for maybe_func in func_or_list_of_func:
                        if callable(maybe_func):
                            item_ret = get_func_ret(maybe_func)
                        else:
                            item_ret = maybe_func
                        ret.append(item_ret)
                # store result for all filepatterns that need it
                for pattern_values in wildcard_values.values():
                    pattern_values[wildcard] = ret
            return do_expand(wildcard_values)

        return inner
    else:
        return do_expand(wildcard_values)


@dataclass
class MultiextValue:
    prefix: str
    name: Optional[str] = None


def multiext(prefix, *extensions, **named_extensions):
    """Expand a given prefix with multiple extensions (e.g. .txt, .csv, _peaks.bed, ...)."""
    if any(
        (r"/" in ext or r"\\" in ext)
        for ext in chain(extensions, named_extensions.values())
    ):
        raise WorkflowError(
            r"Extensions for multiext may not contain path delimiters (/,\)."
        )
    # Ensure either all extensions are named or all are positional
    if not (
        (extensions and not named_extensions) or (not extensions and named_extensions)
    ):
        raise WorkflowError(
            "multiext should be given with all named extensions or all not-named extensions, not a mix."
        )
    if extensions:
        return [
            flag(prefix + ext, "multiext", flag_value=MultiextValue(prefix=prefix))
            for ext in extensions
        ]
    else:
        return [
            flag(
                prefix + ext,
                "multiext",
                flag_value=MultiextValue(name=name, prefix=prefix),
            )
            for name, ext in named_extensions.items()
        ]


def is_multiext_items(
    items: Union[str, _IOFile, Iterable[str], Iterable[_IOFile]],
) -> bool:
    return (
        isinstance(items, collections.abc.Iterable)
        and not isinstance(items, str)
        and all(is_flagged(subitem, "multiext") for subitem in items)
    )


def limit(pattern: Union[str, AnnotatedString], **wildcards):
    """
    Limit wildcards to the given values.

    Arguments:
    **wildcards -- the wildcards as keyword arguments
                   with their values as lists
    """
    return pattern.format(
        **{
            wildcard: f"{{{wildcard},{'|'.join(values)}}}"
            for wildcard, values in wildcards.items()
        }
    )


def glob_wildcards(pattern, files=None, followlinks=False):
    """
    Glob the values of the wildcards by matching the given pattern to the filesystem.
    Returns a named tuple with a list of values for each wildcard.
    """
    if is_flagged(pattern, "storage_object"):
        if files is not None:
            raise WorkflowError(
                "Error in glob_wildcards(): the files argument may not "
                "be combined with a storage object as pattern."
            )
        # for storage object patterns, we obtain the list of files from
        # the storage provider
        storage_object = pattern.flags["storage_object"]
        files = storage_object.list_candidate_matches()
        pattern = storage_object.query
    else:
        pattern = os.path.normpath(pattern)

    first_wildcard = re.search("{[^{]", pattern)
    dirname = (
        os.path.dirname(pattern[: first_wildcard.start()])
        if first_wildcard
        else os.path.dirname(pattern)
    )
    if not dirname:
        dirname = "."

    _names = [match.group("name") for match in WILDCARD_REGEX.finditer(pattern)]
    names: List[str] = sorted(set(_names), key=_names.index)
    Wildcards = collections.namedtuple("Wildcards", names)  # type: ignore[misc]
    wildcards = Wildcards(*[list() for name in names])

    pattern = re.compile(regex_from_filepattern(pattern))

    if files is None:
        files = (
            os.path.normpath(os.path.join(dirpath, f))
            for dirpath, dirnames, filenames in os.walk(
                dirname, followlinks=followlinks
            )
            for f in chain(filenames, dirnames)
        )

    for f in files:
        match = re.match(pattern, f)
        if match:
            for name, value in match.groupdict().items():
                getattr(wildcards, name).append(value)
    return wildcards


def update_wildcard_constraints(
    pattern,
    wildcard_constraints: Dict[str, str],
    global_wildcard_constraints: Dict[str, str],
):
    """Update wildcard constraints

    Args:
      pattern (str): pattern on which to update constraints
      wildcard_constraints (dict): dictionary of wildcard:constraint key-value pairs
      global_wildcard_constraints (dict): dictionary of wildcard:constraint key-value pairs
    """

    def replace_constraint(match: re.Match):
        name = match.group("name")
        constraint = match.group("constraint")
        newconstraint = wildcard_constraints.get(
            name, global_wildcard_constraints.get(name)
        )
        if name in examined_names:
            return match.group(0)
        examined_names.add(name)
        # Don't override if constraint already set
        if constraint is not None:
            return match.group(0)
        # Only update if a new constraint has actually been set
        elif newconstraint is not None:
            return f"{{{name},{newconstraint}}}"
        else:
            return match.group(0)

    examined_names: Set[str] = set()
    updated = WILDCARD_REGEX.sub(replace_constraint, pattern)

    # inherit flags
    if isinstance(pattern, AnnotatedString):
        updated = AnnotatedString(updated)
        updated.flags = dict(pattern.flags)
    return updated


def strip_wildcard_constraints(pattern):
    """Return a string that does not contain any wildcard constraints."""
    if is_callable(pattern):
        # do not apply on e.g. input functions
        return pattern

    def strip_constraint(match):
        return "{{{}}}".format(match.group("name"))

    return WILDCARD_REGEX.sub(strip_constraint, pattern)


##### Wildcard pumping detection #####


class PeriodicityDetector:
    def __init__(self, min_repeat=20, max_repeat=100):
        """
        Args:
            max_repeat (int): The maximum length of the periodic substring.
            min_repeat (int): The minimum length of the periodic substring.
        """
        self.min_repeat = min_repeat
        self.regex = re.compile(
            "((?P<value>.+)(?P=value){{{min_repeat},{max_repeat}}})$".format(
                min_repeat=min_repeat - 1, max_repeat=max_repeat - 1
            )
        )

    def is_periodic(self, value):
        """Returns the periodic substring or None if not periodic."""
        # short-circuit: need at least min_repeat characters
        if len(value) < self.min_repeat:
            return None

        # short-circuit: need at least min_repeat same characters
        last_letter = value[-1]
        counter = collections.Counter(value)
        if counter[last_letter] < self.min_repeat:
            return None

        # short-circuit: need at least min_repeat same characters
        pos = 2
        while (
            value[-pos] != last_letter
        ):  # as long as last letter is not seen, repeat length is minimally pos
            if (
                len(value) < (pos * self.min_repeat)
                or counter[value[-pos]] < self.min_repeat
            ):
                return None
            pos += 1

        # now do the expensive regex
        m = self.regex.search(value)  # search for a periodic suffix.
        if m is not None:
            return m.group("value")
