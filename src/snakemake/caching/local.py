__authors__ = "Johannes Köster, Sven Nahnsen"
__copyright__ = "Copyright 2022, Johannes Köster, Sven Nahnsen"
__email__ = "johannes.koester@uni-due.de"
__license__ = "MIT"

from tempfile import TemporaryDirectory
from pathlib import Path
import os
import shutil
import stat

from snakemake.logging import logger
from snakemake.jobs import Job
from snakemake.exceptions import WorkflowError
from snakemake.caching import AbstractOutputFileCache


class OutputFileCache(AbstractOutputFileCache):
    """
    A cache for output files that uses a provenance hash value that
    describes all steps, parameters, and software needed to generate
    each output file.
    """

    def __init__(self):
        super().__init__()
        self.path = Path(self.cache_location)
        # make readable/writeable for all
        self.file_permissions = (
            stat.S_IRUSR
            | stat.S_IWUSR
            | stat.S_IRGRP
            | stat.S_IWGRP
            | stat.S_IROTH
            | stat.S_IWOTH
        )
        # directories need to have exec permission as well (for opening)
        self.dir_permissions = (
            self.file_permissions | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH
        )

    def check_writeable(self, cachefile):
        if not (os.access(cachefile.parent, os.W_OK) or os.access(cachefile, os.W_OK)):
            self.raise_write_error(cachefile)

    def check_readable(self, cachefile):
        if not os.access(cachefile, os.R_OK):
            self.raise_read_error(cachefile)

    def _is_already_cached(self, outputfile: Path, cachefile: Path) -> bool:
        if outputfile.is_symlink() and cachefile.exists():
            return outputfile.samefile(cachefile)
        if outputfile.is_dir() and not outputfile.is_symlink() and cachefile.is_dir():
            cached_entries = list(cachefile.iterdir())
            return bool(cached_entries) and all(
                (outputfile / f.name).is_symlink()
                and (outputfile / f.name).exists()
                and (outputfile / f.name).samefile(f)
                for f in cached_entries
            )
        return False

    async def store(self, job: Job):
        """
        Store generated job output in the cache.
        """

        if not os.access(self.path, os.W_OK):
            raise WorkflowError(
                "Cannot access cache location {}. Please ensure that "
                "it is present and writeable.".format(self.path)
            )

        entries = await self.get_outputfiles_and_cachefiles(job)
        to_store = []
        for outputfile, cachefile in entries:
            if not os.path.exists(outputfile):
                raise WorkflowError(
                    f"Cannot move output file {outputfile} to cache. It does not exist "
                    "(maybe it was not created by the job?)."
                )
            if self._is_already_cached(outputfile, cachefile):
                continue
            self.check_writeable(cachefile)
            to_store.append((outputfile, cachefile))

        if not to_store:
            return

        with TemporaryDirectory(dir=self.path) as tmpdirname:
            tmpdir = Path(tmpdirname)
            staged = []

            try:
                for outputfile, cachefile in to_store:
                    logger.info(f"Moving output file {outputfile} to cache.")

                    tmp = tmpdir / cachefile.name
                    # First move all outputs into a tempdir on the cache FS (which may copy across FSs)
                    # before publishing any entry, avoiding partial multi-output cache entries and
                    # concurrent writes to shared cache files.
                    # We can use the plain copy method of shutil, because we do not care about the metadata.
                    shutil.move(outputfile, tmp, copy_function=shutil.copy)
                    staged.append((outputfile, cachefile, tmp))

                    self.set_permissions(tmp)
            except Exception:
                for outputfile, _, tmp in reversed(staged):
                    if tmp.exists() and not outputfile.exists():
                        try:
                            shutil.move(tmp, outputfile, copy_function=shutil.copy)
                        except OSError:
                            pass
                raise

            for outputfile, cachefile, tmp in staged:
                # Publish from tmpdir on the same FS so each rename is atomic.
                if tmp.is_dir():
                    if not cachefile.is_dir():
                        try:
                            os.rename(tmp, cachefile)
                        except OSError:
                            if not cachefile.is_dir():
                                raise
                else:
                    os.replace(tmp, cachefile)
                # now restore the outputfile via a symlink
                self.symlink(cachefile, outputfile, utime=False)

    async def fetch(self, job: Job):
        """
        Retrieve cached output file and symlink to the place where the job expects it's output.
        """
        entries = await self.get_outputfiles_and_cachefiles(job)

        for outputfile, cachefile in entries:
            if not cachefile.exists():
                self.raise_cache_miss_exception(job)

            logger.debug(
                "Output file {} exists as {} in the cache.".format(
                    outputfile, cachefile
                )
            )

            self.check_readable(cachefile)

        created = []
        try:
            for outputfile, cachefile in entries:
                if cachefile.is_dir():
                    # For directories, create a new one and symlink each entry.
                    # Then, the .snakemake_timestamp of the new dir is touched
                    # by the executor.
                    created_dir = not outputfile.exists()
                    outputfile.mkdir(parents=True, exist_ok=True)
                    if created_dir:
                        created.append(outputfile)
                    for f in cachefile.iterdir():
                        target = outputfile / f.name
                        self.symlink(f, target)
                        created.append(target)
                else:
                    self.symlink(cachefile, outputfile)
                    created.append(outputfile)
        except Exception:
            for path in reversed(created):
                if path.is_symlink() or path.is_file():
                    path.unlink(missing_ok=True)
                elif path.is_dir():
                    shutil.rmtree(path, ignore_errors=True)
            raise

    async def exists(self, job: Job):
        """
        Return True if job is already cached
        """
        for outputfile, cachefile in await self.get_outputfiles_and_cachefiles(job):
            if not cachefile.exists():
                return False

            logger.debug(
                "Output file {} exists as {} in the cache.".format(
                    outputfile, cachefile
                )
            )

            self.check_readable(cachefile)
        return True

    async def get_outputfiles_and_cachefiles(self, job: Job):
        provenance_hash = await self.provenance_hash_map.get_provenance_hash(job)
        base_path = self.path / provenance_hash

        return [
            (Path(outputfile), Path(f"{base_path}{ext}"))
            for outputfile, ext in self.get_outputfiles(job)
        ]

    def symlink(self, path, outputfile, utime=True):
        if os.utime in os.supports_follow_symlinks or not utime:
            logger.info(f"Symlinking output file {outputfile} from cache.")
            os.symlink(path, outputfile)
            if utime:
                os.utime(outputfile, follow_symlinks=False)
        else:
            logger.info(
                "Copying output file {} from cache (OS does not support updating the modification date of symlinks).".format(
                    outputfile
                )
            )
            shutil.copyfile(path, outputfile)

    def set_permissions(self, entry):
        # make readable/writeable for all
        if entry.is_dir():
            # recursively apply permissions for all contained files
            for root, dirs, files in os.walk(entry):
                root = Path(root)
                for d in dirs:
                    os.chmod(root / d, self.dir_permissions)
                for f in files:
                    os.chmod(root / f, self.file_permissions)
            os.chmod(entry, self.dir_permissions)
        else:
            os.chmod(entry, self.file_permissions)
