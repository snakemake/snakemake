import errno
import logging
import os
from pathlib import Path
import tempfile
from unittest.mock import patch, sentinel

import git
import pytest
import tenacity

from snakemake.exceptions import WorkflowError
from snakemake.logging import logger
from snakemake.sourcecache import (
    GenericSourceFile,
    GithubFile,
    GitlabFile,
    HostedGitRepo,
    LocalGitFile,
    LocalSourceFile,
    SourceCache,
    infer_source_file,
)
from snakemake.common.urls import redact_url_secrets

GIT_FILE_CONTENTS = {
    "non_utf8.bin": b"\x87\x00\xff\n",
    "final_newline.txt": b"text\n",
    "two_final_newlines.txt": b"text\n\n",
    "no_final_newline.txt": b"text",
}


@pytest.fixture
def git_repo(tmp_path):
    repo_path = tmp_path / "repo"
    repo = git.Repo.init(repo_path)
    for name, content in GIT_FILE_CONTENTS.items():
        (repo_path / name).write_bytes(content)
    repo.index.add(list(GIT_FILE_CONTENTS))
    repo.index.commit("add files")
    yield repo
    repo.close()


def test_gitlabfile_host_propagation():
    file = GitlabFile(repo="owner/repo", path="parent/path", tag="tag", host="host.com")

    assert file.get_basedir().host == file.host
    assert file.join("another/path").host == file.host


def test_local_git_file_join():
    # rules from a module loaded via gitfile() have a LocalGitFile basedir, which
    # gets joined with relative paths (e.g. script paths)
    basedir = LocalGitFile("/some/repo", "workflow/Snakefile", tag="v1").get_basedir()
    joined = basedir.join("scripts/test.py")
    assert isinstance(joined, LocalGitFile)
    assert joined.path == "workflow/scripts/test.py"
    assert joined.repo_path == "/some/repo"
    assert joined.ref == "v1"

    # join only accepts str paths, SourceFile objects have to be resolved by the caller
    with pytest.raises(AssertionError):
        basedir.join(LocalSourceFile("scripts/test.py"))


def test_infer_source_file_local_git_basedir():
    # how Job._path_to_source_file resolves a module rule's script path
    basedir = LocalGitFile("/some/repo", "workflow/Snakefile", tag="v1").get_basedir()
    resolved = infer_source_file("scripts/test.py", basedir=basedir)
    assert isinstance(resolved, LocalGitFile)
    assert resolved.path == "workflow/scripts/test.py"
    assert resolved.ref == "v1"
    # absolute local paths are not joined onto the basedir
    resolved = infer_source_file("/abs/scripts/test.py", basedir=basedir)
    assert isinstance(resolved, LocalSourceFile)
    assert resolved.path == "/abs/scripts/test.py"


def test_github_file_fetch():
    # mock the HostedGitRepo.file_exists such that it returns False, causing GithubFile.open to trigger a fetch
    with patch("snakemake.sourcecache.HostedGitRepo.file_exists", return_value=False):
        with tempfile.TemporaryDirectory() as tmpdir:
            file = GithubFile(
                repo="snakemake/snakemake",
                path="README.md",
                branch="main",
                cache_path=Path(tmpdir),
            )
            content = file.open().read()
            assert content


def test_infer_source_file_from_github_shorthand():
    file = infer_source_file("gh:snakemake/snakemake@main:workflow/Snakefile")

    assert isinstance(file, GithubFile)
    assert file.host == "github.com"
    assert file.repo == "snakemake/snakemake"
    assert file.branch == "main"
    assert file.path == "workflow/Snakefile"


def test_infer_source_file_from_github_shorthand_without_path():
    file = infer_source_file("gh:snakemake/snakemake@main")

    assert isinstance(file, GithubFile)
    assert file.host == "github.com"
    assert file.repo == "snakemake/snakemake"
    assert file.branch == "main"
    assert file.path == "workflow/Snakefile"


def test_infer_source_file_from_github_shorthand_custom_host():
    file = infer_source_file(
        "gh:github.example.com:snakemake/snakemake@main:workflow/Snakefile"
    )

    assert isinstance(file, GithubFile)
    assert file.host == "github.example.com"
    assert file.repo == "snakemake/snakemake"
    assert file.branch == "main"
    assert file.path == "workflow/Snakefile"
    assert "github.example.com" in file.get_path_or_uri(secret_free=True)


def test_infer_source_file_from_gitlab_shorthand():
    file = infer_source_file("gl:group/project@main:workflow/Snakefile")

    assert isinstance(file, GitlabFile)
    assert file.host == "gitlab.com"
    assert file.repo == "group/project"
    assert file.branch == "main"
    assert file.path == "workflow/Snakefile"


def test_infer_source_file_from_gitlab_shorthand_without_path():
    file = infer_source_file("gl:group/project@main")

    assert isinstance(file, GitlabFile)
    assert file.host == "gitlab.com"
    assert file.repo == "group/project"
    assert file.branch == "main"
    assert file.path == "workflow/Snakefile"


def test_infer_source_file_from_gitlab_shorthand_custom_host():
    file = infer_source_file(
        "gl:gitlab.cern.ch:group/subgroup/project@main:workflow/Snakefile"
    )

    assert isinstance(file, GitlabFile)
    assert file.host == "gitlab.cern.ch"
    assert file.repo == "group/subgroup/project"
    assert file.branch == "main"
    assert file.path == "workflow/Snakefile"


def test_infer_source_file_from_old_host_first_shorthand_falls_back_to_generic():
    path = "github.com:snakemake/snakemake@main:workflow/Snakefile"

    file = infer_source_file(path)

    assert isinstance(file, GenericSourceFile)
    assert file.get_path_or_uri(secret_free=False) == path


def test_infer_source_file_from_empty_host_shorthand_falls_back_to_generic():
    path = "gh::snakemake/snakemake@main"

    file = infer_source_file(path)

    assert isinstance(file, GenericSourceFile)
    assert file.get_path_or_uri(secret_free=False) == path


def test_infer_source_file_from_empty_ref_shorthand_falls_back_to_generic():
    path = "gh:snakemake/snakemake@:workflow/Snakefile"

    file = infer_source_file(path)

    assert isinstance(file, GenericSourceFile)
    assert file.get_path_or_uri(secret_free=False) == path


def test_generic_source_file_cache_path_encodes_host_port():
    file = GenericSourceFile("http://127.0.0.1:56016/Snakefile")

    assert file.get_cache_path() == os.path.join(
        "http", "127.0.0.1%3A56016", "Snakefile"
    )


def test_infer_source_file_from_github_shorthand_custom_host_without_path():
    file = infer_source_file("gh:github.example.com:snakemake/snakemake@main")

    assert isinstance(file, GithubFile)
    assert file.host == "github.example.com"
    assert file.repo == "snakemake/snakemake"
    assert file.branch == "main"
    assert file.path == "workflow/Snakefile"


def test_infer_source_file_from_shorthand_trailing_colon_defaults_to_snakefile():
    file = infer_source_file("gh:snakemake/snakemake@main:")

    assert isinstance(file, GithubFile)
    assert file.repo == "snakemake/snakemake"
    assert file.branch == "main"
    assert file.path == "workflow/Snakefile"


def test_infer_source_file_from_shorthand_no_slash_in_repo_falls_back_to_generic():
    path = "gh:notarepo@main"

    file = infer_source_file(path)

    assert isinstance(file, GenericSourceFile)
    assert file.get_path_or_uri(secret_free=False) == path


def test_github_shorthand_with_slashed_ref():
    file = infer_source_file("gh:owner/repo@perf/autobump:path/to/file.txt")

    assert isinstance(file, GithubFile)
    assert file.repo == "owner/repo"
    assert file.branch == "perf/autobump"
    assert file.path == "path/to/file.txt"


def test_gitlab_shorthand_with_slashed_ref():
    file = infer_source_file("gl:group/project@feature/branch:path/to/file.py")

    assert isinstance(file, GitlabFile)
    assert file.repo == "group/project"
    assert file.branch == "feature/branch"
    assert file.path == "path/to/file.py"


def test_hosting_provider_cache_path_keeps_slashed_ref_distinct():
    slashed_ref = GithubFile(
        repo="owner/repo",
        path="path/to/Snakefile",
        branch="perf/autobump",
    )
    plain_ref = GithubFile(
        repo="owner/repo",
        path="autobump/path/to/Snakefile",
        branch="perf",
    )

    assert slashed_ref.get_cache_path() != plain_ref.get_cache_path()
    assert "%2F" in slashed_ref.get_cache_path()


def test_hosted_repo_cache_key_distinguishes_provider_and_host():
    old_cache = GithubFile._hosted_repos
    GithubFile._hosted_repos = {}
    GitlabFile._hosted_repos = GithubFile._hosted_repos
    try:
        with tempfile.TemporaryDirectory() as tmpdir:
            with patch(
                "snakemake.sourcecache.HostedGitRepo",
                side_effect=[
                    sentinel.github_repo,
                    sentinel.gitlab_repo,
                    sentinel.custom_repo,
                ],
            ) as hosted_repo_factory:
                github_file = GithubFile(
                    repo="owner/repo",
                    path="workflow/Snakefile",
                    branch="main",
                    host="example.com",
                    cache_path=Path(tmpdir),
                )
                gitlab_file = GitlabFile(
                    repo="owner/repo",
                    path="workflow/Snakefile",
                    branch="main",
                    host="example.com",
                    cache_path=Path(tmpdir),
                )
                custom_host_file = GithubFile(
                    repo="owner/repo",
                    path="workflow/Snakefile",
                    branch="main",
                    host="github.example.com",
                    cache_path=Path(tmpdir),
                )

                assert github_file.hosted_repo is sentinel.github_repo
                assert gitlab_file.hosted_repo is sentinel.gitlab_repo
                assert custom_host_file.hosted_repo is sentinel.custom_repo
                assert hosted_repo_factory.call_count == 3
    finally:
        GithubFile._hosted_repos = old_cache
        GitlabFile._hosted_repos = old_cache


@pytest.mark.parametrize("name", GIT_FILE_CONTENTS)
def test_local_git_file_preserves_bytes(git_repo, tmp_path, name):
    file = LocalGitFile(git_repo.working_dir, name, commit=git_repo.head.commit.hexsha)

    with SourceCache(tmp_path / "cache").open(file, "rb") as content:
        assert content.read() == GIT_FILE_CONTENTS[name]


def make_hosted_file(git_repo, cache_path, path):
    """Return a GithubFile served from a local bare clone of git_repo.

    HostedGitRepo reuses an existing clone instead of cloning from the
    network, so placing one where it looks makes the test run offline.
    """
    file = GithubFile(repo="owner/repo", path=path, commit=git_repo.head.commit.hexsha)
    file.cache_path = cache_path
    git.Repo.clone_from(
        git_repo.working_dir, file.cache_path / file.host / file.repo, bare=True
    ).close()
    return file


@pytest.mark.parametrize("name", GIT_FILE_CONTENTS)
def test_hosted_git_file_preserves_bytes(git_repo, tmp_path, name):
    source_cache = SourceCache(tmp_path / "cache")
    file = make_hosted_file(git_repo, source_cache.cache_path, name)

    with (
        patch.dict(GithubFile._hosted_repos, clear=True),
        source_cache.open(file, "rb") as content,
    ):
        assert content.read() == GIT_FILE_CONTENTS[name]


def test_local_git_file_missing_path_raises_workflow_error(git_repo, tmp_path):
    file = LocalGitFile(
        git_repo.working_dir, "missing.txt", commit=git_repo.head.commit.hexsha
    )

    with pytest.raises(WorkflowError, match="Failed to get local git source file"):
        SourceCache(tmp_path / "cache").open(file, "rb")


def test_hosted_git_file_missing_path_raises_workflow_error(git_repo, tmp_path):
    file = make_hosted_file(git_repo, tmp_path / "cache", "missing.txt")

    with (
        patch.dict(GithubFile._hosted_repos, clear=True),
        pytest.raises(WorkflowError, match="Failed to get git source file"),
    ):
        file.open()


def _bare_clone_into(to_path, **kwargs):
    git.Repo.init(to_path, bare=True).close()


@pytest.mark.parametrize("invalid_cache", [False, True], ids=["new", "invalid"])
def test_hosted_git_repo_initial_clone(git_repo, tmp_path, invalid_cache):
    cache_path = tmp_path / "cache"
    repo_clone = cache_path / "github.com" / "owner" / "repo"
    if invalid_cache:
        repo_clone.mkdir(parents=True)
        (repo_clone / "stale").write_text("not a git repository")
        with pytest.raises(git.InvalidGitRepositoryError):
            git.Repo(repo_clone)

    clone_from = git.Repo.clone_from

    def clone_local(_url, to_path, bare):
        clone_from(git_repo.working_dir, to_path=to_path, bare=bare).close()

    with patch.object(git.Repo, "clone_from", side_effect=clone_local) as clone:
        hosted_repo = HostedGitRepo("owner/repo", cache_path, "", "github.com")

    clone.assert_called_once()
    assert clone.call_args.args == ("https://github.com/owner/repo",)
    assert clone.call_args.kwargs["bare"] is True
    assert Path(clone.call_args.kwargs["to_path"]).parent == repo_clone.parent
    assert hosted_repo.repo.bare
    assert (
        hosted_repo.repo.git.execute(
            ["git", f"--git-dir={repo_clone}", "rev-parse", "HEAD"]
        )
        == git_repo.head.commit.hexsha
    )
    assert not hosted_repo._existed_before
    assert hosted_repo._fetched
    assert not (repo_clone / "stale").exists()
    assert list(repo_clone.parent.iterdir()) == [repo_clone]
    hosted_repo.repo.close()


def test_hosted_git_repo_reuses_existing_clone(git_repo, tmp_path):
    cache_path = tmp_path / "cache"
    repo_clone = cache_path / "github.com" / "owner" / "repo"
    git.Repo.clone_from(git_repo.working_dir, repo_clone, bare=True).close()
    (repo_clone / "existing").touch()

    with patch.object(git.Repo, "clone_from") as clone:
        hosted_repo = HostedGitRepo("owner/repo", cache_path, "", "github.com")

    clone.assert_not_called()
    assert (repo_clone / "existing").exists()
    assert hosted_repo.repo.bare
    assert (
        hosted_repo.repo.git.execute(
            ["git", f"--git-dir={repo_clone}", "rev-parse", "HEAD"]
        )
        == git_repo.head.commit.hexsha
    )
    assert hosted_repo._existed_before
    assert not hosted_repo._fetched
    hosted_repo.repo.close()


def test_hosted_git_repo_clone_lost_race(tmp_path):
    cache_path = tmp_path / "cache"
    repo_clone = cache_path / "github.com" / "owner" / "repo"

    def clone_while_other_process_wins(url, to_path, **kwargs):
        # Another process moves its clone to the final location first.
        _bare_clone_into(repo_clone)
        (repo_clone / "other-process").touch()
        _bare_clone_into(to_path)

    with patch.object(
        git.Repo, "clone_from", side_effect=clone_while_other_process_wins
    ):
        hosted_repo = HostedGitRepo("owner/repo", cache_path, "", "github.com")

    assert hosted_repo.repo_clone == repo_clone
    # The clone of the other process stays, and the own clone is removed.
    assert (repo_clone / "other-process").exists()
    assert os.listdir(repo_clone.parent) == ["repo"]


def test_hosted_git_repo_clone_is_retried(tmp_path, monkeypatch):
    monkeypatch.setattr(HostedGitRepo._clone.retry, "wait", tenacity.wait_none())
    cache_path = tmp_path / "cache"
    calls = []

    def fail_once(url, to_path, **kwargs):
        calls.append(to_path)
        if len(calls) == 1:
            raise git.GitCommandError("clone", 128, "temporary network error")
        _bare_clone_into(to_path)

    with patch.object(git.Repo, "clone_from", side_effect=fail_once):
        hosted_repo = HostedGitRepo("owner/repo", cache_path, "", "github.com")

    assert len(calls) == 2
    assert hosted_repo.repo_clone.exists()
    # The temporary directory of the failed attempt is removed.
    assert os.listdir(hosted_repo.repo_clone.parent) == ["repo"]


def test_hosted_git_repo_clone_gives_up(tmp_path, monkeypatch):
    monkeypatch.setattr(HostedGitRepo._clone.retry, "wait", tenacity.wait_none())
    cache_path = tmp_path / "cache"
    error = git.GitCommandError(
        ["git", "clone", "https://user:secret@github.com/owner/repo"], 128
    )

    with (
        patch.object(git.Repo, "clone_from", side_effect=error) as clone_from,
        pytest.raises(
            WorkflowError, match="Failed to clone github.com/owner/repo"
        ) as e,
    ):
        HostedGitRepo("owner/repo", cache_path, "user:secret@", "github.com")

    assert "secret" not in str(e.value)
    assert clone_from.call_count == 3
    assert os.listdir(cache_path / "github.com" / "owner") == []


def test_hosted_git_repo_clone_removes_temp_dir_after_rename_error(
    tmp_path, monkeypatch
):
    monkeypatch.setattr(HostedGitRepo._clone.retry, "wait", tenacity.wait_none())
    cache_path = tmp_path / "cache"
    error = PermissionError(errno.EACCES, "Permission denied")

    with (
        patch.object(
            git.Repo,
            "clone_from",
            side_effect=lambda url, to_path, **kwargs: _bare_clone_into(to_path),
        ),
        patch("snakemake.sourcecache.os.rename", side_effect=error) as rename,
        pytest.raises(PermissionError),
    ):
        HostedGitRepo("owner/repo", cache_path, "", "github.com")

    assert rename.call_count == 3
    # No attempt leaves its temporary clone.
    assert os.listdir(cache_path / "github.com" / "owner") == []


@pytest.mark.parametrize(
    "url, expected",
    [
        (
            "https://user:secret@example.com/path/file.txt",
            "https://***@example.com/path/file.txt",
        ),
        # An unencoded @ in the password. The host starts after the last @.
        (
            "https://user:p@ss@secret@example.com/path/file.txt",
            "https://***@example.com/path/file.txt",
        ),
        (
            "https://example.com/data?access_token=secret",
            "https://example.com/data?access_token=***",
        ),
        # An apostrophe is valid in the user information and in a query value.
        (
            "https://user:pa'secret@example.com/data?token=t'secret",
            "https://***@example.com/data?token=***",
        ),
    ],
)
def test_exists_does_not_log_url_credentials(tmp_path, caplog, url, expected):
    source_cache = SourceCache(tmp_path / "cache")

    error = WorkflowError(f"Failed for {url} with header Authorization: hdrsecret")

    with (
        patch.object(SourceCache, "cache", side_effect=error),
        caplog.at_level(logging.DEBUG, logger=logger.name),
    ):
        assert not source_cache.exists(GenericSourceFile(url))

    assert f"Source file {expected} is not accessible (WorkflowError)." in caplog.text
    # The message of the exception is not logged.
    assert "secret" not in caplog.text


@pytest.mark.parametrize(
    "url, expected",
    [
        ("https://user:p@ss@example.com/a", "https://***@example.com/a"),
        ("ftp://u@host?x=1@y", "ftp://***@host?x=***"),
        ("https://u:pa'ss@host/a?t='x", "https://***@host/a?t=***"),
        # Outer whitespace does not stop the redaction.
        (" https://u:p@host/a?t=x", "https://***@host/a?t=***"),
        ("\nhttps://u:p@host/a?t=x\n", "https://***@host/a?t=***"),
        # All query values, also values without a key. The fragment stays.
        (
            "https://example.com/a?token=t1&sig=t2&flag&=t3#part",
            "https://example.com/a?token=***&sig=***&***&=***#part",
        ),
        # URLs without credentials or query stay the same.
        ("https://example.com/a@b", "https://example.com/a@b"),
        ("s3://bucket/key", "s3://bucket/key"),
    ],
)
def test_redact_url_secrets(url, expected):
    assert redact_url_secrets(url) == expected
