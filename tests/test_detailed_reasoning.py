"""Tests for --detailed-reasoning.

Unit tests build a plan by hand and check the printed reasoning and its
data. End-to-end tests run Snakemake (a first run, an edit, then
``--detailed-reasoning``) and check that it prints the same reasoning.
"""

import json
import os
import subprocess
import sys
import time
from pathlib import Path

import pytest

from snakemake.provenance.plan import HEADER, PlanJob, format_summary, summarize
from snakemake.provenance.plan import summary_data


def plan(spec):
    """Build a plan, one job per line, in plan order:

        rule [outputs] < [inputs] | reasons

    Reasons: ``params:BEFORE>NOW`` (comma-separated values), ``code``,
    ``script``, ``forced``, ``missing`` (all outputs), ``always``, ``norun``,
    ``new`` (inputs no job makes are updated) or ``new:a,b``, ``nolink``
    (inputs made upstream are not marked as updated), ``why=TEXT`` (Snakemake's
    reason text, to the end of the line).
    """
    jobs, producer = [], {}
    for i, line in enumerate(spec.strip().splitlines()):
        head, _, reasons = line.partition(" | ")
        reasons, _, why = reasons.partition("why=")
        rule, *files = head.split()
        cut = files.index("<") if "<" in files else len(files)
        outputs, inputs = files[:cut], files[cut + 1 :]
        job = PlanJob(key=str(i), rule=rule, outputs=outputs, reason_text=why)
        made = [f for f in inputs if f in producer]
        for f in made:
            producer[f].downstream.setdefault(job.key, []).append(f)
        tokens = reasons.split()
        if "nolink" not in tokens:
            job.updated_input_run = made
        for token in tokens:
            name, _, value = token.partition(":")
            if name == "params":
                before, now = value.split(">")
                job.params_changed = True
                job.params_before = before.split(",") if before else []
                job.params_now = now.split(",") if now else []
            elif name == "new":
                job.updated_input = (
                    value.split(",") if value else [f for f in inputs if f not in made]
                )
            elif name == "script":
                job.code_changed, job.code_source = True, "script"
            elif name == "missing":
                job.missing_output = outputs
            elif name != "nolink":
                attr = {"code": "code_changed", "always": "always_runs"}.get(name, name)
                setattr(job, attr, True)
        jobs.append(job)
        producer.update({f: job for f in outputs})
    return jobs


SMOKE_TAIL = """
strip stripped.txt < output.txt
upper upper.txt < stripped.txt
all < upper.txt | norun"""
DIAMOND_TAIL = """
B B.txt < A.txt
C C.txt < A.txt
D D.txt < B.txt C.txt
all < D.txt | norun"""
JOINED = "join joined.txt < x.txt y.txt\nall < joined.txt | norun"
COPY = "copy output.txt < input.txt"

# case: (plan, expected reasoning)
CASES = {
    "smoke-01": (
        f"{COPY} | params:'v1'>'v2'{SMOKE_TAIL}",
        """\
  [1] param change: before 'v1', now 'v2'
      caused reruns:
        copy
        └── strip   (updated input: output.txt)
            └── upper   (updated input: stripped.txt)""",
    ),
    "smoke-02": (
        f"{COPY} | params:'a'>'b'{SMOKE_TAIL}",
        """\
  [1] param change: before 'a', now 'b'
      caused reruns:
        copy
        └── strip   (updated input: output.txt)
            └── upper   (updated input: stripped.txt)""",
    ),
    "smoke-03": (
        f"{COPY} | new{SMOKE_TAIL}",
        """\
  [1] updated input: input.txt
      caused reruns:
        copy
        └── strip   (updated input: output.txt)
            └── upper   (updated input: stripped.txt)""",
    ),
    "smoke-05": (
        f"{COPY} | params:'v1','a'>'v2','b'{SMOKE_TAIL}",
        """\
  [1] param change: before {'a', 'v1'}, now {'b', 'v2'}
      caused reruns:
        copy
        └── strip   (updated input: output.txt)
            └── upper   (updated input: stripped.txt)""",
    ),
    "smoke-06": (
        f"{COPY} | forced{SMOKE_TAIL}",
        """\
  [1] forced: copy
      caused reruns:
        copy
        └── strip   (updated input: output.txt)
            └── upper   (updated input: stripped.txt)""",
    ),
    "smoke-07": (
        "strip stripped.txt < output.txt | forced"
        "\nupper upper.txt < stripped.txt\nall < upper.txt | norun",
        """\
  [1] forced: strip
      caused reruns:
        strip
        └── upper   (updated input: stripped.txt)""",
    ),
    "smoke-08": (
        "upper upper.txt < stripped.txt | missing\nall < upper.txt | norun",
        """\
  [1] missing output: upper.txt
      caused reruns:
        upper""",
    ),
    "smoke-11": (  # -F: every job forced, and no links between them
        f"{COPY} | forced\nstrip stripped.txt < output.txt | forced nolink"
        "\nupper upper.txt < stripped.txt | forced nolink\nall < upper.txt | norun",
        "  [1] forced: every job",
    ),
    "nothing": ("", "  no reruns"),
    "diamond-param-change": (
        f"A A.txt < raw.txt | params:42>43{DIAMOND_TAIL}",
        """\
  [1] param change: before 42, now 43
      caused reruns:
        A
        ├── B   (updated input: A.txt)
        │   └── D   (updated input: B.txt)
        └── C   (updated input: A.txt)
            └── D   (see above)""",
    ),
    "chain-param-change-and-deleted-output": (
        "A A.txt < raw.txt | params:42>43\nB B.txt < A.txt | missing"
        "\nC C.txt < B.txt\nall < C.txt | norun",
        """\
  [1] param change: before 42, now 43
      caused reruns:
        A
        └── B   (updated input: A.txt, missing output: B.txt)
            └── C   (updated input: B.txt)""",
    ),
    "chain-two-outputs-deleted": (
        "B B.txt < A.txt | missing\nC C.txt < B.txt | missing\nall < C.txt | norun",
        """\
  [1] missing output: B.txt
      caused reruns:
        B
        └── C   (updated input: B.txt, missing output: C.txt)""",
    ),
    "rule-without-output": (
        "report < upper.txt | always",
        "  [1] no output files: report",
    ),
    "rule-without-output-after-param-change": (
        f"{COPY} | params:'v1'>'v2'\nstrip stripped.txt < output.txt"
        "\nupper upper.txt < stripped.txt\nall < upper.txt | norun"
        "\nreport < upper.txt",
        """\
  [1] param change: before 'v1', now 'v2'
      caused reruns:
        copy
        └── strip   (updated input: output.txt)
            └── upper   (updated input: stripped.txt)
                └── report   (updated input: upper.txt)""",
    ),
    "file-read-by-two-jobs": (
        f"x x.txt < raw.txt | new\ny y.txt < raw.txt | new\n{JOINED}",
        """\
  [1] updated input: raw.txt
      caused reruns:
        x
        └── join   (updated input: x.txt)
        y
        └── join   (see above)""",
    ),
    "file-read-by-two-jobs-one-masked": (  # join reads raw.txt too, but is masked
        "x x.txt < raw.txt | new\ny y.txt < raw.txt | new"
        "\njoin joined.txt < x.txt y.txt raw.txt\nall < joined.txt | norun",
        None,  # as file-read-by-two-jobs
    ),
    "two-files-edited": (
        f"x x.txt < rawx.txt | new\ny y.txt < rawy.txt | new\n{JOINED}",
        """\
  [1] updated input: rawx.txt
      caused reruns:
        x
        └── join   (updated input: x.txt)
  [2] updated input: rawy.txt
      caused reruns:
        y
        └── join   (see [1])""",
    ),
    "counted-and-named-by-output": (
        "align a.bam < a.fq | new:ref.fa\nalign b.bam < b.fq | new:ref.fa"
        "\nmerge all.bam < a.bam b.bam\nalign c.bam < c.fq | forced",
        """\
  [1] updated input: ref.fa
      caused reruns:
        align (2)
        └── merge
  [2] forced: align (c.bam)""",
    ),
    "starting-jobs-grouped": (
        "align a.bam < a.fq | forced\nalign b.bam < b.fq | forced"
        "\nsort a.sorted < a.bam\nsort b.sorted < b.bam",
        """\
  [1] forced: align (2)
      caused reruns:
        align (2)
        └── sort (2)""",
    ),
    "different-values-stay-separate": (
        "align a.bam < a.fq | params:'exact'>'fast'"
        "\nalign b.bam < b.fq | params:'fast'>'exact'",
        """\
  [1] param change: before 'exact', now 'fast'
      caused reruns:
        align (a.bam)
  [2] param change: before 'fast', now 'exact'
      caused reruns:
        align (b.bam)""",
    ),
    "script-newer": (
        "count a.tsv < a.txt | script\ncount b.tsv < b.txt | script"
        "\nmerge all.tsv < a.tsv b.tsv",
        """\
  [1] script newer than outputs: count (2)
      caused reruns:
        count (2)
        └── merge""",
    ),
    "missing-outputs-grouped": (  # test_many_jobs, with 3 samples
        """
5 0.in | missing
5 1.in | missing
5 2.in | missing
4 0.inter1 < 0.in | missing
4 1.inter1 < 1.in | missing
4 2.inter1 < 2.in | missing
3 0.out < 0.inter1 | missing
3 1.out < 1.inter1 | missing
3 2.out < 2.inter1 | missing""",
        """\
  [1] missing output: 0.in, 1.in and 1 more
      caused reruns:
        5 (3)
        └── 4 (3)   (missing output)
            └── 3 (3)   (missing output)""",
    ),
    "long-file-lists": (
        """
call a.bcf | missing
scatter chunk.1.bcf chunk.2.bcf chunk.3.bcf chunk.4.bcf chunk.5.bcf < a.bcf | missing
gather all.bcf < chunk.1.bcf chunk.2.bcf chunk.3.bcf chunk.4.bcf chunk.5.bcf | missing
other x.1 x.2 x.3 | missing""",
        """\
  [1] missing output: a.bcf
      caused reruns:
        call
        └── scatter   (updated input: a.bcf, missing output: chunk.1.bcf, chunk.2.bcf and 3 more)
            └── gather   (updated input: chunk.1.bcf, chunk.2.bcf and 3 more, missing output: all.bcf)
  [2] missing output: x.1, x.2 and 1 more
      caused reruns:
        other""",
    ),
    "group-partly-drawn-above": (
        """
get g.fa | missing
index g.idx < g.fa | missing
faidx g.fai < g.fa | missing
map a.bam < g.idx | missing
map b.bam < g.idx | missing
call a.bcf < a.bam g.fai | missing
call b.bcf < b.bam g.fai | missing
call c.bcf < g.fai | missing
call d.bcf < g.fai | missing
concat all.bcf < a.bcf b.bcf c.bcf d.bcf | missing""",
        """\
  [1] missing output: g.fa
      caused reruns:
        get
        ├── index   (updated input: g.fa, missing output: g.idx)
        │   └── map (2)   (missing output)
        │       └── call (2)   (missing output)
        │           └── concat   (missing output: all.bcf)
        └── faidx   (updated input: g.fa, missing output: g.fai)
            └── call (4, 2 shown above)   (missing output)
                └── concat   (see above)""",
    ),
    "group-drawn-in-full-above": (
        """
get g.fa | missing
faidx g.fai < g.fa | missing
index g.idx < g.fa | missing
map a.bam < g.idx | missing
map b.bam < g.idx | missing
call a.bcf < a.bam g.fai | missing
call b.bcf < b.bam g.fai | missing
call c.bcf < g.fai | missing
call d.bcf < g.fai | missing
concat all.bcf < a.bcf b.bcf c.bcf d.bcf | missing""",
        """\
  [1] missing output: g.fa
      caused reruns:
        get
        ├── faidx   (updated input: g.fa, missing output: g.fai)
        │   └── call (4)   (missing output)
        │       └── concat   (missing output: all.bcf)
        └── index   (updated input: g.fa, missing output: g.idx)
            └── map (2)   (missing output)
                └── call (2)   (see above)""",
    ),
    "files-with-the-same-readers-share-a-starting-point": (
        "a report.html < test.0.out test.1.out test.2.out test.3.out | new"
        "\nb b.txt < other.txt | new\nc c.txt < x.txt y.txt | new",
        """\
  [1] updated input: test.0.out, test.1.out and 2 more
      caused reruns:
        a
  [2] updated input: other.txt
      caused reruns:
        b
  [3] updated input: x.txt, y.txt
      caused reruns:
        c""",
    ),
    "one-forced-rule-keeps-its-own-line": (
        "align a.bam < a.fq | forced\nalign b.bam < b.fq | forced",
        "  [1] forced: align (2)",
    ),
    "several-own-reasons": (
        f"{COPY} | params:'v1'>'v2' code{SMOKE_TAIL}",
        """\
  [1] param change: before 'v1', now 'v2'; code change: copy
      caused reruns:
        copy
        └── strip   (updated input: output.txt)
            └── upper   (updated input: stripped.txt)""",
    ),
    "parameter-added": (
        f"{COPY} | params:>'x'{SMOKE_TAIL}",
        """\
  [1] param change: before (none), now 'x'
      caused reruns:
        copy
        └── strip   (updated input: output.txt)
            └── upper   (updated input: stripped.txt)""",
    ),
    "reached-by-no-starting-point": (
        "piped p.txt | why=Output file is a pipe",
        "  other reruns:\n    piped: Output file is a pipe",
    ),
}


def expected(case):
    text = CASES[case][1] or CASES["file-read-by-two-jobs"][1]
    return f"{HEADER}\n{text}"


@pytest.mark.parametrize("case", sorted(CASES))
def test_reasoning_from_plan(case):
    jobs = plan(CASES[case][0])
    data = summary_data(summarize(jobs), jobs)
    assert format_summary(summarize(jobs), jobs) == expected(case)
    assert json.loads(json.dumps(data)) == data


def node(label, ids, reasons=(), children=(), **extra):
    rule = label.split(" (")[0]
    result = dict(rule=rule, label=label, jobids=list(ids), **extra)
    if "see" not in extra:
        result.update(reasons=list(reasons), children=list(children))
    return result


def test_the_data_holds_the_tree_with_snakemakes_job_ids():
    jobs = plan(CASES["chain-param-change-and-deleted-output"][0])

    def upd(f):
        return {"kind": "updated input", "files": [f]}

    c = node("C", [2], [upd("B.txt")])
    b = node(
        "B", [1], [upd("A.txt"), {"kind": "missing output", "files": ["B.txt"]}], [c]
    )
    assert summary_data(summarize(jobs), jobs) == {
        "starting_points": [
            {
                "number": 1,
                "reasons": [{"kind": "param change", "before": ["42"], "now": ["43"]}],
                "jobids": [0],
                "caused_reruns": [node("A", [0], [], [b])],
            }
        ],
        "other": [],
        "jobids": [0, 1, 2],
    }


def test_the_data_keeps_full_file_lists_and_marks_references():
    jobs = plan(CASES["long-file-lists"][0])
    tree = summary_data(summarize(jobs), jobs)["starting_points"][0]["caused_reruns"]
    chunks = [f"chunk.{i}.bcf" for i in range(1, 6)]
    assert tree[0]["children"][0]["reasons"][1]["files"] == chunks
    jobs = plan(CASES["group-drawn-in-full-above"][0])
    tree = summary_data(summarize(jobs), jobs)["starting_points"][0]["caused_reruns"]
    index = tree[0]["children"][1]
    assert index["children"][0]["children"][0] == node("call (2)", [5, 6], see="above")
    jobs = plan(CASES["two-files-edited"][0])
    second = summary_data(summarize(jobs), jobs)["starting_points"][1]
    assert second["caused_reruns"][0]["children"][0]["see"] == 1


# ---------------------------------------------------------------- end to end

SMOKE = """\
rule all:
    input: "upper.txt"

rule copy:
    input: "input.txt"
    output: "output.txt"
    params:
        tag=config.get("tag", "v1"),
        unused=config.get("unused", "a"),
    shell: "echo {params.tag} > {output}; cat {input} >> {output}"

rule strip:
    input: "output.txt"
    output: "stripped.txt"
    shell: "grep -v '^v' {input} > {output}"

rule upper:
    input: "stripped.txt"
    output: "upper.txt"
    shell: "tr '[:lower:]' '[:upper:]' < {input} > {output}"
"""
REPORT = """
rule report:
    input: "upper.txt"
    shell: "wc -l {input}"
"""
DIAMOND = """\
rule all:
    input: "D.txt"

rule A:
    input: "raw.txt"
    output: "A.txt"
    params:
        seed=42
    shell: "echo seed={params.seed} > {output}; cat {input} >> {output}"

rule B:
    input: "A.txt"
    output: "B.txt"
    shell: "grep -v '^seed' {input} > {output}"

rule C:
    input: "A.txt"
    output: "C.txt"
    shell: "tr a-z A-Z < {input} > {output}"

rule D:
    input:
        b="B.txt",
        c="C.txt"
    output: "D.txt"
    shell: "cat {input.b} {input.c} > {output}"
"""
CHAIN = """\
rule all:
    input: "C.txt"

rule A:
    input: "raw.txt"
    output: "A.txt"
    params:
        seed=42
    shell: "echo seed={params.seed} > {output}; cat {input} >> {output}"

rule B:
    input: "A.txt"
    output: "B.txt"
    shell: "tr a-z A-Z < {input} > {output}"

rule C:
    input: "B.txt"
    output: "C.txt"
    shell: "sort -r {input} > {output}"
"""
JOIN = """\
rule all:
    input: "joined.txt"

rule x:
    input: "raw.txt"
    output: "x.txt"
    shell: "cat {input} > {output}"

rule y:
    input: "raw.txt"
    output: "y.txt"
    shell: "tr a-z A-Z < {input} > {output}"

rule join:
    input: "x.txt", "y.txt"
    output: "joined.txt"
    shell: "cat {input} > {output}"
"""
JOIN_ALSO_RAW = """\
rule all:
    input: "joined.txt"

rule x:
    input: "raw.txt"
    output: "x.txt"
    shell: "cat {input} > {output}"

rule y:
    input: "raw.txt"
    output: "y.txt"
    shell: "tr a-z A-Z < {input} > {output}"

rule join:
    input: "x.txt", "y.txt", "raw.txt"
    output: "joined.txt"
    shell: "cat {input} > {output}"
"""
JOIN_TWO_FILES = """\
rule all:
    input: "joined.txt"

rule x:
    input: "rawx.txt"
    output: "x.txt"
    shell: "cat {input} > {output}"

rule y:
    input: "rawy.txt"
    output: "y.txt"
    shell: "tr a-z A-Z < {input} > {output}"

rule join:
    input: "x.txt", "y.txt"
    output: "joined.txt"
    shell: "cat {input} > {output}"
"""
HELLO = {"input.txt": "hello\n"}
RAW = {"raw.txt": "alpha\nbeta\ngamma\n"}


def append(name):
    return lambda d: open(d / name, "a").write("more\n")


def remove(name):
    return lambda d: os.remove(d / name)


def seed(d):
    path = d / "Snakefile"
    path.write_text(path.read_text().replace("seed=42", "seed=43"))


# case: (Snakefile, files, edits after the first run, dry-run arguments)
RUNS = {
    "smoke-01": (SMOKE, HELLO, [], ["--config", "tag=v2"]),
    "smoke-02": (SMOKE, HELLO, [], ["--config", "unused=b"]),
    "smoke-03": (SMOKE, HELLO, [append("input.txt")], []),
    # the tag edit is not shown: Snakemake stops at the first reason
    "smoke-04": (SMOKE, HELLO, [append("input.txt")], ["--config", "tag=v2"]),
    "smoke-05": (SMOKE, HELLO, [], ["--config", "tag=v2", "unused=b"]),
    "smoke-06": (SMOKE, HELLO, [], ["-R", "copy"]),
    "smoke-07": (SMOKE, HELLO, [], ["-R", "strip"]),
    "smoke-08": (SMOKE, HELLO, [remove("upper.txt")], []),
    "smoke-09": (SMOKE, HELLO, [lambda d: Path(d / "input.txt").touch()], []),
    "smoke-10": (SMOKE, HELLO, [], ["--config", "tag=a", "unused=v1"]),  # a swap
    "smoke-11": (SMOKE, HELLO, [], ["-F"]),
    "diamond-param-change": (DIAMOND, RAW, [seed], []),
    "chain-param-change-and-deleted-output": (CHAIN, RAW, [seed, remove("B.txt")], []),
    "chain-two-outputs-deleted": (CHAIN, RAW, [remove("C.txt"), remove("B.txt")], []),
    "rule-without-output": (SMOKE + REPORT, HELLO, [], ["report"]),
    # targets before --config, which takes every word after it
    "rule-without-output-after-param-change": (
        SMOKE + REPORT,
        HELLO,
        [],
        ["all", "report", "--config", "tag=v2"],
    ),
    "file-read-by-two-jobs": (
        JOIN,
        {"raw.txt": "hello\n"},
        [append("raw.txt")],
        [],
    ),
    "file-read-by-two-jobs-one-masked": (
        JOIN_ALSO_RAW,
        {"raw.txt": "hello\n"},
        [append("raw.txt")],
        [],
    ),
    "two-files-edited": (
        JOIN_TWO_FILES,
        {"rawx.txt": "hello\n", "rawy.txt": "hello\n"},
        [append("rawx.txt"), append("rawy.txt")],
        [],
    ),
}
EXPECTED_RUN = {"smoke-04": "smoke-03", "smoke-09": "nothing", "smoke-10": "nothing"}


def snakemake(workdir, *args):
    run = subprocess.run(
        [sys.executable, "-m", "snakemake", *args],
        cwd=workdir,
        capture_output=True,
        text=True,
    )
    return run.returncode, run.stdout + run.stderr


def reasoning(output):
    lines = output.splitlines()
    start = lines.index(HEADER)
    end = start + 1
    while end < len(lines) and lines[end].startswith("  "):
        end += 1
    return "\n".join(lines[start:end])


def first_run(workdir, snakefile, files):
    (workdir / "Snakefile").write_text(snakefile)
    for name, text in files.items():
        (workdir / name).write_text(text)
    code, out = snakemake(workdir, "--cores", "1")
    assert code == 0, out


@pytest.mark.parametrize("case", sorted(RUNS))
def test_detailed_reasoning_end_to_end(case, tmp_path):
    snakefile, files, edits, args = RUNS[case]
    first_run(tmp_path, snakefile, files)
    time.sleep(1)  # so edited files are clearly newer than the outputs
    for edit in edits:
        edit(tmp_path)
    code, out = snakemake(tmp_path, "--detailed-reasoning", *args)
    assert code == 0, out
    assert reasoning(out) == expected(EXPECTED_RUN.get(case, case)), out


def test_without_the_flag_nothing_is_printed(tmp_path):
    first_run(tmp_path, SMOKE, HELLO)
    code, out = snakemake(tmp_path, "-n", "--config", "tag=v2")
    assert code == 0, out
    assert HEADER not in out


def test_the_flag_implies_a_dry_run(tmp_path):
    (tmp_path / "Snakefile").write_text(SMOKE)
    (tmp_path / "input.txt").write_text("hello\n")
    code, out = snakemake(tmp_path, "--detailed-reasoning")
    assert code == 0, out
    assert "This was a dry-run" in out
    assert not (tmp_path / "upper.txt").exists()
    assert reasoning(out).startswith(
        f"{HEADER}\n  [1] missing output: output.txt\n      caused reruns:\n        copy"
    )
