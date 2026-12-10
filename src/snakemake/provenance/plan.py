"""Detailed reasoning for a dry run, built from Snakemake's plan alone.

This module has no Snakemake imports. It works on a list of ``PlanJob``
records (see ``capture.py``) and returns a ``Summary``. ``summary_data``
turns that into plain data (for logger plugins) and ``format_data`` prints
it as one tree per starting point:

- A job with a change (params, code or script, set of input files,
  software environment) is always a starting point.
- A file Snakemake found newer than the outputs made from it is a starting
  point; the jobs that read it form the first level of its tree.
- A job that is forced, missing an output, or always runs (code but no
  output) is a starting point only if no earlier starting point leads to
  it. Otherwise its reason is shown as a note where it appears.
- Below a starting point, a job appears because it needs the output of the
  job above it: Snakemake's "input files updated by another job" links.
- Jobs of one rule in the same place are grouped, with a count. Files
  read by the same jobs share one starting point. When part of a group is
  already drawn higher up in the same tree, only the rest is drawn again.
- When every job is forced (as with ``-F``), one line says so:
  ``forced: every job``.
- Long file lists show two names and a count.
- Rules without code (such as ``all``) take no part.
- Nothing is checked beyond what Snakemake decided: no records are
  compared and no digests computed.
"""

from collections import Counter
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Set, Tuple


@dataclass
class PlanJob:
    """One scheduled job, as Snakemake planned it."""

    key: str
    rule: str
    outputs: List[str] = field(default_factory=list)
    norun: bool = False  # rule without code, e.g. ``all``
    # own reasons (Snakemake's checks on this job)
    params_changed: bool = False
    params_before: List[str] = field(default_factory=list)
    params_now: List[str] = field(default_factory=list)
    code_changed: bool = False
    # "script" or "notebook" when the rule runs one: then "code changed"
    # means only that the file is newer than the outputs
    code_source: str = ""
    input_set_changed: bool = False
    software_changed: bool = False
    updated_input: List[str] = field(default_factory=list)  # own, not inherited
    forced: bool = False
    missing_output: List[str] = field(default_factory=list)
    always_runs: bool = False  # code but no output, or neither input nor output
    # inherited reason: files remade by a job upstream
    updated_input_run: List[str] = field(default_factory=list)
    # Snakemake's own reason text, shown for jobs no starting point explains
    reason_text: str = ""
    # scheduled jobs that read this job's outputs: key -> files they read
    downstream: Dict[str, List[str]] = field(default_factory=dict)


@dataclass
class Entry:
    """One starting point."""

    number: int
    jobs: List[str]  # the starting jobs, or the readers of ``files``
    files: List[str] = field(default_factory=list)  # set for a file starting point
    all_forced: bool = False  # Snakemake forced every job (e.g. -F)
    reasons: List[dict] = field(default_factory=list)  # see "reasons" below
    reach: List[str] = field(default_factory=list)  # reruns it causes, plan order


@dataclass
class Summary:
    entries: List[Entry]
    jobs: List[str]  # every scheduled job that runs code, plan order
    other: List[str]  # scheduled jobs in no entry's reach


# ---------------------------------------------------------------- reasons
#
# A reason is a small dict, ready for JSON: {"kind": ...} plus, where the
# kind has one, its detail ("files", or "before" and "now"). Inside a tree,
# a reason of a group of jobs also gives "jobs": how many of them have it.


def _file_list(files: List[str]) -> str:
    """At most two file names, then a count."""
    files = sorted(files)
    if len(files) <= 2:
        return ", ".join(files)
    return f"{files[0]}, {files[1]} and {len(files) - 2} more"


def _values(values: List[str]) -> str:
    values = sorted(values)
    if not values:
        return "(none)"
    if len(values) == 1:
        return values[0]
    return "{" + ", ".join(values) + "}"


def _change_reasons(job: PlanJob) -> List[dict]:
    """The job's own reasons that are a change."""
    reasons = []
    if job.params_changed:
        reasons.append(
            {
                "kind": "param change",
                "before": sorted(job.params_before),
                "now": sorted(job.params_now),
            }
        )
    if job.code_changed:
        if job.code_source:
            reasons.append({"kind": f"{job.code_source} newer than outputs"})
        else:
            reasons.append({"kind": "code change"})
    if job.input_set_changed:
        reasons.append({"kind": "input list change"})
    if job.software_changed:
        reasons.append({"kind": "software change"})
    return reasons


def _other_reasons(jobs: List[PlanJob]) -> List[dict]:
    """Reasons that are not a change, for a starting job or group."""
    reasons = []
    if any(job.forced for job in jobs):
        reasons.append({"kind": "forced"})
    missing = sorted({f for job in jobs for f in job.missing_output})
    if missing:
        reasons.append({"kind": "missing output", "files": missing})
    if any(job.always_runs for job in jobs):
        reasons.append({"kind": "no output files"})
    return reasons


def _notes(jobs: List[PlanJob]) -> List[dict]:
    """Reasons that are not a change, for a job or group inside a tree."""
    n = len(jobs)
    notes = []
    for kind, have in (
        ("forced", [job for job in jobs if job.forced]),
        ("missing output", [job for job in jobs if job.missing_output]),
        ("no output files", [job for job in jobs if job.always_runs]),
    ):
        if not have:
            continue
        note = {"kind": kind}
        if kind == "missing output":
            note["files"] = sorted({f for job in have for f in job.missing_output})
        if n > 1:
            note["jobs"] = len(have)
        notes.append(note)
    return notes


# ---------------------------------------------------------------- the plan


def _rerun_children(key: str, jobs: Dict[str, PlanJob]) -> List[Tuple[str, List[str]]]:
    """Jobs scheduled because ``key`` remakes a file they read, with those
    files: Snakemake's "input files updated by another job" reasons."""
    result = []
    for down, files in jobs[key].downstream.items():
        job_ = jobs.get(down)
        if job_ is None or job_.norun:
            continue
        linked = sorted(set(files) & set(job_.updated_input_run))
        if linked:
            result.append((down, linked))
    return result


def caused_reruns(starts: List[str], jobs: Dict[str, PlanJob]) -> Set[str]:
    """The starting jobs plus every job scheduled downstream because of them."""
    reached = set(starts)
    queue = list(starts)
    while queue:
        for down, _ in _rerun_children(queue.pop(), jobs):
            if down not in reached:
                reached.add(down)
                queue.append(down)
    return reached


def summarize(plan: List[PlanJob]) -> Summary:
    """Find the starting points. ``plan`` must be in plan (topological) order."""
    jobs = {job.key: job for job in plan}
    order = {job.key: i for i, job in enumerate(plan)}
    running = [job for job in plan if not job.norun]

    def ordered(keys) -> List[str]:
        return sorted(keys, key=order.__getitem__)

    # 1. candidates in plan order; a job without a change is a starting
    #    point only if no earlier starting point leads to it
    candidates = []  # ("file", file, readers) or ("job", key)
    covered: Set[str] = set()
    seen_files: Set[str] = set()
    for job in running:
        for f in job.updated_input:
            if f not in seen_files:
                seen_files.add(f)
                readers = [j.key for j in running if f in j.updated_input]
                candidates.append(("file", f, readers))
                covered |= caused_reruns(readers, jobs)
        if _change_reasons(job) or (_other_reasons([job]) and job.key not in covered):
            candidates.append(("job", job.key))
            covered |= caused_reruns([job.key], jobs)

    # 2. group starting jobs of one rule with the same reasons
    groups: List[list] = []
    index: Dict[tuple, int] = {}
    for item in candidates:
        if item[0] == "file":
            readers = tuple(sorted(item[2]))
            if ("file", readers) in index:
                groups[index[("file", readers)]][1].append(item[1])
            else:
                index[("file", readers)] = len(groups)
                groups.append(["file", [item[1]], item[2]])
            continue
        job = jobs[item[1]]
        group_key = (
            job.rule,
            repr(_change_reasons(job)),
            tuple(reason["kind"] for reason in _other_reasons([job])),
        )
        if group_key in index:
            groups[index[group_key]][1].append(job.key)
        else:
            index[group_key] = len(groups)
            groups.append(["job", [job.key]])

    entries = []
    for number, group in enumerate(groups, 1):
        if group[0] == "file":
            starts = ordered(group[2])
            entries.append(
                Entry(
                    number=number,
                    jobs=starts,
                    files=sorted(group[1]),
                    reasons=[{"kind": "updated input", "files": sorted(group[1])}],
                )
            )
        else:
            starts = ordered(group[1])
            entries.append(
                Entry(
                    number=number,
                    jobs=starts,
                    reasons=_change_reasons(jobs[starts[0]])
                    + _other_reasons([jobs[key] for key in starts]),
                )
            )
        entries[-1].reach = ordered(caused_reruns(starts, jobs))

    # every job forced (as with -F): one entry instead of one per rule
    if len(entries) > 1 and all(job.forced for job in running):
        keys = [job.key for job in running]
        entries = [
            Entry(
                number=1,
                jobs=keys,
                all_forced=True,
                reasons=[{"kind": "forced"}],
                reach=keys,
            )
        ]

    reached = set()
    for entry in entries:
        reached.update(entry.reach)
    return Summary(
        entries=entries,
        jobs=[job.key for job in running],
        other=[job.key for job in running if job.key not in reached],
    )


# ---------------------------------------------------------------- the data
#
# ``summary_data`` turns a Summary into plain data (dicts and lists, ready
# for JSON): Snakemake sends it with the printed text, so a logger plugin
# can show the same reasoning its own way. ``format_data`` prints it.
#
# {"starting_points": [
#     {"number": 1,
#      "reasons": [{"kind": "updated input", "files": ["ref/genome.fa"]}],
#      "jobids": [4, 5, 6],          # the starting jobs, or the readers
#      "caused_reruns": [node, ...]}],
#  "other": [{"jobid": 9, "label": "x", "reason": "<Snakemake's text>"}],
#  "jobids": [...]}                   # every job that runs code
#
# node: {"rule": "align", "label": "align (3)", "jobids": [4, 5, 6],
#        "reasons": [...], "children": [node, ...]}
#   plus "shown_above": k when k jobs of the group are drawn higher up in
#   the same tree (only the rest is drawn), or "see": "above" or "see": n
#   (a starting point's number) in place of reasons and children when the
#   node is drawn elsewhere.
#
# Job ids are Snakemake's own, as in the dry run's "jobid:" lines.


def _jobid(key: str):
    return int(key) if key.isdigit() else key


def summary_data(summary: Optional[Summary], plan: List[PlanJob]) -> dict:
    """The summary as plain data, with its trees worked out."""
    data = {"starting_points": [], "other": [], "jobids": []}
    if summary is None or not summary.jobs:
        return data

    jobs = {job.key: job for job in plan}
    order = {job.key: i for i, job in enumerate(plan)}
    counts = Counter(job.rule for job in plan if not job.norun)

    def name(key: str) -> str:
        job = jobs[key]
        if counts[job.rule] > 1 and job.outputs:
            return f"{job.rule} ({job.outputs[0]})"
        return job.rule

    def label(keys: List[str]) -> str:
        if len(keys) == 1:
            return name(keys[0])
        return f"{jobs[keys[0]].rule} ({len(keys)})"

    def by_rule(keys) -> List[List[str]]:
        groups: Dict[str, List[str]] = {}
        for key in sorted(keys, key=order.__getitem__):
            groups.setdefault(jobs[key].rule, []).append(key)
        return list(groups.values())

    def children(node: List[str]) -> List[List[str]]:
        return by_rule({down for key in node for down, _ in _rerun_children(key, jobs)})

    root_of = {key: e.number for e in summary.entries if not e.files for key in e.jobs}
    shown_in: Dict[str, int] = {}  # job -> starting point under which it was drawn

    for entry in summary.entries:
        drawn: Set[str] = set()  # jobs drawn in this starting point's tree

        def build(node: List[str], parent: Optional[List[str]]) -> dict:
            result = {
                "rule": jobs[node[0]].rule,
                "label": label(node),
                "jobids": [_jobid(key) for key in node],
            }
            new = [key for key in node if key not in drawn]
            if not new:
                result["see"] = "above"
                return result
            partial = len(new) < len(node)
            if partial:
                # part of the group is already drawn in this tree: keep the
                # full count, then draw only the rest
                result["shown_above"] = len(node) - len(new)
                node = new
            elsewhere = {shown_in.get(key, root_of.get(key)) for key in node}
            if None not in elsewhere and entry.number not in elsewhere:
                result["see"] = min(elsewhere)
                return result
            reasons = []
            if (
                parent is not None
                and len(parent) == 1
                and len(node) == 1
                and not partial
            ):
                files = dict(_rerun_children(parent[0], jobs)).get(node[0], [])
                if files:
                    reasons.append({"kind": "updated input", "files": files})
            reasons += _notes([jobs[key] for key in node])
            result["reasons"] = reasons
            drawn.update(node)
            for key in node:
                shown_in.setdefault(key, entry.number)
            result["children"] = [build(kid, node) for kid in children(node)]
            return result

        point = {
            "number": entry.number,
            "reasons": entry.reasons,
            "jobids": [_jobid(key) for key in entry.jobs],
            "caused_reruns": [],
        }
        if entry.all_forced:
            point["every_job"] = True
        elif entry.files:
            point["caused_reruns"] = [
                build(group, None) for group in by_rule(entry.jobs)
            ]
        else:
            drawn.update(entry.jobs)
            for key in entry.jobs:
                shown_in.setdefault(key, entry.number)
            point["caused_reruns"] = [
                {
                    "rule": jobs[entry.jobs[0]].rule,
                    "label": label(entry.jobs),
                    "jobids": [_jobid(key) for key in entry.jobs],
                    "reasons": [],
                    "children": [
                        build(kid, entry.jobs) for kid in children(entry.jobs)
                    ],
                }
            ]
        data["starting_points"].append(point)

    data["other"] = [
        {"jobid": _jobid(key), "label": name(key), "reason": jobs[key].reason_text}
        for key in summary.other
    ]
    data["jobids"] = [_jobid(key) for key in summary.jobs]
    return data


# ---------------------------------------------------------------- printing

HEADER = "detailed reasoning:"


def _reason_text(reason: dict, label: str) -> str:
    """A reason on a starting point's line: ``kind: detail``."""
    kind = reason["kind"]
    if "files" in reason:
        return f"{kind}: {_file_list(reason['files'])}"
    if kind == "param change":
        return (
            f"{kind}: before {_values(reason['before'])}, now {_values(reason['now'])}"
        )
    return f"{kind}: {label}"


def _note_text(reason: dict, n: int) -> str:
    """A reason in brackets on a tree line; ``n`` jobs on that line."""
    kind = reason["kind"]
    if n > 1:
        have = reason.get("jobs", n)
        return kind if have == n else f"{kind}: {have} of {n} jobs"
    if "files" in reason:
        return f"{kind}: {_file_list(reason['files'])}"
    return kind


def _node_label(node: dict) -> str:
    if "shown_above" in node:
        return (
            f"{node['rule']} ({len(node['jobids'])}, {node['shown_above']} shown above)"
        )
    return node["label"]


def format_data(data: dict) -> str:
    """The summary as text: one tree per starting point."""
    lines = [HEADER]
    if not data["jobids"]:
        lines.append("  no reruns")
        return "\n".join(lines)

    def draw(node: dict, prefix: str, arm: str, below: str):
        text = prefix + arm + _node_label(node)
        if "see" in node:
            where = "above" if node["see"] == "above" else f"[{node['see']}]"
            lines.append(f"{text}   (see {where})")
            return
        n = len(node["jobids"]) - node.get("shown_above", 0)
        notes = [_note_text(reason, n) for reason in node["reasons"]]
        lines.append(text + (f"   ({', '.join(notes)})" if notes else ""))
        kids = node["children"]
        for i, kid in enumerate(kids):
            last = i == len(kids) - 1
            draw(
                kid,
                prefix + below,
                "└── " if last else "├── ",
                "    " if last else "│   ",
            )

    for point in data["starting_points"]:
        tops = point["caused_reruns"]
        # kinds with no detail of their own name the starting jobs
        start = "every job" if point.get("every_job") else tops[0]["label"]
        lines.append(
            f"  [{point['number']}] "
            + "; ".join(_reason_text(reason, start) for reason in point["reasons"])
        )
        # the tree is left out when it is only the job named on the line
        names_job = any(
            "files" not in reason and reason["kind"] != "param change"
            for reason in point["reasons"]
        )
        if not tops or (names_job and len(tops) == 1 and not tops[0]["children"]):
            continue
        lines.append("      caused reruns:")
        for top in tops:
            draw(top, "        ", "", "")

    if data["other"]:
        lines.append("  other reruns:")
        for job in data["other"]:
            lines.append(f"    {job['label']}: {job['reason']}")
    return "\n".join(lines)


def format_summary(summary: Optional[Summary], plan: List[PlanJob]) -> str:
    """The text Snakemake prints for ``--detailed-reasoning``."""
    return format_data(summary_data(summary, plan))
