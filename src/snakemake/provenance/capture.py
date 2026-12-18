"""Read Snakemake's plan into ``PlanJob`` records for ``plan.summarize``.

Each record's key is Snakemake's own job id, so the reasoning sent to logger
plugins can be matched with the other messages about the same job.

Call after the DAG's needrun pass and before the scheduler runs: in a dry
run the scheduler marks every reason as finished.
"""

from typing import List

from snakemake.provenance.plan import PlanJob


def _files(files) -> List[str]:
    return sorted(str(f) for f in files)


def plan_snapshot(dag) -> List[PlanJob]:
    """Every scheduled job with its reasons, in plan (topological) order."""
    scheduled = set(dag.needrun_jobs(exclude_finished=False))
    ordered = [
        job
        for level in dag.toposorted(scheduled)
        for job in sorted(level, key=lambda j: (j.rule.name, _files(j.output)))
    ]
    keys = {job: str(dag.jobid(job)) for job in ordered}

    plan = []
    for job in ordered:
        reason = dag.reason(job)
        params = reason.params_changed
        inherited = set(reason.updated_input_run)
        plan.append(
            PlanJob(
                key=keys[job],
                rule=job.rule.name,
                outputs=[str(f) for f in job.output],
                norun=bool(job.rule.norun),
                params_changed=bool(params),
                params_before=sorted(str(v) for v in getattr(params, "only_old", ())),
                params_now=sorted(str(v) for v in getattr(params, "only_new", ())),
                code_changed=bool(reason.code_changed),
                code_source=(
                    "script"
                    if job.rule.script
                    else "notebook" if job.rule.notebook else ""
                ),
                input_set_changed=bool(reason.input_changed),
                software_changed=bool(reason.software_stack_changed),
                updated_input=_files(set(reason.updated_input) - inherited),
                forced=bool(reason.forced),
                missing_output=_files(reason.missing_output),
                always_runs=bool(reason.nooutput or reason.noio),
                updated_input_run=_files(inherited),
                reason_text=str(reason),
                downstream={
                    keys[job_]: _files(files)
                    for job_, files in dag.depending.get(job, {}).items()
                    if job_ in keys
                },
            )
        )
    return plan
