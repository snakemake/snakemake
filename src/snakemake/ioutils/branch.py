from collections.abc import Callable, Mapping
import sys
from typing import Optional, Union

from snakemake.iocontainers import Wildcards


def branch(
    condition: Union[Callable, bool],
    then: Optional[Union[str, list[str], Callable]] = None,
    otherwise: Optional[Union[str, list[str], Callable]] = None,
    cases: Optional[Mapping] = None,
):
    """Branch based on a condition that is provided as a function pointer (i.e. a Callable)
    or a value.

    If then and optionally otherwise are specified, do the following:
    If the condition is (or evaluates to) True, return the value
    of the then parameter. Otherwise, return the value of the otherwise parameter.

    If cases is specified, do the following:
    Retrieve the value of the cases mapping using the return value of the condition
    (if it is a function), or the condition value itself as a key.

    The given condition function has to take wildcards as its only parameter.
    Similarly, then, otherwise and the values of the cases mapping can be such functions.

    If any such function is given to any of those arguments, this function returns a derived
    input function that will be evaluated once the wildcards are known.
    """

    def convert_none(value):
        if is_pandas_numpy_na(value):
            return []
        return value or []

    def evaluate(value, wildcards: Wildcards | None):
        if isinstance(value, Callable):
            assert wildcards is not None
            return value(wildcards)
        return value

    def handle_callable(value, wildcards: Wildcards | None):
        return convert_none(evaluate(value, wildcards))

    def do_branch_then_otherwise(wildcards: Wildcards | None):
        if handle_callable(condition, wildcards):
            return handle_callable(then, wildcards)
        else:
            return handle_callable(otherwise, wildcards)

    def do_branch_cases(wildcards: Wildcards | None):
        res = evaluate(condition, wildcards)
        try:
            selected_case = cases[res]
        except KeyError:
            if otherwise is not None:
                return handle_callable(otherwise, wildcards)
            raise KeyError(f"Key {res} not found in given cases of branch function")
        return handle_callable(selected_case, wildcards)

    do_branch = do_branch_then_otherwise
    if cases is not None:
        if then is not None:
            raise ValueError(
                "Cannot use 'cases' together with 'then' in 'branch' function."
            )
        do_branch = do_branch_cases

    if any(isinstance(value, Callable) for value in (condition, then, otherwise)) or (
        cases is not None
        and any(isinstance(value, Callable) for value in cases.values())
    ):

        def inner(wildcards: Wildcards):
            return do_branch(wildcards)

        return inner
    else:
        return do_branch(None)


def is_pandas_numpy_na(value):
    if "pandas" in sys.modules:
        from pandas import isna
        from pandas.api.types import is_scalar

        return is_scalar(value) and isna(value)
    elif "numpy" in sys.modules:
        import numpy as np

        if np.isscalar(value):
            scalar = np.asarray(value)
            return scalar.dtype.kind in "biufcmM" and np.isnan(scalar)
        return False
    return False
