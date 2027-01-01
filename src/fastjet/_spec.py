# BSD 3-Clause License; see https://github.com/scikit-hep/fastjet/blob/main/LICENSE
"""Argument checks shared by the dataclasses that mirror C++ classes."""

from __future__ import annotations

import dataclasses
import numbers
from typing import Any

import numpy as np


class Spec:
    """Common behavior of the frozen dataclasses that mirror C++ classes."""

    def __post_init__(self) -> None:
        # C++ takes the int fields as (unsigned) int: a float would be truncated, a negative wrap
        for f in dataclasses.fields(self):
            if f.type == "int":
                _check_int(f.name, getattr(self, f.name), f.metadata.get("min", 0))
            elif "min" in f.metadata:
                _check_min(f.name, getattr(self, f.name), f.metadata["min"])
            if f.type == "bool":
                _check_bool(f.name, getattr(self, f.name))
            if "choices" in f.metadata:
                _check_choice(f.name, getattr(self, f.name), f.metadata["choices"])
            if "between" in f.metadata:
                _check_between(f.name, getattr(self, f.name), *f.metadata["between"])

    def _positional_values(self) -> list[Any]:
        """Constructor arguments in C++ order, dropping trailing defaults."""
        values = [
            getattr(self, f.name) for f in dataclasses.fields(self) if not f.kw_only
        ]
        while values and values[-1] is None:
            values.pop()
        return values

    def __repr__(self) -> str:
        fields = sorted(dataclasses.fields(self), key=lambda f: f.kw_only)
        args = ", ".join(f"{f.name}={getattr(self, f.name)!r}" for f in fields)
        return f"{type(self).__name__}({args})"


def _check_choice(name: str, value: Any, choices: tuple[Any, ...]) -> None:
    if value not in choices:
        raise ValueError(f"{name} must be one of {choices}, not {value!r}")


def _check_bool(name: str, value: bool) -> None:
    if not isinstance(value, (bool, np.bool_)):
        raise TypeError(f"{name} must be True or False, not {value!r}")


def _check_int(name: str, value: int, minimum: int) -> None:
    if (
        isinstance(value, bool)
        or not isinstance(value, numbers.Integral)
        or not minimum <= value < 2**31
    ):
        raise ValueError(
            f"{name} must be an integer in [{minimum}, 2**31), not {value!r}"
        )


def _check_min(name: str, value: float, minimum: float) -> None:
    if not value >= minimum:  # also refuses NaN
        raise ValueError(f"{name} must be at least {minimum}, not {value!r}")


def _check_between(name: str, value: float, low: float, high: float) -> None:
    if not low < value < high:  # also refuses NaN
        raise ValueError(f"{name} must be between {low} and {high}, not {value!r}")
