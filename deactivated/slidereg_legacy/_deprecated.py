"""Deprecation marks: the code still works, but it is not part of the current workflow (docs/deprecated/)."""
from __future__ import annotations

import functools
import warnings


def deprecated(use_instead):
    """Decorator: warn (``DeprecationWarning``) on every call and prefix the docstring with the replacement."""

    def wrap(f):
        msg = f"slidereg.{f.__module__.split('.')[-1]}.{f.__name__} is deprecated; use {use_instead}"

        @functools.wraps(f)
        def inner(*args, **kwargs):
            warnings.warn(msg, DeprecationWarning, stacklevel=2)
            return f(*args, **kwargs)

        inner.__doc__ = f"DEPRECATED: use {use_instead}.\n\n{f.__doc__ or ''}"
        inner.__deprecated__ = use_instead
        return inner

    return wrap

