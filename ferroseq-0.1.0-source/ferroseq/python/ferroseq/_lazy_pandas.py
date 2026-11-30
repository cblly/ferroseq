"""Register the pandas ``.seq`` accessor without importing pandas up front.

Importing pandas costs ~0.25 s, which would slow every ``import ferroseq`` and CLI call. If pandas
is already imported we register immediately; otherwise a one-shot import hook registers the accessor
right after the user's own ``import pandas`` finishes.
"""

from __future__ import annotations

import importlib.abc
import importlib.util
import sys


def _register() -> None:
    try:
        from ferroseq import _pandas  # noqa: F401
    except Exception:  # pragma: no cover - never break the user's pandas import
        pass


class _PandasImportHook(importlib.abc.MetaPathFinder):
    def find_spec(self, fullname, path, target=None):
        if fullname != "pandas":
            return None
        if self in sys.meta_path:
            sys.meta_path.remove(self)  # one-shot; also prevents recursion below
        spec = importlib.util.find_spec("pandas")
        if spec is None or spec.loader is None or not hasattr(spec.loader, "exec_module"):
            return spec
        original = spec.loader.exec_module

        def exec_module(module):
            original(module)
            _register()

        spec.loader.exec_module = exec_module
        return spec


def register_pandas_accessor_when_imported() -> None:
    if "pandas" in sys.modules:
        _register()
    elif importlib.util.find_spec("pandas") is not None:
        sys.meta_path.insert(0, _PandasImportHook())
