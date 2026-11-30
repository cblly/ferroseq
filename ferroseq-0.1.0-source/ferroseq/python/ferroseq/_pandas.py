"""``Series.seq`` accessor for pandas, backed by the same Rust kernels via Polars."""

from __future__ import annotations

import pandas as pd
import polars as pl

from ferroseq._expr import SeqExprNamespace


def _to_pl(s: pd.Series, name: str) -> pl.Series:
    return pl.from_pandas(s.reset_index(drop=True)).cast(pl.String).alias(name)


@pd.api.extensions.register_series_accessor("seq")
class SeqPandasAccessor:
    """Vectorised sequence methods for a pandas Series of strings.

    >>> import pandas as pd, ferroseq
    >>> pd.Series(["ATGGCC", "GGNNAT"]).seq.gc_content()
    """

    def __init__(self, s: pd.Series) -> None:
        self._s = s

    def __getattr__(self, name: str):
        method = getattr(SeqExprNamespace(pl.col("__s__")), name)

        def run(*args, **kwargs) -> pd.Series:
            cols = [_to_pl(self._s, "__s__")]
            new_args = []
            for a in args:
                if isinstance(a, pd.Series):
                    cols.append(_to_pl(a, "__other__"))
                    new_args.append(pl.col("__other__"))
                else:
                    new_args.append(a)
            out = pl.DataFrame(cols).select(method(*new_args, **kwargs)).to_series().to_pandas()
            out.index = self._s.index
            out.name = self._s.name
            return out

        run.__doc__ = method.__doc__
        return run

    def __dir__(self):
        return [m for m in dir(SeqExprNamespace) if not m.startswith("_")]
