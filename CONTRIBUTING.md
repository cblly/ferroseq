# Contributing to ferroseq

## Adding a new sequence method (three layers)

1. **Kernel** in `crates/ferroseq-core/src/` works on `&[u8]`, has no Python types, and comes with a
   `#[cfg(test)]` unit test. Avoid per-base branches and allocations in hot loops: prefer 256-entry
   lookup tables and `*_into(&[u8], &mut Vec<u8>)` signatures that reuse a buffer.
2. **Expression** in `src/expressions.rs` uses `#[polars_expr]` and one of the helpers `map_f64`,
   `map_u32`, `map_bool` or `map_str`, which handle nulls and multi-threading for you. Keyword arguments
   come in through a `#[derive(Deserialize)]` struct.
3. **Python method** goes on `SeqExprNamespace` in `python/ferroseq/_expr.py`, with a docstring that
   states its exact semantics. The Polars Series and pandas accessors pick it up automatically.

4. **CLI (optional)**: if the method is useful from the shell, wire it into `python/ferroseq/cli.py`
   as a transform passed to `_stream`, so it streams in bounded memory like the other commands.

Then add a test in `tests/` that checks the new method against an independent implementation
(Biopython, or a short plain-Python reference), and add a benchmark row in `bench/bench.py` if speed is
the point of the change.

## Checks before opening a PR

```bash
cargo fmt --all && cargo clippy --all-targets -- -D warnings
cargo test -p ferroseq-core
maturin develop --release && pytest      # SEQKIT=/path/to/seqkit also runs the seqkit comparisons
```
