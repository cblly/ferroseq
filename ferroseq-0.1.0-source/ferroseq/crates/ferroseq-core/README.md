# ferroseq-core

Pure-Rust sequence kernels behind the [`ferroseq`](https://pypi.org/project/ferroseq/) Python package.
Every function works on byte slices (`&[u8]`) and has no Python dependency, so the crate can be used
directly from Rust.

```rust
use ferroseq_core::{gc_content, reverse_complement, translate};
assert_eq!(reverse_complement(b"ACGTN", false), b"NACGT".to_vec());
assert_eq!(gc_content(b"GGCCAATT"), Some(0.5));
assert_eq!(translate(b"ATGGCCTAA", 1, false).unwrap(), b"MA*".to_vec());
```
