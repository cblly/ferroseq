//! Python extension module and Polars expression plugin for ferroseq.

mod expressions;
mod io;
mod pieces;

use pyo3::prelude::*;
use pyo3_polars::PolarsAllocator;

// Share Polars' allocator so buffers can cross the plugin boundary safely.
#[global_allocator]
static ALLOC: PolarsAllocator = PolarsAllocator::new();

#[pymodule]
fn _internal(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<io::FastxBatches>()?;
    m.add_class::<io::FastxWriter>()?;
    m.add_class::<pieces::PieceTable>()?;
    m.add_class::<pieces::Segment>()?;
    m.add("__version__", env!("CARGO_PKG_VERSION"))?;
    m.add(
        "SUPPORTED_TABLES",
        ferroseq_core::SUPPORTED_TABLES
            .iter()
            .map(|&t| u32::from(t))
            .collect::<Vec<u32>>(),
    )?;
    Ok(())
}
