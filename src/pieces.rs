//! Piece table for GeneFrame chromosomes: an editable sequence that never rewrites the chromosome.
//!
//! A sequence is a list of pieces, each a window into a reference-counted, immutable buffer. An edit
//! splits at most two pieces and inserts one, so its cost depends on the number of pieces, not on
//! the chromosome's length. Copying a region between chromosomes shares the source's buffers, so no
//! bases are copied at all. Pieces that still come from this chromosome's own reference remember it,
//! which is how edits are mapped back to reference coordinates.

use std::sync::Arc;

use ferroseq_core::transform::reverse_complement;
use pyo3::exceptions::PyIndexError;
use pyo3::prelude::*;
use pyo3::types::PyBytes;

#[derive(Clone)]
struct Piece {
    buf: Arc<[u8]>,
    off: usize,
    len: usize,
    /// True when the bases are this table's own reference, at reference offset `off`.
    reference: bool,
}

impl Piece {
    fn bytes(&self) -> &[u8] {
        &self.buf[self.off..self.off + self.len]
    }
}

/// An immutable snapshot of some bases, sharing memory with the chromosomes they came from.
/// The edit log keeps one per copy, so logging a 100 Mb copy costs no memory or time until the bases
/// are actually needed (saving, or showing the edit table).
#[pyclass(module = "ferroseq._internal", frozen)]
pub struct Segment {
    pieces: Vec<Piece>,
    len: usize,
}

#[pymethods]
impl Segment {
    fn __len__(&self) -> usize {
        self.len
    }

    fn to_bytes<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyBytes>> {
        PyBytes::new_with(py, self.len, |buf| {
            let mut w = 0;
            for p in &self.pieces {
                buf[w..w + p.len].copy_from_slice(p.bytes());
                w += p.len;
            }
            Ok(())
        })
    }

    fn __bytes__<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyBytes>> {
        self.to_bytes(py)
    }
}

#[pyclass(module = "ferroseq._internal")]
pub struct PieceTable {
    orig: Arc<[u8]>,
    pieces: Vec<Piece>,
    starts: Vec<usize>,
    len: usize,
}

impl PieceTable {
    fn reindex(&mut self) {
        self.starts.clear();
        self.starts.reserve(self.pieces.len());
        let mut acc = 0;
        for p in &self.pieces {
            self.starts.push(acc);
            acc += p.len;
        }
        self.len = acc;
    }

    /// Index of the piece containing `pos` (requires `pos < len`).
    fn locate(&self, pos: usize) -> usize {
        self.starts.partition_point(|&s| s <= pos) - 1
    }

    /// Make `pos` a piece boundary; return the index of the piece starting there.
    fn split(&mut self, pos: usize) -> usize {
        if pos >= self.len {
            return self.pieces.len();
        }
        let i = self.locate(pos);
        let start = self.starts[i];
        if start == pos {
            return i;
        }
        let cut = pos - start;
        let mut right = self.pieces[i].clone();
        right.off += cut;
        right.len -= cut;
        self.pieces[i].len = cut;
        self.pieces.insert(i + 1, right);
        self.starts.insert(i + 1, pos);
        i + 1
    }

    fn check(&self, start: usize, end: usize) -> PyResult<()> {
        if start > end || end > self.len {
            return Err(PyIndexError::new_err(format!(
                "span [{start}, {end}) is outside 0..{}",
                self.len
            )));
        }
        Ok(())
    }

    /// Pieces covering `[start, end)`, sharing this table's buffers.
    fn window(&self, start: usize, end: usize) -> Vec<Piece> {
        let mut out = Vec::new();
        if start >= end {
            return out;
        }
        let mut i = self.locate(start);
        while i < self.pieces.len() && self.starts[i] < end {
            let p0 = self.starts[i];
            let p = &self.pieces[i];
            let a = start.max(p0) - p0;
            let b = end.min(p0 + p.len) - p0;
            out.push(Piece {
                buf: p.buf.clone(),
                off: p.off + a,
                len: b - a,
                reference: p.reference,
            });
            i += 1;
        }
        out
    }

    fn fill(&self, start: usize, end: usize, out: &mut [u8]) {
        let mut w = 0;
        for p in self.window(start, end) {
            out[w..w + p.len].copy_from_slice(p.bytes());
            w += p.len;
        }
    }

    fn splice(&mut self, start: usize, end: usize, new: Vec<Piece>) {
        let i = self.split(start);
        let j = self.split(end);
        self.pieces
            .splice(i..j, new.into_iter().filter(|p| p.len > 0));
        self.reindex();
    }
}

#[pymethods]
impl PieceTable {
    #[new]
    fn new(original: &[u8]) -> Self {
        let orig: Arc<[u8]> = Arc::from(original);
        let mut t = PieceTable {
            orig: orig.clone(),
            pieces: Vec::new(),
            starts: Vec::new(),
            len: 0,
        };
        if !orig.is_empty() {
            t.pieces.push(Piece {
                buf: orig.clone(),
                off: 0,
                len: orig.len(),
                reference: true,
            });
        }
        t.reindex();
        t
    }

    fn __len__(&self) -> usize {
        self.len
    }

    #[getter]
    fn n_pieces(&self) -> usize {
        self.pieces.len()
    }

    /// The unedited reference sequence.
    #[getter]
    fn original<'py>(&self, py: Python<'py>) -> Bound<'py, PyBytes> {
        PyBytes::new(py, &self.orig)
    }

    /// A new table holding this table's unedited reference, sharing its memory.
    fn reference_copy(&self) -> PieceTable {
        let mut t = PieceTable {
            orig: self.orig.clone(),
            pieces: Vec::new(),
            starts: Vec::new(),
            len: 0,
        };
        if !self.orig.is_empty() {
            t.pieces.push(Piece {
                buf: self.orig.clone(),
                off: 0,
                len: self.orig.len(),
                reference: true,
            });
        }
        t.reindex();
        t
    }

    #[getter]
    fn original_length(&self) -> usize {
        self.orig.len()
    }

    /// Reference bases `[start, end)`, clipped to the reference like a Python slice.
    fn original_slice<'py>(
        &self,
        py: Python<'py>,
        start: usize,
        end: usize,
    ) -> Bound<'py, PyBytes> {
        let end = end.min(self.orig.len());
        PyBytes::new(py, &self.orig[start.min(end)..end])
    }

    /// Current bases `[start, end)`.
    fn slice<'py>(
        &self,
        py: Python<'py>,
        start: usize,
        end: usize,
    ) -> PyResult<Bound<'py, PyBytes>> {
        self.check(start, end)?;
        PyBytes::new_with(py, end - start, |buf| {
            self.fill(start, end, buf);
            Ok(())
        })
    }

    /// The whole current sequence.
    fn to_bytes<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyBytes>> {
        self.slice(py, 0, self.len)
    }

    /// Replace `[start, end)` with `data`; returns the bases removed.
    fn replace<'py>(
        &mut self,
        py: Python<'py>,
        start: usize,
        end: usize,
        data: &[u8],
    ) -> PyResult<Bound<'py, PyBytes>> {
        self.check(start, end)?;
        let removed = self.slice(py, start, end)?;
        let new = if data.is_empty() {
            vec![]
        } else {
            vec![Piece {
                buf: Arc::from(data),
                off: 0,
                len: data.len(),
                reference: false,
            }]
        };
        self.splice(start, end, new);
        Ok(removed)
    }

    /// Insert a copy of `source[start, end)` before `pos` without copying the bases (the pieces share
    /// the source's memory). `source` may be this table. With `reverse_complement`, the copy is
    /// reverse-complemented (that one does materialise the bases). Returns the inserted bases as a
    /// `Segment`, which shares the same memory.
    #[pyo3(signature = (source, start, end, pos, reverse_complement=false))]
    fn copy_from(
        slf: &Bound<'_, Self>,
        source: &Bound<'_, PieceTable>,
        start: usize,
        end: usize,
        pos: usize,
        reverse_complement: bool,
    ) -> PyResult<Segment> {
        let window = {
            let src = if slf.is(source) {
                slf.borrow()
            } else {
                source.borrow()
            };
            src.check(start, end)?;
            if reverse_complement {
                let mut fwd = vec![0u8; end - start];
                src.fill(start, end, &mut fwd);
                let rc = reverse_complement_bytes(&fwd);
                vec![Piece {
                    buf: Arc::from(rc),
                    off: 0,
                    len: end - start,
                    reference: false,
                }]
            } else {
                src.window(start, end)
                    .into_iter()
                    .map(|p| Piece {
                        reference: false,
                        ..p
                    }) // copied bases are new here
                    .collect()
            }
        };
        let mut me = slf.borrow_mut();
        if pos > me.len {
            return Err(PyIndexError::new_err(format!(
                "position {pos} is outside 0..{}",
                me.len
            )));
        }
        let segment = Segment {
            pieces: window.clone(),
            len: end - start,
        };
        me.splice(pos, pos, window);
        Ok(segment)
    }

    /// Reference coordinates of current `[start, end)`, or None if any base there was added by an
    /// earlier edit or the span crosses a deletion.
    fn reference_span(&self, start: usize, end: usize) -> Option<(usize, usize)> {
        if start == end {
            return self.reference_point(start).map(|p| (p, p));
        }
        if start > end || end > self.len {
            return None;
        }
        let mut expect: Option<usize> = None;
        let mut first = None;
        for p in self.window(start, end) {
            if !p.reference {
                return None;
            }
            if let Some(e) = expect {
                if p.off != e {
                    return None;
                }
            }
            first.get_or_insert(p.off);
            expect = Some(p.off + p.len);
        }
        Some((first?, expect?))
    }

    /// Reference coordinate of the gap before current position `pos` (for insertions).
    fn reference_point(&self, pos: usize) -> Option<usize> {
        if pos < self.len {
            let i = self.locate(pos);
            let p = &self.pieces[i];
            if p.reference {
                return Some(p.off + (pos - self.starts[i]));
            }
        }
        if pos > 0 && pos <= self.len {
            let i = self.locate(pos - 1);
            let p = &self.pieces[i];
            if p.reference {
                return Some(p.off + (pos - 1 - self.starts[i]) + 1);
            }
        }
        if self.len == 0 && self.orig.is_empty() {
            return Some(0);
        }
        None
    }
}

fn reverse_complement_bytes(seq: &[u8]) -> Vec<u8> {
    reverse_complement(seq, false)
}
