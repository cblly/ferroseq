//! Streaming FASTA/FASTQ <-> Polars DataFrame, implemented in Rust with the GIL released.

use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::PathBuf;
use std::sync::Mutex;

use ferroseq_core::io::{FastxStream, ParseError, RecordRef};
use flate2::write::GzEncoder;
use flate2::Compression;
use polars::prelude::*;
use pyo3::exceptions::{PyIOError, PyValueError};
use pyo3::prelude::*;
use pyo3_polars::PyDataFrame;

pub const COLUMNS: [&str; 4] = ["id", "description", "sequence", "quality"];

enum ReadError {
    Parse(ParseError),
    Polars(PolarsError),
    Value(String),
}

impl From<ParseError> for ReadError {
    fn from(e: ParseError) -> Self {
        ReadError::Parse(e)
    }
}

impl From<ReadError> for PyErr {
    fn from(e: ReadError) -> Self {
        match e {
            ReadError::Parse(e) => PyIOError::new_err(e.to_string()),
            ReadError::Polars(e) => PyValueError::new_err(e.to_string()),
            ReadError::Value(e) => PyValueError::new_err(e),
        }
    }
}

struct OwnedRecord {
    id: Vec<u8>,
    description: Option<Vec<u8>>,
    seq: Vec<u8>,
    qual: Option<Vec<u8>>,
}

impl OwnedRecord {
    fn as_ref(&self) -> RecordRef<'_> {
        RecordRef {
            id: &self.id,
            description: self.description.as_deref(),
            seq: &self.seq,
            qual: self.qual.as_deref(),
        }
    }
}

/// Which columns to materialise (projection pushdown).
#[derive(Clone, Copy)]
struct Projection {
    id: bool,
    description: bool,
    sequence: bool,
    quality: bool,
}

impl Projection {
    fn parse(columns: Option<&[String]>, fastq: bool) -> Result<Self, ReadError> {
        let Some(cols) = columns else {
            return Ok(Self {
                id: true,
                description: true,
                sequence: true,
                quality: fastq,
            });
        };
        let mut p = Self {
            id: false,
            description: false,
            sequence: false,
            quality: false,
        };
        for c in cols {
            match c.as_str() {
                "id" => p.id = true,
                "description" => p.description = true,
                "sequence" => p.sequence = true,
                "quality" => p.quality = true,
                other => {
                    return Err(ReadError::Value(format!(
                        "unknown column {other:?}; expected one of {COLUMNS:?}"
                    )))
                }
            }
        }
        Ok(p)
    }
}

struct Builders {
    proj: Projection,
    id: StringChunkedBuilder,
    description: StringChunkedBuilder,
    sequence: StringChunkedBuilder,
    quality: StringChunkedBuilder,
}

impl Builders {
    fn new(proj: Projection, cap: usize) -> Self {
        let cap = cap.min(1 << 16);
        Self {
            proj,
            id: StringChunkedBuilder::new("id".into(), cap),
            description: StringChunkedBuilder::new("description".into(), cap),
            sequence: StringChunkedBuilder::new("sequence".into(), cap),
            quality: StringChunkedBuilder::new("quality".into(), cap),
        }
    }

    fn push(&mut self, r: RecordRef<'_>) -> Result<(), ReadError> {
        let p = self.proj;
        if p.id {
            self.id.append_value(&*String::from_utf8_lossy(r.id));
        }
        if p.description {
            self.description
                .append_option(r.description.map(String::from_utf8_lossy).as_deref());
        }
        if p.sequence {
            self.sequence.append_value(&*String::from_utf8_lossy(r.seq));
        }
        if p.quality {
            match r.qual {
                Some(q) => self.quality.append_value(&*String::from_utf8_lossy(q)),
                None => self.quality.append_null(),
            }
        }
        Ok(())
    }

    fn finish(self, height: usize) -> Result<DataFrame, ReadError> {
        let p = self.proj;
        let mut cols: Vec<Column> = Vec::new();
        if p.id {
            cols.push(self.id.finish().into_column());
        }
        if p.description {
            cols.push(self.description.finish().into_column());
        }
        if p.sequence {
            cols.push(self.sequence.finish().into_column());
        }
        if p.quality {
            cols.push(self.quality.finish().into_column());
        }
        if cols.is_empty() {
            return DataFrame::new(height, cols).map_err(ReadError::Polars);
        }
        DataFrame::new_infer_height(cols).map_err(ReadError::Polars)
    }
}

struct State {
    stream: Option<FastxStream>,
    pending: Option<OwnedRecord>,
    fastq: Option<bool>,
}

/// Reads a FASTA/FASTQ source in DataFrame batches. The format is detected on open.
#[pyclass(module = "ferroseq._internal")]
pub struct FastxBatches {
    state: Mutex<State>,
}

impl FastxBatches {
    fn from_stream(stream: Option<FastxStream>) -> Result<Self, ReadError> {
        let mut st = State {
            stream,
            pending: None,
            fastq: None,
        };
        if let Some(s) = st.stream.as_mut() {
            let mut first = None;
            s.read_batch::<ReadError, _>(1, |r| {
                first = Some(OwnedRecord {
                    id: r.id.to_vec(),
                    description: r.description.map(<[u8]>::to_vec),
                    seq: r.seq.to_vec(),
                    qual: r.qual.map(<[u8]>::to_vec),
                });
                Ok(())
            })?;
            st.fastq = first.as_ref().map(|r| r.qual.is_some());
            st.pending = first;
        }
        Ok(Self {
            state: Mutex::new(st),
        })
    }
}

#[pymethods]
impl FastxBatches {
    /// Open a FASTA/FASTQ file (plain or gzip).
    #[staticmethod]
    fn from_path(py: Python<'_>, path: PathBuf) -> PyResult<Self> {
        if !path.exists() {
            return Err(PyIOError::new_err(format!(
                "no such file: {}",
                path.display()
            )));
        }
        Ok(py.detach(|| {
            FastxStream::open_path(&path)
                .map_err(ReadError::from)
                .and_then(Self::from_stream)
        })?)
    }

    /// Parse FASTA/FASTQ content held in memory (plain or gzip bytes).
    #[staticmethod]
    fn from_bytes(py: Python<'_>, data: Vec<u8>) -> PyResult<Self> {
        Ok(py.detach(|| {
            FastxStream::open_reader(std::io::Cursor::new(data))
                .map_err(ReadError::from)
                .and_then(Self::from_stream)
        })?)
    }

    /// Read FASTA/FASTQ from the process's standard input (plain or gzip).
    #[staticmethod]
    fn from_stdin(py: Python<'_>) -> PyResult<Self> {
        Ok(py.detach(|| {
            FastxStream::open_reader(std::io::stdin())
                .map_err(ReadError::from)
                .and_then(Self::from_stream)
        })?)
    }

    /// "fasta", "fastq", or None for an empty input.
    #[getter]
    fn format(&self) -> Option<&'static str> {
        let st = self.state.lock().expect("reader lock");
        st.fastq.map(|q| if q { "fastq" } else { "fasta" })
    }

    /// Stream every remaining record straight into `writer` (no DataFrame). Returns records written.
    fn copy_into(&self, py: Python<'_>, writer: &FastxWriter) -> PyResult<usize> {
        let (fastq, line_width) = (writer.fastq, writer.line_width);
        let n = py.detach(|| -> PyResult<usize> {
            let mut st = self.state.lock().expect("reader lock");
            let mut guard = writer.out.lock().expect("writer lock");
            let w = guard
                .as_mut()
                .ok_or_else(|| PyValueError::new_err("writer is closed"))?;
            let mut put = |r: RecordRef<'_>| -> Result<(), ReadError> {
                write_record(
                    w.as_mut(),
                    fastq,
                    line_width,
                    r.id,
                    r.description,
                    r.seq,
                    r.qual,
                )
                .map_err(ReadError::Value)
            };
            let mut n = 0usize;
            if let Some(first) = st.pending.take() {
                put(first.as_ref())?;
                n += 1;
            }
            if let Some(stream) = st.stream.as_mut() {
                n += stream.read_batch(usize::MAX, &mut put)?;
            }
            st.stream = None;
            Ok(n)
        })?;
        *writer.written.lock().expect("count lock") += n;
        Ok(n)
    }

    /// One pass over the remaining records, aggregated per sequence length: columns
    /// len, count, gap, gc, n, q20, q30, err (sums of per-read counts / error probabilities).
    #[pyo3(signature = (gap_letters, gc_letters, n_letters, offset=33))]
    fn length_histogram(
        &self,
        py: Python<'_>,
        gap_letters: &str,
        gc_letters: &str,
        n_letters: &str,
        offset: u8,
    ) -> PyResult<PyDataFrame> {
        let (gap_set, gc_set, n_set) = (
            ferroseq_core::byte_set(gap_letters.as_bytes()),
            ferroseq_core::byte_set(gc_letters.as_bytes()),
            ferroseq_core::byte_set(n_letters.as_bytes()),
        );
        let err_table = ferroseq_core::error_table(offset);
        let df = py.detach(|| -> Result<DataFrame, ReadError> {
            let mut hist: std::collections::HashMap<u64, LenAcc> = std::collections::HashMap::new();
            let mut add = |r: RecordRef<'_>| -> Result<(), ReadError> {
                let a = hist.entry(r.seq.len() as u64).or_default();
                a.count += 1;
                a.gap += u64::from(ferroseq_core::count_bytes(r.seq, &gap_set));
                a.gc += u64::from(ferroseq_core::count_bytes(r.seq, &gc_set));
                a.n += u64::from(ferroseq_core::count_bytes(r.seq, &n_set));
                if let Some(q) = r.qual {
                    a.q20 += u64::from(ferroseq_core::count_at_least(q, offset, 20));
                    a.q30 += u64::from(ferroseq_core::count_at_least(q, offset, 30));
                    a.err += ferroseq_core::expected_errors(q, &err_table);
                }
                Ok(())
            };
            let mut st = self.state.lock().expect("reader lock");
            if let Some(first) = st.pending.take() {
                add(first.as_ref())?;
            }
            if let Some(stream) = st.stream.as_mut() {
                stream.read_batch(usize::MAX, &mut add)?;
            }
            st.stream = None;
            let mut rows: Vec<(u64, LenAcc)> = hist.into_iter().collect();
            rows.sort_unstable_by_key(|(l, _)| *l);
            let col_u = |name: &str, f: &dyn Fn(&LenAcc) -> u64| {
                Column::new(
                    name.into(),
                    rows.iter().map(|(_, a)| f(a)).collect::<Vec<u64>>(),
                )
            };
            let cols = vec![
                Column::new(
                    "len".into(),
                    rows.iter().map(|(l, _)| *l).collect::<Vec<u64>>(),
                ),
                col_u("count", &|a| a.count),
                col_u("gap", &|a| a.gap),
                col_u("gc", &|a| a.gc),
                col_u("n", &|a| a.n),
                col_u("q20", &|a| a.q20),
                col_u("q30", &|a| a.q30),
                Column::new(
                    "err".into(),
                    rows.iter().map(|(_, a)| a.err).collect::<Vec<f64>>(),
                ),
            ];
            DataFrame::new(rows.len(), cols).map_err(ReadError::Polars)
        })?;
        Ok(PyDataFrame(df))
    }

    /// Next batch of at most `batch_size` records as a DataFrame, or None at end of input.
    #[pyo3(signature = (batch_size, columns=None))]
    fn next_batch(
        &self,
        py: Python<'_>,
        batch_size: usize,
        columns: Option<Vec<String>>,
    ) -> PyResult<Option<PyDataFrame>> {
        if batch_size == 0 {
            return Err(PyValueError::new_err("batch_size must be positive"));
        }
        let out = py.detach(|| -> Result<Option<DataFrame>, ReadError> {
            let mut st = self.state.lock().expect("reader lock");
            let fastq = st.fastq.unwrap_or(false);
            let proj = Projection::parse(columns.as_deref(), fastq)?;
            let mut b = Builders::new(proj, batch_size);
            let mut n = 0usize;
            if let Some(first) = st.pending.take() {
                b.push(first.as_ref())?;
                n += 1;
            }
            if n < batch_size {
                if let Some(stream) = st.stream.as_mut() {
                    let read = stream.read_batch(batch_size - n, |r| b.push(r))?;
                    if read == 0 {
                        st.stream = None;
                    }
                    n += read;
                }
            }
            if n == 0 {
                return Ok(None);
            }
            b.finish(n).map(Some)
        })?;
        Ok(out.map(PyDataFrame))
    }
}

/// Write one record. FASTQ output requires `qual`; FASTA output ignores it.
fn write_record(
    w: &mut dyn Write,
    fastq: bool,
    line_width: Option<usize>,
    id: &[u8],
    desc: Option<&[u8]>,
    seq: &[u8],
    qual: Option<&[u8]>,
) -> Result<(), String> {
    let io = |e: std::io::Error| e.to_string();
    w.write_all(if fastq { b"@" } else { b">" }).map_err(io)?;
    w.write_all(id).map_err(io)?;
    if let Some(d) = desc {
        w.write_all(b" ").map_err(io)?;
        w.write_all(d).map_err(io)?;
    }
    w.write_all(b"\n").map_err(io)?;
    if fastq {
        let q = qual.ok_or("quality is missing")?;
        if q.len() != seq.len() {
            return Err(format!(
                "quality length {} != sequence length {}",
                q.len(),
                seq.len()
            ));
        }
        w.write_all(seq).map_err(io)?;
        w.write_all(b"\n+\n").map_err(io)?;
        w.write_all(q).map_err(io)?;
        w.write_all(b"\n").map_err(io)?;
    } else {
        match line_width {
            Some(lw) => {
                for line in seq.chunks(lw) {
                    w.write_all(line).map_err(io)?;
                    w.write_all(b"\n").map_err(io)?;
                }
            }
            None => {
                w.write_all(seq).map_err(io)?;
                w.write_all(b"\n").map_err(io)?;
            }
        }
    }
    Ok(())
}

#[derive(Default, Clone, Copy)]
struct LenAcc {
    count: u64,
    gap: u64,
    gc: u64,
    n: u64,
    q20: u64,
    q30: u64,
    err: f64,
}

fn str_col<'a>(df: &'a DataFrame, name: &str) -> PyResult<&'a StringChunked> {
    df.column(name)
        .and_then(|c| c.str())
        .map_err(|e| PyValueError::new_err(format!("column {name:?}: {e}")))
}

/// Writes DataFrame batches as FASTA or FASTQ to a file ("-" = standard output), optionally gzipped.
#[pyclass(module = "ferroseq._internal")]
pub struct FastxWriter {
    out: Mutex<Option<Box<dyn Write + Send>>>,
    fastq: bool,
    line_width: Option<usize>,
    written: Mutex<usize>,
}

#[pymethods]
impl FastxWriter {
    #[new]
    #[pyo3(signature = (path, fastq, line_width=None, gzip=false))]
    fn new(path: String, fastq: bool, line_width: Option<usize>, gzip: bool) -> PyResult<Self> {
        if line_width == Some(0) {
            return Err(PyValueError::new_err("line_width must be positive"));
        }
        let sink: Box<dyn Write + Send> = if path == "-" {
            Box::new(std::io::stdout())
        } else {
            Box::new(File::create(&path).map_err(|e| PyIOError::new_err(format!("{path}: {e}")))?)
        };
        let w: Box<dyn Write + Send> = if gzip {
            Box::new(BufWriter::with_capacity(
                1 << 20,
                GzEncoder::new(sink, Compression::default()),
            ))
        } else {
            Box::new(BufWriter::with_capacity(1 << 20, sink))
        };
        Ok(Self {
            out: Mutex::new(Some(w)),
            fastq,
            line_width,
            written: Mutex::new(0),
        })
    }

    /// Append the rows of `df`. Returns the number of records written by this call.
    #[pyo3(signature = (df, id_col="id", seq_col="sequence", qual_col=None, desc_col=None))]
    fn write(
        &self,
        py: Python<'_>,
        df: PyDataFrame,
        id_col: &str,
        seq_col: &str,
        qual_col: Option<&str>,
        desc_col: Option<&str>,
    ) -> PyResult<usize> {
        let df = df.0;
        let ids = str_col(&df, id_col)?;
        let seqs = str_col(&df, seq_col)?;
        let quals = if self.fastq {
            Some(str_col(
                &df,
                qual_col
                    .ok_or_else(|| PyValueError::new_err("FASTQ output needs a quality column"))?,
            )?)
        } else {
            None
        };
        let descs = desc_col.map(|c| str_col(&df, c)).transpose()?;
        let (fastq, line_width) = (self.fastq, self.line_width);
        let n = py.detach(|| -> PyResult<usize> {
            let mut guard = self.out.lock().expect("writer lock");
            let w = guard
                .as_mut()
                .ok_or_else(|| PyValueError::new_err("writer is closed"))?;
            for i in 0..df.height() {
                let (Some(id), Some(seq)) = (ids.get(i), seqs.get(i)) else {
                    return Err(PyValueError::new_err(format!(
                        "row {i}: id and sequence must not be null"
                    )));
                };
                let qual = match quals {
                    Some(qc) => Some(
                        qc.get(i)
                            .ok_or_else(|| {
                                PyValueError::new_err(format!("row {i}: quality is null"))
                            })?
                            .as_bytes(),
                    ),
                    None => None,
                };
                let desc = descs.and_then(|c| c.get(i)).map(str::as_bytes);
                write_record(
                    w.as_mut(),
                    fastq,
                    line_width,
                    id.as_bytes(),
                    desc,
                    seq.as_bytes(),
                    qual,
                )
                .map_err(|e| {
                    if e.contains("length") || e.contains("missing") {
                        PyValueError::new_err(format!("row {i}: {e}"))
                    } else {
                        PyIOError::new_err(e)
                    }
                })?;
            }
            Ok(df.height())
        })?;
        *self.written.lock().expect("count lock") += n;
        Ok(n)
    }

    /// Total records written so far.
    #[getter]
    fn written(&self) -> usize {
        *self.written.lock().expect("count lock")
    }

    /// Flush and close (finishes the gzip stream). Safe to call twice.
    fn close(&self, py: Python<'_>) -> PyResult<()> {
        py.detach(|| {
            if let Some(mut w) = self.out.lock().expect("writer lock").take() {
                w.flush().map_err(|e| PyIOError::new_err(e.to_string()))?;
            }
            Ok(())
        })
    }

    fn __enter__(slf: Py<Self>) -> Py<Self> {
        slf
    }

    #[pyo3(signature = (*_args))]
    fn __exit__(&self, py: Python<'_>, _args: &Bound<'_, pyo3::types::PyTuple>) -> PyResult<bool> {
        self.close(py)?;
        Ok(false)
    }
}
