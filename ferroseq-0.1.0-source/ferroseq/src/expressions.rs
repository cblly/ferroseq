//! Polars expression plugins. Each `#[polars_expr]` function is exported from the shared library
//! and registered on the Python side (see `python/ferroseq/_expr.py`).
//!
//! Large columns are split into one slice per thread of Polars' own rayon pool, so the work runs
//! in parallel without oversubscribing the machine.

use ferroseq_core as core;
use polars::prelude::*;
use polars_core::runtime::RAYON as POOL;
use pyo3_polars::derive::polars_expr;
use rayon::prelude::*;
use serde::Deserialize;

/// Below this many rows the threading overhead is not worth it.
const PAR_THRESHOLD: usize = 20_000;

fn par_parts<O, G>(ca: &StringChunked, g: G) -> Vec<O>
where
    O: Send,
    G: Fn(&StringChunked) -> O + Send + Sync,
{
    let n = ca.len();
    let threads = POOL.current_num_threads().max(1);
    if n < PAR_THRESHOLD || threads == 1 {
        return vec![g(ca)];
    }
    let chunk = n.div_ceil(threads);
    POOL.install(|| {
        (0..threads)
            .into_par_iter()
            .filter_map(|i| {
                let off = i * chunk;
                (off < n).then(|| g(&ca.slice(off as i64, chunk.min(n - off))))
            })
            .collect()
    })
}

fn concat<T>(parts: Vec<ChunkedArray<T>>, name: &PlSmallStr) -> PolarsResult<Series>
where
    T: PolarsDataType,
    ChunkedArray<T>: IntoSeries,
{
    let mut it = parts.into_iter().map(IntoSeries::into_series);
    let mut out = it.next().expect("at least one part");
    for p in it {
        out.append(&p)?;
    }
    out.rename(name.clone());
    Ok(out)
}

fn map_f64(
    ca: &StringChunked,
    f: impl Fn(&[u8]) -> Option<f64> + Send + Sync,
) -> PolarsResult<Series> {
    let parts = par_parts(ca, |part| {
        part.iter()
            .map(|o| o.and_then(|s| f(s.as_bytes())))
            .collect::<Float64Chunked>()
    });
    concat(parts, ca.name())
}

fn map_u32(
    ca: &StringChunked,
    f: impl Fn(&[u8]) -> Option<u32> + Send + Sync,
) -> PolarsResult<Series> {
    let parts = par_parts(ca, |part| {
        part.iter()
            .map(|o| o.and_then(|s| f(s.as_bytes())))
            .collect::<UInt32Chunked>()
    });
    concat(parts, ca.name())
}

fn map_bool(ca: &StringChunked, f: impl Fn(&[u8]) -> bool + Send + Sync) -> PolarsResult<Series> {
    let parts = par_parts(ca, |part| {
        part.iter()
            .map(|o| o.map(|s| f(s.as_bytes())))
            .collect::<BooleanChunked>()
    });
    concat(parts, ca.name())
}

/// Map each string to a new string. `f` appends bytes to the output buffer.
///
/// Safety contract for `f`: it must only append bytes that keep the buffer valid UTF-8. All our
/// kernels either emit ASCII or copy non-ASCII bytes through unchanged and in order.
fn map_str(
    ca: &StringChunked,
    f: impl Fn(&str, &mut Vec<u8>) + Send + Sync,
) -> PolarsResult<Series> {
    let parts = par_parts(ca, |part| {
        part.apply_into_string_amortized(|s, buf| {
            // SAFETY: see function-level contract above.
            let v = unsafe { buf.as_mut_vec() };
            f(s, v);
        })
    });
    concat(parts, ca.name())
}

// ---------------------------------------------------------------------------------------------
// Composition

#[polars_expr(output_type=Float64)]
fn gc_content(inputs: &[Series]) -> PolarsResult<Series> {
    map_f64(inputs[0].str()?, core::gc_content)
}

#[polars_expr(output_type=Float64)]
fn gc_skew(inputs: &[Series]) -> PolarsResult<Series> {
    map_f64(inputs[0].str()?, core::gc_skew)
}

#[polars_expr(output_type=Float64)]
fn shannon_entropy(inputs: &[Series]) -> PolarsResult<Series> {
    map_f64(inputs[0].str()?, core::shannon_entropy)
}

#[derive(Deserialize)]
struct ValidKwargs {
    alphabet: String,
    iupac: bool,
    allow_gaps: bool,
}

#[polars_expr(output_type=Boolean)]
fn is_valid(inputs: &[Series], kwargs: ValidKwargs) -> PolarsResult<Series> {
    let Some(alpha) = core::Alphabet::parse(&kwargs.alphabet) else {
        polars_bail!(InvalidOperation: "unknown alphabet {:?}; expected 'dna', 'rna' or 'protein'", kwargs.alphabet)
    };
    map_bool(inputs[0].str()?, |s| {
        core::is_valid(s, alpha, kwargs.iupac, kwargs.allow_gaps)
    })
}

// ---------------------------------------------------------------------------------------------
// Transforms

#[derive(Deserialize)]
struct RnaKwargs {
    rna: bool,
}

#[polars_expr(output_type=String)]
fn reverse_complement(inputs: &[Series], kwargs: RnaKwargs) -> PolarsResult<Series> {
    let table = if kwargs.rna {
        &core::alphabet::COMPLEMENT_RNA
    } else {
        &core::alphabet::COMPLEMENT_DNA
    };
    map_str(inputs[0].str()?, |s, out| {
        if s.is_ascii() {
            core::reverse_complement_into(s.as_bytes(), kwargs.rna, out);
        } else {
            // Rare slow path: reverse by characters so multi-byte UTF-8 stays valid.
            let mut tmp = [0u8; 4];
            for ch in s.chars().rev() {
                if ch.is_ascii() {
                    out.push(table[ch as usize]);
                } else {
                    out.extend_from_slice(ch.encode_utf8(&mut tmp).as_bytes());
                }
            }
        }
    })
}

#[polars_expr(output_type=String)]
fn complement(inputs: &[Series], kwargs: RnaKwargs) -> PolarsResult<Series> {
    map_str(inputs[0].str()?, |s, out| {
        core::complement_into(s.as_bytes(), kwargs.rna, out)
    })
}

#[polars_expr(output_type=String)]
fn transcribe(inputs: &[Series]) -> PolarsResult<Series> {
    map_str(inputs[0].str()?, |s, out| {
        core::transcribe_into(s.as_bytes(), out)
    })
}

#[polars_expr(output_type=String)]
fn back_transcribe(inputs: &[Series]) -> PolarsResult<Series> {
    map_str(inputs[0].str()?, |s, out| {
        core::back_transcribe_into(s.as_bytes(), out)
    })
}

#[derive(Deserialize)]
struct TranslateKwargs {
    table: u8,
    to_stop: bool,
}

#[polars_expr(output_type=String)]
fn translate(inputs: &[Series], kwargs: TranslateKwargs) -> PolarsResult<Series> {
    let Some(aas) = core::table_aas(kwargs.table) else {
        polars_bail!(InvalidOperation: "{}", core::TranslateError::UnknownTable(kwargs.table))
    };
    map_str(inputs[0].str()?, |s, out| {
        core::translate_into(s.as_bytes(), aas, kwargs.to_stop, out)
    })
}

// ---------------------------------------------------------------------------------------------
// Motifs and k-mers

#[derive(Deserialize)]
struct MotifKwargs {
    motif: String,
    both_strands: bool,
    max_mismatches: usize,
}

fn compile(k: &MotifKwargs) -> PolarsResult<core::Motif> {
    core::Motif::with_mismatches(k.motif.as_bytes(), k.both_strands, k.max_mismatches)
        .map_err(|e| polars_err!(InvalidOperation: "{}", e))
}

#[polars_expr(output_type=UInt32)]
fn count_motif(inputs: &[Series], kwargs: MotifKwargs) -> PolarsResult<Series> {
    let m = compile(&kwargs)?;
    map_u32(inputs[0].str()?, |s| Some(m.count(s)))
}

#[polars_expr(output_type=Boolean)]
fn contains_motif(inputs: &[Series], kwargs: MotifKwargs) -> PolarsResult<Series> {
    let m = compile(&kwargs)?;
    map_bool(inputs[0].str()?, |s| m.find(s).is_some())
}

#[polars_expr(output_type=UInt32)]
fn find_motif(inputs: &[Series], kwargs: MotifKwargs) -> PolarsResult<Series> {
    let m = compile(&kwargs)?;
    map_u32(inputs[0].str()?, |s| m.find(s).map(|i| i as u32))
}

fn list_u32(fields: &[Field]) -> PolarsResult<Field> {
    Ok(Field::new(
        fields[0].name().clone(),
        DataType::List(Box::new(DataType::UInt32)),
    ))
}

fn list_str(fields: &[Field]) -> PolarsResult<Field> {
    Ok(Field::new(
        fields[0].name().clone(),
        DataType::List(Box::new(DataType::String)),
    ))
}

#[polars_expr(output_type_func=list_u32)]
fn motif_positions(inputs: &[Series], kwargs: MotifKwargs) -> PolarsResult<Series> {
    let m = compile(&kwargs)?;
    let ca = inputs[0].str()?;
    let parts = par_parts(ca, |part| {
        let mut b = ListPrimitiveChunkedBuilder::<UInt32Type>::new(
            part.name().clone(),
            part.len(),
            part.len(),
            DataType::UInt32,
        );
        for o in part.iter() {
            match o {
                Some(s) => b.append_slice(&m.positions(s.as_bytes())),
                None => b.append_null(),
            }
        }
        b.finish()
    });
    concat(parts, ca.name())
}

#[derive(Deserialize)]
struct KmerKwargs {
    k: usize,
    canonical: bool,
}

#[polars_expr(output_type_func=list_str)]
fn kmers(inputs: &[Series], kwargs: KmerKwargs) -> PolarsResult<Series> {
    polars_ensure!(kwargs.k > 0, InvalidOperation: "k must be >= 1");
    let ca = inputs[0].str()?;
    let parts = par_parts(ca, |part| {
        let mut b = ListStringChunkedBuilder::new(part.name().clone(), part.len(), part.len() * 4);
        let mut flat: Vec<u8> = Vec::new();
        let mut ends: Vec<usize> = Vec::new();
        for o in part.iter() {
            match o {
                // k-mers are byte windows, so they are only meaningful for ASCII sequences.
                Some(s) if s.is_ascii() => {
                    flat.clear();
                    ends.clear();
                    core::for_each_kmer(s.as_bytes(), kwargs.k, kwargs.canonical, |w| {
                        flat.extend_from_slice(w);
                        ends.push(flat.len());
                    });
                    let mut start = 0;
                    b.append_values_iter(ends.iter().map(|&e| {
                        // SAFETY: `flat` only contains bytes copied from an ASCII string or ASCII complements.
                        let piece = unsafe { std::str::from_utf8_unchecked(&flat[start..e]) };
                        start = e;
                        piece
                    }));
                }
                _ => b.append_null(),
            }
        }
        b.finish()
    });
    concat(parts, ca.name())
}

// ---------------------------------------------------------------------------------------------
// Pairwise distances (second argument may be a column or a broadcast literal)

#[polars_expr(output_type=UInt32)]
fn hamming(inputs: &[Series]) -> PolarsResult<Series> {
    let (a, b) = (inputs[0].str()?, inputs[1].str()?);
    let out: UInt32Chunked =
        arity::broadcast_binary_elementwise(a, b, |x: Option<&str>, y: Option<&str>| {
            match (x, y) {
                (Some(x), Some(y)) => core::hamming(x.as_bytes(), y.as_bytes()),
                _ => None,
            }
        });
    Ok(out.with_name(a.name().clone()).into_series())
}

#[polars_expr(output_type=UInt32)]
fn levenshtein(inputs: &[Series]) -> PolarsResult<Series> {
    let (a, b) = (inputs[0].str()?, inputs[1].str()?);
    let out: UInt32Chunked =
        arity::broadcast_binary_elementwise(a, b, |x: Option<&str>, y: Option<&str>| {
            match (x, y) {
                (Some(x), Some(y)) => Some(core::levenshtein(x.as_bytes(), y.as_bytes())),
                _ => None,
            }
        });
    Ok(out.with_name(a.name().clone()).into_series())
}

// ---------------------------------------------------------------------------------------------
// Quality strings

#[derive(Deserialize)]
struct QualKwargs {
    offset: u8,
}

#[polars_expr(output_type=Float64)]
fn mean_phred(inputs: &[Series], kwargs: QualKwargs) -> PolarsResult<Series> {
    map_f64(inputs[0].str()?, |q| core::mean_phred(q, kwargs.offset))
}

#[polars_expr(output_type=Float64)]
fn mean_error_phred(inputs: &[Series], kwargs: QualKwargs) -> PolarsResult<Series> {
    let t = core::error_table(kwargs.offset);
    map_f64(inputs[0].str()?, |q| core::mean_error_phred(q, &t))
}

#[polars_expr(output_type=Float64)]
fn expected_errors(inputs: &[Series], kwargs: QualKwargs) -> PolarsResult<Series> {
    let t = core::error_table(kwargs.offset);
    map_f64(inputs[0].str()?, |q| Some(core::expected_errors(q, &t)))
}

#[derive(Deserialize)]
struct TrimKwargs {
    offset: u8,
    threshold: i32,
}

#[polars_expr(output_type=UInt32)]
fn quality_trim_index(inputs: &[Series], kwargs: TrimKwargs) -> PolarsResult<Series> {
    map_u32(inputs[0].str()?, |q| {
        Some(core::quality_trim_index(q, kwargs.offset, kwargs.threshold) as u32)
    })
}

// ---------------------------------------------------------------------------------------------
// Counting (building blocks for summary statistics)

#[derive(Deserialize)]
struct CountKwargs {
    letters: String,
}

#[polars_expr(output_type=UInt32)]
fn count_bases(inputs: &[Series], kwargs: CountKwargs) -> PolarsResult<Series> {
    let set = core::byte_set(kwargs.letters.as_bytes());
    map_u32(inputs[0].str()?, |s| Some(core::count_bytes(s, &set)))
}

#[derive(Deserialize)]
struct AtLeastKwargs {
    offset: u8,
    min_q: u8,
}

#[polars_expr(output_type=UInt32)]
fn count_quality_at_least(inputs: &[Series], kwargs: AtLeastKwargs) -> PolarsResult<Series> {
    map_u32(inputs[0].str()?, |q| {
        Some(core::count_at_least(q, kwargs.offset, kwargs.min_q))
    })
}
