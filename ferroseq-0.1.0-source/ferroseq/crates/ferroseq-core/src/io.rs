//! Streaming FASTA/FASTQ reading (plain or gzip, detected automatically) via `needletail`.

use std::path::Path;

pub use needletail::errors::{ParseError, ParseErrorKind};

/// A borrowed view of one FASTA/FASTQ record.
pub struct RecordRef<'a> {
    /// Header up to the first whitespace.
    pub id: &'a [u8],
    /// Rest of the header after the first whitespace, if any.
    pub description: Option<&'a [u8]>,
    /// Sequence with line breaks removed.
    pub seq: &'a [u8],
    /// Quality string for FASTQ, `None` for FASTA.
    pub qual: Option<&'a [u8]>,
}

/// Split a header line into (id, description).
pub fn split_header(header: &[u8]) -> (&[u8], Option<&[u8]>) {
    match header.iter().position(|b| b.is_ascii_whitespace()) {
        Some(i) => {
            let rest = header[i..].trim_ascii();
            (&header[..i], (!rest.is_empty()).then_some(rest))
        }
        None => (header, None),
    }
}

fn drive<E, F>(mut reader: Box<dyn needletail::FastxReader>, mut f: F) -> Result<(), E>
where
    E: From<ParseError>,
    F: FnMut(RecordRef<'_>) -> Result<(), E>,
{
    while let Some(record) = reader.next() {
        let rec = record?;
        let (id, description) = split_header(rec.id());
        let seq = rec.seq();
        f(RecordRef {
            id,
            description,
            seq: &seq,
            qual: rec.qual(),
        })?;
    }
    Ok(())
}

/// Call `f` for every record of a FASTA or FASTQ file (optionally gzip-compressed).
pub fn for_each_record<P, E, F>(path: P, f: F) -> Result<(), E>
where
    P: AsRef<Path>,
    E: From<ParseError>,
    F: FnMut(RecordRef<'_>) -> Result<(), E>,
{
    drive(needletail::parse_fastx_file(path)?, f)
}

/// Same as [`for_each_record`] for any reader (e.g. bytes already in memory).
pub fn for_each_record_reader<R, E, F>(reader: R, f: F) -> Result<(), E>
where
    R: std::io::Read + Send + 'static,
    E: From<ParseError>,
    F: FnMut(RecordRef<'_>) -> Result<(), E>,
{
    drive(needletail::parse_fastx_reader(reader)?, f)
}

/// A pull-based FASTA/FASTQ reader for batched processing (e.g. streaming into DataFrames).
pub struct FastxStream {
    reader: Box<dyn needletail::FastxReader>,
}

fn empty_to_none<T>(r: Result<T, ParseError>) -> Result<Option<T>, ParseError> {
    match r {
        Ok(v) => Ok(Some(v)),
        Err(e) if e.kind == ParseErrorKind::EmptyFile => Ok(None),
        Err(e) => Err(e),
    }
}

impl FastxStream {
    /// Open a file (plain or gzip). Returns `Ok(None)` for an empty input.
    pub fn open_path<P: AsRef<Path>>(path: P) -> Result<Option<Self>, ParseError> {
        Ok(empty_to_none(needletail::parse_fastx_file(path))?.map(|reader| Self { reader }))
    }

    /// Open any reader (stdin, bytes in memory, ...). Returns `Ok(None)` for an empty input.
    pub fn open_reader<R: std::io::Read + Send + 'static>(
        r: R,
    ) -> Result<Option<Self>, ParseError> {
        Ok(empty_to_none(needletail::parse_fastx_reader(r))?.map(|reader| Self { reader }))
    }

    /// Read up to `max` records, calling `f` for each. Returns how many were read (0 at end of input).
    pub fn read_batch<E, F>(&mut self, max: usize, mut f: F) -> Result<usize, E>
    where
        E: From<ParseError>,
        F: FnMut(RecordRef<'_>) -> Result<(), E>,
    {
        let mut n = 0;
        while n < max {
            let Some(record) = self.reader.next() else {
                break;
            };
            let rec = record?;
            let (id, description) = split_header(rec.id());
            let seq = rec.seq();
            f(RecordRef {
                id,
                description,
                seq: &seq,
                qual: rec.qual(),
            })?;
            n += 1;
        }
        Ok(n)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn stream_batches() {
        let fa = b">a\nAC\n>b\nGG\n>c\nTT\n".to_vec();
        let mut st = FastxStream::open_reader(std::io::Cursor::new(fa))
            .unwrap()
            .unwrap();
        let mut ids = Vec::new();
        let n = st
            .read_batch::<ParseError, _>(2, |r| {
                ids.push(r.id.to_vec());
                Ok(())
            })
            .unwrap();
        assert_eq!(n, 2);
        let n = st
            .read_batch::<ParseError, _>(2, |r| {
                ids.push(r.id.to_vec());
                Ok(())
            })
            .unwrap();
        assert_eq!(n, 1);
        assert_eq!(st.read_batch::<ParseError, _>(2, |_| Ok(())).unwrap(), 0);
        assert_eq!(ids, vec![b"a".to_vec(), b"b".to_vec(), b"c".to_vec()]);
        assert!(FastxStream::open_reader(std::io::Cursor::new(Vec::new()))
            .unwrap()
            .is_none());
    }

    #[test]
    fn header() {
        assert_eq!(
            split_header(b"r1 some desc"),
            (&b"r1"[..], Some(&b"some desc"[..]))
        );
        assert_eq!(split_header(b"r1"), (&b"r1"[..], None));
        assert_eq!(split_header(b"r1   "), (&b"r1"[..], None));
    }

    #[test]
    fn reads_fasta_and_fastq() {
        let fa = b">a one\nACG\nTT\n>b\nGG\n".to_vec();
        let mut got = Vec::new();
        for_each_record_reader::<_, ParseError, _>(std::io::Cursor::new(fa), |r| {
            got.push((
                r.id.to_vec(),
                r.description.map(<[u8]>::to_vec),
                r.seq.to_vec(),
                r.qual.is_some(),
            ));
            Ok(())
        })
        .unwrap();
        assert_eq!(
            got[0],
            (
                b"a".to_vec(),
                Some(b"one".to_vec()),
                b"ACGTT".to_vec(),
                false
            )
        );
        assert_eq!(got[1].2, b"GG".to_vec());

        let fq = b"@r1\nACGT\n+\nIIII\n".to_vec();
        let mut n = 0;
        for_each_record_reader::<_, ParseError, _>(std::io::Cursor::new(fq), |r| {
            assert_eq!(r.qual, Some(&b"IIII"[..]));
            n += 1;
            Ok(())
        })
        .unwrap();
        assert_eq!(n, 1);
    }
}
