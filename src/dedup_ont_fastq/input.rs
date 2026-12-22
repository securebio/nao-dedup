//! Input readers: FASTQ records or rows of a TSV with sequence and quality
//! columns, from plain or gzip files or stdin.

use flate2::read::MultiGzDecoder;
use nao_dedup::ont::validate_quality;
use std::fs::File;
use std::io::{self, BufRead, BufReader, Read, Write};
use std::ops::Range;
use std::path::Path;

/// TSV column names for the read ID, sequence and quality.
#[derive(Clone, Debug)]
pub struct TsvColumns {
    pub id: String,
    pub seq: String,
    pub qual: String,
}

/// One FASTQ record. Lines are stored without their line endings and written
/// back with `\n`.
#[derive(Default)]
struct FastqRecord {
    header: Vec<u8>,
    sequence: Vec<u8>,
    plus: Vec<u8>,
    quality: Vec<u8>,
}

/// One TSV row, without its line ending, and the byte ranges of the columns
/// we use.
#[derive(Default)]
struct TsvRow {
    line: Vec<u8>,
    id: Range<usize>,
    seq: Range<usize>,
    qual: Range<usize>,
}

/// Column positions found in a TSV header.
struct TsvLayout {
    header: Vec<u8>,
    /// Number of header fields. Every row must have exactly this many, so
    /// the annotation columns appended to the output line up with the
    /// header's.
    fields: usize,
    id: usize,
    seq: usize,
    qual: usize,
}

enum Format {
    Fastq(FastqRecord),
    Tsv(TsvLayout, TsvRow),
}

/// Reads records one at a time, reusing one record's buffers. After
/// `next_record` returns true, `id`, `seq` and `qual` describe the current
/// record.
pub struct RecordReader {
    reader: Box<dyn BufRead>,
    format: Format,
    records_read: usize,
    /// Whether to validate quality bytes (skipped when rereading input
    /// that was already validated).
    pub check_quality: bool,
}

impl RecordReader {
    /// Read the next record; returns false at end of input. Errors name the
    /// (1-based) record that failed.
    pub fn next_record(&mut self) -> io::Result<bool> {
        let result = match &mut self.format {
            Format::Fastq(record) => read_fastq_record(&mut self.reader, record),
            Format::Tsv(layout, row) => read_tsv_row(&mut self.reader, layout, row),
        };
        let result = result.and_then(|more| {
            if more && self.check_quality && !validate_quality(self.qual()) {
                return Err(invalid("quality bytes must be valid Phred+33 (33..=126)"));
            }
            Ok(more)
        });
        let result = result.map_err(|e| {
            let (kind, n) = match self.format {
                Format::Fastq(_) => ("FASTQ record", self.records_read + 1),
                // Data rows start on line 2.
                Format::Tsv(..) => ("TSV line", self.records_read + 2),
            };
            io::Error::new(e.kind(), format!("{kind} {n}: {e}"))
        });
        if let Ok(true) = result {
            self.records_read += 1;
        }
        result
    }

    /// Read ID: the FASTQ header up to the first whitespace (without `@`),
    /// or the TSV ID column.
    pub fn id(&self) -> &[u8] {
        match &self.format {
            Format::Fastq(r) => {
                let name = &r.header[1..];
                let end = name
                    .iter()
                    .position(u8::is_ascii_whitespace)
                    .unwrap_or(name.len());
                &name[..end]
            }
            Format::Tsv(_, row) => &row.line[row.id.clone()],
        }
    }

    pub fn seq(&self) -> &[u8] {
        match &self.format {
            Format::Fastq(r) => &r.sequence,
            Format::Tsv(_, row) => &row.line[row.seq.clone()],
        }
    }

    pub fn qual(&self) -> &[u8] {
        match &self.format {
            Format::Fastq(r) => &r.quality,
            Format::Tsv(_, row) => &row.line[row.qual.clone()],
        }
    }

    /// The TSV header line, or None for FASTQ.
    pub fn tsv_header(&self) -> Option<&[u8]> {
        match &self.format {
            Format::Fastq(_) => None,
            Format::Tsv(layout, _) => Some(&layout.header),
        }
    }

    /// Write the current record as read, ending lines with `\n`. TSV rows
    /// get `extra` appended (including its leading tab).
    pub fn write_record(&self, out: &mut dyn Write, extra: &[u8]) -> io::Result<()> {
        match &self.format {
            Format::Fastq(r) => {
                for line in [&r.header, &r.sequence, &r.plus, &r.quality] {
                    out.write_all(line)?;
                    out.write_all(b"\n")?;
                }
                Ok(())
            }
            Format::Tsv(_, row) => {
                out.write_all(&row.line)?;
                out.write_all(extra)?;
                out.write_all(b"\n")
            }
        }
    }
}

fn read_fastq_record(reader: &mut impl BufRead, record: &mut FastqRecord) -> io::Result<bool> {
    if !read_line(reader, &mut record.header)? {
        return Ok(false);
    }
    if !record.header.starts_with(b"@") {
        return Err(invalid("FASTQ header must start with '@'"));
    }
    let complete = read_line(reader, &mut record.sequence)?
        && read_line(reader, &mut record.plus)?
        && read_line(reader, &mut record.quality)?;
    if !complete {
        return Err(io::Error::new(
            io::ErrorKind::UnexpectedEof,
            "incomplete FASTQ record",
        ));
    }
    if !record.plus.starts_with(b"+") {
        return Err(invalid("FASTQ separator line must start with '+'"));
    }
    if record.sequence.len() != record.quality.len() {
        return Err(invalid("FASTQ sequence and quality lengths differ"));
    }
    Ok(true)
}

fn read_tsv_row(
    reader: &mut impl BufRead,
    layout: &TsvLayout,
    row: &mut TsvRow,
) -> io::Result<bool> {
    if !read_line(reader, &mut row.line)? {
        return Ok(false);
    }
    let mut fields = 0;
    let mut start = 0;
    for (i, field) in row.line.split(|&b| b == b'\t').enumerate() {
        fields += 1;
        let range = start..start + field.len();
        start = range.end + 1;
        if i == layout.id {
            row.id = range.clone();
        }
        if i == layout.seq {
            row.seq = range.clone();
        }
        if i == layout.qual {
            row.qual = range;
        }
    }
    if fields != layout.fields {
        return Err(invalid(&format!(
            "expected {} tab-separated fields as in the header, got {fields}",
            layout.fields
        )));
    }
    // An empty quality uses the assumed error rate; otherwise lengths must agree.
    if row.qual.is_empty() || row.seq.len() == row.qual.len() {
        Ok(true)
    } else {
        Err(invalid("sequence and quality lengths differ"))
    }
}

pub fn invalid(message: &str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message.to_string())
}

/// Read one line without its line ending; returns false at end of input.
fn read_line(reader: &mut impl BufRead, line: &mut Vec<u8>) -> io::Result<bool> {
    line.clear();
    if reader.read_until(b'\n', line)? == 0 {
        return Ok(false);
    }
    while matches!(line.last(), Some(b'\n' | b'\r')) {
        line.pop();
    }
    Ok(true)
}

/// Open FASTQ, or TSV when `tsv` names its columns, from a file or stdin
/// (`-`), detecting gzip by its magic bytes.
pub fn open_input(path: &Path, tsv: Option<&TsvColumns>) -> io::Result<RecordReader> {
    let source: Box<dyn Read> = if path == Path::new("-") {
        Box::new(io::stdin())
    } else {
        Box::new(File::open(path).map_err(|e| with_path(e, path))?)
    };
    record_reader(source, tsv).map_err(|e| with_path(e, path))
}

pub fn record_reader(
    mut source: impl Read + 'static,
    tsv: Option<&TsvColumns>,
) -> io::Result<RecordReader> {
    let mut prefix = Vec::with_capacity(2);
    source.by_ref().take(2).read_to_end(&mut prefix)?;
    let gzipped = prefix == [0x1f, 0x8b];
    let source = io::Cursor::new(prefix).chain(source);
    let mut reader: Box<dyn BufRead> = if gzipped {
        Box::new(BufReader::new(MultiGzDecoder::new(source)))
    } else {
        Box::new(BufReader::new(source))
    };
    let format = match tsv {
        None => Format::Fastq(FastqRecord::default()),
        Some(columns) => Format::Tsv(read_tsv_header(&mut reader, columns)?, TsvRow::default()),
    };
    Ok(RecordReader {
        reader,
        format,
        records_read: 0,
        check_quality: true,
    })
}

fn read_tsv_header(reader: &mut impl BufRead, columns: &TsvColumns) -> io::Result<TsvLayout> {
    let mut header = Vec::new();
    if !read_line(reader, &mut header)? {
        return Err(invalid("TSV input is empty (expected a header line)"));
    }
    let names: Vec<&[u8]> = header.split(|&b| b == b'\t').collect();
    // One column must not serve two roles (say, qualities read from the
    // sequence column, whose letters are valid Phred+33).
    let roles = [
        ("--id-column", &columns.id),
        ("--seq-column", &columns.seq),
        ("--qual-column", &columns.qual),
    ];
    for (i, (flag, name)) in roles.iter().enumerate() {
        if let Some((other, _)) = roles[..i].iter().find(|(_, n)| n == name) {
            return Err(invalid(&format!(
                "{other} and {flag} both name column '{name}'"
            )));
        }
    }
    let find = |name: &str| {
        let mut matches = names
            .iter()
            .enumerate()
            .filter(|&(_, &n)| n == name.as_bytes());
        let (position, _) = matches
            .next()
            .ok_or_else(|| invalid(&format!("TSV header is missing column '{name}'")))?;
        if matches.next().is_some() {
            return Err(invalid(&format!(
                "TSV header has more than one column named '{name}'"
            )));
        }
        Ok(position)
    };
    let (id, seq, qual) = (
        find(&columns.id)?,
        find(&columns.seq)?,
        find(&columns.qual)?,
    );
    Ok(TsvLayout {
        fields: names.len(),
        header,
        id,
        seq,
        qual,
    })
}

/// Add the file path to an I/O error's message.
pub fn with_path(e: io::Error, path: &Path) -> io::Error {
    io::Error::new(e.kind(), format!("{}: {e}", path.display()))
}

#[cfg(test)]
mod tests {
    use super::*;
    use flate2::Compression;
    use flate2::write::GzEncoder;

    struct ShortReads(io::Cursor<Vec<u8>>);

    impl Read for ShortReads {
        fn read(&mut self, buffer: &mut [u8]) -> io::Result<usize> {
            let len = buffer.len().min(1);
            self.0.read(&mut buffer[..len])
        }
    }

    #[test]
    fn gzip_detection_handles_short_reads_and_preserves_the_prefix() {
        let input = b"@r0\nACGT\n+\nIJIJ\n";
        let mut encoder = GzEncoder::new(Vec::new(), Compression::default());
        encoder.write_all(input).unwrap();
        for bytes in [input.to_vec(), encoder.finish().unwrap()] {
            let mut reader = record_reader(ShortReads(io::Cursor::new(bytes)), None).unwrap();
            assert!(reader.next_record().unwrap());
            assert_eq!(reader.seq(), b"ACGT");
            assert_eq!(reader.qual(), b"IJIJ");
            assert!(!reader.next_record().unwrap());
        }
        assert!(
            !record_reader(io::empty(), None)
                .unwrap()
                .next_record()
                .unwrap()
        );
        let error = record_reader(io::Cursor::new(b"@"), None)
            .unwrap()
            .next_record()
            .unwrap_err();
        assert_eq!(error.kind(), io::ErrorKind::UnexpectedEof);
    }

    fn columns() -> TsvColumns {
        TsvColumns {
            id: "seq_id".into(),
            seq: "query_seq".into(),
            qual: "query_qual".into(),
        }
    }

    #[test]
    fn tsv_rows_expose_named_columns_in_any_order() {
        let input = b"query_qual\tother\tseq_id\tquery_seq\r\nIJ\tx\tr0\tAC\r\n\t\tr1\tGT\n";
        let mut reader = record_reader(io::Cursor::new(input.to_vec()), Some(&columns())).unwrap();
        assert_eq!(
            reader.tsv_header().unwrap(),
            b"query_qual\tother\tseq_id\tquery_seq"
        );
        assert!(reader.next_record().unwrap());
        assert_eq!(
            (reader.id(), reader.seq(), reader.qual()),
            (&b"r0"[..], &b"AC"[..], &b"IJ"[..])
        );
        let mut out = Vec::new();
        reader.write_record(&mut out, b"\tE").unwrap();
        assert_eq!(out, b"IJ\tx\tr0\tAC\tE\n");
        // An empty quality is allowed.
        assert!(reader.next_record().unwrap());
        assert_eq!(
            (reader.id(), reader.seq(), reader.qual()),
            (&b"r1"[..], &b"GT"[..], &b""[..])
        );
        assert!(!reader.next_record().unwrap());
    }

    #[test]
    fn tsv_errors_name_the_line_or_column() {
        let read = |input: &[u8]| {
            let mut reader = record_reader(io::Cursor::new(input.to_vec()), Some(&columns()))?;
            while reader.next_record()? {}
            Ok::<_, io::Error>(())
        };
        let message = |input: &[u8]| read(input).unwrap_err().to_string();
        assert!(message(b"").contains("expected a header"));
        assert!(message(b"seq_id\tquery_seq\n").contains("missing column 'query_qual'"));
        // A repeated name is ambiguous, whichever copy holds the reads.
        assert_eq!(
            message(b"seq_id\tquery_seq\tquery_qual\tquery_seq\n"),
            "TSV header has more than one column named 'query_seq'"
        );
        // Columns not read may repeat.
        assert!(read(b"seq_id\tquery_seq\tquery_qual\tx\tx\n").is_ok());
        let header = b"seq_id\tquery_seq\tquery_qual\n";
        assert!(
            message(&[&header[..], b"r0\tACG\n"].concat())
                .starts_with("TSV line 2: expected 3 tab-separated fields as in the header, got 2")
        );
        // Extra fields would misalign the appended annotation columns too,
        // even after the selected columns.
        assert!(
            message(&[&header[..], b"r0\tA\tI\nr1\tA\tI\textra\n"].concat())
                .starts_with("TSV line 3: expected 3 tab-separated fields as in the header, got 4")
        );
        assert!(
            message(&[&header[..], b"r0\tA\tI\nr1\tACG\tII\n"].concat())
                .starts_with("TSV line 3: sequence and quality")
        );
        assert!(message(&[&header[..], b"r0\tA\t\x1f\n"].concat()).contains("Phred+33"));
    }

    #[test]
    fn tsv_roles_need_distinct_columns() {
        let input = b"seq_id\tquery_seq\tquery_qual\n";
        let error = |columns: TsvColumns| {
            record_reader(io::Cursor::new(input.to_vec()), Some(&columns))
                .err()
                .unwrap()
                .to_string()
        };
        assert_eq!(
            error(TsvColumns {
                qual: "query_seq".into(),
                ..columns()
            }),
            "--seq-column and --qual-column both name column 'query_seq'"
        );
        assert_eq!(
            error(TsvColumns {
                seq: "seq_id".into(),
                ..columns()
            }),
            "--id-column and --seq-column both name column 'seq_id'"
        );
    }
}
