//! FASTQ reader for plain or gzip files.

use flate2::read::MultiGzDecoder;
use nao_dedup::ont::validate_quality;
use std::fs::File;
use std::io::{self, BufRead, BufReader, Read, Write};
use std::path::Path;

/// One FASTQ record. Lines are stored without their line endings and written
/// back with `\n`.
#[derive(Default)]
struct FastqRecord {
    header: Vec<u8>,
    sequence: Vec<u8>,
    plus: Vec<u8>,
    quality: Vec<u8>,
}

/// Reads records one at a time, reusing one record's buffers. After
/// `next_record` returns true, `id`, `seq` and `qual` describe the current
/// record.
pub struct RecordReader {
    reader: Box<dyn BufRead>,
    record: FastqRecord,
    records_read: usize,
    /// Whether to validate quality bytes (skipped when rereading input
    /// that was already validated).
    pub check_quality: bool,
}

impl RecordReader {
    /// Read the next record; returns false at end of input. Errors name the
    /// (1-based) record that failed.
    pub fn next_record(&mut self) -> io::Result<bool> {
        let result = read_fastq_record(&mut self.reader, &mut self.record);
        let result = result.and_then(|more| {
            if more && self.check_quality && !validate_quality(self.qual()) {
                return Err(invalid("quality bytes must be valid Phred+33 (33..=126)"));
            }
            Ok(more)
        });
        let result = result.map_err(|e| {
            let n = self.records_read + 1;
            io::Error::new(e.kind(), format!("FASTQ record {n}: {e}"))
        });
        if let Ok(true) = result {
            self.records_read += 1;
        }
        result
    }

    /// Read ID: the header up to the first whitespace, without `@`.
    pub fn id(&self) -> &[u8] {
        let name = &self.record.header[1..];
        let end = name
            .iter()
            .position(u8::is_ascii_whitespace)
            .unwrap_or(name.len());
        &name[..end]
    }

    pub fn seq(&self) -> &[u8] {
        &self.record.sequence
    }

    pub fn qual(&self) -> &[u8] {
        &self.record.quality
    }

    /// Write the current record as read, ending lines with `\n`.
    pub fn write_record(&self, out: &mut dyn Write) -> io::Result<()> {
        let r = &self.record;
        for line in [&r.header, &r.sequence, &r.plus, &r.quality] {
            out.write_all(line)?;
            out.write_all(b"\n")?;
        }
        Ok(())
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

/// Open a FASTQ file, detecting gzip by its magic bytes.
pub fn open_input(path: &Path) -> io::Result<RecordReader> {
    let file = File::open(path).map_err(|e| with_path(e, path))?;
    record_reader(file).map_err(|e| with_path(e, path))
}

fn record_reader(mut source: impl Read + 'static) -> io::Result<RecordReader> {
    let mut prefix = Vec::with_capacity(2);
    source.by_ref().take(2).read_to_end(&mut prefix)?;
    let gzipped = prefix == [0x1f, 0x8b];
    let source = io::Cursor::new(prefix).chain(source);
    let reader: Box<dyn BufRead> = if gzipped {
        Box::new(BufReader::new(MultiGzDecoder::new(source)))
    } else {
        Box::new(BufReader::new(source))
    };
    Ok(RecordReader {
        reader,
        record: FastqRecord::default(),
        records_read: 0,
        check_quality: true,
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
            let mut reader = record_reader(ShortReads(io::Cursor::new(bytes))).unwrap();
            assert!(reader.next_record().unwrap());
            assert_eq!(reader.seq(), b"ACGT");
            assert_eq!(reader.qual(), b"IJIJ");
            assert!(!reader.next_record().unwrap());
        }
        assert!(!record_reader(io::empty()).unwrap().next_record().unwrap());
        let error = record_reader(io::Cursor::new(b"@"))
            .unwrap()
            .next_record()
            .unwrap_err();
        assert_eq!(error.kind(), io::ErrorKind::UnexpectedEof);
    }
}
