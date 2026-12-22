//! Per-comparison diagnostics, compiled only with the `debug-log` feature.
//!
//! Each line of the log is one event, as TSV with a header:
//!
//! - `read_idx`, `leader_idx`: 0-based input positions of the read and of the
//!   leader it was compared with (`NA` for `new_cluster` events).
//! - `strand`: `same` or `opposite`, the orientation tried (`NA` for
//!   `new_cluster`).
//! - `read_len`, `leader_len`: sequence lengths.
//! - `result`: `match`, the rejecting stage (see `Rejection::stage`), or
//!   `new_cluster` when the read matched no candidate and became a leader.
//! - `detail`: `key=value` pairs separated by `;` with the numbers behind the
//!   decision.

use super::compare::{EndRejection, Rejection};
use std::io::{self, Write};

pub(crate) struct DebugLog {
    out: Box<dyn Write>,
    /// The first write error; later events are dropped.
    error: Option<io::Error>,
}

/// Outcome of one comparison, as logged.
pub(crate) type Outcome = Result<(usize, usize), Rejection>;

impl DebugLog {
    pub fn new(out: Box<dyn Write>) -> Self {
        let mut log = Self { out, error: None };
        log.write(format_args!(
            "read_idx\tleader_idx\tstrand\tread_len\tleader_len\tresult\tdetail\n"
        ));
        log
    }

    fn write(&mut self, args: std::fmt::Arguments) {
        if self.error.is_none()
            && let Err(e) = self.out.write_fmt(args)
        {
            self.error = Some(e);
        }
    }

    /// Log one comparison. A match carries (edit distance, pair budget).
    pub fn comparison(
        &mut self,
        read_idx: u32,
        leader_idx: u32,
        reverse: bool,
        lens: (usize, usize),
        outcome: &Outcome,
    ) {
        let (read_len, leader_len) = lens;
        let strand = if reverse { "opposite" } else { "same" };
        let length_diff = read_len.abs_diff(leader_len);
        let (result, detail) = match outcome {
            Ok((distance, budget)) => ("match", format!("distance={distance};budget={budget}")),
            Err(rejection) => (
                rejection.stage(),
                match rejection {
                    Rejection::LengthCap { cap } => format!("length_diff={length_diff};cap={cap}"),
                    Rejection::Endpoint { reason, .. } => match reason {
                        EndRejection::TooManyErrors => String::new(),
                        EndRejection::Displaced {
                            cost,
                            displaced_cost,
                        } => format!("cost={cost};displaced_cost={displaced_cost}"),
                    },
                    Rejection::NoBudget => String::new(),
                    Rejection::LengthBudget { budget } => {
                        format!("length_diff={length_diff};budget={budget}")
                    }
                    Rejection::EditDistance { budget } => format!("budget={budget}"),
                },
            ),
        };
        self.write(format_args!(
            "{read_idx}\t{leader_idx}\t{strand}\t{read_len}\t{leader_len}\t{result}\t{detail}\n"
        ));
    }

    /// Log a read that matched no candidate and became a new leader.
    pub fn new_cluster(
        &mut self,
        read_idx: u32,
        read_len: usize,
        compared: usize,
        seeds: (usize, usize),
    ) {
        let (start, end) = seeds;
        self.write(format_args!(
            "{read_idx}\tNA\tNA\t{read_len}\tNA\tnew_cluster\tcandidates={compared};start_seeds={start};end_seeds={end}\n"
        ));
    }

    /// Flush the log and report the first write error, if any.
    pub fn finish(mut self) -> io::Result<()> {
        match self.error.take() {
            Some(e) => Err(e),
            None => self.out.flush(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::cell::RefCell;
    use std::rc::Rc;

    type Shared<T> = Rc<RefCell<T>>;

    /// Fails every write after the first `ok_writes`, numbering its errors,
    /// and optionally fails flushes. Shares the bytes and calls it saw.
    struct Faulty {
        ok_writes: usize,
        fail_flush: bool,
        writes: Shared<usize>,
        bytes: Shared<Vec<u8>>,
    }

    impl Write for Faulty {
        fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
            let mut writes = self.writes.borrow_mut();
            *writes += 1;
            if *writes > self.ok_writes {
                return Err(io::Error::other(format!("write {writes} failed")));
            }
            self.bytes.borrow_mut().extend_from_slice(buf);
            Ok(buf.len())
        }

        fn flush(&mut self) -> io::Result<()> {
            if self.fail_flush {
                Err(io::Error::other("flush failed"))
            } else {
                Ok(())
            }
        }
    }

    fn log(ok_writes: usize, fail_flush: bool) -> (DebugLog, Shared<usize>, Shared<Vec<u8>>) {
        let (writes, bytes) = (Rc::default(), Rc::default());
        let out = Faulty {
            ok_writes,
            fail_flush,
            writes: Rc::clone(&writes),
            bytes: Rc::clone(&bytes),
        };
        (DebugLog::new(Box::new(out)), writes, bytes)
    }

    fn events(log: &mut DebugLog) {
        log.comparison(1, 0, false, (100, 100), &Ok((2, 5)));
        log.comparison(2, 0, true, (100, 90), &Err(Rejection::LengthCap { cap: 4 }));
        log.new_cluster(2, 90, 1, (8, 8));
    }

    #[test]
    fn first_write_error_is_reported_and_later_events_dropped() {
        // The header succeeds and the first event fails.
        let (mut log, writes, bytes) = log(1, false);
        events(&mut log);
        let failed_at = *writes.borrow();
        events(&mut log);
        // No write is attempted after the first error.
        assert_eq!(*writes.borrow(), failed_at);
        assert_eq!(
            log.finish().unwrap_err().to_string(),
            format!("write {failed_at} failed")
        );
        assert!(
            String::from_utf8(bytes.take())
                .unwrap()
                .starts_with("read_idx\t")
        );
    }

    #[test]
    fn flush_error_is_reported() {
        let (mut log, _, bytes) = log(usize::MAX, true);
        events(&mut log);
        assert_eq!(log.finish().unwrap_err().to_string(), "flush failed");
        let text = String::from_utf8(bytes.take()).unwrap();
        assert_eq!(text.lines().count(), 4);
        assert!(
            text.contains("\tlength_cap\tlength_diff=10;cap=4\n"),
            "{text}"
        );
    }

    #[test]
    fn successful_log_finishes_cleanly() {
        let (mut log, _, _) = log(usize::MAX, false);
        events(&mut log);
        assert!(log.finish().is_ok());
    }
}
