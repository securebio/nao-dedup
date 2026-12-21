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
