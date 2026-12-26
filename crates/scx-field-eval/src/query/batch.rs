// Written for solidcorex. Apache-2.0.
//! Ordered, metered batches that retain local uncertainty.
use super::{
    Answer, Budget, Error, Evaluator, Point3, QueryError, Scratch, Stop, Vec3, answer, gradient,
};
use crate::{MAX_BATCH, Value, completed};
use scx_num::error::ErrorKind;
use std::fmt;

/// A finite field value and its spatial derivative in the parent frame.
/// A crease may have a well-defined value without a unique derivative.
#[derive(Debug, Copy, Clone, PartialEq)]
pub struct Sample {
    /// The scalar expression, which need not be a distance.
    pub value: f64,
    /// The derivative, or the origin of the selected ambiguity.
    pub gradient: Answer<Vec3>,
}

/// Failure of an entire typed batch. No prefix of samples is returned.
#[derive(Debug, Copy, Clone, PartialEq, Eq)]
pub struct BatchQueryError {
    /// Zero-based input index. None for request-wide failures such as binding.
    pub point: Option<usize>,
    /// Field failure with the source node when known.
    pub error: QueryError,
}

impl BatchQueryError {
    /// Actionable kernel classification.
    #[must_use]
    pub const fn kind(self) -> ErrorKind {
        self.error.kind()
    }

    fn request(cause: Error) -> Self {
        Self {
            point: None,
            error: QueryError { node: None, cause },
        }
    }
}

impl fmt::Display for BatchQueryError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if let Some(i) = self.point {
            write!(f, "at point {i}, ")?;
        }
        self.error.fmt(f)
    }
}

impl std::error::Error for BatchQueryError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        Some(&self.error)
    }
}

impl Evaluator<'_> {
    /// Evaluate up to 1,048,576 points in order with a shared work counter.
    /// Each numerical uncertainty becomes an [`Answer::Undecided`]. Any other
    /// point failure discards the whole result and identifies the input index.
    ///
    /// Each point costs one tape plus the provider work it reaches, as in
    /// [`Self::value_at`]. The first admitted point also resolves each external
    /// instruction once for the batch. These lookups take time but add no
    /// budget units. An empty batch with externals charges one tape to check
    /// revisions. The provider must lend immutable snapshots for the duration
    /// of the batch. Any binding failure aborts the request.
    pub fn values_at(
        &self,
        points: &[Point3],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Answer<f64>>, BatchQueryError> {
        self.query_batch(points, budget, stop, false, |v| Ok(v.v))
    }

    /// Collect values and spatial gradients in one tape traversal per point.
    /// Uses [`Self::values_at`] admission and binding, with provider charges
    /// as in [`Self::gradient_at`]. A singular value leaves the point undecided.
    /// An ambiguous derivative keeps its scalar value. An unsupported selected
    /// derivative fails the batch. Use [`Self::values_at`] for scalar-only fields.
    pub fn samples_at(
        &self,
        points: &[Point3],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Vec<Answer<Sample>>, BatchQueryError> {
        self.query_batch(points, budget, stop, true, |v| {
            Ok(Sample {
                value: v.v,
                gradient: gradient(v)?,
            })
        })
    }

    fn query_batch<T>(
        &self,
        points: &[Point3],
        budget: &mut Budget,
        stop: &Stop,
        gradients: bool,
        read: impl Fn(Value) -> Result<T, QueryError>,
    ) -> Result<Vec<Answer<T>>, BatchQueryError> {
        if points.len() > MAX_BATCH {
            return Err(BatchQueryError::request(Error::Limit));
        }
        let poll = || {
            stop.check()
                .map_err(|_| BatchQueryError::request(Error::Cancelled))
        };
        poll()?;
        let bind = || {
            self.bind_externals(Some(stop))
                .map_err(|error| BatchQueryError { point: None, error })
        };
        if points.is_empty() && !self.packed {
            scx_field::charge(budget, stop, self.tape.len() as u64)
                .map_err(BatchQueryError::request)?;
            bind()?;
        }
        let mut bindings = None;
        let mut scratch = Scratch::default();
        let mut answers = Vec::new();
        for (i, point) in points.iter().enumerate() {
            let at_point = |error| BatchQueryError {
                point: Some(i),
                error,
            };
            let p = point.to_array();
            let mut meter = Some((&mut *budget, stop));
            self.admit_point(p, &mut meter)
                .map_err(|cause| at_point(QueryError { node: None, cause }))?;
            if i == 0 && !self.packed {
                bindings = Some(bind()?);
            }
            scratch.node = None;
            let result = self.evaluate_admitted(
                p,
                gradients,
                &mut scratch,
                &|| stop.is_set(),
                meter,
                bindings.as_deref(),
            );
            answers.push(match completed(result, stop) {
                Ok(v) => Answer::Value(read(v).map_err(at_point)?),
                Err(cause) => answer(Err(cause), scratch.node).map_err(at_point)?,
            });
        }
        poll()?;
        Ok(answers)
    }
}

#[cfg(test)]
mod tests;
