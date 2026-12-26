// Written for solidcorex.
//! Conservative field bounds with shared accounting.
use super::{
    Aabb, Error, Evaluator, Field, Frame, Instruction, Interval, Ivl, Meter, Op, QueryError, Stop,
    at, transpose,
};

// Enclose the pullback R^T (p-t) in local coordinates. Each subtraction,
// multiplication and addition widens by one ULP under ordinary binary64
// rounding. Reject overflow instead of pruning from nonfinite bounds.
fn pullback(f: &Frame, b: Aabb) -> Result<Aabb, Error> {
    let mut out = Aabb {
        min: [0.; 3],
        max: [0.; 3],
    };
    for ((min, max), col) in out
        .min
        .iter_mut()
        .zip(&mut out.max)
        .zip(transpose(f.rotation))
    {
        let mut sum = Ivl::from(0.);
        for (((a, b), offset), c) in b.min.into_iter().zip(b.max).zip(f.translation).zip(col) {
            let shifted = Ivl::new(a, b).sub_ulp(Ivl::from(offset));
            sum = sum.add_ulp(shifted.mul_ulp(Ivl::from(c)));
        }
        *min = sum.lo;
        *max = sum.hi;
    }
    out.validate().map_err(|_| Error::Unknown)?;
    Ok(out)
}

impl Evaluator<'_> {
    // Resolve every reachable external reference (the tape holds only
    // reachable nodes) before any frame enclosure: a stale or missing binding
    // fails the whole query even where a pullback overflows to Unknown.
    // A soft resolution failure (Unknown, Unsupported) is held until every
    // reference is resolved, so it cannot mask a later missing revision.
    pub(super) fn resolve_externals(&self, meter: &Meter) -> Result<Vec<&dyn Field>, Error> {
        self.bind_externals(meter.as_ref().map(|(_, stop)| *stop))
            .map_err(|e| e.cause)
    }

    pub(super) fn bind_externals(
        &self,
        stop: Option<&Stop>,
    ) -> Result<Vec<&dyn Field>, QueryError> {
        let mut fields = Vec::new();
        let mut uncertain = None;
        let poll = || {
            if stop.is_some_and(Stop::is_set) {
                Err(QueryError {
                    node: None,
                    cause: Error::Cancelled,
                })
            } else {
                Ok(())
            }
        };
        for (_, ins, id) in &self.tape {
            poll()?;
            if matches!(ins, Instruction::External(..)) {
                let error = |cause| QueryError {
                    node: Some(*id),
                    cause,
                };
                match self.leaf(ins) {
                    Ok(field) => fields.push(field),
                    Err(e @ (Error::Unknown | Error::Unsupported)) => {
                        uncertain.get_or_insert_with(|| error(e));
                    }
                    Err(e) => return Err(error(e)),
                }
            }
        }
        // The last provider can also request a stop while resolving.
        poll()?;
        match uncertain {
            Some(e) => Err(e),
            None => Ok(fields),
        }
    }

    // Evaluate every resolved provider before any soft failure can
    // short-circuit an enclosing Boolean. Never prune using a stale asset.
    fn external_ranges(
        &self,
        fields: &[&dyn Field],
        boxes: &[Aabb],
        meter: &mut Meter,
    ) -> Result<Vec<Interval>, Error> {
        let mut results = Vec::new();
        let mut uncertain = None;
        let externals = self
            .tape
            .iter()
            .filter(|(_, ins, _)| matches!(ins, Instruction::External(..)));
        for ((frame, _, _), field) in externals.zip(fields) {
            if let Some((_, stop)) = meter {
                stop.check().map_err(|_| Error::Cancelled)?;
            }
            let cell = at(boxes, *frame)?;
            let range = match meter {
                Some((budget, stop)) => field.bounds_with(cell, budget, stop),
                None => field.bounds(cell),
            };
            match range {
                Ok(interval) => results.push(interval),
                Err(e @ (Error::Unknown | Error::Unsupported)) => {
                    uncertain.get_or_insert(e);
                }
                Err(e) => return Err(e),
            }
        }
        if let Some(e) = uncertain {
            return Err(e);
        }
        Ok(results)
    }

    pub(super) fn enclose(&self, b: Aabb, mut meter: Meter) -> Result<Interval, Error> {
        b.validate()?;
        if let Some((budget, stop)) = &mut meter {
            scx_field::charge(budget, stop, self.tape.len() as u64)?;
        }
        self.trace_ranges(b, meter, false)?
            .last()
            .copied()
            .ok_or(Error::Invalid)
    }

    // The caller validates the domain and reserves instruction work. When
    // specializing, also cover the CPU's scaled primitive calculations.
    pub(super) fn trace_ranges(
        &self,
        b: Aabb,
        mut meter: Meter,
        execution: bool,
    ) -> Result<Vec<Interval>, Error> {
        let fields = self.resolve_externals(&meter)?;
        let mut boxes = Vec::with_capacity(self.frames.len() + 1);
        boxes.push(b);
        for f in &self.frames {
            if let Some((_, stop)) = &meter {
                stop.check().map_err(|_| Error::Cancelled)?;
            }
            boxes.push(pullback(f, at(&boxes, f.parent)?)?);
        }
        let mut external = self
            .external_ranges(&fields, &boxes, &mut meter)?
            .into_iter();
        let mut ranges = Vec::<Interval>::with_capacity(self.tape.len());
        for (frame, ins, _) in &self.tape {
            if let Some((_, stop)) = &meter {
                stop.check().map_err(|_| Error::Cancelled)?;
            }
            let range = match *ins {
                Instruction::Scalar(op, i, j) => op.range(at(&boxes, *frame)?, &ranges, i, j)?,
                Instruction::Boolean(op, i, j) => {
                    let a = at(&ranges, i)?;
                    let b = at(&ranges, j)?;
                    match op {
                        Op::Union => Interval {
                            lo: a.lo.min(b.lo),
                            hi: a.hi.min(b.hi),
                        },
                        Op::Intersection => Interval {
                            lo: a.lo.max(b.lo),
                            hi: a.hi.max(b.hi),
                        },
                        Op::Difference => Interval {
                            lo: a.lo.max(-b.hi),
                            hi: a.hi.max(-b.lo),
                        },
                    }
                }
                Instruction::Rotate(i, _) => at(&ranges, i)?,
                Instruction::External(..) => external.next().ok_or(Error::Defect)?,
                _ if execution => super::regional::ranges::primitive(ins, at(&boxes, *frame)?)?,
                _ => self.leaf(ins)?.bounds(at(&boxes, *frame)?)?,
            };
            if !range.lo.is_finite() || !range.hi.is_finite() || range.lo > range.hi {
                return Err(Error::Unknown);
            }
            ranges.push(range);
        }
        Ok(ranges)
    }
}
