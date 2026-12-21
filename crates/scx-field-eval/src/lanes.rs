// Written for solidcorex.
//! Independent binary64 lanes for LLVM's loop and SLP vectorizers. No
//! reductions across points. External providers stay on the scalar path
//! to preserve call ordering, revision checks and first-error semantics.
use super::{Error, Evaluator, Instruction, Op, Scratch, Vec3, at, dot, finite, transpose};

const WIDTH: usize = 8;
type Points = [Vec3; WIDTH];
type Values = [f64; WIDTH];

// As in scx-field's fixtures, normalize before squaring to avoid overflow
// and underflow. Zero has an exactly representable norm.
#[inline]
fn norm([x, y, z]: Vec3) -> f64 {
    let m = x.abs().max(y.abs()).max(z.abs());
    let scale = if m == 0. { 1. } else { m };
    let v = [x / scale, y / scale, z / scale];
    m * dot(v, v).sqrt()
}

#[derive(Default)]
struct Lanes {
    points: Vec<Points>,
    values: Vec<Values>,
}

impl Evaluator<'_> {
    pub(super) fn ordered_batch<P: Copy>(
        &self,
        ps: &[P],
        xyz: impl Fn(P) -> Vec3,
        cancel: &dyn Fn() -> bool,
    ) -> Result<Vec<f64>, Error> {
        let mut out = Vec::with_capacity(ps.len());
        let mut scalar = Scratch::default();
        let mut lanes = Lanes::default();
        let mut remaining = ps;
        if ps.len() >= WIDTH && self.packed {
            let (chunks, tail) = ps.as_chunks::<WIDTH>();
            for chunk in chunks {
                match self.packet(chunk.map(&xyz), &mut lanes, cancel) {
                    Ok(v) => out.extend(v),
                    Err(
                        e @ (Error::Limit
                        | Error::Cancelled
                        | Error::Defect
                        | Error::Refused
                        | Error::Missing),
                    ) => return Err(e),
                    // A later invalid input must never mask an earlier overflow.
                    Err(_) => {
                        for &p in chunk {
                            out.push(self.evaluate(xyz(p), false, &mut scalar, cancel, None)?.v);
                        }
                    }
                }
            }
            remaining = tail;
        }
        for &p in remaining {
            out.push(self.evaluate(xyz(p), false, &mut scalar, cancel, None)?.v);
        }
        Ok(out)
    }

    fn packet(
        &self,
        points: Points,
        scratch: &mut Lanes,
        cancel: &dyn Fn() -> bool,
    ) -> Result<Values, Error> {
        if !points.into_iter().all(finite) {
            return Err(Error::Invalid);
        }
        scratch.points.clear();
        scratch.values.clear();
        scratch.points.push(points);
        for (i, f) in self.frames.iter().enumerate() {
            if i % 32 == 0 && cancel() {
                return Err(Error::Cancelled);
            }
            let [a, b, c] = f.translation;
            let cols = transpose(f.rotation);
            let q = at(&scratch.points, f.parent)?.map(|[x, y, z]| {
                let v = [x - a, y - b, z - c];
                cols.map(|col| dot(col, v))
            });
            if !q.into_iter().all(finite) {
                return Err(Error::Unknown);
            }
            scratch.points.push(q);
        }
        for (i, (frame, ins, _)) in self.tape.iter().enumerate() {
            if i % 32 == 0 && cancel() {
                return Err(Error::Cancelled);
            }
            let v = match *ins {
                Instruction::Sphere(s) => {
                    let [a, b, c] = s.center;
                    at(&scratch.points, *frame)?
                        .map(|[x, y, z]| norm([x - a, y - b, z - c]) - s.radius)
                }
                Instruction::Block(b) => {
                    let [a, d, c] = b.center;
                    let [hx, hy, hz] = b.half;
                    at(&scratch.points, *frame)?.map(|[x, y, z]| {
                        let u = (x - a).abs() - hx;
                        let v = (y - d).abs() - hy;
                        let w = (z - c).abs() - hz;
                        norm([u.max(0.), v.max(0.), w.max(0.)]) + u.max(v).max(w).min(0.)
                    })
                }
                Instruction::Rotate(j, _) => at(&scratch.values, j)?,
                Instruction::Boolean(op, l, r) => {
                    let mut a = at(&scratch.values, l)?;
                    let b = at(&scratch.values, r)?;
                    for (x, y) in a.iter_mut().zip(b) {
                        // Strict comparisons retain the left-hand zero's sign.
                        match op {
                            Op::Union if y < *x => *x = y,
                            Op::Intersection if y > *x => *x = y,
                            Op::Difference if -y > *x => *x = -y,
                            _ => {}
                        }
                    }
                    a
                }
                Instruction::Scalar(op, i, j) => {
                    let read = |k| at(&scratch.values, k);
                    let a = i.map(read).transpose()?.unwrap_or([0.; WIDTH]);
                    let b = j.map(read).transpose()?.unwrap_or([0.; WIDTH]);
                    op.values(at(&scratch.points, *frame)?, a, b)
                }
                Instruction::External(..) => {
                    return Err(Error::Unsupported);
                }
            };
            if !v.into_iter().all(f64::is_finite) {
                return Err(Error::Unknown);
            }
            scratch.values.push(v);
        }
        scratch.values.last().copied().ok_or(Error::Invalid)
    }
}
