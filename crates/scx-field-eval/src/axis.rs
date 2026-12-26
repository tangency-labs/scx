// Written for solidcorex. Apache-2.0.
//! Local source evidence. Only the sign of a Boolean can be simplified
//! by excluding one zero set. Never use that shortcut as a numerical slope.
use super::{
    Aabb, Budget, Error, Evaluator, Field, Instruction, Interval, Ivl, Op, Scalar, Stop, at,
};

#[derive(Clone, Copy)]
struct Evidence {
    // None inside the array means structural independence, not a rounded zero.
    slopes: Option<[Option<Ivl>; 3]>,
    regular: bool,
}

impl Evidence {
    fn sign(regular: bool) -> Self {
        Self {
            slopes: None,
            regular,
        }
    }
    fn scalar(slopes: [Option<Ivl>; 3]) -> Self {
        let regular = slopes
            .iter()
            .flatten()
            .all(|d| d.is_finite() && (d.lo > 0. || d.hi < 0.));
        Self {
            slopes: Some(slopes),
            regular,
        }
    }
}

fn derivative(op: Scalar, a: Ivl, b: Ivl, da: Ivl, db: Ivl) -> Option<Ivl> {
    use Scalar::{Abs, Add, Cos, Div, Mul, Neg, Sin, Sqrt, Sub};
    use scx_num::trig::Trig;
    match op {
        Add => Some(da.add_ulp(db)),
        Sub => Some(da.sub_ulp(db)),
        Mul => Some(da.mul_ulp(b).add_ulp(a.mul_ulp(db))),
        Div if b.lo > 0. || b.hi < 0. => {
            Some(da.mul_ulp(b).sub_ulp(a.mul_ulp(db)).div_ulp(b.mul_ulp(b)))
        }
        Sin => Some(da.mul_ulp(a.sin_cos().1)),
        Cos => Some(Ivl::new(-da.hi, -da.lo).mul_ulp(a.sin_cos().0)),
        Neg => Some(Ivl::new(-da.hi, -da.lo)),
        Abs if a.lo > 0. => Some(da),
        Abs if a.hi < 0. => Some(Ivl::new(-da.hi, -da.lo)),
        Sqrt if a.lo > 0. => Some(da.div_ulp(Ivl::from(2.).mul_ulp(a.sqrt_ulp()))),
        _ => None,
    }
}

fn scalar(
    op: Scalar,
    i: Option<usize>,
    j: Option<usize>,
    ranges: &[Interval],
    values: &[Evidence],
) -> Result<Evidence, Error> {
    use Scalar::{Constant, X, Y, Z};
    let one = Some(Ivl::from(1.));
    match op {
        X => return Ok(Evidence::scalar([one, None, None])),
        Y => return Ok(Evidence::scalar([None, one, None])),
        Z => return Ok(Evidence::scalar([None, None, one])),
        Constant(_) => return Ok(Evidence::scalar([None; 3])),
        _ => (),
    }
    let read = |slot: Option<usize>| -> Result<_, Error> {
        if let Some(k) = slot {
            let r = at(ranges, k)?;
            Ok((Ivl::new(r.lo, r.hi), at(values, k)?.slopes))
        } else {
            Ok((Ivl::from(0.), Some([None; 3])))
        }
    };
    let (a, Some(da)) = read(i)? else {
        return Ok(Evidence::sign(false));
    };
    let (b, Some(db)) = read(j)? else {
        return Ok(Evidence::sign(false));
    };
    let mut out = [None; 3];
    for ((slot, dx), dy) in out.iter_mut().zip(da).zip(db) {
        if dx.is_some() || dy.is_some() {
            let zero = Ivl::from(0.);
            let Some(d) = derivative(op, a, b, dx.unwrap_or(zero), dy.unwrap_or(zero)) else {
                return Ok(Evidence::sign(false));
            };
            if !d.is_finite() {
                return Ok(Evidence::sign(false));
            }
            *slot = Some(d);
        }
    }
    Ok(Evidence::scalar(out))
}

impl Evaluator<'_> {
    pub(super) fn axis_regular(
        &self,
        b: Aabb,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, Error> {
        b.validate()?;
        scx_field::charge(budget, stop, self.tape.len() as u64)?;
        // Resolve revisions and check intermediate domains before any shortcut.
        let ranges = self.trace_ranges(b, Some((budget, stop)), false)?;
        if !self.frames.is_empty() {
            return Ok(false);
        }
        let mut values: Vec<Evidence> = Vec::with_capacity(self.tape.len());
        for (_, ins, _) in &self.tape {
            scx_field::charge(budget, stop, 1)?;
            values.push(match *ins {
                Instruction::Block(s) => Evidence::sign(s.axis_regular_with(b, budget, stop)?),
                Instruction::Sphere(s) => Evidence::sign(s.axis_regular_with(b, budget, stop)?),
                Instruction::Scalar(op, i, j) => scalar(op, i, j, &ranges, &values)?,
                Instruction::Boolean(op, i, j) => {
                    let a = at(&ranges, i)?;
                    let c = at(&ranges, j)?;
                    let left = at(&values, i)?.regular;
                    let right = at(&values, j)?.regular;
                    Evidence::sign(match op {
                        Op::Union => (left && c.lo > 0.) || (right && a.lo > 0.),
                        Op::Intersection => (left && c.hi < 0.) || (right && a.hi < 0.),
                        Op::Difference => (left && c.lo > 0.) || (right && a.hi < 0.),
                    })
                }
                _ => Evidence::sign(false),
            });
        }
        values.last().map(|e| e.regular).ok_or(Error::Invalid)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Graph, Node::*};

    /// Evidence claimed for a box holds at the samples of it: along every coordinate line the
    /// sign changes at most once, and all lines of one direction that change, change the same way.
    #[test]
    fn claimed_evidence_holds_on_sampled_lines() -> Result<(), Error> {
        let ball = |center, radius| Sphere { center, radius };
        let slab = |center, half| Box { center, half };
        let graphs = [
            vec![ball([0.; 3], 0.75)],
            vec![slab([0.; 3], [0.75, 0.5, 0.25])],
            vec![
                ball([0.; 3], 0.9),
                ball([0.4, 0., 0.], 0.2),
                Difference(0, 1),
            ],
            vec![slab([0.; 3], [0.7; 3]), ball([0.7; 3], 0.4), Union(0, 1)],
            vec![
                slab([0.; 3], [0.7; 3]),
                ball([0.5; 3], 0.6),
                Intersection(0, 1),
            ],
            // x y - 1/16, and a wave in x less a line in y.
            vec![X, Y, Mul(0, 1), Constant(0.0625), Sub(2, 3)],
            vec![X, Constant(3.), Mul(0, 1), Sin(2), Y, Sub(3, 4)],
        ];
        let stop = Stop::new();
        for (case, nodes) in graphs.into_iter().enumerate() {
            let root = nodes.len() as u32 - 1;
            let e = Evaluator::new(&Graph { nodes, root }, None)?;
            let mut claimed = 0;
            for cell in 0..512_u32 {
                let min = [cell % 8, cell / 8 % 8, cell / 64].map(|i| f64::from(i) / 4. - 1.);
                let b = Aabb {
                    min,
                    max: min.map(|x| x + 0.25),
                };
                if !e.axis_regular_with(b, &mut Budget::unlimited(), &stop)? {
                    continue;
                }
                claimed += 1;
                for axis in 0..3 {
                    let mut way = None;
                    for line in 0..25_u32 {
                        let (mut last, mut changes) = (None, 0);
                        for k in 0..5_u32 {
                            let mut at = [line % 5, line / 5, 0];
                            at.swap(axis, 2);
                            *at.get_mut(axis).ok_or(Error::Defect)? = k;
                            let [i, j, l] = at.map(|i| f64::from(i) / 16.);
                            let [x, y, z] = min;
                            let v = e.sample([x + i, y + j, z + l])?;
                            if v == 0. {
                                continue;
                            }
                            let sign = v > 0.;
                            if last.is_some_and(|s| s != sign) {
                                changes += 1;
                                assert_eq!(*way.get_or_insert(sign), sign, "case {case} {b:?}");
                            }
                            last = Some(sign);
                        }
                        assert!(changes <= 1, "case {case} {b:?}");
                    }
                }
            }
            assert!(claimed > 0, "case {case} claims nothing");
        }
        Ok(())
    }
}
