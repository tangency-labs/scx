// Written for solidcorex. Apache-2.0.
//! The straight run of a joint between two parts and the gap along it: a piece of it, the points
//! beside its middle, and how far an inside corner's run stands off its faces (PF5072, research
//! 107 slice S6; SolidCraft's `cad_geom::run`).
//!
//! | SolidCraft (`cad_geom::run`) | here |
//! |---|---|
//! | `run: [[f64; 3]; 2]` with `gap: [f64; 2]` beside it | [`JointRun`] |
//! | `fractions -> Option<[f64; 2]>`, `None` for the whole run or none of it | [`JointRun::part`]` -> `[`RunPart`] |
//! | `cut`, `beside`, `across` | [`JointRun::cut`], [`JointRun::beside`], [`JointRun::across`] |
//! | `corner_standoff(air, base, rising, gap, reach)`, a face as two directions in it | [`JointRun::corner_standoff`], a face as its normal |
//! | `off_corner(run, air, by, back)` | [`JointRun::moved`], back by `-by` |
//! | `joined` | `scx_algo::geom::chain::joined` |

use scx_num::vector3d::{Point3, UnitVec3};

/// A joint's straight run, and the gap across the joint at its two ends: negative where the
/// parts overlap.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct JointRun {
    /// Where it starts and ends.
    pub path: [Point3; 2],
    /// The gap at the two ends, straight between them.
    pub gap: [f64; 2],
}

/// What of a run a piece covers ([`JointRun::part`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum RunPart {
    /// All of it.
    Whole,
    /// From the first to the second fraction of its length, from its start.
    Between([f64; 2]),
    /// None of it: the piece has no length along the run, or the run has none.
    Nothing,
}

/// Where a face beside a run is looked for ([`JointRun::beside`]).
#[derive(Debug, Clone, PartialEq)]
pub struct Beside {
    /// The places, in the order to try them.
    pub tries: Vec<Point3>,
    /// How far off the run they lie at most.
    pub off: f64,
}

/// The least sine between a corner's open direction and a face that can be looked into (the
/// pin's).
const LEAST_SINE: f64 = 1e-9;

impl JointRun {
    /// What of the run `piece` covers, its ends dropped onto it; the ends of the run itself
    /// within `tol`.
    #[must_use]
    pub fn part(&self, piece: [Point3; 2], tol: f64) -> RunPart {
        let [start, end] = self.path;
        let len2 = (end - start).length_squared();
        if !(len2.is_finite() && len2 > 0.0) {
            return RunPart::Nothing;
        }
        let [s, e] = piece.map(|p| scx_num::line::nearest_on_segment(p, start, end).1);
        let [s, e] = if s <= e { [s, e] } else { [e, s] };
        // First: on a run shorter than twice `tol` every place is within it of both ends.
        let has_length = s < e;
        if !has_length {
            return RunPart::Nothing;
        }
        let slack = tol / len2.sqrt();
        if s <= slack && e >= 1.0 - slack {
            RunPart::Whole
        } else {
            RunPart::Between([s, e])
        }
    }

    /// The run from fraction `s` to fraction `e` of its length, the gap read straight along it.
    #[must_use]
    pub fn cut(&self, [s, e]: [f64; 2]) -> Self {
        let ([a, b], [g, h]) = (self.path, self.gap);
        Self {
            path: [a.lerp(b, s), a.lerp(b, e)],
            gap: [s, e].map(|t| g + t * (h - g)),
        }
    }

    /// The unit direction across the run, square to it and to `air`; `None` when the run has no
    /// length or lies along `air`.
    #[must_use]
    pub fn across(&self, air: UnitVec3) -> Option<UnitVec3> {
        let [a, b] = self.path;
        (b - a).cross(*air).normalized()
    }

    /// Where a pick on a face beside the run is looked for: the run's middle, then the points to
    /// either side of it [`across`](Self::across) the run, half the size of the two ends' gaps
    /// added away.
    #[must_use]
    pub fn beside(&self, air: UnitVec3) -> Beside {
        let ([a, b], [g, h]) = (self.path, self.gap);
        let middle = a.lerp(b, 0.5);
        let off = 0.5 * (g + h).abs();
        let mut tries = vec![middle];
        if let Some(side) = self.across(air) {
            tries.extend([middle + side * off, middle - side * off]);
        }
        Beside { tries, off }
    }

    /// How far along `air` an inside corner's run is moved to lie at least `reach` off both its
    /// faces, where a part closing the corner would be found. `base` is the normal of the face
    /// the run lies over, the run's gap its distance off that face; `rising` the normal of the
    /// other face, on which it lies, where that face is flat.
    ///
    /// A point `d` along `air` is `d |air . n|` farther off a plane of normal `n`: `d` is
    /// `reach` and the deepest overlap over that for the base, `reach` over it for the rising
    /// face, and the larger is taken, for `air` need not halve the corner (a tapered run's does
    /// not). `reach` times the root of 2 at a square corner touching. `None` for a corner too
    /// narrow to look into.
    #[must_use]
    pub fn corner_standoff(
        &self,
        air: UnitVec3,
        base: UnitVec3,
        rising: Option<UnitVec3>,
        reach: f64,
    ) -> Option<f64> {
        let off = |normal: UnitVec3, by: f64| {
            let sine = air.dot(*normal).abs();
            let d = by / sine;
            (sine > LEAST_SINE && d.is_finite()).then_some(d)
        };
        let [g, h] = self.gap;
        let overlap = (-g.min(h)).max(0.0);
        let off_base = off(base, reach + overlap)?;
        match rising {
            Some(normal) => off(normal, reach).map(|d| d.max(off_base)),
            None => Some(off_base),
        }
    }

    /// The run moved `by` along `air`, its gap as it was: into an inside corner's open space
    /// ([`corner_standoff`](Self::corner_standoff)), and back by `-by`.
    #[must_use]
    pub fn moved(&self, air: UnitVec3, by: f64) -> Self {
        Self {
            path: self.path.map(|p| p + air * by),
            gap: self.gap,
        }
    }
}
