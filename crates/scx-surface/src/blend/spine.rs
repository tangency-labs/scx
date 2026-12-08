// Written for solidcorex. Apache-2.0.
//! A blend's spine joined from a smooth chain's edges (row `PF2406`, ruled 12-08 option A):
//! the scx form of the pin's one composite spine (`FilletExecutive::create_smooth_edge_sequence`,
//! solidcore-blend `fillet_executive/p1.rs`).
//!
//! The pin turns every edge of a smooth sequence into a B-spline, rescales each interval after
//! the first so its speed at the joint is the one before's, and joins them into one curve. scx
//! keeps each piece its own exact curve on its own parameter (a circle or an ellipse on its
//! angle, which no NURBS form keeps): the spine's parameter `t` is the first piece's, and each
//! later piece is read through an affine map `u = at + scale (t - joint)` (ruling condition 1,
//! only an affine reparametrisation). The pin's C1 rescale is `scale`: the speed ratio at the
//! joint. Where the pieces meet, the spine's points may stand apart by the edges' accuracy;
//! that gap is recorded per joint ([`Spine::gaps`], ruling condition 2), never assumed zero.
//!
//! WIP (blend-merge-6, 12-08): the type and its evaluation only. Not yet held by
//! [`crate::blend::Blend`]; the readers, the interval enclosures and the record follow (see
//! coord notes area-blend-merge-6-handoff).

use scx_curve::Curve;
use scx_num::jet::CurveJet;
use scx_num::vector3d::Point3;
use scx_nurbs::Approach;

/// A piece past a joint: its curve read at `u = at + scale (t - joint)`.
#[derive(Debug, Clone, PartialEq)]
pub struct Piece {
    /// The piece's own curve, on its own parameter.
    pub curve: Curve,
    /// The spine parameter of the joint where this piece starts (or ends, before the first).
    pub joint: f64,
    /// The piece's own parameter at the joint.
    pub at: f64,
    /// `du/dt`: the pin's C1 rescale (the speed before the joint over this piece's there).
    /// Negative where the piece runs backwards from the joint.
    pub scale: f64,
    /// How far the piece's point at the joint may stand from the spine's before it: the two
    /// edges' accuracy (ruling condition 2).
    pub gap: f64,
}

/// A spine: one curve, or a curve run on past its ends along the pieces joined there.
#[derive(Debug, Clone, PartialEq)]
pub struct Spine {
    own: Curve,
    /// Pieces before the own curve (`t` below their joints), nearest first.
    before: Vec<Piece>,
    /// Pieces after the own curve (`t` above their joints), nearest first.
    after: Vec<Piece>,
}

impl From<Curve> for Spine {
    fn from(own: Curve) -> Self {
        Self {
            own,
            before: Vec::new(),
            after: Vec::new(),
        }
    }
}

/// Why a piece was not joined.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum JoinError {
    /// The joint does not lie past the pieces already joined on that side.
    Order,
    /// The speed of either curve at the joint is zero or not finite.
    Speed,
    /// The curves stand apart at the joint by more than the gap allowed.
    Apart,
}

impl Spine {
    /// The spine's own curve: the link's, on the spine's parameter.
    #[must_use]
    pub const fn own(&self) -> &Curve {
        &self.own
    }

    /// Whether the spine is its own curve alone.
    #[must_use]
    pub fn is_single(&self) -> bool {
        self.before.is_empty() && self.after.is_empty()
    }

    /// The joints, in increasing `t`.
    #[must_use]
    pub fn joints(&self) -> Vec<f64> {
        let mut j: Vec<f64> = self.before.iter().rev().map(|p| p.joint).collect();
        j.extend(self.after.iter().map(|p| p.joint));
        j
    }

    /// The gap recorded at each joint, in the order of [`Spine::joints`].
    #[must_use]
    pub fn gaps(&self) -> Vec<f64> {
        let mut g: Vec<f64> = self.before.iter().rev().map(|p| p.gap).collect();
        g.extend(self.after.iter().map(|p| p.gap));
        g
    }

    /// The spine run on past `t = joint` along `next` (`after`: past the top, else past the
    /// bottom), `next` read from its parameter `at` at the joint, one way along it (`forward`:
    /// its parameter grows away from the joint). The scale is the pin's C1 rescale: the
    /// spine's speed at the joint from the joined side over `next`'s there. `gap` is how far
    /// the two may stand apart there (the edges' accuracy).
    ///
    /// # Errors
    ///
    /// [`JoinError`]: a joint not past those joined on that side, a speed that is zero or not
    /// finite, or ends further apart than `gap`.
    pub fn joined(
        mut self,
        after: bool,
        joint: f64,
        next: Curve,
        at: f64,
        forward: bool,
        gap: f64,
    ) -> Result<Self, JoinError> {
        let past = if after {
            self.after.last().is_none_or(|p| joint > p.joint)
        } else {
            self.before.last().is_none_or(|p| joint < p.joint)
        };
        if !past {
            return Err(JoinError::Order);
        }
        let (side, next_side) = if after {
            (
                Approach::Below,
                if forward {
                    Approach::Above
                } else {
                    Approach::Below
                },
            )
        } else {
            (
                Approach::Above,
                if forward {
                    Approach::Below
                } else {
                    Approach::Above
                },
            )
        };
        let here = self.jet::<1>(joint, side);
        let there = next.jet::<1>(at, next_side);
        let (s, n) = (here.d[0].length(), there.d[0].length());
        if !(s > 0.0 && n > 0.0 && s.is_finite() && n.is_finite()) {
            return Err(JoinError::Speed);
        }
        // `forward` along the spine's growing `t` past the top; past the bottom the spine runs
        // the other way, so a piece whose parameter grows away from the joint runs backwards
        let grows = forward == after;
        let scale = if grows { s / n } else { -s / n };
        let apart = (here.point - there.point).length();
        if apart.is_nan() || apart > gap {
            return Err(JoinError::Apart);
        }
        let piece = Piece {
            curve: next,
            joint,
            at,
            scale,
            gap,
        };
        if after {
            self.after.push(piece);
        } else {
            self.before.push(piece);
        }
        Ok(self)
    }

    /// The curve and its parameter at spine parameter `t`, read from `side` at a joint.
    #[must_use]
    pub fn piece_at(&self, t: f64, side: Approach) -> (&Curve, f64, f64) {
        let above = side == Approach::Above;
        let mut found: Option<&Piece> = None;
        for p in &self.after {
            if t > p.joint || (t == p.joint && above) {
                found = Some(p);
            }
        }
        for p in &self.before {
            if t < p.joint || (t == p.joint && !above) {
                found = Some(p);
            }
        }
        match found {
            Some(p) => (&p.curve, p.at + p.scale * (t - p.joint), p.scale),
            None => (&self.own, t, 1.0),
        }
    }

    /// The point at `t` (from above at a joint).
    #[must_use]
    pub fn point(&self, t: f64) -> Point3 {
        self.jet::<0>(t, Approach::Above).point
    }

    /// The point and the first `D` derivatives in `t`, from `side` at a joint: the piece's
    /// derivatives times the powers of its scale.
    #[must_use]
    pub fn jet<const D: usize>(&self, t: f64, side: Approach) -> CurveJet<D> {
        let (curve, u, scale) = self.piece_at(t, side);
        let side = if scale < 0.0 {
            match side {
                Approach::Above => Approach::Below,
                Approach::Below => Approach::Above,
            }
        } else {
            side
        };
        let mut j = curve.jet::<D>(u, side);
        let mut f = 1.0;
        for d in &mut j.d {
            f *= scale;
            *d *= f;
        }
        j
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_curve::{Ellipse, Line};
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::Vec3;

    // an ellipse in z = 0, semi-axes 2 and 1, run on past its angle pi/2 (the top of its
    // minor axis, where its tangent is -x) along the line y = 1 going -x at unit speed
    fn ellipse_then_line() -> (Spine, f64) {
        let e = Ellipse::new(
            Frame::WORLD,
            Length::from_mm(2.0),
            Length::from_mm(1.0),
            Sense::Forward,
        )
        .unwrap();
        let joint = core::f64::consts::FRAC_PI_2;
        let line = Line::new(Point3::new(0.0, 1.0, 0.0), Vec3::new(-1.0, 0.0, 0.0)).unwrap();
        let s = Spine::from(Curve::Ellipse(e))
            .joined(true, joint, Curve::Line(line), 0.0, true, 1e-12)
            .unwrap();
        (s, joint)
    }

    #[test]
    fn an_ellipse_run_on_along_a_line_is_c1_at_the_joint_and_each_piece_on_its_own_parameter() {
        let (s, joint) = ellipse_then_line();
        let below = s.jet::<1>(joint, Approach::Below);
        let above = s.jet::<1>(joint, Approach::Above);
        assert!((below.point - above.point).length() <= 1e-15);
        assert!(
            (below.d[0] - above.d[0]).length() <= 1e-15,
            "{below:?} {above:?}"
        );
        // the own piece is the ellipse on its angle, bit for bit
        let Curve::Ellipse(e) = s.own().clone() else {
            unreachable!()
        };
        assert_eq!(s.point(1.0), Curve::Ellipse(e).point(1.0));
        // past the joint, the line at the ellipse's speed there (2: the major semi-axis)
        let p = s.point(joint + 0.25);
        assert!((p - Point3::new(-0.5, 1.0, 0.0)).length() <= 1e-15, "{p:?}");
        assert_eq!(s.joints(), vec![joint]);
        assert_eq!(s.gaps(), vec![1e-12]);
    }

    #[test]
    fn a_piece_run_on_before_the_start_reads_backwards() {
        let line = Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
        // a second line, reached at its parameter 3, its parameter growing toward the joint
        let other = Line::new(Point3::new(-3.0, 0.0, 0.0), Vec3::new(2.0, 0.0, 0.0)).unwrap();
        let s = Spine::from(Curve::Line(line))
            .joined(false, 0.0, Curve::Line(other), 1.5, false, 1e-12)
            .unwrap();
        let j = s.jet::<1>(-1.0, Approach::Above);
        assert!(
            (j.point - Point3::new(-1.0, 0.0, 0.0)).length() <= 1e-15,
            "{j:?}"
        );
        assert!(
            (j.d[0] - Vec3::new(1.0, 0.0, 0.0)).length() <= 1e-15,
            "{j:?}"
        );
    }

    #[test]
    fn pieces_apart_or_out_of_order_are_not_joined() {
        let line = Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let off = Line::new(Point3::new(1.0, 1e-6, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
        let s = Spine::from(Curve::Line(line));
        assert_eq!(
            s.clone()
                .joined(true, 1.0, Curve::Line(off), 0.0, true, 1e-9)
                .err(),
            Some(JoinError::Apart)
        );
        let s = s
            .joined(true, 1.0, Curve::Line(off), 0.0, true, 1e-5)
            .unwrap();
        assert_eq!(
            s.joined(true, 0.5, Curve::Line(off), 0.0, true, 1e-5).err(),
            Some(JoinError::Order)
        );
    }
}
