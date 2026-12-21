// Written for solidcorex. Apache-2.0.
//! The sides of a surface of revolution's sector that a box lies past (row PF5059).
//!
//! A cylinder, a cone or a ring (or horn) torus is `S(u, v) = O + f(v) D(u) + g(v) Z`, with
//! `D(u) = cos(t) X + sin(t) Y` turning by the angle `t(u)` about the axis and `f >= 0` over
//! the face. Over an extent `[u0, u1]` of `u` whose angle sweeps less than half a turn,
//! `t1 - t0 < pi` (read as `D(u0) x D(u1)` along `+Z`, the angle rising with `u`), every point `Q` of the surface lies in the half-space
//! `(Q - O) . N0 >= 0`, `N0 = D'(u0) / |D'| = -sin(t0) X + cos(t0) Y` (the plane through the
//! axis at `u0`, the sector on its side): `(Q - O) . N0 = f sin(t - t0) >= 0` for
//! `t` in `[t0, t0 + pi]`. Likewise `(Q - O) . N1 >= 0` with `N1 = sin(t1) X - cos(t1) Y`. A
//! point `P` with `(P - O) . N0 < -m` is therefore farther than `m` from every point of the
//! face: its distance from the half-space is `-(P - O) . N0`. Where the foot parameter is an
//! angle, so not affine in the point (`Surface::foot_over` reads only affine ones), this is the
//! bound that tells a box past a side of the extent: at an angle `d` outside the sector, a
//! point at `rho` from the axis lies `rho sin d` past that half-plane.
//!
//! Rounding: `N0` and `N1` come from the kind's own `cos_sin` (a few units in the last place
//! of each), and the frame's `X`, `Y`, `Z` are orthonormal to their rounding, so a point of
//! the face reads `(Q - O) . N` down to `-gamma(16) (|f| + |g|)`; `|f| + |g|` is bounded by
//! twice the face box's L1 reach from `O`. The box side `(P - O) . N` is enclosed with its
//! own rounding ([`crate::invert::dot_over`]).

use scx_curve::arcs::Arcs;
use scx_num::certified::gamma;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;

use crate::Surface;
use crate::common::Axes;
use crate::invert::dot_over;

/// The half-planes of a surface of revolution's sector over an extent, read once
/// ([`Surface::sector`]) for the many boxes a trace asks against the same face (module doc):
/// each side's unit normal through the axis with its bit, and the face's own rounding slack.
/// [`Surface::past_sector`] and [`Surface::reaches_past_sector`] are its answers for one box,
/// bit for bit.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Sector {
    /// The axis's origin.
    o: Point3,
    /// Each side's normal, pointing into the sector, with its bit (1 the low side, 2 the
    /// high side).
    sides: [(Vec3, u8); 2],
    /// How far below 0 a point of the face may read, the margin's part left out (module doc,
    /// "Rounding"): `gamma(16)` times twice the face box's L1 reach from the origin.
    face_slack: f64,
}

impl Sector {
    /// The side of the sector, as a bit (1 the low side, 2 the high side), that every point
    /// within `widen` of `b` on each coordinate lies past by more than `margin` in space
    /// ([`Surface::past_sector`]).
    #[must_use]
    pub fn past(&self, b: &Extent3d, widen: f64, margin: f64) -> Option<u8> {
        let (sides, bar) = self.offsets(b, widen, margin);
        sides
            .into_iter()
            .find(|&(d, _)| d.hi < -bar)
            .map(|(_, bit)| bit)
    }

    /// The sides some point within `widen` of `b` may lie past by more than `margin`
    /// ([`Surface::reaches_past_sector`]): a choice of where to split, never a proof.
    #[must_use]
    pub fn reaches(&self, b: &Extent3d, widen: f64, margin: f64) -> u8 {
        let (sides, bar) = self.offsets(b, widen, margin);
        sides
            .iter()
            .filter(|(d, _)| d.lo < -bar)
            .fold(0, |bits, (_, bit)| bits | bit)
    }

    /// Each side's half-plane offset of `b` (widened by `widen`) with its bit, and the bar
    /// past which a point is farther than `margin` from the face.
    fn offsets(&self, b: &Extent3d, widen: f64, margin: f64) -> ([(Ivl, u8); 2], f64) {
        let slack = self.face_slack + gamma(4) * margin;
        let bar = (Ivl::from(margin) + Ivl::from(slack)).hi;
        (
            self.sides
                .map(|(n, bit)| (dot_over(b, widen, self.o, n), bit)),
            bar,
        )
    }
}

impl Surface {
    /// The side of `over` in `u`, as a bit (1 the low side, 2 the high side), that every point
    /// within `widen` of `b` on each coordinate lies past by more than `margin` in space: no
    /// such point is within `margin` of the surface over `over` (module doc). Only for a
    /// cylinder, a cone whose radius is not negative over `over`'s `v`, and a torus whose
    /// major radius is at least its minor one, over less than half a turn of angle; `None`
    /// elsewhere, and where no side is proved.
    #[must_use]
    pub fn past_sector(
        &self,
        b: &Extent3d,
        widen: f64,
        over: &Extent2d,
        margin: f64,
    ) -> Option<u8> {
        self.sector(over)?.past(b, widen, margin)
    }

    /// The sides of `over`'s sector some point within `widen` of `b` may lie past by more
    /// than `margin` (row `PF5311`), as [`Self::past_sector`]'s bits, 0 for none: the box
    /// reaches past a side's half-plane, where [`Self::past_sector`] would read a part of it
    /// past that side, though not all of it. For a kind and extent [`Self::past_sector`]
    /// reads (0 elsewhere); a choice of where to split, never a proof.
    #[must_use]
    pub fn reaches_past_sector(
        &self,
        b: &Extent3d,
        widen: f64,
        over: &Extent2d,
        margin: f64,
    ) -> u8 {
        self.sector(over).map_or(0, |s| s.reaches(b, widen, margin))
    }

    /// The sector of `over` that [`Self::past_sector`] reads, for asking many boxes against
    /// one face (row PF6106: a trace's screen asks it of every square, and the face's own
    /// box and the ends' angles were most of a turn mitre's cost when read again for each).
    /// `None` where [`Self::past_sector`] reads no side for any box: a kind or extent it does
    /// not read.
    #[must_use]
    pub fn sector(&self, over: &Extent2d) -> Option<Sector> {
        let (axes, arcs) = self.sector_axes(over)?;
        let period = self.domain().u.period()?;
        let (u0, u1) = (over.x_min(), over.x_max());
        // Under a turn of `u`, the angle (monotone in `u`, if not affine in it for a rational
        // kind's arcs) sweeps under a full turn.
        if (Ivl::from(u1) - Ivl::from(u0)).hi >= period {
            return None;
        }
        let (c0, s0) = arcs.cos_sin(u0, arcs.piece(u0, Approach::Above));
        let (c1, s1) = arcs.cos_sin(u1, arcs.piece(u1, Approach::Below));
        // Less than half a turn of angle: `D(u0) x D(u1)` points along `+Z`, above its
        // rounding. The sector then lies on one side of each end's plane.
        let turn = Ivl::from(c0) * Ivl::from(s1) - Ivl::from(s0) * Ivl::from(c1);
        if turn.lo <= gamma(8) {
            return None;
        }
        let n0: Vec3 = axes.x * -s0 + axes.y * c0;
        let n1: Vec3 = axes.x * s1 - axes.y * c1;
        // How far below 0 a point of the face may read (module doc, "Rounding").
        let face = self.box_over(*over)?;
        let o = axes.o;
        let reach = [
            (face.x_min() - o.x).abs().max((face.x_max() - o.x).abs()),
            (face.y_min() - o.y).abs().max((face.y_max() - o.y).abs()),
            (face.z_min() - o.z).abs().max((face.z_max() - o.z).abs()),
        ]
        .iter()
        .sum::<f64>();
        Some(Sector {
            o,
            sides: [(n0, 1), (n1, 2)],
            face_slack: gamma(16) * 2.0 * reach,
        })
    }

    /// The axes and the angle's arcs of a kind [`Self::past_sector`] reads over `over`, where
    /// its radial factor `f` is not negative there.
    fn sector_axes(&self, over: &Extent2d) -> Option<(Axes, Arcs)> {
        match self {
            Self::Cylinder(s) => (s.radius().mm() >= 0.0).then(|| (s.axes(), s.arcs())),
            Self::Cone(s) => {
                let r = Ivl::from(s.radius().mm());
                let slope = Ivl::from(s.slope());
                let least = (r + slope * Ivl::from(over.y_min()))
                    .lo
                    .min((r + slope * Ivl::from(over.y_max())).lo);
                (least >= 0.0).then(|| (s.axes(), crate::Cone::arcs()))
            }
            Self::Torus(s) => {
                (s.major().mm() >= s.minor().mm()).then(|| (s.axes(), crate::torus::TURN))
            }
            _ => None,
        }
    }
}
