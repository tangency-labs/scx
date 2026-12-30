// Written for solidcorex. Apache-2.0.
//! The side a blend square to its chain leaves the chain on: out of the support faces or back
//! over them, one side for the whole chain ([`Walk::leaves_outward`]).
//!
//! The side is a sum over the chain's pieces of the way out of the face, `tangent x normal`,
//! each as long as the piece. A piece stands for its part of the chain by its chord and by one
//! normal, so neither may turn much over it. Even steps of the parameter do not keep to that:
//! uneven knots put most of a rim into one of them. The pieces are cut at the edge's knots, then
//! halved until the edge's tangents and the face's normals over each keep within [`TURN`] of one
//! direction, both by their proved cones ([`Curve::tangent_cone`], [`Surface::normal_cone_over`]).
//!
//! **What is sampled.** The sum itself, with that turn a piece; and the pieces no cone settles,
//! each read at its middle: one across less than [`LEAST`] of the chain (at a cusp, a crease or
//! an apex), what is left of an edge after [`MOST`] halvings, and, on a surface kind with no
//! enclosure of its normal, one whose normals at its ends and middle agree. The side is a choice
//! between two blends that are both right on their own terms, so a sum near the edge of
//! [`EVEN`]'s tie proves nothing false: it says which of the two is built.
//!
//! **What is paid.** Every read is charged before it is done and the stop polled with it
//! ([`Work`]): a unit for each edge, each of its knots, each piece as it is told and as it is
//! summed, and under a piece each further span of the pcurve and piece the face's normals are read
//! from ([`Surface::normal_pieces`]). A cone over more than [`BLOCK`] of either is not asked for;
//! the piece is halved first.

use std::collections::VecDeque;

use scx_brep::{Face, FaceId, Use, UseGeom};
use scx_curve::{Curve, Curve2};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::vector3d::Vec3;
use scx_surface::Surface;

use super::error::SheetBlendError;
use super::frames::{Run, Station, Walk};
use super::uses::{Uses, Work};

/// How far a chain's parts that face one way and those that face the other can differ, as a part
/// of them all, and still cancel out: the chain then faces both ways alike. A round rim that runs
/// all but round (past about 330 degrees) is so left as the whole ring is, and not over its face
/// for the sake of its gap.
const EVEN: f64 = 0.15;

/// The angle off a chain (radians) that is only rounding: a direction no further to one side runs
/// along the chain.
const LEVEL: f64 = 1e-9;

/// The most the edge's tangents and the face's normals over a piece turn from one direction
/// (radians): a sixteenth of a circle keeps within 0.2.
const TURN: f64 = 0.3;

/// The part of the chain's length a piece may lie across and be read at its middle, however it
/// turns.
const LEAST: f64 = 1e-6;

/// The most halvings of one edge's pieces, for each of its knot spans and beside those.
const MOST: [usize; 2] = [16, 1024];

/// The halvings of a knot span before the normals are read at points, where they have no cone.
const SAMPLED: u32 = 4;

/// The most spans of a pcurve, and pieces of a surface, a cone is asked for over. A limit on the
/// patches between a net's knots: one whose weights are not proved positive is halved inside, to a
/// fixed depth of six.
pub(super) const BLOCK: usize = 64;

/// A piece of an edge: its parameters, the lesser first, and how often its knot span was halved.
#[derive(Debug, Clone, Copy)]
struct Piece {
    ends: [f64; 2],
    halved: u32,
}

/// An edge and its use of the face it is left by, as its pieces are read.
struct Read<'w> {
    walk: &'w Walk,
    run: usize,
    r: &'w Run,
    f: Face<'w>,
    u: Use<'w>,
    /// Whether the surface's normals have a cone where the edge's middle lies.
    coned: bool,
    /// The size below which a piece is not halved.
    least: f64,
}

impl Walk {
    /// Whether a blend that leaves the chain square to it goes out of the faces `faces` (one a
    /// run; a run without one is passed over), and not back over them: the side that `toward`
    /// lies on along the chain as a whole. One side for all of it: a rim that turns past a
    /// quarter from `toward` still leaves its face the same way there. Out where neither side is
    /// more towards it (a whole ring in a plane, [`EVEN`]).
    ///
    /// The work is paid from `uses` as the module docs say.
    pub(super) fn leaves_outward(
        &self,
        uses: &mut Uses<'_, '_>,
        faces: impl IntoIterator<Item = Option<FaceId>>,
        toward: Vec3,
    ) -> Result<bool, SheetBlendError> {
        let least = LEAST * self.length();
        let (mut sum, mut size, mut length) = (0.0, 0.0, 0.0);
        for (run, (r, face)) in self.runs.iter().zip(faces).enumerate() {
            let Some(face) = face else { continue };
            let (f, u) = uses.on(face, r.edge)?;
            let work = &mut uses.work;
            let mut read = Read {
                walk: self,
                run,
                r,
                f,
                u,
                coned: false,
                least,
            };
            for [a, b] in read.pieces(work)? {
                work.charge(1)?;
                let on = self.on_use(r, f, u, &station(run, r, 0.5 * (a + b)))?;
                let Some(n) = on.normal() else {
                    continue;
                };
                // `tangent x n` summed over the piece: its chord the way the use runs, whatever
                // the curve's speed
                let chord = r.on.curve.point(b) - r.on.curve.point(a);
                let part = (chord * on.sense).cross(n).dot(toward);
                sum += part;
                size += part.abs();
                length += chord.length();
            }
        }
        Ok(sum >= -(EVEN * size).max(LEVEL * length * toward.length()))
    }
}

impl Read<'_> {
    /// The parameters the edge is cut between so that neither it nor the face along it turns past
    /// [`TURN`] over a piece (module docs). In no order.
    fn pieces(&mut self, work: &mut Work<'_>) -> Result<Vec<[f64; 2]>, SheetBlendError> {
        let mut left = spans(self.r, work)?;
        let middle = 0.5 * (self.r.on.interval.min() + self.r.on.interval.max());
        self.coned = half_angle(self.f.surface(), self.u.geom(), [middle; 2], work)?.is_some();
        let most = MOST[0] * left.len() + MOST[1];
        let mut out = Vec::with_capacity(left.len());
        let mut halvings = 0;
        // the widest of a span first, so that a budget of halvings is spent evenly
        while let Some(piece) = left.pop_front() {
            work.charge(1)?;
            let [a, b] = piece.ends;
            let m = 0.5 * (a + b);
            if halvings >= most || !(a < m && m < b) || self.settled(&piece, work)? {
                out.push(piece.ends);
                continue;
            }
            halvings += 1;
            let halved = piece.halved + 1;
            left.extend([[a, m], [m, b]].map(|ends| Piece { ends, halved }));
        }
        Ok(out)
    }

    /// Whether `piece` is read at its middle as it is.
    fn settled(&self, piece: &Piece, work: &mut Work<'_>) -> Result<bool, SheetBlendError> {
        let [a, b] = piece.ends;
        let cone = self.r.on.curve.tangent_cone(a, b);
        let straight = cone.is_some_and(|c| c.half_angle <= TURN);
        if straight {
            let level = if self.coned {
                half_angle(self.f.surface(), self.u.geom(), piece.ends, work)?
                    .is_some_and(|h| h <= TURN)
            } else {
                piece.halved >= SAMPLED && self.normals_agree(piece.ends)?
            };
            if level {
                return Ok(true);
            }
        }
        let across = self.r.on.curve.enclose_over(a, b);
        let wide = [across.x, across.y, across.z].map(|c| c.hi - c.lo);
        Ok(wide.iter().all(|w| *w <= self.least))
    }

    /// Whether the normals at `ends` keep within [`TURN`] of the one midway.
    fn normals_agree(&self, [a, b]: [f64; 2]) -> Result<bool, SheetBlendError> {
        let at = |t: f64| -> Result<Option<Vec3>, SheetBlendError> {
            let s = station(self.run, self.r, t);
            Ok(self.walk.on_use(self.r, self.f, self.u, &s)?.normal())
        };
        let (Some(m), Some(x), Some(y)) = (at(0.5 * (a + b))?, at(a)?, at(b)?) else {
            return Ok(false);
        };
        Ok([x, y].iter().all(|n| m.dot(*n) >= fmath::cos(TURN)))
    }
}

fn station(run: usize, r: &Run, t: f64) -> Station {
    Station {
        run,
        t,
        p: r.on.curve.point(t),
    }
}

/// The half angle of a cone proved to hold the normals of `surface` along the use `geom` between
/// `ends`. `None` where it has none, and where it would take more than [`BLOCK`] spans of the
/// pcurve or pieces of the surface: then none is read. Each past the first is charged.
pub(super) fn half_angle(
    surface: &Surface,
    geom: &UseGeom,
    ends: [f64; 2],
    work: &mut Work<'_>,
) -> Result<Option<f64>, SheetBlendError> {
    let uv = match geom {
        UseGeom::Pcurve { curve, .. } => {
            let spans = spans_under(curve, ends);
            if spans > BLOCK {
                return Ok(None);
            }
            work.charge(spans as u64 - 1)?;
            let q = curve.enclose_boxed_over(ends[0], ends[1]);
            Extent2d::from_bounds(q.x.lo, q.y.lo, q.x.hi, q.y.hi)
        }
        UseGeom::Point(p) => Extent2d::from_corners(*p, *p),
    };
    let Some(uv) = uv else { return Ok(None) };
    let Some(pieces) = surface.normal_pieces(uv, BLOCK) else {
        return Ok(None);
    };
    work.charge((pieces as u64).saturating_sub(1))?;
    Ok(surface.normal_cone_over(uv).map(|(_, half)| half))
}

/// How many spans of `curve` are read over `ends`, at least one.
fn spans_under(curve: &Curve2, [a, b]: [f64; 2]) -> usize {
    match curve {
        Curve2::Nurbs(n) => {
            let past = n.knots().partition_point(|&k| k <= a);
            1 + n.knots().partition_point(|&k| k < b).saturating_sub(past)
        }
        Curve2::OnChart(c) => c.spans_over(a, b),
        _ => 1,
    }
}

/// The run's interval cut at its curve's knots.
fn spans(r: &Run, work: &mut Work<'_>) -> Result<VecDeque<Piece>, SheetBlendError> {
    let (lo, hi) = (r.on.interval.min(), r.on.interval.max());
    let knots = match &r.on.curve {
        Curve::Nurbs(n) => {
            let ks = n.knots();
            ks.get(ks.partition_point(|&k| k <= lo)..ks.partition_point(|&k| k < hi))
                .unwrap_or_default()
        }
        _ => &[],
    };
    let mut out = VecDeque::new();
    let mut from = lo;
    for &k in knots.iter().chain([&hi]) {
        if k < hi {
            work.charge(1)?;
        }
        if from < k {
            out.push_back(Piece {
                ends: [from, k],
                halved: 0,
            });
            from = k;
        }
    }
    Ok(out)
}
