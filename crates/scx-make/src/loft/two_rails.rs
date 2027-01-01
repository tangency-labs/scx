// Derived from solidcore `solidcore/crates/solidcore/src/sweep/loft_rails.rs` (`sweep_two_rails`,
// `rail_at`, `chord_frame` and `Birail`) at commit 03e16c9ee766de5b9b1ced845e5149d62ff493b8.
// Upstream record (verbatim from that file): Upstream: none (not in SMLib). The station
// maps are SolidCraft's (`crates/kernel/src/ loft_rails.rs` at 52afe21: `railed`,
// `station_map`, `rail`, `centroid`), moved into the kernel so no application builds them;
// the certificate and the placement of the stations are new (tangency-labs/solidcore#3140,
// its hull case).
// Changes: the profile is one curve (a caller joins its pieces first), so its ends are the
// curve's; a profile whose start is on the second rail is run the other way rather than the
// rails swapped, so the certificate keeps the rails in the order given; the stations are
// placed and certified by MK10's loop, which refuses a span unproved at the cap
// (`RailPastStationCap`, PF1775); the skin degree is the
// loft's, `min(3, wires - 1)`, not an option. Errors are typed.

//! [`sweep_two_rails`]: one open profile swept along two rails (research 75 §4.1; task
//! `MK10b`; the NURBS Book §10.4's birail).
//!
//! The profile starts on the first rail's start and ends on the second's. At the common
//! parameter `f` of the rails (each rail's domain mapped linearly onto `[0, 1]`) the chord
//! runs from the first rail's point to the second's, and the direction of travel is the mean
//! of the rails' unit tangents made square to it. The station there is the profile moved from
//! the start's frame to that one ([`RailFit`]): its start onto the first rail, the start's
//! chord onto the chord sized by their lengths, the start's travel onto the travel, and the
//! third way sized as the chord ([`RailFit::Scale`]) or kept ([`RailFit::Stretch`]). So the
//! station's ends are on the rails, at the profile's `u = 0` and `u = 1`.
//!
//! The stations are skinned open, of degree `min(3, wires - 1)`, at `v = f`, and MK10's loop
//! ([`loft_guided`](super::loft_guided)) adds them until each rail is certified within the
//! tolerance of the skin's edge (`u = 0` for the first rail, `u = 1` for the second), or
//! refuses at the cap
//! ([`LoftRefusal::RailPastStationCap`](super::LoftRefusal::RailPastStationCap)). The sheet is
//! the skin's one face.
//!
//! Two parallel line rails and a line between them sweep a planar strip exactly; diverging
//! line rails scale the profile in closed form.
//!
//! **Refused**, naming why: a profile closed (its ends within the resolution), not finite, or
//! whose ends are not on the rails' starts; rails starting the opposite ways; a station where
//! the rails come together, or run along the chord; and a tolerance not above the resolution.

use scx_brep::op::Cx;
use scx_num::budget::{Budget, Stop};
use std::sync::Arc;

use scx_brep::{Document, FaceId};
use scx_num::units::Accuracy;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, CompatibleCurves, NurbsCurve};
use scx_nurbs_surface::fit::Edge;
use scx_nurbs_surface::skin::{Skin, Skinned, skin};

use super::build::LoftCertificate;
use super::error::{LoftError, LoftRefusal};
use super::guide::{
    Around, Guides, RailNode, Rounds, Skins, Start, Wire, WireAt, check_tolerance, rounds,
};
use super::runs::{REMOVAL, on_knots, spans_apart};
use super::warp::{point_at, points_of, with_points};
use crate::Made;
use crate::error::MakeError;
use crate::face::Bound;
use crate::face_nurbs::nurbs_face;
use crate::sweep::{RailFit, apply, rail_map};

/// The sheet of a two-rail sweep.
#[derive(Debug, Clone, PartialEq)]
pub struct RailSheet {
    /// Its one face.
    pub face: FaceId,
    /// How it was made and proved: each rail's bound on each span, rail 0 on the skin's
    /// `u = 0` edge and rail 1 on its `u = 1` edge.
    pub certificate: LoftCertificate,
}

/// `profile` (open, a clamped NURBS curve, its start on the start of `rails[0]` and its end
/// on the start of `rails[1]`, or the other way round) swept along the two `rails` within
/// `tolerance`, the profile sized by `fit` (the [module](self)'s construction).
///
/// The work is [`loft_guided`](super::loft_guided)'s, with per station two rail
/// evaluations and the profile's control points moved.
///
/// # Errors
///
/// [`MakeError::Loft`] with a [`LoftError`]: the refusals the [module](self) names,
/// [`loft_guided`](super::loft_guided)'s; the sheet's constructor's.
pub fn sweep_two_rails(
    profile: &NurbsCurve<3>,
    rails: &[NurbsCurve<3>; 2],
    fit: RailFit,
    tolerance: Accuracy,
    cx: &mut Cx<'_>,
) -> Result<Made<RailSheet>, MakeError> {
    let mut budget = cx.budget();
    let made = sweep_two_rails_within(profile, rails, fit, tolerance, cx, &mut budget);
    cx.scratch.note_charged(budget.used());
    made
}

/// [`sweep_two_rails`] under the caller's `budget`.
#[allow(clippy::too_many_arguments)]
fn sweep_two_rails_within(
    profile: &NurbsCurve<3>,
    rails: &[NurbsCurve<3>; 2],
    fit: RailFit,
    tolerance: Accuracy,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Made<RailSheet>, MakeError> {
    let doc = cx.doc;
    let stop = cx.stop;
    check_tolerance(tolerance, *doc)?;
    let res = doc.resolution().zone().mm();
    let birail = Birail::new(profile, rails, fit, res)?;
    let first = Start {
        curve: birail.profile.clone(),
        place: (0, 0.0),
        v: 0.0,
    };
    let last = Start {
        curve: birail.placed(1.0)?,
        place: (0, 1.0),
        v: 1.0,
    };
    let skin_of = |wires: &CompatibleCurves<3>,
                   v: &[f64],
                   _corners: &[usize],
                   _places: &[(usize, f64)],
                   _budget: &mut Budget,
                   _stop: &Stop|
     -> Result<Skinned<3>, LoftError> {
        let degree = wires.count().saturating_sub(1).min(3);
        let open = Skin::Open {
            start: Edge::Point,
            end: Edge::Point,
        };
        Ok(skin(wires, v, degree, &open)?)
    };
    let done = rounds(
        vec![first, last],
        1.0,
        &birail,
        Skins::Guided,
        tolerance,
        &skin_of,
        Around::Open,
        None,
        budget,
        stop,
    )?;
    sheet(done, *doc)
}

/// The one face of `done`'s skin (every span proved within the tolerance), and its
/// certificate.
pub(super) fn sheet(done: Rounds, doc: Document) -> Result<Made<RailSheet>, MakeError> {
    let surface = done.skinned.surface;
    let made = nurbs_face(
        &crate::face_nurbs::face_surface(Arc::new(surface.clone())),
        &surface,
        &Bound::Box(surface.domain()),
        // a box has no oblique side, so nothing is charged
        &mut Budget::unlimited(),
        doc,
    )?;
    Ok(Made {
        body: made.body,
        faces: RailSheet {
            face: made.faces,
            certificate: LoftCertificate {
                through: done.skinned.through,
                wires: done.wires,
                spans: done.spans,
                held: done.held,
                limited: None,
            },
        },
    })
}

/// A two-rail sweep's construction: its profile on `[0, 1]`, run so its start is on the
/// first rail, and the frame it is drawn in at the start.
struct Birail<'a> {
    profile: NurbsCurve<3>,
    rails: &'a [NurbsCurve<3>; 2],
    /// The first rail's start, where the profile's start lies.
    origin: Point3,
    /// The direction of travel at the start.
    along: Vec3,
    /// The unit chord at the start.
    across: Vec3,
    /// The chord's length at the start.
    length: f64,
    size: f64,
    fit: RailFit,
}

/// A rail at a common parameter: its own parameter, the point and the unit tangent.
struct RailAt {
    t: f64,
    p: Point3,
    d: Vec3,
}

impl<'a> Birail<'a> {
    fn new(
        profile: &NurbsCurve<3>,
        rails: &'a [NurbsCurve<3>; 2],
        fit: RailFit,
        res: f64,
    ) -> Result<Self, LoftError> {
        let refused = |r| LoftError::Refused(r);
        let points = points_of(profile);
        if points
            .iter()
            .any(|p| !p.to_array().iter().all(|x| x.is_finite()))
        {
            return Err(refused(LoftRefusal::NotFinite { section: 0 }));
        }
        let mut curve = unit(profile)?;
        let (a0, b0) = (point_at(&curve, 0.0)?, point_at(&curve, 1.0)?);
        if a0.distance(b0) <= res {
            return Err(refused(LoftRefusal::ProfileClosed));
        }
        let [r0, r1] = rails;
        let (s0, s1) = (rail_at(r0, 0.0)?, rail_at(r1, 0.0)?);
        if s1.p.distance(a0) <= res && s0.p.distance(b0) <= res {
            curve = unit(&curve.reversed())?;
        } else if !(s0.p.distance(a0) <= res && s1.p.distance(b0) <= res) {
            return Err(refused(LoftRefusal::ProfileOffRails));
        }
        if s0.d.dot(s1.d) <= 0.0 {
            return Err(refused(LoftRefusal::RailsOpposite));
        }
        let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        for q in &points {
            let q = q.to_array();
            for ((l, h), &x) in lo.iter_mut().zip(hi.iter_mut()).zip(q.iter()) {
                *l = l.min(x);
                *h = h.max(x);
            }
        }
        let chord = s1.p - s0.p;
        let size = Point3::from_array(lo)
            .distance(Point3::from_array(hi))
            .max(chord.length());
        let (across, along) = chord_frame(chord, s0.d, s1.d, size, 0.0)?;
        Ok(Self {
            profile: curve,
            rails,
            origin: s0.p,
            along,
            across,
            length: chord.length(),
            size,
            fit,
        })
    }

    /// The rails at the common parameter `f`.
    fn at(&self, f: f64) -> Result<[RailAt; 2], LoftError> {
        let [r0, r1] = self.rails;
        Ok([rail_at(r0, f)?, rail_at(r1, f)?])
    }

    /// The profile placed at the common parameter `f`.
    fn placed(&self, f: f64) -> Result<NurbsCurve<3>, LoftError> {
        let [a, b] = self.at(f)?;
        let chord = b.p - a.p;
        let (across, along) = chord_frame(chord, a.d, b.d, self.size, f)?;
        let m = rail_map(
            self.along,
            self.across,
            along,
            across,
            chord.length() / self.length,
            self.fit,
        );
        let moved: Vec<Point3> = points_of(&self.profile)
            .into_iter()
            .map(|x| a.p + apply(&m, x - self.origin))
            .collect();
        with_points(&self.profile, &moved)
    }
}

impl Guides for Birail<'_> {
    fn rails(&self) -> &[NurbsCurve<3>] {
        self.rails
    }

    fn nodes(&self, wire: &Wire<'_>) -> Result<Vec<RailNode>, LoftError> {
        let f = match wire.at {
            WireAt::Section(0) => 0.0,
            WireAt::Section(_) => 1.0,
            WireAt::Station { f, .. } => f,
        };
        let [a, b] = self.at(f)?;
        Ok(vec![
            RailNode { t: a.t, u: 0.0 },
            RailNode { t: b.t, u: 1.0 },
        ])
    }

    fn station(
        &self,
        _span: usize,
        f: f64,
        _skin: &NurbsCurve<3>,
    ) -> Result<NurbsCurve<3>, LoftError> {
        self.placed(f)
    }
}

/// `c` on `[0, 1]`: its knots mapped linearly, its points and weights kept, a rational curve's as
/// the homogeneous points it holds ([`on_knots`]), which are not made again. The mapped knots
/// round, which bends the curve where a span is only some roundings long: a curve with a span
/// whose length changes by more than [`REMOVAL`] roundings of it, the share a removed knot may
/// move a curve by, has its spans taken apart first ([`spans_apart`]), so that a knot that moves
/// changes the parameter and not the shape. The knots outside the domain of a curve that is not
/// clamped shape its end spans too, so the spans between them are held alike; taken apart, the
/// curve is clamped on its own parameters and has no such knots.
///
/// # Errors
///
/// [`LoftRefusal::SpansTooShort`] where two knots of the domain come to one number.
// perf: one pass over the knots and one over the domain's distinct ones; a curve taken apart has
// up to its degree of copies put in at each inner knot.
pub(super) fn unit(c: &NurbsCurve<3>) -> Result<NurbsCurve<3>, LoftError> {
    let d = c.domain();
    let (a, w) = (d.min(), d.max() - d.min());
    let at = |k: f64| (k - a) / w;
    let breaks: Vec<f64> = c.knot_vector().breakpoints().map(|(k, _)| k).collect();
    let one = |s: &[f64]| matches!(s, [lo, hi] if at(*lo) >= at(*hi));
    if breaks.windows(2).any(one) {
        return Err(LoftError::Refused(LoftRefusal::SpansTooShort));
    }
    // Every knot's step to the next, those outside the domain too: the basis is ratios of sums of
    // them. A step that overflows is not held.
    let held = |s: &[f64]| {
        matches!(s, [lo, hi]
            if ((at(*hi) - at(*lo)) * w - (hi - lo)).abs() <= REMOVAL * f64::EPSILON * (hi - lo))
    };
    let apart = if c.knots().windows(2).all(held) {
        None
    } else {
        Some(spans_apart(c)?)
    };
    let c = apart.as_ref().unwrap_or(c);
    on_knots(c, c.knots().iter().map(|&k| at(k)).collect())
}

/// Rail `c` at the common parameter `f`.
fn rail_at(c: &NurbsCurve<3>, f: f64) -> Result<RailAt, LoftError> {
    let d = c.domain();
    let t = if f >= 1.0 {
        d.max()
    } else {
        d.min() + (d.max() - d.min()) * f
    };
    let side = if f >= 1.0 {
        Approach::Below
    } else {
        Approach::Above
    };
    let [p, dp] = c.derivs::<2>(t, side)?;
    let d = Vec3::from_array(dp)
        .normalized()
        .ok_or(LoftError::Refused(LoftRefusal::NoTravel { f }))?;
    Ok(RailAt {
        t,
        p: Point3::from_array(p),
        d: d.as_vec(),
    })
}

/// The unit chord and the direction of travel at `f`: the chord between the rails' points,
/// and the mean of their unit tangents `t0`, `t1` made square to it.
fn chord_frame(
    chord: Vec3,
    t0: Vec3,
    t1: Vec3,
    size: f64,
    f: f64,
) -> Result<(Vec3, Vec3), LoftError> {
    if chord.length().is_nan() || chord.length() <= 1e-6 * size.max(1e-9) {
        return Err(LoftError::Refused(LoftRefusal::ChordShrinks { f }));
    }
    let across = chord
        .normalized()
        .ok_or(LoftError::Refused(LoftRefusal::ChordShrinks { f }))?
        .as_vec();
    let mean = (t0 + t1) * 0.5;
    let along = mean - across * mean.dot(across);
    if along.length().is_nan() || along.length() <= 1e-6 {
        return Err(LoftError::Refused(LoftRefusal::NoTravel { f }));
    }
    let along = along
        .normalized()
        .ok_or(LoftError::Refused(LoftRefusal::NoTravel { f }))?
        .as_vec();
    Ok((across, along))
}
