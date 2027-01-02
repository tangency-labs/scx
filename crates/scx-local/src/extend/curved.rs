// Written for solidcorex. Apache-2.0.
//! A trimmed edge of a one-face sheet grown by growing the trim within the surface: on a curved
//! analytic surface an edge whose curves at a distance have no closed form (an ellipse or a
//! NURBS curve on a cylinder, cone, sphere or torus), and on a NURBS surface any edge of a face
//! trimmed within it (holes, not the surface's whole box, or the edge along no one side of it:
//! the pin's ops `one_face` over `trimmed_within`); and an edge along a whole side of a curved
//! face's box past which one step of the surface would not be one distance (a loft's end, a
//! cone's ruling, a sphere's or torus's meridian: [`uneven`], the pin's `all_along`,
//! solidcore#33017), so that every point of the new edge is the distance from the old one
//! across the surface. The pin's
//! `topology::brep::trim_extend::curved::extend_trim_on_surface`, its `trimmed`, `corner`,
//! `offset_by_pieces`, `geodesic`, `piece`, `crosses_itself`, `grown` and `sides_crossed`. An
//! analytic surface is itself past any box, so it needs no continuation and the face keeps
//! it; a NURBS surface is continued past the sides of its box the new trim crosses
//! ([`Grow::curved_trim`]).
//!
//! - The picked edge moves `by` outward across the surface to its geodesic offset
//!   ([`scx_surface::geodesic_offset`]), measured at the stations' span middles and quarter
//!   points ([`scx_surface::GeodesicOffset::worst`]) within a tenth of the tolerance.
//! - Each neighbour is carried on along the geodesic leaving its end along its end tangent
//!   ([`scx_surface::geodesic_from`], [`REACH`] times the distance long, within the work box's
//!   part of the surface) to where it meets the moved edge: the moved edge's end where the
//!   geodesic passes through it, else where it crosses the moved edge, else where it crosses
//!   the moved edge carried on past its end along its own geodesic, which is then added as an
//!   edge from the moved end to the corner (on a cylinder a helix). The crossings are
//!   [`Curve::meetings_under`] (scx's `global_curve_intersect`, the pin's `intersect_curves`).
//! - A straight neighbour whose carried piece is straight too (a ruling) is lengthened to the
//!   corner; any other (a circle round a cylinder, an ellipse, a NURBS curve) is kept and its
//!   carried piece added as an edge of its own from its end to the corner.
//! - A neighbour that runs along the picked edge where they meet, and does not leave it outward, is
//!   kept, and the geodesic runs square to the picked edge instead ([`super::beside`]).
//! - A grown trim crossing its own outline is [`ExtendRefusal::Crosses`]; an offset that folds
//!   over itself (the distance past the edge's radius of curvature on the surface) is
//!   [`ExtendRefusal::Folds`].
//!
//! - An edge with interior knots is offset piece by piece between them and the pieces joined; pieces whose offsets do not meet (a corner within the edge) are
//!   [`ExtendUnsupported::Kinked`].
//!
//! Sampled: the offset and the geodesics are measured, not proved (owing
//! [`Owed::GeodesicOffset`], pending), and so are crossings of the meetings' sampled arm under
//! [`Proofs::Sample`]. Under [`Proofs::Prove`] the moved edge's distance from the surface is
//! bounded all along (the pin's `moved_edge_gap`, the Prove arm of that check): proved past
//! the tolerance, [`ExtendUnsupported::OffSurface`].
//!
//! The sides crossed are found by reading each new curve at 33 points, as the pin samples them
//! (a curve bulging past a side between two points by less than its sag is missed): sampled,
//! the pin's method; the continuation itself is exact. A NURBS continuation keeps the
//! surface's parameters, so the face faces as it did and is never turned over (the pin's
//! `turn_over` where the normal turned has nothing to do). The pin continues a surface a
//! shorter distance where its extension refuses naming one (a retry in `grown`); that retry
//! is not ported: the refusal stands ([`ExtendRefusal::TooFar`] and the extension's others).
//!
//! Differences from the pin, in scx idiom: the outward side is read from the face's use of the
//! edge (the face lies to the left of its uses, as [`Grow::outward`] reads it) where the pin
//! reads the loop's winding (`winds_left`); the geodesics run within the work box's part of
//! the surface ([`Work::extent`](crate::replace::Work)) where the pin grows the surface's box
//! by `GROWTH` times the distance; the crossings use the body's intersection tolerance where
//! the pin's `intersect_curves` uses its fixed `0.001`. A conic is offset as one piece (the pin
//! cuts it at its rational quarters' knots, where it is smooth). The pin's Level2 validity
//! check after the build is not ported (scx's ops do not check themselves).

use super::{
    Added, BTreeMap, BTreeSet, Basis, Boundary, Continuation, Curve, Definition, EdgeId, EdgeShape,
    Entity, ExtendRefusal, ExtendUnsupported, Extent1d, FaceId, Grow, Leaves, Leg, Length, Line,
    LocalDefect, LocalError, Owing, Plan, Point2, Point3, Sense, Surface, Vec3, VertexId, absent,
    slot,
};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::domain::ParamDomain;
use scx_num::eft::two_prod;
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::invert::Inversion;
use scx_nurbs::Approach;
use scx_nurbs_surface::ParamAxis;
use scx_surface::{
    Aim, GapError, GeodesicOffsetError, HoldError, PastSide, Ray, Short, Side, curve_surface_gap,
    extend_to_hold, geodesic_end, geodesic_from, geodesic_leaves, geodesic_offset, spans_period,
};

/// How long, as a multiple of the distance, the geodesics are that a neighbour and the moved
/// edge's ends are carried along to find a corner (the pin's `trim_extend::curved::REACH`): a
/// neighbour meeting the moved edge at an angle `a` meets it `distance / sin a` from where it
/// leaves the face, so 2 finds every corner whose neighbour meets it at 30 degrees or more.
pub(super) const REACH: f64 = 2.0;

/// The fraction of the tolerance below which the bound on a moved edge's distance from its
/// surface stops tightening (the pin's `trim_extend::curved::GAP_BOUND_FLOOR`: the bound is
/// held to the tolerance, so a hundredth of it is the scale asked).
const GAP_BOUND_FLOOR: f64 = 1.0e-2;

/// How far past its box, as a multiple of the distance, an analytic surface's trim is looked
/// for, and a Tangent or Curvature continuation is made past each side crossed (the pin's
/// `trim_extend::curved::GROWTH`): the moved edge lies within the distance of the face across
/// the surface, and each geodesic finding a corner within [`REACH`] times it from there, so
/// `1 + REACH`. A surface continued as itself goes as far as the geodesics do instead
/// ([`Grow::held`]).
const GROWTH: f64 = 1.0 + REACH;

/// Even steps along the picked edge between the geodesics a surface is continued to hold: the
/// offset's own first stations ([`scx_surface::geodesic_offset`]).
const HELD_STEPS: u32 = 16;

/// How far past a side of the box the moved edge's geodesics may end, where the surface is not
/// continued past it (a tube's sharp corner): as far as they are read. The edge is held to the
/// surface afterwards, to the body's tolerance ([`Grow::moved_edge_gap`], [`Grow::sides_crossed`]),
/// and one within that is right though it ends past the geodesics' own settling.
const MOVED_PAST: PastSide = PastSide::Read;

/// Steps read along each new curve of the grown trim, its ends included (33 points), to find
/// the sides of the box it crosses (the pin's `trim_extend::curved::SAMPLES`): a curve bulging
/// past a side between two points by less than its sag there, `(L / 32)^2 / (8 r)` for a curve
/// `L` long curving at radius `r`, is missed.
const SAMPLES: u32 = 32;

/// The sides of a box in the pin's `BoxSide::ALL` order.
const SIDES: [Boundary; 4] = [
    Boundary::UMin,
    Boundary::UMax,
    Boundary::VMin,
    Boundary::VMax,
];

/// The one face of `sheet` and the one edge picked on it, where there is one of each.
fn one_of_each<'b>(
    sheet: &'b scx_brep::Brep,
    picked: &BTreeSet<EdgeId>,
) -> Option<(scx_brep::Face<'b>, EdgeId)> {
    let mut faces = sheet.faces();
    let (Some(f), None) = (faces.next(), faces.next()) else {
        return None;
    };
    let mut it = picked.iter();
    let (Some(&e), None) = (it.next(), it.next()) else {
        return None;
    };
    Some((f, e))
}

/// Whether `sheet`'s picked edge takes this route whatever the distance's measure (module
/// docs), chosen up front from the geometry: one face, one edge picked, the face growing its
/// trim within its surface for it ([`trims_within`]). `band`: how near a pcurve must run to a
/// side of the box to run along it.
pub(super) fn takes_curved_trim(
    sheet: &scx_brep::Brep,
    picked: &BTreeSet<EdgeId>,
    band: f64,
) -> bool {
    one_of_each(sheet, picked).is_some_and(|(f, e)| trims_within(f, e, band))
}

/// Whether `sheet`, one face grown past its picked edges by its surface's extension, is asked a
/// distance `d` one step of that extension does not make all along one of them ([`uneven`]),
/// chosen up front from the geometry: it takes this route first, so that every
/// point of the new edge is the distance from the old one ([`Grow::all_along`]).
///
/// # Errors
///
/// [`ExtendRefusal::SeveralUneven`] for several edges picked on one face, one of them so, and
/// two of them sharing a corner;
/// [`ExtendRefusal::UnevenInSheet`] for a face of a sheet of several that would step so.
pub(super) fn steps_unevenly(
    sheet: &scx_brep::Brep,
    picked: &BTreeSet<EdgeId>,
    band: f64,
    d: f64,
    how: Continuation,
    seams: &mut super::Seams,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, LocalError> {
    // An analytic face run off flat is judged by [`Grow::flat`]: this route follows the
    // surface, which bends.
    let off_surface = |f: scx_brep::Face<'_>| {
        how == Continuation::Ruled
            && !matches!(f.surface(), Surface::Nurbs(_) | Surface::Procedural(_))
    };
    if let Some((f, e)) = one_of_each(sheet, picked) {
        return Ok(!off_surface(f) && !trims_within(f, e, band) && uneven(f, e, band, d, how)?);
    }
    let mut faces = sheet.faces();
    if let (Some(f), None) = (faces.next(), faces.next()) {
        let mut any = false;
        for &e in picked.iter().filter(|_| !off_surface(f)) {
            any |= uneven(f, e, band, d, how)?;
        }
        let mut corners: BTreeSet<VertexId> = BTreeSet::new();
        for u in f
            .uses()
            .filter(|u| any && picked.contains(&u.record().edge))
        {
            if !corners.insert(u.start().id()) || !corners.insert(u.end().id()) {
                return Err(ExtendRefusal::SeveralUneven(f.id()).into());
            }
        }
        return Ok(any);
    }
    let even =
        |f: scx_brep::Face<'_>| matches!(f.surface(), Surface::Plane(_) | Surface::Cylinder(_));
    if sheet.faces().all(even) {
        return Ok(false);
    }
    for (f, e) in super::steps(sheet, picked, seams, budget, stop)? {
        let f = sheet.face(f).ok_or_else(|| absent(f.into()))?;
        if !off_surface(f) && !trims_within(f, e, band) && uneven(f, e, band, d, how)? {
            return Err(ExtendRefusal::UnevenInSheet(f.id()).into());
        }
    }
    Ok(false)
}

/// Whether face `f`'s surface is straight square to its edge `e` however far it runs on (the
/// pin's `straight_across`), proved by their forms: a plane; a cylinder or cone past a circle
/// square to its axis; a net that is one straight span across, its rulings all one way
/// ([`rulings`]), past an edge square to them all along ([`square_to`]). Continued as itself there
/// it is its flat run-off. The rulings and the edge are each held within half the angle that moves
/// the end of a run `d` long by `tol`.
///
/// Proved where the pin reads stations along the edge. What is not proved so (a net whose rulings
/// turn, as a cone's form) is not told straight, and has no flat run-off of its own
/// ([`ExtendUnsupported::FlatRunOff`]).
pub(super) fn straight_across(f: scx_brep::Face<'_>, e: EdgeId, d: f64, tol: f64) -> bool {
    let tilt = 0.5 * tol / d.max(tol);
    let Some(edge) = f.uses().find(|u| u.record().edge == e) else {
        return false;
    };
    let EdgeShape::Curve { curve, interval } = &edge.edge().geometry().shape else {
        return false;
    };
    let square_circle = |axis: Vec3| {
        matches!(curve, Curve::Circle(c)
            if c.frame().z().as_vec().cross(axis).length() <= tilt)
    };
    match f.surface() {
        Surface::Plane(_) => true,
        Surface::Cylinder(c) => square_circle(c.frame().z().as_vec()),
        Surface::Cone(c) => square_circle(c.frame().z().as_vec()),
        Surface::Nurbs(n) => {
            rulings(n, tilt).is_some_and(|along| square_to(curve, *interval, along, tilt))
        }
        _ => false,
    }
}

/// The largest length of the vectors in `v`, rounded up, and the least.
fn lengths(v: Vec3<Ivl>) -> [f64; 2] {
    let l = (v.x.square() + v.y.square() + v.z.square()).sqrt();
    [l.hi, l.lo]
}

/// `v` as a point interval.
fn exactly(v: Vec3) -> Vec3<Ivl> {
    Vec3::new(Ivl::from(v.x), Ivl::from(v.y), Ivl::from(v.z))
}

/// The point the homogeneous row `h` of weight `w` is, enclosed: the curve and the surface are
/// their stored homogeneous rows, and their points those rounded.
fn placed(h: [f64; 3], w: f64) -> Vec3<Ivl> {
    let [x, y, z] = h.map(|x| Ivl::from(x) / Ivl::from(w));
    Vec3::new(x, y, z)
}

/// The one direction (unit) of the rulings of `n`, a net of one straight span one way, where
/// every ruling is proved within the tangent `tilt` of it; `None` for any other net.
///
/// A ruling joins the points of the span's two rows at one parameter `t`, `sum b_i p_i` and `sum
/// c_i q_i`, with `b` and `c` the rows' basis functions times their weights, divided by their
/// sums. Where the rows' weights are in one ratio `b = c`, and the ruling is a mean of the legs
/// `q_i - p_i` with weights that are positive and sum to one: within `tilt` of the direction where
/// each leg is. Where they are not it is no mean of the legs, whatever those are: legs all one way
/// give rulings that turn. Ratios within `1 +- r` of the first move a mean of points within `D` of
/// one of them by at most `2 r D / (1 - r)`, which each leg then has to spare.
fn rulings(n: &scx_nurbs_surface::NurbsSurface<3>, tilt: f64) -> Option<Vec3> {
    let net = n.weighted_points().unwrap_or_else(|| n.points());
    let one = Ivl::from(1.0);
    // two rows, each a point and its weight
    let straight = |axis: ParamAxis, rows: [Vec<([f64; 3], f64)>; 2]| {
        if n.degree(axis) != 1 {
            return None;
        }
        let [p, q] = &rows;
        let (first, last) = (p.first()?, q.first()?);
        let (mut r, mut spread) = (0.0_f64, 0.0_f64);
        let mut legs = Vec::with_capacity(p.len());
        for (a, b) in p.iter().zip(q) {
            let ratio =
                (Ivl::from(b.1) * Ivl::from(first.1)) / (Ivl::from(a.1) * Ivl::from(last.1));
            r = r.max((ratio - one).mag());
            let end = placed(b.0, b.1);
            spread = spread.max(lengths(end - placed(last.0, last.1))[0]);
            legs.push(end - placed(a.0, a.1));
        }
        // (a ratio exactly one, and only that, moves nothing)
        let same = p
            .iter()
            .zip(q)
            .all(|(a, b)| two_prod(b.1, first.1) == two_prod(a.1, last.1));
        let moved = if same {
            Ivl::from(0.0)
        } else {
            Ivl::from(2.0) * Ivl::from(r) * Ivl::from(spread) / (one - Ivl::from(r))
        };
        let along = legs
            .iter()
            .find_map(|l| Vec3::new(l.x.mid(), l.y.mid(), l.z.mid()).normalized())?
            .as_vec();
        let a = exactly(along);
        let moved = moved * Ivl::from(lengths(a)[0]);
        let parallel = |l: &Vec3<Ivl>| {
            let off = Ivl::from(lengths(l.cross(a))[0]) + moved;
            let on = l.dot(a) - moved;
            on.is_positive() && (Ivl::from(tilt) * on - off).lo >= 0.0
        };
        (r < 1.0 && legs.iter().all(parallel)).then_some(along)
    };
    let weight = |row: usize, col: usize| {
        n.weights()
            .map_or(Some(1.0), |w| w.row(row)?.get(col).copied())
    };
    if net.ncols() == 2 {
        let side = |col: usize| {
            net.rows()
                .enumerate()
                .map(|(i, r)| Some((*r.get(col)?, weight(i, col)?)))
                .collect::<Option<Vec<_>>>()
        };
        if let Some(along) = straight(ParamAxis::V, [side(0)?, side(1)?]) {
            return Some(along);
        }
    }
    if net.nrows() == 2 {
        let side = |row: usize| {
            net.row(row)?
                .iter()
                .enumerate()
                .map(|(j, p)| Some((*p, weight(row, j)?)))
                .collect::<Option<Vec<_>>>()
        };
        return straight(ParamAxis::U, [side(0)?, side(1)?]);
    }
    None
}

/// Pieces a span of an edge's curve is cut into at most in bounding its speed from below.
const SPEEDS: u32 = 16;

/// Whether `curve` over `over` is proved square to the unit `along` within `tilt`: no tangent of
/// it has more than that part of its length along it.
fn square_to(curve: &Curve, over: Extent1d, along: Vec3, tilt: f64) -> bool {
    let a = exactly(along);
    let off_plane =
        |z: Vec3| (Ivl::from(tilt) - Ivl::from(lengths(exactly(z).cross(a))[0])).lo >= 0.0;
    match curve {
        Curve::Line(l) => {
            let t = exactly(l.direction());
            (Ivl::from(tilt) * Ivl::from(lengths(t)[1]) - Ivl::from(t.dot(a).mag())).lo >= 0.0
        }
        Curve::Circle(c) => off_plane(c.frame().z().as_vec()),
        Curve::Ellipse(c) => off_plane(c.frame().z().as_vec()),
        Curve::Nurbs(c) => net_square_to(c, curve, over, a, tilt).unwrap_or(false),
        _ => false,
    }
}

/// [`square_to`] for the NURBS curve `c` (`curve`), span by span. With `x_i` the control points'
/// lengths along `a` from the first, the point's is `A / w`, `A` the spline of `w_i x_i`, and its
/// derivative `(A' - (A / w) w') / w`: at most `(A' + x w') / w` over the span's own points, each
/// derivative the largest of its control differences'. The curve's speed is at least that of the
/// pieces the span is cut into.
fn net_square_to(
    c: &scx_nurbs::NurbsCurve<3>,
    curve: &Curve,
    over: Extent1d,
    a: Vec3<Ivl>,
    tilt: f64,
) -> Option<bool> {
    let p = c.degree();
    let knots = c.knots();
    let rows = c.weighted_points().unwrap_or_else(|| c.points());
    let weight = |i: usize| c.weights().map_or(Some(1.0), |w| w.get(i).copied());
    let from = placed(*rows.first()?, weight(0)?);
    // each control point's weight, and its length along `a` times it
    let mut nets = Vec::with_capacity(rows.len());
    for (i, &h) in rows.iter().enumerate() {
        let w = weight(i)?;
        nets.push((Ivl::from(w), (placed(h, w) - from).dot(a)));
    }
    for k in p..rows.len() {
        let (lo, hi) = (*knots.get(k)?, *knots.get(k + 1)?);
        let (lo, hi) = (lo.max(over.min()), hi.min(over.max()));
        if hi <= lo {
            continue;
        }
        let near = nets.get(k - p..=k)?;
        let (mut far, mut least) = (0.0_f64, f64::INFINITY);
        for (w, x) in near {
            far = far.max(x.mag());
            least = least.min(w.lo);
        }
        let mut turn = [0.0_f64; 2];
        for i in k - p + 1..=k {
            let ((w0, x0), (w1, x1)) = (*nets.get(i - 1)?, *nets.get(i)?);
            let rate =
                Ivl::from(p as f64) / (Ivl::from(*knots.get(i + p)?) - Ivl::from(*knots.get(i)?));
            for (t, d) in turn.iter_mut().zip([w1 * x1 - w0 * x0, w1 - w0]) {
                *t = t.max((d * rate).mag());
            }
        }
        let [rise, thin] = turn.map(Ivl::from);
        let climb = (rise + Ivl::from(far) * thin) / Ivl::from(least);
        let mut slow = f64::INFINITY;
        let at = |i: u32| {
            if i == SPEEDS {
                hi
            } else {
                lo + (hi - lo) * f64::from(i) / f64::from(SPEEDS)
            }
        };
        for i in 0..SPEEDS {
            let (s, e) = (at(i), at(i + 1));
            if s < e {
                let [t] = curve.enclose_jet_over(s, e).d;
                slow = slow.min(lengths(t)[1]);
            }
        }
        let holds = (Ivl::from(tilt) * Ivl::from(slow) - climb).lo >= 0.0;
        if !holds {
            return Some(false);
        }
    }
    Some(true)
}

/// Whether growing face `f`'s surface past its edge `e` by one step would not make `d` one distance
/// all along the edge (the pin's `one_face` over `Surface::distance_is_uniform`): a cone's
/// ruling or a torus's or sphere's meridian, turned round an axis its points are not all as far
/// from; and an edge along a side of a NURBS or procedural face's box whose rows across it
/// differ ([`scx_surface::distance_is_uniform`]). An edge along no one side is not this route's
/// to judge.
pub(super) fn uneven(
    f: scx_brep::Face<'_>,
    e: EdgeId,
    band: f64,
    d: f64,
    how: Continuation,
) -> Result<bool, LocalError> {
    let s = f.surface();
    let edge = f.uses().find(|u| u.record().edge == e);
    let curve = match edge.as_ref().map(|u| &u.edge().geometry().shape) {
        Some(EdgeShape::Curve { curve, .. }) => curve.clone(),
        _ => return Ok(false),
    };
    let tol = band / super::NEAR;
    let dom = match (s, &curve) {
        (Surface::Cone(_), Curve::Line(_)) => return Ok(true),
        (Surface::Torus(t), Curve::Circle(c)) => {
            return Ok(super::meridian(
                t.frame(),
                t.major().mm(),
                t.minor().mm(),
                c,
                tol,
            ));
        }
        (Surface::Sphere(b), Curve::Circle(c)) => {
            return Ok(super::meridian(b.frame(), 0.0, b.radius().mm(), c, tol));
        }
        (Surface::Nurbs(n), _) => n.domain(),
        (Surface::Procedural(_), _) => match super::pcurve_box(f) {
            Some(dom) => dom,
            None => return Ok(false),
        },
        _ => return Ok(false),
    };
    let Some(n) = super::net_view(s, dom) else {
        return Ok(false);
    };
    let Some(on) = super::use_sides(f, &n, dom, band) else {
        return Ok(false);
    };
    let mut sides = on.iter().filter(|&&(h, _)| h == e).map(|&(_, side)| side);
    let (Some(side), None) = (sides.next(), sides.next()) else {
        return Ok(false);
    };
    let even = scx_surface::distance_is_uniform(s, dom, side, d, how.into())
        .map_err(|err| super::grow_error(err, f.id(), e))?;
    Ok(!even)
}

/// Whether face `f` grows its trim within its surface past its edge `e`: on a cylinder, cone,
/// sphere or torus an edge whose curve is neither a line nor a circle (those [`Grow::wall`]
/// moves in closed form, or refuses); on a NURBS surface a face trimmed within it
/// ([`trimmed_within`]).
pub(super) fn trims_within(f: scx_brep::Face<'_>, e: EdgeId, band: f64) -> bool {
    if matches!(f.surface(), Surface::Nurbs(_)) {
        return trimmed_within(f, e, band);
    }
    let curved = matches!(
        f.surface(),
        Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) | Surface::Torus(_)
    );
    let free_kind = f.uses().any(|u| {
        u.record().edge == e
            && matches!(
                &u.edge().geometry().shape,
                EdgeShape::Curve { curve, .. } if !matches!(curve, Curve::Line(_) | Curve::Circle(_))
            )
    });
    curved && free_kind
}

/// Whether NURBS face `f` is trimmed within its surface for its edge `e` (the pin's ops
/// `one_face`, which grows its trim where `surface_grown` refuses it as `trimmed_within`): a
/// face [`off_box`], or an edge that runs along no one side. Any other face grows by its
/// surface's extension ([`Grow::nurbs`]).
pub(super) fn trimmed_within(f: scx_brep::Face<'_>, e: EdgeId, band: f64) -> bool {
    let Surface::Nurbs(n) = f.surface() else {
        return false;
    };
    match super::use_sides(f, n, n.domain(), band) {
        Some(on) if !off_box(f, band) => on.iter().filter(|&&(h, _)| h == e).count() != 1,
        _ => true,
    }
}

/// Whether NURBS face `f` is trimmed within its surface whatever edge is picked: a face with
/// holes, or one that is not its surface's whole box (a use that runs along no side of it, or
/// a side no use runs along, a pole's apart). No edge of it grows by its surface's extension.
pub(super) fn off_box(f: scx_brep::Face<'_>, band: f64) -> bool {
    let Surface::Nurbs(n) = f.surface() else {
        return false;
    };
    let dom = n.domain();
    if f.loops().count() != 1 {
        return true;
    }
    let Some(on) = super::use_sides(f, n, dom, band) else {
        return true;
    };
    !super::whole_box(f.surface(), dom, &on, band)
}

/// The sides of box `whole` that point `p`, its foot on `s` at `uv`, lies past (the pin's
/// `sides_crossed` at one point): the foot past a side by more than the tolerance in that
/// side's parameter, or on the side with the point more than the tolerance out across it,
/// measured along the part of the derivative across the side square to the derivative along
/// it.
fn sides_past(s: &Surface, whole: Extent2d, uv: Point2, p: Point3, tol: f64) -> Vec<Boundary> {
    let jet = s.jet::<1>(uv, [Approach::Above; 2]);
    let (Some(su), Some(sv)) = (jet.get(1, 0), jet.get(0, 1)) else {
        return Vec::new();
    };
    let off = p - s.point(uv);
    let mut out = Vec::new();
    for side in SIDES {
        let (x, d, along) = if matches!(side, Boundary::UMin | Boundary::UMax) {
            (uv.x, su, sv)
        } else {
            (uv.y, sv, su)
        };
        let a2 = along.dot(along);
        let d = if a2 > 0.0 {
            d - along * (d.dot(along) / a2)
        } else {
            d
        };
        let speed = d.length();
        let bound = super::side_at(whole, side);
        let (past, out_by) = if matches!(side, Boundary::UMax | Boundary::VMax) {
            (x - bound, off.dot(d))
        } else {
            (bound - x, -off.dot(d))
        };
        let eps = if speed > 0.0 { tol / speed } else { 0.0 };
        let across = speed > 0.0 && out_by > tol * speed;
        if past > eps || (past > -eps && across) {
            out.push(side);
        }
    }
    out
}

/// What [`Grow::curved_trim`] grows: the face, the picked edge, the outer loop's runs, the
/// picked one and its neighbours, and the side the edge moves to about the surface's normal.
struct Outline {
    face: FaceId,
    e: EdgeId,
    runs: Vec<Run>,
    picked_run: Run,
    before: Run,
    after: Run,
    side: Side,
    /// Whether the edge before, and the edge after, runs along the picked one where they meet and
    /// does not leave it outward ([`super::beside`]): it is kept, and the trim's side leaves their
    /// corner square to the picked edge.
    square: [bool; 2],
}

/// A grown outline ([`Grow::trimmed`]): the plan, the new curves, and the kept ones the new
/// must not cross.
struct Trim {
    plan: Plan,
    fresh: Vec<(Curve, Extent1d)>,
    /// The neighbours lengthened to their corners, each straight.
    lengthened: BTreeMap<EdgeId, (Curve, Extent1d)>,
    kept: BTreeMap<EdgeId, (Curve, Extent1d)>,
}

/// Every new curve of `trims`, the neighbours lengthened included.
fn fresh_of(trims: &[Trim]) -> Vec<(Curve, Extent1d)> {
    let new = |t: &Trim| {
        let lines: Vec<_> = t.lengthened.values().cloned().collect();
        t.fresh.iter().cloned().chain(lines).collect::<Vec<_>>()
    };
    trims.iter().flat_map(new).collect()
}

/// `run` made the line from `from` to `to`, its own ends' places in the loop's order: it keeps its
/// curve's direction.
fn lengthened(run: &Run, from: Point3, to: Point3) -> Result<(Curve, Extent1d), LocalError> {
    let (p, q) = if run.sense == Sense::Forward {
        (from, to)
    } else {
        (to, from)
    };
    let unit = Extent1d::new(0.0, 1.0).ok_or(LocalDefect::NoBox)?;
    Ok((Line::through(p, q)?.into(), unit))
}

/// What a step of the growth comes to on a surface's box: made, or a geodesic that stopped at a
/// side of the box before the corner it was carried to find.
enum InBox<T> {
    Made(T),
    /// The geodesic whole, and the neighbour it was to meet.
    Stops(Ray, EdgeId),
}

/// One end of the grown trim (the pin's `Corner`): where the carried neighbour meets the moved
/// edge, its parameter on the moved edge there (`None` where it meets the moved edge's own
/// carried end), the neighbour's carried piece (run from the neighbour's end) and the piece the
/// moved edge is carried on by (run from its end), if any.
struct Corner {
    point: Point3,
    t: Option<f64>,
    carried: (Curve, Extent1d),
    added: Option<(Curve, Extent1d)>,
}

/// A use of the face's outer loop: its edge, its curve over its interval and its sense.
#[derive(Clone)]
struct Run {
    edge: EdgeId,
    curve: Curve,
    over: Extent1d,
    sense: Sense,
    from: VertexId,
    to: VertexId,
}

impl Run {
    /// The unit direction the loop runs along the edge at its start (`at_end` false) or end.
    fn direction(&self, at_end: bool) -> Option<Vec3> {
        let at_max = (self.sense == Sense::Forward) == at_end;
        let t = if at_max {
            self.over.max()
        } else {
            self.over.min()
        };
        let d = self.curve.jet::<1>(t, self.approach(t)).d[0] * self.sense.sign();
        d.normalized().map(scx_num::math::UnitVec3::as_vec)
    }

    /// The side of `t` the edge lies on: its curve may turn a corner where the edge ends.
    fn approach(&self, t: f64) -> Approach {
        if t < self.over.max() {
            Approach::Above
        } else {
            Approach::Below
        }
    }
}

/// The bounded interval of a fitted curve (a geodesic's B-spline).
fn span(c: &Curve) -> Option<Extent1d> {
    match c.domain() {
        ParamDomain::Bounded(e) => Some(e),
        _ => None,
    }
}

/// Whether `c` over `over` is straight within `tol` (the pin's `trim_extend::is_straight`).
pub(super) fn straight(c: &Curve, over: Extent1d, tol: f64) -> bool {
    matches!(c, Curve::Line(_)) || c.line_within(over, tol).is_some()
}

impl Grow<'_, '_> {
    /// The plan of the curved trim's growth (module docs; the pin's `extend_trim_on_surface`).
    /// On an analytic surface the trim grows on the surface itself; on a NURBS surface it is
    /// grown first on the surface continued as itself as far as its geodesics run (the pin's
    /// probe, [`GROWTH`] times the distance past every side: [`Grow::trimmed_held`]), the sides of the face's own box its new curves cross found
    /// ([`Grow::sides_crossed`]), and those sides continued as `how` says that far: Natural
    /// keeps the probe's trim (the surface past the sides crossed is the probe's), Tangent and
    /// Curvature grow it again on the continuation continued on as itself (where only the
    /// geodesics that find the corners run), any side it crosses there continued too. A trim
    /// still crossing a side of the continuation is [`ExtendRefusal::TooFar`].
    ///
    /// Several picked edges of the one face, no two sharing a corner, are grown on one surface
    /// together, each by its own geodesics, and their trims put together ([`Grow::joined`]); two
    /// that reach each other are [`ExtendRefusal::Crosses`].
    pub(super) fn curved_trim(
        &mut self,
        picked: &BTreeSet<EdgeId>,
        proofs: Proofs,
        how: Continuation,
    ) -> Result<Plan, LocalError> {
        let outlines: Vec<Outline> = picked
            .iter()
            .map(|&e| self.outline(e))
            .collect::<Result<_, _>>()?;
        let (Some(o), Some(&e)) = (outlines.first(), picked.first()) else {
            return Err(ExtendRefusal::NoEdges.into());
        };
        let face = o.face;
        let f = self
            .work
            .body
            .face(face)
            .ok_or_else(|| absent(face.into()))?;
        let (s, whole) = continued_kind(f)?;

        let (on, trim) = if let Some(whole) = whole {
            // the sides the grown trim crosses, found on the surface continued as itself
            let mut rays = Vec::new();
            for (i, o) in outlines.iter().enumerate() {
                let own = self.rays(&s, whole, o)?;
                rays.extend(own.into_iter().map(|(ray, nb)| (ray, i, nb)));
            }
            let (probe, probe_dom, trial) =
                self.trimmed_held(&s, whole, &mut rays, &outlines, proofs)?;
            let mut crossed = self.sides_crossed(&probe, probe_dom, whole, &fresh_of(&trial))?;
            if crossed.is_empty() {
                // within the box the continued surface is the face's own, bit for bit
                (None, trial)
            } else {
                let (on, on_dom, trim) = if how == Continuation::Natural {
                    // the surface past the sides crossed is the probe's, bit for bit on a net
                    let on_dom = only(probe_dom, whole, &crossed)?;
                    let on = if on_dom == probe_dom {
                        probe
                    } else {
                        let (budget, stop) = (&mut *self.work.budget, self.work.stop);
                        scx_surface::extend_as_itself(&s, on_dom, budget, stop)
                            .map_err(|err| super::grow_error(err, face, e))?
                    };
                    (on, on_dom, trial)
                } else {
                    // The trim differs on the continuation asked for, and may cross a side the
                    // probe's did not: that side is continued too, so at most four rounds.
                    // perf: a trim more per round after the first.
                    loop {
                        let (on, on_dom) = self.grown(&s, whole, &crossed, how, (face, e))?;
                        // the geodesics the corners are found on run on past it: there the
                        // surface continued on as itself (the face does not reach it)
                        let (work, work_dom, trim) =
                            self.trimmed_held(&on, on_dom, &mut rays, &outlines, proofs)?;
                        let held = crossed.len();
                        for side in self.sides_crossed(&work, work_dom, on_dom, &fresh_of(&trim))? {
                            if !crossed.contains(&side) {
                                crossed.push(side);
                            }
                        }
                        if crossed.len() == held {
                            break (on, on_dom, trim);
                        }
                    }
                };
                if !self
                    .sides_crossed(&on, on_dom, on_dom, &fresh_of(&trim))?
                    .is_empty()
                {
                    // the grown trim runs past the surface's continuation
                    return Err(ExtendRefusal::TooFar(e).into());
                }
                (Some(on), trim)
            }
        } else {
            let dom = analytic_probe(f, &s, GROWTH * self.d, self.work.body.resolution())?;
            let mut trims = Vec::with_capacity(outlines.len());
            for o in &outlines {
                let trim = match self.trimmed(&s, &dom, o, proofs) {
                    Ok(InBox::Made(trim)) => Ok(trim),
                    Ok(InBox::Stops(_, nb)) => Err(ExtendRefusal::NeverMeets(nb).into()),
                    Err(err) => Err(err),
                };
                trims.push(trim.map_err(|err| run_out(&s, &dom, face, err))?);
            }
            (None, trims)
        };
        let trim = Self::joined(trim, &o.runs, face)?;
        // The grown trim must not cross its own outline (the pin's `crosses_itself`).
        let kept: Vec<(Curve, Extent1d)> = trim.kept.into_values().collect();
        self.crosses_itself(&trim.fresh, &kept, face, proofs)?;
        let mut plan = trim.plan;
        if let Some(on) = on {
            plan.surfaces.insert(face, on);
        }
        self.owed.push(Owing {
            owed: Owed::GeodesicOffset,
            at: Some(Entity::Face(face)),
            basis: Basis::Sampled {
                owed: Owed::GeodesicOffset,
            },
        });
        Ok(plan)
    }

    /// The outline of picked edge `e` on its face ([`Outline`]).
    fn outline(&mut self, e: EdgeId) -> Result<Outline, LocalError> {
        let body = self.work.body;
        let face = body
            .edge(e)
            .ok_or_else(|| absent(e.into()))?
            .fins()
            .next()
            .ok_or(ExtendRefusal::NotBoundary(e))?
            .face;
        let f = body.face(face).ok_or_else(|| absent(face.into()))?;
        let outer = f.loops().next().ok_or(ExtendUnsupported::Surface(face))?;
        let mut runs: Vec<Run> = Vec::new();
        for u in outer.uses() {
            let edge = u.record().edge;
            let x = body.edge(edge).ok_or_else(|| absent(edge.into()))?;
            let EdgeShape::Curve { curve, interval } = &x.geometry().shape else {
                return Err(ExtendUnsupported::Curve(edge).into());
            };
            runs.push(Run {
                edge,
                curve: curve.clone(),
                over: *interval,
                sense: u.sense(),
                from: u.start().id(),
                to: u.end().id(),
            });
        }
        // The edge on the outer loop once (a seam's two uses put the face on both its
        // sides), in a loop of three edges or more.
        let at = runs
            .iter()
            .position(|r| r.edge == e)
            .ok_or(ExtendUnsupported::Surface(face))?;
        let n = runs.len();
        let (Some(picked_run), Some(before), Some(after)) = (
            runs.get(at).cloned(),
            runs.get((at + n - 1) % n).cloned(),
            runs.get((at + 1) % n).cloned(),
        ) else {
            return Err(ExtendUnsupported::Surface(face).into());
        };
        if n < 3 || runs.iter().filter(|r| r.edge == e).count() > 1 {
            return Err(ExtendUnsupported::Vertex(picked_run.from).into());
        }
        // Outward: away from the face across the edge, as the use runs it; the offset's side
        // about the surface's normal and the curve's own direction. A continuation keeps the
        // surface's parameters (its net inside it bit for bit), so its normal is the face's
        // (the pin's `flip` is never set here).
        let out = self.outward(e, face)?;
        let mid = picked_run.over.mid();
        let tc = picked_run.curve.jet::<1>(mid, Approach::Above).d[0];
        let side = if out.n.as_vec().cross(tc).dot(out.o) > 0.0 {
            Side::Left
        } else {
            Side::Right
        };
        let mut square = [false; 2];
        for (on, (nb, v)) in square
            .iter_mut()
            .zip([(before.edge, picked_run.from), (after.edge, picked_run.to)])
        {
            if !self.shared(nb)
                && self.tangent_at([e, nb], v)?
                && let Some(o) = self.out_at(face, e, v)?
                && !self.bends_in(e, v, o)?
            {
                let goes = self.goes([e, nb], v, o)?;
                *on = goes.is_some_and(|g| g != Leaves::Outward);
            }
        }
        Ok(Outline {
            face,
            e,
            runs,
            picked_run,
            before,
            after,
            side,
            square,
        })
    }

    /// The geodesics the outline `o` grows by on `s` over `dom`, as known before any is built:
    /// the offset's at [`HELD_STEPS`] steps of the picked edge, and each neighbour's from its end,
    /// as long as it takes to be the distance out from the edge on a flat sheet, at most
    /// [`REACH`] times it; with each neighbour's the neighbour.
    fn rays(
        &mut self,
        s: &Surface,
        dom: Extent2d,
        o: &Outline,
    ) -> Result<Vec<(Ray, Option<EdgeId>)>, LocalError> {
        let (run, d) = (&o.picked_run, self.d);
        let tol = Length::from_mm(0.1 * self.work.tol);
        let mut rays = Vec::new();
        for i in 0..=HELD_STEPS {
            let t = run.over.evaluate(f64::from(i) / f64::from(HELD_STEPS));
            let (from, along) = geodesic_leaves(
                s,
                &dom,
                &run.curve,
                t,
                run.approach(t),
                o.side,
                tol,
                self.work.budget,
                self.work.stop,
            )
            .map_err(|err| offset_error(err, o.e))?;
            let length = Length::from_mm(d);
            let ray = Ray {
                from,
                along,
                length,
            };
            rays.push((ray, None));
        }
        let (Some(first), Some(last)) = (rays.first().map(|r| r.0), rays.last().map(|r| r.0))
        else {
            return Ok(rays);
        };
        let ends = if run.sense == Sense::Forward {
            [first, last]
        } else {
            [last, first]
        };
        let beside = [
            (o.before.direction(true), o.before.edge),
            (o.after.direction(false).map(|x| x * -1.0), o.after.edge),
        ];
        for ((end, (dir, nb)), square) in ends.into_iter().zip(beside).zip(o.square) {
            // one with no direction is refused where its corner is looked for
            let Some(along) = (if square { Some(end.along) } else { dir }) else {
                continue;
            };
            let out = along.dot(end.along);
            let far = if out * REACH > 1.0 {
                d / out
            } else {
                REACH * d
            };
            let ray = Ray {
                from: end.from,
                along,
                length: Length::from_mm(far),
            };
            rays.push((ray, Some(nb)));
        }
        Ok(rays)
    }

    /// The outlines `outlines` grown ([`Grow::trimmed`]) on `s`, of box `face`, continued as itself as
    /// far as its geodesics `rays` run ([`extend_to_hold`]), with that surface and its box. A
    /// corner's geodesic that stops at a side before it meets the moved edge joins the rays at
    /// its whole length and the trim is grown again: each of the four at most once, as it runs
    /// whole after.
    // perf: every trim again for each such geodesic, none where every neighbour meets the moved edge
    // within the length it has on a flat sheet.
    fn trimmed_held(
        &mut self,
        s: &Surface,
        face: Extent2d,
        rays: &mut Vec<(Ray, usize, Option<EdgeId>)>,
        outlines: &[Outline],
        proofs: Proofs,
    ) -> Result<(Surface, Extent2d, Vec<Trim>), LocalError> {
        let first = outlines.first().ok_or(ExtendRefusal::NoEdges)?;
        let mut to = face;
        'boxes: loop {
            // the geodesics; each with the outline it is run for and the neighbour (none: the
            // edge's own offset)
            let shot: Vec<Ray> = rays.iter().map(|r| r.0).collect();
            let edge_of = |i: usize| outlines.get(i).map_or(first.e, |o| o.e);
            let held = extend_to_hold(
                s,
                face,
                to,
                &shot,
                Length::from_mm(0.1 * self.work.tol),
                self.work.budget,
                self.work.stop,
            )
            .map_err(|err| match err {
                HoldError::Ends { ray, reach } => match rays.get(ray) {
                    Some(&(_, i, Some(neighbour))) => ExtendRefusal::NeighbourEnds {
                        edge: edge_of(i),
                        neighbour,
                    },
                    own => ExtendRefusal::SurfaceEnds {
                        edge: own.map_or(first.e, |r| edge_of(r.1)),
                        reach: scx_brep::op::Mm::new(reach.mm()),
                    },
                }
                .into(),
                HoldError::Unsettled => ExtendUnsupported::Offset(first.e).into(),
                HoldError::Geodesic(GeodesicOffsetError::Surface(err)) => {
                    super::grow_error(err, first.face, first.e)
                }
                HoldError::Geodesic(err) => offset_error(err, first.e),
            })?;
            for owed in held.owed {
                self.owed.push(Owing {
                    owed,
                    at: Some(Entity::Face(first.face)),
                    basis: Basis::Sampled { owed },
                });
            }
            to = held.to;
            let mut trims = Vec::with_capacity(outlines.len());
            for (i, o) in outlines.iter().enumerate() {
                match self.trimmed(&held.surface, &to, o, proofs)? {
                    InBox::Made(trim) => trims.push(trim),
                    InBox::Stops(ray, nb) => {
                        if shot.contains(&ray) {
                            // it leaves by a side that is not continued
                            return Err(ExtendRefusal::NeverMeets(nb).into());
                        }
                        rays.push((ray, i, Some(nb)));
                        continue 'boxes;
                    }
                }
            }
            return Ok((held.surface, to, trims));
        }
    }

    /// The outline `o` grown on surface `s` over `dom` (the pin's `trimmed`): the picked edge
    /// moved, its neighbours carried to the corners; the plan of the face's new trim, its new
    /// curves and the kept curves they must not cross.
    fn trimmed(
        &mut self,
        s: &Surface,
        dom: &Extent2d,
        o: &Outline,
        proofs: Proofs,
    ) -> Result<InBox<Trim>, LocalError> {
        let body = self.work.body;
        let (face, e, side) = (o.face, o.e, o.side);
        let (picked_run, before, after) = (&o.picked_run, &o.before, &o.after);
        let tol = self.work.tol;
        let d = self.d;
        let moved = self.offset_by_pieces(s, dom, picked_run, d, side, tol, proofs)?;
        let ivl = picked_run.over;
        let forward = picked_run.sense == Sense::Forward;
        // The moved edge's parameters at the loop's start and end of it, and the loop's sense.
        let (t_start, t_end, sign) = if forward {
            (ivl.min(), ivl.max(), 1.0)
        } else {
            (ivl.max(), ivl.min(), -1.0)
        };
        let (m0, d0) = self.geodesic_end_at(s, dom, picked_run, t_start, d, side, tol)?;
        let (m1, d1) = self.geodesic_end_at(s, dom, picked_run, t_end, d, side, tol)?;
        let point = |v: VertexId| -> Result<Point3, LocalError> {
            Ok(body.vertex(v).ok_or_else(|| absent(v.into()))?.point())
        };
        let (v0, v1) = (picked_run.from, picked_run.to);
        let [dir_before, dir_after] = [
            (o.square[0], t_start, before.direction(true), v0),
            (
                o.square[1],
                t_end,
                after.direction(false).map(|x| x * -1.0),
                v1,
            ),
        ]
        .map(|(square, t, dir, v)| {
            if !square {
                return dir.ok_or_else(|| LocalError::from(ExtendUnsupported::Vertex(v)));
            }
            geodesic_leaves(
                s,
                dom,
                &picked_run.curve,
                t,
                picked_run.approach(t),
                side,
                Length::from_mm(0.1 * tol),
                self.work.budget,
                self.work.stop,
            )
            .map(|(_, along)| along)
            .map_err(|err| offset_error(err, e))
        });
        let (dir_before, dir_after) = (dir_before?, dir_after?);
        let c0 = match self.corner(
            s,
            dom,
            (point(v0)?, dir_before),
            (&moved, ivl),
            (m0, t_start),
            d0 * -sign,
            proofs,
            (e, before.edge),
        )? {
            InBox::Made(c) => c,
            InBox::Stops(ray, nb) => return Ok(InBox::Stops(ray, nb)),
        };
        let c1 = match self.corner(
            s,
            dom,
            (point(v1)?, dir_after),
            (&moved, ivl),
            (m1, t_end),
            d1 * sign,
            proofs,
            (e, after.edge),
        )? {
            InBox::Made(c) => c,
            InBox::Stops(ray, nb) => return Ok(InBox::Stops(ray, nb)),
        };
        let (a, z) = (c0.t.unwrap_or(t_start), c1.t.unwrap_or(t_end));
        // the corners in the loop's order along the moved edge
        if (z - a) * sign <= 0.0 {
            return Err(ExtendRefusal::Flips(e).into());
        }
        let piece = Extent1d::new(a.min(z), a.max(z)).ok_or(ExtendRefusal::Flips(e))?;

        let mut plan = Plan {
            vertices: BTreeMap::new(),
            added: Vec::new(),
            edges: BTreeMap::new(),
            faces: BTreeSet::from([face]),
            surfaces: BTreeMap::new(),
            fitted: BTreeSet::from([face]),
        };
        // Each neighbour lengthened to its corner where it and its carried piece are straight;
        // any other kept, its carried piece added as an edge of its own from its end to the
        // corner (the pin's `trimmed`). The moved edge's carried end is added from the corner.
        let mut fresh: Vec<(Curve, Extent1d)> = vec![(moved.clone(), piece)];
        let mut lines: BTreeMap<EdgeId, (Curve, Extent1d)> = BTreeMap::new();
        for (run, c, v, far, m, square) in [
            (before, &c0, v0, before.from, m0, o.square[0]),
            (after, &c1, v1, after.to, m1, o.square[1]),
        ] {
            let grows_straight = !square
                && straight(&run.curve, run.over, tol)
                && straight(&c.carried.0, c.carried.1, tol);
            let mut legs: Vec<Leg> = Vec::new();
            if grows_straight {
                let other = point(far)?;
                let line = if run.from == far {
                    lengthened(run, other, c.point)?
                } else {
                    lengthened(run, c.point, other)?
                };
                plan.edges.insert(run.edge, line.clone());
                plan.vertices.insert(v, c.point);
                lines.insert(run.edge, line);
            } else {
                fresh.push(c.carried.clone());
                legs.push(Leg {
                    end: c.point,
                    curve: c.carried.0.clone(),
                    over: c.carried.1,
                    back: false,
                });
            }
            if let Some((curve, over)) = &c.added {
                fresh.push((curve.clone(), *over));
                legs.push(Leg {
                    end: m,
                    curve: curve.clone(),
                    over: *over,
                    back: true,
                });
            }
            if !legs.is_empty() {
                plan.added.push(Added {
                    at: v,
                    to: legs.last().map_or(c.point, |l| l.end),
                    edge: e,
                    face,
                    slot: slot(body, face, run.edge, e, v)?,
                    legs,
                });
            }
        }
        plan.edges.insert(e, (moved, piece));
        let kept = o
            .runs
            .iter()
            .filter(|r| r.edge != e && !lines.contains_key(&r.edge))
            .map(|r| (r.edge, (r.curve.clone(), r.over)))
            .collect();
        Ok(InBox::Made(Trim {
            plan,
            fresh,
            lengthened: lines,
            kept,
        }))
    }

    /// The trims `trims` of one face's edges, no two sharing a corner, as one, their lengthened
    /// neighbours among its new curves: a neighbour two of them lengthen, one at each end, is the
    /// line between its two corners; a run one of them moves or lengthens is not kept for another.
    /// `runs`: the face's outer loop.
    fn joined(trims: Vec<Trim>, runs: &[Run], face: FaceId) -> Result<Trim, LocalError> {
        let mut plan = Plan {
            vertices: BTreeMap::new(),
            added: Vec::new(),
            edges: BTreeMap::new(),
            faces: BTreeSet::from([face]),
            surfaces: BTreeMap::new(),
            fitted: BTreeSet::from([face]),
        };
        let (mut fresh, mut kept) = (Vec::new(), BTreeMap::new());
        let mut lines: BTreeMap<EdgeId, (Curve, Extent1d)> = BTreeMap::new();
        let mut twice: BTreeSet<EdgeId> = BTreeSet::new();
        for t in trims {
            plan.vertices.extend(t.plan.vertices);
            plan.added.extend(t.plan.added);
            plan.edges.extend(t.plan.edges);
            fresh.extend(t.fresh);
            kept.extend(t.kept);
            for (edge, line) in t.lengthened {
                if lines.insert(edge, line).is_some() {
                    twice.insert(edge);
                }
            }
        }
        for edge in twice {
            let run = runs
                .iter()
                .find(|r| r.edge == edge)
                .ok_or_else(|| absent(edge.into()))?;
            let place = |v: VertexId| match plan.vertices.get(&v) {
                Some(&p) => Ok(p),
                None => Err(absent(v.into())),
            };
            let line = lengthened(run, place(run.from)?, place(run.to)?)?;
            plan.edges.insert(edge, line.clone());
            lines.insert(edge, line);
        }
        kept.retain(|edge, _| !plan.edges.contains_key(edge));
        fresh.extend(lines.into_values());
        Ok(Trim {
            plan,
            fresh,
            lengthened: BTreeMap::new(),
            kept,
        })
    }

    /// `s` (over its face box `face`) continued past each of `sides` by [`GROWTH`] times the
    /// distance as `how` says (the pin's `grown` over `Surface::extended_sides`, here
    /// [`scx_surface::extend_sides_over_by`]), and the continuation's box. A NURBS surface is
    /// given back as extended (the pin gives only an analytic source back its analytic kind:
    /// a B-spline stays one, so a bump between the recogniser's samples is kept). `(f, e)`:
    /// the face and the picked edge, for the refusals.
    fn grown(
        &mut self,
        s: &Surface,
        face: Extent2d,
        sides: &[Boundary],
        how: Continuation,
        (f, e): (FaceId, EdgeId),
    ) -> Result<(Surface, Extent2d), LocalError> {
        let far = GROWTH * self.d;
        let by = SIDES.map(|side| sides.contains(&side).then_some(far));
        let x = scx_surface::extend_sides_over_by(
            s,
            face,
            how.into(),
            by,
            self.work.budget,
            self.work.stop,
        )
        .map_err(|err| super::grow_error(err, f, e))?;
        for owed in x.owed {
            self.owed.push(Owing {
                owed,
                at: Some(Entity::Face(f)),
                basis: Basis::Sampled { owed },
            });
        }
        Ok((x.surface, x.to))
    }

    /// The sides of the box `whole` that the points of `curves`, on `s` over `over`, pass (the
    /// pin's `sides_crossed`, which reads the points on the surface not yet continued: one out
    /// past a corner of the box has its foot at the corner there, and how far it lies past the
    /// second side is lost where the carried neighbour leaves that side by its curvature only,
    /// as an uneven offset's does), each curve read at [`SAMPLES`] even steps, its ends
    /// included: a point's foot on `s` over the box past a side by more than the tolerance (in that side's
    /// parameter), or on the side with the point more than the tolerance out across it (along
    /// the surface's derivative across the side, outward). Distances across a side are
    /// measured square to the side: along the part of the derivative across it square to the
    /// derivative along it (on a skewed parameterisation the whole derivative runs partly
    /// along the side, and would read a point out across it as nearer).
    fn sides_crossed(
        &mut self,
        s: &Surface,
        over: Extent2d,
        whole: Extent2d,
        curves: &[(Curve, Extent1d)],
    ) -> Result<Vec<Boundary>, LocalError> {
        let tol = self.work.tol;
        let mut crossed: Vec<Boundary> = Vec::new();
        for (c, ivl) in curves {
            for i in 0..=SAMPLES {
                let p = c.point(ivl.evaluate(f64::from(i) / f64::from(SAMPLES)));
                let uv = s
                    .invert(p, None, Some(&over), self.work.budget, self.work.stop)?
                    .foot()
                    .at;
                for side in sides_past(s, whole, uv, p, tol) {
                    if !crossed.contains(&side) {
                        crossed.push(side);
                    }
                }
            }
        }
        Ok(crossed)
    }

    /// `run`'s curve over its interval offset `d` along `s` to `side` (the pin's
    /// `offset_by_pieces`): within a tenth of the tolerance, measured at the stations' span
    /// middles and quarter points ([`scx_surface::GeodesicOffset::worst`]); piece by piece between the
    /// curve's knots (an interpolating cubic does not converge across a jump in the curve's
    /// second derivative, a rational circle's quarters or a cubic fit's joints, and across one in
    /// its third, a cubic's simple knots, too slowly to reach a tenth of the tolerance:
    /// solidcore#33017), a knot within the tolerance
    /// of an end (along the curve) making no piece; each piece offset on its own (at a knot
    /// where the curve turns, each piece's tangent there its own side's) and the offsets
    /// joined end to end on the curve's own parameters. Two pieces' offsets that do not meet
    /// within the tolerance (the curve turns at the knot, the offsets `2 d sin(a / 2)` apart
    /// for a turn `a`) are [`ExtendUnsupported::Kinked`]. Under [`Proofs::Prove`] each piece's
    /// distance from `s` is bounded ([`moved_edge_gap`]): proved past the tolerance, it is
    /// [`ExtendUnsupported::OffSurface`].
    #[allow(clippy::too_many_arguments)] // the pin's inputs, plus the mode
    fn offset_by_pieces(
        &mut self,
        s: &Surface,
        dom: &Extent2d,
        run: &Run,
        d: f64,
        side: Side,
        tol: f64,
        proofs: Proofs,
    ) -> Result<Curve, LocalError> {
        let e = run.edge;
        let ivl = run.over;
        // the curve's pieces between its joints, each with its interval
        let parts: Vec<(Curve, Extent1d)> = match &run.curve {
            Curve::Nurbs(c) => {
                let knots = c.knots();
                let mut breaks: Vec<f64> = Vec::new();
                for (i, &k) in knots.iter().enumerate() {
                    let first = i == 0 || knots.get(i - 1) != Some(&k);
                    if !(first && k > ivl.min() && k < ivl.max()) {
                        continue;
                    }
                    // farther than the tolerance from either end along the curve (its speed
                    // there times the parameter between): nearer, the piece would be no
                    // longer than a point
                    let speed = run.curve.jet::<1>(k, Approach::Above).d[0].length();
                    if (k - ivl.min()) * speed > tol && (ivl.max() - k) * speed > tol {
                        breaks.push(k);
                    }
                }
                let mut parts = Vec::with_capacity(breaks.len() + 1);
                let mut rest = (**c).clone();
                let mut lo = ivl.min();
                for &k in &breaks {
                    let (left, right) = rest.split(k).map_err(nurbs_defect)?;
                    let over = Extent1d::new(lo, k).ok_or(LocalDefect::NoBox)?;
                    parts.push((Curve::Nurbs(left.into()), over));
                    rest = right;
                    lo = k;
                }
                let over = Extent1d::new(lo, ivl.max()).ok_or(LocalDefect::NoBox)?;
                parts.push((Curve::Nurbs(rest.into()), over));
                parts
            }
            other => vec![(other.clone(), ivl)],
        };
        let (dd, t10) = (Length::from_mm(d), Length::from_mm(0.1 * tol));
        let mut pieces: Vec<Curve> = Vec::with_capacity(parts.len());
        for (part, over) in &parts {
            let off = geodesic_offset(
                s,
                dom,
                part,
                *over,
                dd,
                side,
                MOVED_PAST,
                t10,
                self.work.budget,
                self.work.stop,
            )
            .map_err(|err| offset_error(err, e))?;
            // read at the spans' middles and quarter points
            #[allow(clippy::neg_cmp_op_on_partial_ord)] // refuses NaN too
            if !(off.worst.mm() <= 0.1 * tol) {
                return Err(ExtendUnsupported::Offset(e).into());
            }
            // the face is built again from this curve: proved within the tolerance of the
            // surface all along, not only where it was measured
            if self.moved_edge_gap(s, &off.curve, *over, tol, proofs)? {
                return Err(ExtendUnsupported::OffSurface(e).into());
            }
            pieces.push(off.curve);
        }
        // consecutive pieces meet: each is within a tenth of the tolerance of the geodesics'
        // ends, which meet where the curve is smooth
        let mut joined: Option<scx_nurbs::NurbsCurve<3>> = None;
        for piece in pieces {
            let Curve::Nurbs(n) = piece else {
                return Err(ExtendUnsupported::Offset(e).into());
            };
            joined = Some(match joined {
                None => (*n).clone(),
                Some(sofar) => sofar.joined(&n, tol).map_err(|err| match err {
                    scx_nurbs::NurbsError::EndsApart { .. } => {
                        LocalError::from(ExtendUnsupported::Kinked(e))
                    }
                    other => nurbs_defect(other),
                })?,
            });
        }
        joined
            .map(|n| Curve::Nurbs(n.into()))
            .ok_or_else(|| ExtendUnsupported::Offset(e).into())
    }

    /// Whether the moved edge's piece `piece` over `over` is proved farther than `tol` from
    /// `s` (the pin's `moved_edge_gap`): the Prove arm bounds its distance
    /// ([`curve_surface_gap`], to the tolerance within the pin's hundredth of it); a bound the
    /// search cannot close, or a surface it does not take, leaves the piece taken on the
    /// gaps measured, as the pin does (its `None`). Under [`Proofs::Sample`] nothing is
    /// bounded, nor under Defer (the pin's kernel that skips its proofs), and the piece is taken on the
    /// measured gaps, owing [`Owed::GeodesicOffset`] as every offset does.
    fn moved_edge_gap(
        &mut self,
        s: &Surface,
        piece: &Curve,
        over: Extent1d,
        tol: f64,
        proofs: Proofs,
    ) -> Result<bool, LocalError> {
        if proofs.defers() {
            return Ok(false);
        }
        let aim = Aim::Decide {
            allowance: tol,
            width: GAP_BOUND_FLOOR * tol,
        };
        match curve_surface_gap(piece, &over, s, aim, self.work.budget, self.work.stop) {
            Ok(b) => Ok(b.exceeds(tol) == Some(true)),
            Err(GapError::Undecided {
                why: Short::Stopped,
                ..
            }) => Err(LocalError::Stopped),
            Err(GapError::Undecided { reached, .. }) => Ok(reached.exceeds(tol) == Some(true)),
            // not enclosed (the pin's `None`): taken on the measured gaps
            Err(_) => Ok(false),
        }
    }

    /// The moved edge's end at `t` and its direction there (the pin's `geodesic_end`).
    #[allow(clippy::too_many_arguments)] // the pin's inputs
    fn geodesic_end_at(
        &mut self,
        s: &Surface,
        dom: &Extent2d,
        run: &Run,
        t: f64,
        d: f64,
        side: Side,
        tol: f64,
    ) -> Result<(Point3, Vec3), LocalError> {
        geodesic_end(
            s,
            dom,
            &run.curve,
            t,
            run.approach(t),
            Length::from_mm(d),
            side,
            MOVED_PAST,
            Length::from_mm(0.1 * tol),
            self.work.budget,
            self.work.stop,
        )
        .map_err(|err| offset_error(err, run.edge))
    }

    /// The geodesic from `from` along `dir`, [`REACH`] times the distance long, within a tenth
    /// of the tolerance (the pin's `geodesic`), over its own arc length.
    fn geodesic(
        &mut self,
        s: &Surface,
        dom: &Extent2d,
        from: Point3,
        dir: Vec3,
        e: EdgeId,
    ) -> Result<(Curve, Extent1d), LocalError> {
        let tol = self.work.tol;
        let g = geodesic_from(
            s,
            dom,
            from,
            dir,
            Length::from_mm(REACH * self.d),
            Length::from_mm(0.1 * tol),
            self.work.budget,
            self.work.stop,
        )
        .map_err(|err| offset_error(err, e))?;
        #[allow(clippy::neg_cmp_op_on_partial_ord)] // refuses NaN too
        if !(g.worst.mm() <= 0.1 * tol) {
            return Err(ExtendUnsupported::Offset(e).into());
        }
        let over = span(&g.curve).ok_or(ExtendUnsupported::Offset(e))?;
        Ok((g.curve, over))
    }

    /// The first point past `from` where `line` (run from `from`) meets `target` over
    /// `target_over` (the pin's `first_crossing`): the point, its parameter on `target` and on
    /// `line`. An overlap counts by its start, as the pin's intersector reports it.
    fn first_crossing(
        &mut self,
        line: (&Curve, Extent1d),
        target: (&Curve, Extent1d),
        from: Point3,
        proofs: Proofs,
    ) -> Result<Option<(Point3, f64, f64)>, LocalError> {
        let tol = self.work.tol;
        let found = line.0.meetings_under(
            proofs,
            line.1,
            target.0,
            target.1,
            tol,
            self.work.budget,
            self.work.stop,
        )?;
        if let Some(owed) = found.owed {
            self.owed.push(Owing {
                owed,
                at: None,
                basis: Basis::Sampled { owed },
            });
        }
        let mut best: Option<(Point3, f64, f64)> = None;
        for m in found.meets {
            let (t1, t2) = match m {
                scx_curve::Meeting::Point { t, .. } => (t[0], t[1]),
                scx_curve::Meeting::Overlap { over, reversed, .. } => (
                    over[0].min(),
                    if reversed {
                        over[1].max()
                    } else {
                        over[1].min()
                    },
                ),
            };
            let p = line.0.point(t1);
            if p.distance(from) > tol && best.is_none_or(|(_, _, b)| t1 < b) {
                best = Some((p, t2, t1));
            }
        }
        Ok(best)
    }

    /// The corner where the neighbour ending at `from`, carried along its geodesic in `dir`,
    /// first meets the moved edge carried on past its end `end` (at `end_t`) along its geodesic
    /// in `away` (the pin's `corner`, module docs). `edges`: the picked edge and the neighbour.
    #[allow(clippy::too_many_arguments)] // the pin's inputs, plus the mode and the edges named
    fn corner(
        &mut self,
        s: &Surface,
        dom: &Extent2d,
        (from, dir): (Point3, Vec3),
        moved: (&Curve, Extent1d),
        (end, end_t): (Point3, f64),
        away: Vec3,
        proofs: Proofs,
        (e, nb): (EdgeId, EdgeId),
    ) -> Result<InBox<Corner>, LocalError> {
        let tol = self.work.tol;
        let (line, over) = self.geodesic(s, dom, from, dir, nb)?;
        let piece = |to: f64| -> Result<(Curve, Extent1d), LocalError> {
            let o = Extent1d::new(over.min(), to).ok_or(ExtendRefusal::NeverMeets(nb))?;
            Ok((line.clone(), o))
        };
        // the moved edge's end on the neighbour's line: the line touches it there
        if let Inversion::Inside(foot) = self.work.foot_within(&line, end, Some(&over))?
            && foot.distance <= tol
            && foot.at - over.min() > tol
        {
            return Ok(InBox::Made(Corner {
                point: end,
                t: Some(end_t),
                carried: piece(foot.at)?,
                added: None,
            }));
        }
        if let Some((p, t, along)) = self.first_crossing((&line, over), moved, from, proofs)? {
            return Ok(InBox::Made(Corner {
                point: p,
                t: Some(t),
                carried: piece(along)?,
                added: None,
            }));
        }
        // a geodesic short of its length stopped at a side of the box
        let whole = REACH * self.d;
        let stops = |from: Point3, along: Vec3, over: Extent1d| {
            let length = Length::from_mm(whole);
            (over.length() < whole - tol).then_some(Ray {
                from,
                along,
                length,
            })
        };
        let (on, on_over) = self.geodesic(s, dom, end, away, e)?;
        let Some((p, t_on, along)) =
            self.first_crossing((&line, over), (&on, on_over), from, proofs)?
        else {
            return match stops(from, dir, over).or_else(|| stops(end, away, on_over)) {
                Some(ray) => Ok(InBox::Stops(ray, nb)),
                None => Err(ExtendRefusal::NeverMeets(nb).into()),
            };
        };
        // the neighbour meets the moved edge at its end (within the tolerance)
        if p.distance(end) <= tol || t_on - on_over.min() <= tol {
            return Ok(InBox::Made(Corner {
                point: end,
                t: Some(end_t),
                carried: piece(along)?,
                added: None,
            }));
        }
        let added = Extent1d::new(on_over.min(), t_on).ok_or(ExtendRefusal::NeverMeets(nb))?;
        Ok(InBox::Made(Corner {
            point: p,
            t: None,
            carried: piece(along)?,
            added: Some((on, added)),
        }))
    }

    /// Whether a new curve of the grown outer loop crosses another of its curves anywhere but
    /// at an end the two share (the pin's `crosses_itself`): each new curve against every other
    /// new one once and every kept one. Ends within ten tolerances are shared, as the pin's
    /// face constructor merges the loop's vertices.
    fn crosses_itself(
        &mut self,
        fresh: &[(Curve, Extent1d)],
        kept: &[(Curve, Extent1d)],
        face: FaceId,
        proofs: Proofs,
    ) -> Result<(), LocalError> {
        let tol = self.work.tol;
        let ends = |(c, o): &(Curve, Extent1d)| [c.point(o.min()), c.point(o.max())];
        let near = |p: Point3, q: Point3| p.distance(q) <= 10.0 * tol;
        for (i, a) in fresh.iter().enumerate() {
            let ea = ends(a);
            for b in fresh.iter().skip(i + 1).chain(kept) {
                let eb = ends(b);
                let shared: Vec<Point3> = ea
                    .iter()
                    .filter(|p| eb.iter().any(|q| near(**p, *q)))
                    .copied()
                    .collect();
                let found = a.0.meetings_under(
                    proofs,
                    a.1,
                    &b.0,
                    b.1,
                    tol,
                    self.work.budget,
                    self.work.stop,
                )?;
                let off = |p: Point3| !shared.iter().any(|q| near(p, *q));
                let crosses = found.meets.iter().any(|m| match *m {
                    scx_curve::Meeting::Point { t, .. } => off(a.0.point(t[0])),
                    scx_curve::Meeting::Overlap { over, .. } => {
                        off(a.0.point(over[0].min())) || off(a.0.point(over[0].max()))
                    }
                });
                if crosses {
                    return Err(ExtendRefusal::Crosses(face).into());
                }
            }
        }
        Ok(())
    }
}

/// The box `whole` with its sides `sides` where `grown` has them.
fn only(grown: Extent2d, whole: Extent2d, sides: &[Boundary]) -> Result<Extent2d, LocalError> {
    let pick = |side, far, near| if sides.contains(&side) { far } else { near };
    let b = Extent2d::from_bounds(
        pick(Boundary::UMin, grown.x_min(), whole.x_min()),
        pick(Boundary::VMin, grown.y_min(), whole.y_min()),
        pick(Boundary::UMax, grown.x_max(), whole.x_max()),
        pick(Boundary::VMax, grown.y_max(), whole.y_max()),
    );
    Ok(b.ok_or(LocalDefect::NoBox)?)
}

/// The surface face `f`'s trim grows on and the box it is continued past, `None` for an
/// analytic one, which is itself past any box: a NURBS surface over its net's box; a blend or
/// an offset over the face's box; a revolution or an extrusion as its exact form over that box
/// (as [`scx_surface::extend_by_distance`] continues it).
fn continued_kind(f: scx_brep::Face<'_>) -> Result<(Surface, Option<Extent2d>), LocalError> {
    let s = f.surface();
    let p = match s {
        Surface::Nurbs(n) => return Ok((s.clone(), Some(n.domain()))),
        Surface::Procedural(p) => p,
        _ => return Ok((s.clone(), None)),
    };
    let dom = super::pcurve_box(f).ok_or_else(|| ExtendUnsupported::Surface(f.id()))?;
    Ok(match p.definition() {
        Definition::Revolution(_) | Definition::Extrusion(_) => {
            let n = p.to_nurbs(&dom)?;
            let whole = n.domain();
            (Surface::Nurbs(n.into()), Some(whole))
        }
        _ => (s.clone(), Some(dom)),
    })
}

/// The box of an analytic face's surface its trim grows on (the pin's probe in
/// `extend_trim_on_surface`: the face's own surface `grown` past every side by [`GROWTH`]
/// times the distance, `ext`, and given back its analytic kind): the face's box (its region's
/// extent with the box it was made over, as [`crate::delete`] grows an analytic face from,
/// unless that box goes round the axis's whole turn) grown as [`probe_box`] grows it.
fn analytic_probe(
    f: scx_brep::Face<'_>,
    s: &Surface,
    ext: f64,
    resolution: scx_num::units::Resolution,
) -> Result<Extent2d, LocalError> {
    let mut from = f.uv_extent().ok_or(LocalDefect::NoBox)?;
    let gap = resolution.xsect().mm();
    if let Some(m) = f.record().made_box() {
        let made = from.union(m);
        // never round a whole turn: a face made round it and since cut grows from its region
        if crate::delete::extended::arc_left(s, made) > gap {
            from = made;
        }
    }
    probe_box(s, from, ext, gap).ok_or_else(|| LocalDefect::NoBox.into())
}

/// Region `from` of analytic surface `s` grown across each side as the pin's
/// `analytic_extended_sides` grows it ([`crate::delete::extended::grown`]), the turn round the
/// axis and a torus's turn round its tube decided apart, as the pin's frame keeps them
/// (`quarter`, `tube_left`), never past an apex or a pole. Round the axis and round the tube each
/// side has all of the turn the region leaves open, less `gap`, whatever the distance: a geodesic
/// out of the box there has come round to the face's other side, so the run-out is the face
/// lapping itself ([`run_out`]) and never the box's size. The pin's quarter of the open turn (half
/// of a tube's) stops the ruling of a quarter cone of 30 degrees 0.67 of its lower slant away,
/// where the cone sets no limit. Both sides grown may add up to more than a turn, which the made
/// face is read for ([`laps`]); a start's foot is still the face's own, the lowest in the box
/// ([`scx_surface::Surface::invert`]), the low side being short of a turn below the face's high
/// one by `gap`. A direction the region closes within `gap` (a
/// length, [`crate::delete::extended::arc_left`], [`crate::delete::extended::tube_left`]) is
/// that whole turn: its own ends where they are no narrower than the period and the geodesic
/// takes them for a period apart ([`spans_period`], bit for bit), else one period from its low
/// end on the same test, else, where `lo + period` rounds too far from `lo` or short of it, the
/// surface's canonical turn (`base` to
/// `base + period`, `[0, period]` for an analytic surface), so a geodesic runs across the seam
/// there (the geodesic's period test, 8 epsilons of the period, is tighter than `gap`). The
/// face and its pcurves keep their parameters; only the box the geodesics run in changes.
/// `None` as `grown`'s.
fn probe_box(s: &Surface, from: Extent2d, ext: f64, gap: f64) -> Option<Extent2d> {
    use crate::delete::extended::{arc_left, grown, tube_left};
    let (arc, tube_arc) = (arc_left(s, from), tube_left(s, from));
    let g = grown(s, from, ext, arc <= gap)?;
    let dom = s.domain();
    let turn = |left: f64, kind: ParamDomain, side: Extent1d, open: (f64, f64)| match kind {
        ParamDomain::Periodic { period, .. } if left > gap => {
            let by = (period - side.length()) * (1.0 - gap / left);
            (side.min() - by, side.max() + by)
        }
        ParamDomain::Periodic { period, base, .. } => {
            // A period to the geodesic (`spans_period`) and no narrower than the period: the
            // start's foot is found on a side short of it only within its bounds, so one just
            // below `lo` (the seam's rounding) would be no foot
            let whole = |lo: f64, hi: f64| {
                Extent1d::new(lo, hi)
                    .is_some_and(|w| w.length() >= period && spans_period(w, period))
            };
            let lo = side.min();
            if whole(lo, side.max()) {
                (lo, side.max())
            } else if whole(lo, lo + period) {
                (lo, lo + period)
            } else {
                // `lo + period` rounds too far from `lo` (`lo` far from zero) to be a period
                // to the geodesic: the surface's own turn, exact from an analytic `base` of 0
                (base, base + period)
            }
        }
        _ => open,
    };
    let (ua, ub) = turn(arc, dom.u, from.x_interval(), (g.x_min(), g.x_max()));
    let (va, vb) = turn(tube_arc, dom.v, from.y_interval(), (g.y_min(), g.y_max()));
    Extent2d::from_bounds(ua, va, ub, vb)
}

/// The refusal `err` of a trim grown on analytic surface `s` over `dom` ([`probe_box`]), a
/// geodesic out of the box ([`ExtendRefusal::TooFar`]) read for what it met: the box's sides
/// along `v` lie three times the distance off, so but for a pole or an apex there the geodesic
/// has come round to the face's other side, [`ExtendRefusal::Laps`].
fn run_out(s: &Surface, dom: &Extent2d, face: FaceId, err: LocalError) -> LocalError {
    use crate::error::LocalRefusal;
    let far = matches!(
        err,
        LocalError::Refused(LocalRefusal::Extend(ExtendRefusal::TooFar(_)))
    );
    let pole = match s.domain().v {
        ParamDomain::Bounded(v) => dom.y_min() <= v.min() || dom.y_max() >= v.max(),
        ParamDomain::AtLeast { from, .. } => dom.y_min() <= from,
        ParamDomain::AtMost { to, .. } => dom.y_max() >= to,
        ParamDomain::Periodic { .. } | ParamDomain::Unbounded => false,
    };
    if far && !pole {
        ExtendRefusal::Laps(face).into()
    } else {
        err
    }
}

/// Refuses ([`ExtendRefusal::Laps`]) a face of `made` among `faces` grown to a whole turn round
/// its surface's axis or tube, within the resolution, that `sheet`'s was short of.
pub(super) fn laps(
    sheet: &scx_brep::Brep,
    made: &scx_brep::Brep,
    faces: &BTreeSet<FaceId>,
) -> Result<(), LocalError> {
    use crate::delete::extended::whole_turn;
    let gap = made.resolution().xsect().mm();
    let closed = |b: &scx_brep::Brep, f: FaceId| {
        let face = b.face(f)?;
        Some(whole_turn(face.surface(), face.uv_extent()?, gap))
    };
    for &f in faces {
        if closed(made, f) == Some(true) && closed(sheet, f) != Some(true) {
            return Err(ExtendRefusal::Laps(f).into());
        }
    }
    Ok(())
}

/// A geodesic offset's or geodesic's refusal as the extension's: an offset folding over itself
/// is [`ExtendRefusal::Folds`], one leaving the surface's box (past the sides it is continued
/// to, the pin's "the offset leaves the surface") [`ExtendRefusal::TooFar`], a stop is
/// [`LocalError::Stopped`], any other no offset built.
#[allow(clippy::needless_pass_by_value)] // taken from `map_err`
fn offset_error(err: GeodesicOffsetError, e: EdgeId) -> LocalError {
    match err {
        GeodesicOffsetError::Folds => ExtendRefusal::Folds(e).into(),
        GeodesicOffsetError::LeavesSurface => ExtendRefusal::TooFar(e).into(),
        GeodesicOffsetError::Surface(s) => LocalError::from(s),
        _ => ExtendUnsupported::Offset(e).into(),
    }
}

/// A NURBS split's or join's failure inside the offset (none for a built curve split at an
/// interior knot, or pieces of one offset).
#[allow(clippy::needless_pass_by_value)] // taken from `map_err`
fn nurbs_defect(err: scx_nurbs::NurbsError) -> LocalError {
    LocalDefect::Curve(scx_curve::CurveError::Nurbs(err)).into()
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::*;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_nurbs_surface::{Net, NurbsSurface};

    /// Ported from the pin (`a_side_of_a_skewed_patch_is_crossed_square_to_it`): the
    /// biquadratic patch `x = u + 100 v`, `y = v`, `z = x^2 / 20` over `u` in [-1, 1] and `v`
    /// in [0, 1] (each control point the blossom of `g = u + 100 v` and of `g^2 / 20`), whose
    /// `S_v = (100, 1, ..)` runs almost along the side `v = 0`. A curve near x = 0 lying ten
    /// tolerances out across that side (y = -1e-5) crosses it: measured along the whole of
    /// `S_v` it would read a hundredth of that, within the tolerance; measured square to the
    /// side it is ten tolerances out.
    #[test]
    fn a_side_of_a_skewed_patch_is_crossed_square_to_it() {
        let tol = 1e-6;
        let g = |t: f64, v: f64| 2.0 * t - 1.0 + 100.0 * v;
        let args = [[0.0, 0.0], [0.0, 1.0], [1.0, 1.0]];
        let mut pts = Vec::new();
        for &[t1, t2] in &args {
            for &[v1, v2] in &args {
                let x = g(0.5 * (t1 + t2), 0.5 * (v1 + v2));
                let z = (g(t1, v1) * g(t2, v2) + g(t1, v2) * g(t2, v1)) / 40.0;
                pts.push([x, 0.5 * (v1 + v2), z]);
            }
        }
        let s = Surface::Nurbs(std::sync::Arc::new(
            NurbsSurface::new(
                KnotVector::new(2, vec![-1.0, -1.0, -1.0, 1.0, 1.0, 1.0]).unwrap(),
                KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
                Net::new(3, 3, pts).unwrap(),
                None,
            )
            .unwrap(),
        ));
        let whole = Extent2d::from_bounds(-1.0, 0.0, 1.0, 1.0).unwrap();
        let on = s.point(Point2::new(0.5, 0.25));
        let w = 0.5 + 25.0;
        assert!(
            on.distance(Point3::new(w, 0.25, w * w / 20.0)) <= 1e-9,
            "{on:?}"
        );
        let dy = -10.0 * tol;
        let c = Curve::Nurbs(
            NurbsCurve::new(
                KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
                vec![[-0.1, dy, 0.0005], [0.0, dy, -0.0005], [0.1, dy, 0.0005]],
                None,
            )
            .unwrap()
            .into(),
        );
        let over = Extent1d::new(0.0, 1.0).unwrap();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let mut crossed: Vec<Boundary> = Vec::new();
        for i in 0..=SAMPLES {
            let p = c.point(over.evaluate(f64::from(i) / f64::from(SAMPLES)));
            let uv = s
                .invert(p, None, Some(&whole), &mut budget, &stop)
                .unwrap()
                .foot()
                .at;
            for side in sides_past(&s, whole, uv, p, tol) {
                if !crossed.contains(&side) {
                    crossed.push(side);
                }
            }
        }
        assert_eq!(crossed, vec![Boundary::VMin]);
    }

    /// The frame at the origin about +Z, reference +X.
    fn z_frame() -> scx_num::frame::Frame {
        scx_num::frame::Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap()
    }

    /// The trim's probe of a face over `from` of analytic surface `s` (grown by 3 x a distance
    /// of 1), and the face's low `u` iso over `from` as the exact NURBS iso of its surface (the
    /// curve kind a trim is grown along).
    fn probe_on(s: &Surface, from: Extent2d) -> (Extent2d, Curve) {
        let gap = scx_num::units::Resolution::DEFAULT.xsect().mm();
        let probe = probe_box(s, from, 3.0, gap).unwrap();
        let iso = s
            .to_nurbs(&from)
            .unwrap()
            .iso(ParamAxis::U, from.x_min())
            .unwrap();
        (probe, Curve::Nurbs(iso.into()))
    }

    /// The torus of major radius 10 and minor radius 2 about +Z (reference +X), its trim's
    /// probe over `from` and its low `u` meridian ([`probe_on`]).
    fn torus_probe(from: Extent2d) -> (Surface, Extent2d, Curve) {
        let s = Surface::Torus(
            scx_surface::Torus::new(
                z_frame(),
                Length::from_mm(10.0),
                Length::from_mm(2.0),
                Sense::Forward,
            )
            .unwrap(),
        );
        let (probe, c) = probe_on(&s, from);
        (s, probe, c)
    }

    /// The end of the geodesic of length 1 leaving `c` at `t` to its left, over `dom`.
    fn left_end(
        s: &Surface,
        dom: &Extent2d,
        c: &Curve,
        t: f64,
    ) -> Result<Point3, GeodesicOffsetError> {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        geodesic_end(
            s,
            dom,
            c,
            t,
            Approach::Above,
            Length::from_mm(1.0),
            Side::Left,
            PastSide::Settled,
            Length::from_mm(1e-6),
            &mut budget,
            &stop,
        )
        .map(|(p, _)| p)
    }

    /// A torus face a quarter of the way round the axis and the whole way round its tube
    /// (review 1218zzBP): closed round the tube, its probe still grows round the axis, into
    /// the open turn, and keeps its tube's whole turn bit for bit. The geodesic of length 1 leaving
    /// its `u = 0` meridian at the inner equator (t = 0.5) to the left runs round the inner
    /// equator by 1 / 8 radians, to (8 cos(1/8), -8 sin(1/8), 0) = (7.93758, -0.99740, 0):
    /// out of the face, inside the probe. Frozen round the axis (the probe before this row,
    /// which froze `u` for a closed tube) it leaves the surface.
    #[test]
    fn a_torus_face_closed_round_its_tube_grows_round_the_axis() {
        let from = Extent2d::from_bounds(0.0, 0.0, 0.25, 1.0).unwrap();
        let (s, probe, c) = torus_probe(from);
        assert_eq!((probe.y_min(), probe.y_max()), (0.0, 1.0));
        assert!(probe.x_min() < -0.05 && probe.x_max() > 0.30, "{probe:?}");
        let a = 1.0_f64 / 8.0;
        let truth = Point3::new(
            8.0 * scx_num::fmath::cos(a),
            -8.0 * scx_num::fmath::sin(a),
            0.0,
        );
        let p = left_end(&s, &probe, &c, 0.5).unwrap();
        assert!(p.distance(truth) <= 1e-6, "{p:?}");
        let frozen = crate::delete::extended::grown(&s, from, 3.0, true).unwrap();
        assert!(matches!(
            left_end(&s, &frozen, &c, 0.5),
            Err(GeodesicOffsetError::LeavesSurface)
        ));
    }

    /// The control: a torus face the whole way round the axis and a quarter of the way round
    /// its tube keeps its turn round the axis bit for bit (its seam periodic) and grows round
    /// its tube on both sides, by 3 / 2 radians of the tube's radius 2 (under half the open
    /// three quarters of a turn).
    #[test]
    fn a_torus_face_closed_round_the_axis_keeps_its_turn_and_grows_round_its_tube() {
        let from = Extent2d::from_bounds(0.0, 0.0, 1.0, 0.25).unwrap();
        let (_, probe, _) = torus_probe(from);
        assert_eq!((probe.x_min(), probe.x_max()), (0.0, 1.0));
        assert!(probe.y_min() < -0.1 && probe.y_max() > 0.35, "{probe:?}");
    }

    /// A torus face short of the whole turn round its axis by a billionth of it (an arc of
    /// 7.5e-8 at the outer equator's radius 12, under the resolution) is the whole turn: its
    /// probe is one period from its low end, so a geodesic leaving its `u = 0` meridian to the
    /// left runs across the seam, to the end it reaches on the face of the whole turn. Left
    /// short of the period (the face's own box) the geodesic's seam test, tighter than the
    /// resolution, does not join the ends and the station finds no end (`NoFoot`, which the
    /// extension reads as no offset built).
    #[test]
    fn a_torus_face_short_of_its_turn_by_under_the_resolution_is_the_whole_turn() {
        let from = Extent2d::from_bounds(0.0, 0.0, 1.0 - 1e-9, 0.25).unwrap();
        let (s, probe, c) = torus_probe(from);
        assert_eq!((probe.x_min(), probe.x_max()), (0.0, 1.0));
        let p = left_end(&s, &probe, &c, 0.5).unwrap();
        assert!(p.y < -0.5, "{p:?}");
        let whole = Extent2d::from_bounds(0.0, 0.0, 1.0, 0.25).unwrap();
        let (_, whole_probe, wc) = torus_probe(whole);
        let q = left_end(&s, &whole_probe, &wc, 0.5).unwrap();
        assert!(p.distance(q) <= 1e-6, "{p:?} {q:?}");
        let r = left_end(&s, &from, &c, 0.5);
        assert!(r.is_err(), "{r:?}");
    }

    /// Review 1218zzCG: a torus face whose turn round the axis starts far from zero, at
    /// `lo` = 63.12500000000001 turns, short of the whole turn by a billionth (under the
    /// resolution) and the whole way round its tube. `lo + 1` rounds to 64.125, a width short of
    /// the period by 7.1e-15, over the geodesic's 8-epsilon period test (1.8e-15), so the probe
    /// takes the surface's own turn `[0, 1]` there; its tube's `[0, 1]` it keeps bit for bit.
    /// The geodesic of length 1 leaving the `u = lo` meridian at the inner equator to the left
    /// runs round that equator (radius 8) by 1 / 8 radians, from the angle pi / 4 (an eighth of
    /// a turn past 63 turns) to pi / 4 - 1 / 8: (6.317984386, 4.907450795, 0). One period from
    /// `lo` leaves the surface.
    #[test]
    fn a_torus_turn_far_from_zero_short_by_rounding_is_the_surface_turn() {
        let lo = 63.125_000_000_000_01_f64;
        assert!(lo > 63.125);
        let from = Extent2d::from_bounds(lo, 0.0, lo + 1.0 - 1e-9, 1.0).unwrap();
        let (s, probe, c) = torus_probe(from);
        assert!(!spans_period(Extent1d::new(lo, lo + 1.0).unwrap(), 1.0));
        assert_eq!((probe.x_min(), probe.x_max()), (0.0, 1.0));
        assert_eq!((probe.y_min(), probe.y_max()), (0.0, 1.0));
        let a = core::f64::consts::FRAC_PI_4 - 1.0 / 8.0;
        let truth = Point3::new(
            8.0 * scx_num::fmath::cos(a),
            8.0 * scx_num::fmath::sin(a),
            0.0,
        );
        assert!(truth.distance(Point3::new(6.317_984_386, 4.907_450_795, 0.0)) <= 1e-9);
        let p = left_end(&s, &probe, &c, 0.5).unwrap();
        assert!(p.distance(truth) <= 1e-6, "{p:?}");
        let shifted = Extent2d::from_bounds(lo, 0.0, lo + 1.0, 1.0).unwrap();
        assert!(matches!(
            left_end(&s, &shifted, &c, 0.5),
            Err(GeodesicOffsetError::LeavesSurface)
        ));
    }

    /// Review 1218zzCO: a torus face from `lo` = 0.001 turns round the axis to the stored
    /// `1.001 - 1e-15` = 1.0009999999999988, a width short of the period by 1.2e-15, within the
    /// geodesic's 8-epsilon period test (1.8e-15) but under the period, and the whole way round
    /// its tube. On that side the start's foot (just below `lo` by rounding) is outside it, so
    /// the probe does not keep it: it takes a full period. The geodesic of length 1 leaving the
    /// `u = lo` meridian at the inner equator (radius 8, itself a geodesic) to the left runs
    /// round that equator by 1 / 8 radians: the start turned by -1 / 8 about Z.
    #[test]
    fn a_torus_turn_short_by_rounding_within_the_period_test_is_a_full_period() {
        let lo = 0.001_f64;
        let hi = 1.001 - 1e-15;
        let own = Extent1d::new(lo, hi).unwrap();
        assert!(spans_period(own, 1.0) && own.length() < 1.0);
        let from = Extent2d::from_bounds(lo, 0.0, hi, 1.0).unwrap();
        let (s, probe, c) = torus_probe(from);
        assert!(probe.x_max() - probe.x_min() >= 1.0, "{probe:?}");
        assert_eq!((probe.y_min(), probe.y_max()), (0.0, 1.0));
        let start = c.point(0.5);
        assert!(
            (scx_num::fmath::hypot(start.x, start.y) - 8.0).abs() <= 1e-9 && start.z.abs() <= 1e-9
        );
        let (sin, cos) = (scx_num::fmath::sin(-0.125), scx_num::fmath::cos(-0.125));
        let truth = Point3::new(
            start.x * cos - start.y * sin,
            start.x * sin + start.y * cos,
            0.0,
        );
        let p = left_end(&s, &probe, &c, 0.5).unwrap();
        assert!(p.distance(truth) <= 1e-6, "{p:?} {truth:?}");
    }

    /// Review 1218zzCG's second control: a unit cylinder about +Z, a face from `lo` = 100 tau
    /// (its `u` the arc, period tau) short of the whole turn by a billionth, `v` over `[0, 1]`.
    /// `lo + tau` is short of the period by 2.1e-14, over the 8-epsilon test (1.1e-14), so the
    /// probe takes the surface's own turn `[0, tau]`. The geodesic of length 1 leaving the
    /// ruling `u = lo` (the angle 100 tau, 0 up to rounding) at half height to the left runs
    /// round the circle at that height by 1 radian, to (cos 1, -sin 1, 0.5).
    #[test]
    fn a_cylinder_turn_far_from_zero_short_by_rounding_is_the_surface_turn() {
        let tau = core::f64::consts::TAU;
        let s = Surface::Cylinder(
            scx_surface::Cylinder::new(z_frame(), Length::from_mm(1.0), Sense::Forward).unwrap(),
        );
        let lo = 100.0 * tau;
        let from = Extent2d::from_bounds(lo, 0.0, lo + tau - 1e-9, 1.0).unwrap();
        let (probe, c) = probe_on(&s, from);
        assert!(!spans_period(Extent1d::new(lo, lo + tau).unwrap(), tau));
        assert_eq!((probe.x_min(), probe.x_max()), (0.0, tau));
        assert!(probe.y_min() < 0.0 && probe.y_max() > 1.0, "{probe:?}");
        let truth = Point3::new(scx_num::fmath::cos(1.0), -scx_num::fmath::sin(1.0), 0.5);
        let p = left_end(&s, &probe, &c, 0.5).unwrap();
        assert!(p.distance(truth) <= 1e-6, "{p:?}");
    }
}
