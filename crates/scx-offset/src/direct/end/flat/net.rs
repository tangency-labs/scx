// Written for solidcorex. Apache-2.0.
//! A finite rational patch has no implicit extension. Require a proof of
//! the entire cylindrical flank, its trims past the net's ends included,
//! before joining it to its neighbour.
use super::super::{Brep, Cx, FaceId, OffsetError, Surface, scan};
use scx_brep::{Changes, EdgeShape};
use scx_curve::Curve;
use scx_num::{
    budget::Budget,
    error::ErrorKind,
    extent2d::Extent2d,
    frame::{Frame, Sense},
    interval::Ivl,
    math::Affine,
    units::{Accuracy, Length},
    vector3d::Point3,
};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{Cylinder, Plane, StandIn, normals_oppose};
use std::sync::Arc;

/// Two ruled patches bounded by the same analytic rim. The rim gives
/// the exact axis and radius independently of either parameterization.
fn flanks(
    b: &Brep,
    id: FaceId,
    tick: &mut dyn FnMut() -> Option<()>,
) -> Option<([FaceId; 2], Cylinder)> {
    let mut sides = Vec::new();
    for u in b.face(id)?.uses() {
        tick()?;
        let e = u.edge();
        if e.fins().len() != 2 {
            return None;
        }
        let f = b.face(e.fins().find(|f| f.face != id)?.face)?;
        match f.surface() {
            Surface::Nurbs(net)
                if sides.len() < 2
                    && net.degree(ParamAxis::U) == 2
                    && net.degree(ParamAxis::V) == 1
                    && net.is_rational()
                    && f.loops().len() == 1
                    && f.uses().take(5).count() == 4 =>
            {
                sides.push(f);
            }
            Surface::Plane(_) => {}
            _ => return None,
        }
    }
    let [a, z] = sides.as_slice() else {
        return None;
    };
    if a.id() == z.id() {
        return None;
    }
    for u in a.uses() {
        tick()?;
        let EdgeShape::Curve {
            curve: Curve::Circle(rim),
            ..
        } = u.edge().shape()
        else {
            continue;
        };
        if z.uses().any(
            |v| matches!(v.edge().shape(),EdgeShape::Curve{curve:Curve::Circle(c),..} if c==rim),
        ) {
            let c = Cylinder::new(*rim.frame(), rim.radius(), Sense::Forward).ok()?;
            return Some(([a.id(), z.id()], c));
        }
    }
    None
}

/// How far a flank may stand from the cylinder it is read as, as a share of
/// the resolution: what a file that keeps twelve digits leaves, and far under
/// anything the model tells apart. Every point of the wall moves by less.
const CLOSE: f64 = 1e-4;

/// The least a net is read past an end that a trim passes at all, as a share
/// of its domain. A trim's box is rounded outward past an end it lies on, and
/// a piece as thin as that rounding cannot be read.
const LEAST: f64 = 1. / (1_u64 << 30) as f64;

/// What a flank face reads of its net: the whole domain, and past an end of
/// it at least as far as the face's trims go, where the net is its end pieces
/// continued. `trims` are the boxes of the loops as they stand
/// ([`FaceRecord::containment_box`](scx_brep::FaceRecord::containment_box)):
/// the box of a face is cut to the domain and does not show a trim past it.
fn scope(net: &NurbsSurface<3>, trims: Extent2d) -> Option<Extent2d> {
    let own = net.domain();
    let along = |[a, b]: [f64; 2], [lo, hi]: [f64; 2]| {
        let least = LEAST * (b - a);
        [
            if lo < a { lo.min(a - least) } else { a },
            if hi > b { hi.max(b + least) } else { b },
        ]
    };
    let (p, q, lo, hi) = (own.min(), own.max(), trims.min(), trims.max());
    let [ua, ub] = along([p.x, q.x], [lo.x, hi.x]);
    let [va, vb] = along([p.y, q.y], [lo.y, hi.y]);
    Extent2d::from_bounds(ua, va, ub, vb)
}

/// How many times the most that any control point is off a point of the net
/// over `over` can be. Once in the domain, where a point is a mean of them.
/// Past an end the weights of that mean change sign: `t` end spans out the
/// sizes of a degree `p` piece's Bernstein values add up to at most
/// `(1 + 2 t)^p`, and the net's own basis is a mean of those. The denominator
/// is no less than the least weight of the net continued there.
fn spread(net: &NurbsSurface<3>, over: Extent2d) -> Option<f64> {
    let own = net.domain();
    if own.union(over) == own {
        return Some(1.);
    }
    let one = Ivl::from(1.);
    let mut most = one;
    for (axis, have, want) in [
        (ParamAxis::U, own.x_interval(), over.x_interval()),
        (ParamAxis::V, own.y_interval(), over.y_interval()),
    ] {
        let knots = net.knot_vector(axis);
        let (a, b) = (have.min(), have.max());
        let first = knots.breakpoints_from(a).map(|k| k.0).find(|&k| k > a)?;
        let last = knots
            .breakpoints_down_from(b)
            .map(|k| k.0)
            .find(|&k| k < b)?;
        let out = |by: Ivl, span: Ivl| (by / span).hi.max(0.);
        let low = out(
            Ivl::from(a) - Ivl::from(want.min()),
            Ivl::from(first) - Ivl::from(a),
        );
        let high = out(
            Ivl::from(want.max()) - Ivl::from(b),
            Ivl::from(b) - Ivl::from(last),
        );
        let sizes = one + Ivl::from(2.) * Ivl::from(low.max(high));
        for _ in 0..net.degree(axis) {
            most = most * sizes;
        }
    }
    if let Some(w) = net.weights() {
        let (on, e) = net.extended_bounded(own.union(over)).ok()?;
        let least = on
            .weights()?
            .points()
            .iter()
            .copied()
            .fold(f64::INFINITY, f64::min);
        let least = Ivl::from(least) - Ivl::from(e);
        if least.lo <= 0. {
            return None;
        }
        let largest = w.points().iter().copied().fold(0., f64::max);
        most = most * Ivl::from(largest) / least;
    }
    most.hi.is_finite().then_some(most.hi)
}

/// Prove distance and normal side to `c0`, whose own origin is `o`, over all that
/// the face reads of the net. The distance is proved beside that origin, on the net's stored
/// numerators moved there: in place, large coordinates hide it. The side is
/// proved on the net itself as well, since a move may open or close a narrow
/// row.
fn agrees(
    s: &Surface,
    (c0, o): (&Surface, Point3),
    trims: Extent2d,
    zone: f64,
    budget: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<bool, OffsetError> {
    let Surface::Nurbs(net) = s else {
        return Ok(false);
    };
    let Some(over) = scope(net, trims) else {
        return Ok(false);
    };
    let local = Affine::translation(Point3::ORIGIN - o);
    let (Ok((patch, off)), Ok((claim, _))) = (net.less([o.x, o.y, o.z]), c0.transformed(&local))
    else {
        return Ok(false);
    };
    let Some(spread) = spread(&patch, over) else {
        return Ok(false);
    };
    let left = (Ivl::from(zone) * Ivl::from(CLOSE) - Ivl::from(off) * Ivl::from(spread)).lo;
    let Some(within) = Accuracy::new(Length::from_mm(left)) else {
        return Ok(false);
    };
    let ended = |kind| match kind {
        ErrorKind::Exhausted => Err(OffsetError::Exhausted),
        ErrorKind::Cancelled => Err(OffsetError::Stopped),
        _ => Ok(false),
    };
    let before = budget.used();
    let patch = Surface::Nurbs(Arc::new(patch));
    let near = StandIn::proved(&patch, claim, over, within, within, budget, cx.stop);
    cx.scratch.note_charged(budget.used() - before);
    if let Err(e) = near {
        return ended(e.kind());
    }
    let before = budget.used();
    let side = normals_oppose(c0, s, &over, Length::ZERO, budget, cx.stop);
    cx.scratch.note_charged(budget.used() - before);
    match side {
        Ok(side) => Ok(side.is_some_and(|n| !n.opposed && n.owed.is_empty() && n.short.is_none())),
        Err(e) => ended(e.kind()),
    }
}

pub(in super::super) fn stock(
    b: &Brep,
    id: FaceId,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Option<(Brep, Changes, Cylinder)>, OffsetError> {
    if !cx.promotes() {
        return Ok(None);
    }
    let Some((sides, c)) = scan(cx, budget, |tick| flanks(b, id, tick))? else {
        return Ok(None);
    };
    let sides = sides.map(|id| (id, Surface::Cylinder(c), true));
    Ok(written(b, &sides, cx, budget)?.map(|(body, changes)| (body, changes, c)))
}

/// `b` with its outer walls `faces`, nets with circles about `at` on their rims,
/// written as that cylinder, and its nets `flats` as their planes. None where one
/// that has to be is not proved so, or nets are to stay nets. A flat marked false
/// keeps its net where it is not proved.
pub(in super::super) fn read(
    b: &Brep,
    faces: &[FaceId],
    (at, r): (Frame, f64),
    flats: &[(FaceId, Plane, bool)],
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Option<(Brep, Changes)>, OffsetError> {
    if !cx.promotes() {
        return Ok(None);
    }
    let Ok(c) = Cylinder::new(at, Length::from_mm(r), Sense::Forward) else {
        return Ok(None);
    };
    let walls = faces.iter().map(|&id| (id, Surface::Cylinder(c), true));
    let flats = flats
        .iter()
        .map(|&(id, flat, must)| (id, Surface::Plane(flat), must));
    let all: Vec<_> = walls.chain(flats).collect();
    written(b, &all, cx, budget)
}

/// Whether the net `s` is proved to be the plane `flat` over its whole domain.
pub(in super::super) fn on_plane(
    s: &Surface,
    flat: Plane,
    zone: f64,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<bool, OffsetError> {
    let Surface::Nurbs(net) = s else {
        return Ok(false);
    };
    let to = (&Surface::Plane(flat), flat.frame().origin());
    Ok(cx.promotes() && agrees(s, to, net.domain(), zone, budget, cx)?)
}

fn written(
    b: &Brep,
    faces: &[(FaceId, Surface, bool)],
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Option<(Brep, Changes)>, OffsetError> {
    let mut draft = b.edit();
    for &(face, ref to, must) in faces {
        let o = match to {
            Surface::Cylinder(c) => c.frame().origin(),
            Surface::Plane(p) => p.frame().origin(),
            _ => return Ok(None),
        };
        let Some(f) = b.face(face) else {
            return Ok(None);
        };
        // None for a net that closes, or loops that are not proved to bound
        // the face from outside: those keep their nets.
        let zone = b.resolution().zone().mm();
        let proved = match f.record().containment_box() {
            Some(trims) => agrees(f.surface(), (to, o), trims, zone, budget, cx)?,
            None => false,
        };
        if !proved {
            if must {
                return Ok(None);
            }
            continue;
        }
        let Some(rec) = draft.face_mut(face) else {
            return Ok(None);
        };
        rec.surface = to.clone();
        if draft.write_pcurves(face, cx.doc).is_err() {
            return Ok(None);
        }
    }
    Ok(draft.finish(cx.doc).ok())
}

#[test]
fn an_interior_pole_off_the_circle_prevents_extension() {
    use scx_brep::{Document, op::PlainCx};
    use scx_num::{budget::Stop, frame::Frame};
    let c = Cylinder::new(Frame::WORLD, Length::from_mm(11.), Sense::Forward).unwrap();
    let domain = Extent2d::from_bounds(23., 0., 28., 17.).unwrap();
    let net = Surface::Cylinder(c).to_nurbs(&domain).unwrap();
    let zone = 1e-5;
    let original = Surface::Nurbs(Arc::new(net.clone()));
    let mut pc = PlainCx::new();
    let doc = Document::default();
    let stopped = Stop::new();
    stopped.set();
    assert!(matches!(
        agrees(
            &original,
            (&Surface::Cylinder(c), c.frame().origin()),
            domain,
            zone,
            &mut Budget::unlimited(),
            &mut pc.cx_stopping(&doc, &stopped)
        ),
        Err(OffsetError::Stopped)
    ));
    assert!(matches!(
        agrees(
            &original,
            (&Surface::Cylinder(c), c.frame().origin()),
            domain,
            zone,
            &mut Budget::new(0),
            &mut pc.cx(&doc)
        ),
        Err(OffsetError::Exhausted)
    ));
    let mut check = |n| {
        let mut budget = Budget::unlimited();
        let before = pc.charged();
        let ok = agrees(
            &Surface::Nurbs(Arc::new(n)),
            (&Surface::Cylinder(c), c.frame().origin()),
            domain,
            zone,
            &mut budget,
            &mut pc.cx(&doc),
        )
        .unwrap();
        assert!(budget.used() > 0);
        assert_eq!(pc.charged() - before, budget.used());
        ok
    };
    assert!(check(net.clone()));
    let mut index = 0;
    let points = net.points().map(|p| {
        let mut q = *p;
        if index == 2 {
            q[0] += 1e-8;
        }
        index += 1;
        q
    });
    let bowed = net.with_points(points).unwrap();
    assert!(!check(bowed));
}

/// A flank of the cylinder of radius 1 about Z, 120 degrees wide, its rows at the heights and
/// radii of `rows`.
#[cfg(test)]
fn ruled(rows: &[(f64, f64)], heights: Vec<f64>) -> NurbsSurface<3> {
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;
    let half = 3_f64.sqrt() / 2.;
    // The polygon's corner stands at twice the radius, with half the weight.
    let columns = [(0.5, -half, 0.75), (2., 0., 0.375), (0.5, half, 0.75)];
    let points = columns
        .iter()
        .flat_map(|&(x, y, _)| rows.iter().map(move |&(z, r)| [x * r, y * r, z]));
    let weights = columns
        .iter()
        .flat_map(|&(_, _, w)| rows.iter().map(move |_| w));
    NurbsSurface::new(
        KnotVector::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap(),
        KnotVector::new(1, heights).unwrap(),
        Net::new(3, rows.len(), points.collect()).unwrap(),
        Some(Net::new(3, rows.len(), weights.collect()).unwrap()),
    )
    .unwrap()
}

#[cfg(test)]
fn reads(net: NurbsSurface<3>, height: f64, trims: [f64; 2]) -> bool {
    use scx_brep::{Document, op::PlainCx};
    use scx_num::{frame::Frame, vector3d::Vec3};
    let rim = Frame::new(Point3::new(0., 0., height), Vec3::Z, Vec3::X).unwrap();
    let c = Cylinder::new(rim, Length::from_mm(1.), Sense::Forward).unwrap();
    let doc = Document::default();
    agrees(
        &Surface::Nurbs(Arc::new(net)),
        (&Surface::Cylinder(c), c.frame().origin()),
        Extent2d::from_bounds(0., trims[0], 1., trims[1]).unwrap(),
        1e-5,
        &mut Budget::unlimited(),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
}

/// The last span, 1e-6 tall, widens by 4e-10. Inside the net that is nothing; continued to a
/// trim 5e-6 above its end it is 2.4e-9, past the ten-thousandth of the resolution allowed.
#[test]
fn a_trim_past_the_net_s_end_is_part_of_the_proof() {
    let h = 1e-6;
    let net = |wide: f64| {
        ruled(
            &[(0., 1.), (1., 1.), (1. + h, 1. + wide)],
            vec![0., 0., 1., 1. + h, 1. + h],
        )
    };
    assert!(reads(net(4e-10), 0., [0., 1. + h]));
    assert!(!reads(net(4e-10), 0., [0., 1. + 6. * h]));
    // One that goes straight on is the cylinder there too.
    assert!(reads(net(0.), 0., [0., 1. + 6. * h]));
}

/// Two rows one stored step apart, whose weighted heights are one number: the net has no
/// normal, though its points tell the rows apart.
#[test]
fn a_row_closed_by_its_weights_is_no_flank() {
    let step = 1e6_f64.next_up() - 1e6;
    let (low, high) = (1e6 + 2. * step, 1e6 + 3. * step);
    assert!(low < high && (low * 0.75).to_bits() == (high * 0.75).to_bits());
    assert!(!reads(
        ruled(&[(low, 1.), (high, 1.)], vec![0., 0., 1., 1.]),
        1e6,
        [0., 1.]
    ));
    assert!(reads(
        ruled(&[(1e6, 1.), (1e6 + 1., 1.)], vec![0., 0., 1., 1.]),
        1e6,
        [0., 1.]
    ));
}

/// A bar with two flats, its wall two nets of which each ends five spans of 1e-6 short of the
/// face's own rim. The box of the face is cut to the net and does not show it; the flank is a
/// cylinder only where the net goes on as one.
#[test]
fn a_face_trimmed_past_its_net_is_read_to_its_trim() {
    use scx_brep::{Document, op::PlainCx, op::Proofs};
    use scx_num::{budget::Stop, frame::Frame, vector3d::Vec3};
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;
    let doc = Document::default();
    let mut pc = PlainCx::new();
    let cx = &mut pc.cx(&doc);
    let at = |x, y, z| Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap();
    let mm = Length::from_mm;
    let bar = scx_make::cylinder(&at(0., 0., 0.), mm(11.), mm(17.), cx).unwrap();
    let tool = [mm(24.5), mm(24.5), mm(30.)];
    let tool = scx_make::block(&at(-9.5, -15., -5.), tool, cx).unwrap();
    let both = scx_boolean::BooleanOp::Intersect;
    let bar = scx_boolean::boolean(&bar.body, &tool.body, both, cx)
        .unwrap()
        .body;
    let h = 1e-6;
    let made = |wide: Option<f64>| {
        let mut draft = bar.edit();
        for f in bar.faces() {
            let Surface::Cylinder(c) = f.surface() else {
                continue;
            };
            let whole = c.to_nurbs(&f.uv_box().unwrap()).unwrap();
            let own = whole.domain();
            draft.face_mut(f.id()).unwrap().surface = Surface::Nurbs(Arc::new(whole.clone()));
            let mut budget = Budget::unlimited();
            draft
                .write_pcurves_fitting(f.id(), &doc, Proofs::Prove, &mut budget, &Stop::new())
                .unwrap();
            let Some(wide) = wide else { continue };
            // The same parameters, the last span ending 5 h short of the rim.
            let (low, high) = (own.min().y, own.max().y);
            let (a, b) = (high - 6. * h, high - 5. * h);
            let (points, w) = (whole.points(), whole.weights().unwrap());
            let rows = points.points().len() / 2;
            assert_eq!(rows, whole.knot_vector(ParamAxis::U).point_count());
            let mut net = Vec::new();
            let mut weights = Vec::new();
            for (row, w) in points.points().chunks(2).zip(w.points().chunks(2)) {
                let z = |v: f64| row[0][2] + (row[1][2] - row[0][2]) * (v - low) / (high - low);
                let k = 1. + wide / 11.;
                let [x, y, _] = row[0];
                net.extend([row[0], [x, y, z(a)], [x * k, y * k, z(b)]]);
                weights.extend([w[0]; 3]);
            }
            let short = NurbsSurface::new(
                whole.knot_vector(ParamAxis::U).clone(),
                KnotVector::new(1, vec![low, low, a, b, b]).unwrap(),
                Net::new(rows, 3, net).unwrap(),
                Some(Net::new(rows, 3, weights).unwrap()),
            )
            .unwrap();
            draft.face_mut(f.id()).unwrap().surface = Surface::Nurbs(Arc::new(short));
        }
        draft.finish(&doc).unwrap().0
    };
    let mut reads = |wide| {
        let b = made(wide);
        let mut nets = 0;
        for f in b.faces() {
            let Surface::Nurbs(net) = f.surface() else {
                continue;
            };
            nets += 1;
            if wide.is_some() {
                let end = net.domain().max().y;
                assert!(f.uv_box().unwrap().max().y <= end);
                assert!(f.record().containment_box().unwrap().max().y > end + 4.9 * h);
            }
        }
        assert_eq!(nets, 2);
        let flat = b
            .faces()
            .find(|f| crate::thin::outward_plane(*f).is_some_and(|(_, n)| n.x < -0.9))
            .unwrap();
        stock(&b, flat.id(), cx, &mut Budget::unlimited())
            .unwrap()
            .is_some()
    };
    assert!(reads(None));
    assert!(reads(Some(0.)));
    assert!(!reads(Some(4e-10)));
}

/// A point of a net past its end moves by more than its control points do.
#[test]
fn a_control_point_s_error_grows_past_the_end() {
    let net = ruled(&[(0., 1.), (1., 1.)], vec![0., 0., 1., 1.]);
    let to = |v| Extent2d::from_bounds(0., 0., 1., v).unwrap();
    assert_eq!(
        spread(&net, to(1.)).map(f64::to_bits),
        Some(1_f64.to_bits())
    );
    // Five spans out the two rows count -5 and 6 times.
    let most = spread(&net, to(6.)).unwrap();
    assert!((11. ..30.).contains(&most), "{most}");
}
