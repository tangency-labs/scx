// Written for solidcorex. Apache-2.0.
//! Two rounds that cross at a thin wall, one of them dented beside the crossing, where a seam also runs
//! into the rim: the full check never takes the pair for clean once the dent is
//! deeper than the resolution.
//!
//! The dent moves one pole of the round's net, so that a point of the round beside the ridge comes to
//! lie as far on the other side of it, `deep` outside the other round's face. In between the round goes
//! through that face. How far outside it any point comes is read at points of the net, from the other
//! round's axis circle.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::f64::consts::TAU;
use std::sync::Arc;

use scx_blend::{BlendAsk, Size};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Finding, Findings, Scope, Undecided};
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::sc::{cut, mm, with_cx};

/// How far the bore's axis is from the disc's; the radii of the two, and of the rounds.
const OFF: f64 = 9.4;
const RADII: [f64; 2] = [15.0, 5.0];
const ROUND: f64 = 0.5;
/// The disc's height, and the rounds' axis circles': their radii, and their height.
const HIGH: f64 = 5.0;
const AXES: [f64; 2] = [RADII[0] - ROUND, RADII[1] + ROUND];
const LEVEL: f64 = HIGH - ROUND;

fn post(x: f64, r: f64, [low, high]: [f64; 2], seam: f64) -> Brep {
    let (s, c) = fmath::sin_cos(seam);
    let at = Point3::new(x, 0.0, low);
    let f = Frame::new(at, Vec3::Z, Vec3::new(c, s, 0.0)).unwrap();
    with_cx(|cx| {
        scx_make::cylinder(&f, mm(r), mm(high - low), cx)
            .unwrap()
            .body
    })
}

/// The disc with both upper rims rounded, the disc's seam 6e-5 past the place where the rims of the
/// rounds cross on the flat, and the bore's at it.
fn rounded() -> Brep {
    let [a, b] = AXES;
    let x = (OFF * OFF + a * a - b * b) / (2.0 * OFF);
    let seams = [-fmath::acos(x / a) - 6e-5, fmath::acos((x - OFF) / b)];
    let disc = post(0.0, RADII[0], [0.0, HIGH], seams[0]);
    let body = cut(&disc, &post(OFF, RADII[1], [-1.0, HIGH + 2.0], seams[1]));
    let above = |e: &scx_brep::Edge<'_>| match e.shape() {
        EdgeShape::Curve {
            curve: scx_curve::Curve::Circle(c),
            ..
        } => (c.frame().origin().z - HIGH).abs() < 1e-9,
        _ => false,
    };
    let edges: Vec<EdgeId> = body.edges().filter(above).map(scx_brep::Edge::id).collect();
    assert_eq!(edges.len(), 2);
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(ROUND)),
        section: Section::Circle,
    };
    with_cx(|cx| scx_blend::blend(&body, &[ask], cx).unwrap().done.body)
}

/// How far `p` lies outside round `k`, less than nothing inside it.
fn outside(p: Point3, k: usize) -> f64 {
    let around = fmath::hypot(p.x - [0.0, OFF][k], p.y) - AXES[k];
    fmath::hypot(around, p.z - LEVEL) - ROUND
}

/// `body` with the round of rim `k` dented `deep` through the other, half `q` along it from the ridge at
/// `q` from the round's middle, over `share` of the way to the ridge; and how far it goes through.
fn dented(body: &Brep, k: usize, deep: f64, (q, share): (f64, f64)) -> (Findings, f64) {
    let beside = 0.5 * q;
    let up = (ROUND * ROUND - q * q).sqrt();
    let [ra, rb] = [AXES[0] + q, AXES[1] - q];
    let x = (OFF * OFF + ra * ra - rb * rb) / (2.0 * OFF);
    let y = -(ra * ra - x * x).sqrt();
    // the point of round `n` beside the ridge that is on its face: within the other round
    let near = |n: usize| {
        let (axis, r) = [(0.0, ra), (OFF, rb)][n];
        let ridge = fmath::atan2(y, x - axis);
        let at = |w: f64| {
            let (s, c) = fmath::sin_cos(ridge + w * beside / r);
            Point3::new(axis + r * c, r * s, LEVEL + up)
        };
        let far = |p: &Point3| outside(*p, 1 - n);
        let ways = [at(1.0), at(-1.0)].into_iter();
        let p = ways.min_by(|a, b| far(a).total_cmp(&far(b)));
        p.filter(|p| far(p) < 0.0).unwrap()
    };
    let (p, past) = (near(k), near(1 - k));
    // `deep` out from the other round's axis circle
    let (axis, r) = ([0.0, OFF][1 - k], [ra, rb][1 - k]);
    let turn = Vec3::new((past.x - axis) / r, past.y / r, 0.0);
    let middle = Point3::new(axis, 0.0, LEVEL) + turn * AXES[1 - k];
    let to = past + (past - middle) * (deep / ROUND);
    let (axis, r) = [(0.0, ra), (OFF, rb)][k];

    let on = |f: &scx_brep::Face<'_>| match f.surface() {
        Surface::Torus(s) => (s.frame().origin().x - axis).abs() < 1e-9,
        _ => false,
    };
    let face = body.faces().find(on).unwrap();
    let Surface::Torus(torus) = face.surface() else {
        unreachable!()
    };
    let bx = face.uv_box().unwrap();
    let foot = torus.invert(p, Some(&bx)).into_foot();
    assert!(foot.distance < 1e-9, "{foot:?}");
    let (u, v) = (foot.at.x, foot.at.y);
    assert!(bx.contains_point(foot.at, 0.0), "{foot:?} {bx:?}");

    let whole = |lo: f64, hi: f64| {
        if hi - lo > 1.0 - 1e-6 {
            (0.0, 1.0)
        } else {
            (lo, hi)
        }
    };
    let (us, vs) = (whole(bx.x_min(), bx.x_max()), whole(bx.y_min(), bx.y_max()));
    let over = Extent2d::from_bounds(us.0, vs.0, us.1, vs.1).unwrap();
    let mut net = face.surface().to_nurbs(&over).unwrap();
    // knots so near that the pole moves nothing past 0.8 of the way to the ridge
    let half = [share * beside / (TAU * r), share * beside / (TAU * ROUND)];
    for (axis, at, half) in [(ParamAxis::U, u, half[0]), (ParamAxis::V, v, half[1])] {
        let n = u32::try_from(net.degree(axis) + 2).unwrap();
        for i in 0..n {
            let t = at + half * (2.0 * f64::from(i) / f64::from(n - 1) - 1.0);
            net = net.insert_knot(axis, t, 1).unwrap();
        }
    }
    let pole = [(ParamAxis::U, u), (ParamAxis::V, v)].map(|(axis, at)| {
        let (knots, p) = (net.knots(axis), net.degree(axis));
        #[allow(clippy::cast_precision_loss)]
        let off = |i: &usize| (knots[i + 1..=i + p].iter().sum::<f64>() / p as f64 - at).abs();
        let all = 0..knots.len() - p - 1;
        all.min_by(|i, j| off(i).total_cmp(&off(j))).unwrap()
    });
    let cols = net.points().rows().next().unwrap().len();
    let rows = net.points().points().len() / cols;
    let moved = |by: Vec3| {
        let mut points = net.points().points().to_vec();
        let pole = &mut points[pole[0] * cols + pole[1]];
        for (x, d) in pole.iter_mut().zip([by.x, by.y, by.z]) {
            *x += d;
        }
        let points = Net::new(rows, cols, points).unwrap();
        net.with_points(points).unwrap()
    };
    // a point moves by the pole's share of what the pole moves by
    let place = |n: NurbsSurface<3>| Surface::Nurbs(Arc::new(n)).point(foot.at);
    let part = (place(moved(Vec3::Z)) - place(net.clone())).z;
    let net = moved((to - p) * (1.0 / part));
    let through = through(&net, foot.at, half, k);

    let mut draft = body.clone().into_draft();
    draft.face_mut(face.id()).unwrap().surface = Surface::Nurbs(Arc::new(net));
    let (body, _) = draft
        .finish(&Document::default())
        .map_err(|e| e.cause)
        .unwrap();
    let said = with_cx(|cx| scx_check::check(&body, cx, Scope::Full).unwrap());
    (said, through)
}

/// The furthest a read point of the net about `at` lies outside the other round.
fn through(net: &NurbsSurface<3>, at: Point2, half: [f64; 2], k: usize) -> f64 {
    let net = Surface::Nurbs(Arc::new(net.clone()));
    let steps = || (-40..=40).map(|i| f64::from(i) / 40.0);
    let points = steps().flat_map(|a| steps().map(move |b| (a, b)));
    points
        .map(|(a, b)| net.point(Point2::new(at.x + half[0] * a, at.y + half[1] * b)))
        .map(|p| outside(p, 1 - k))
        .fold(f64::NEG_INFINITY, f64::max)
}

/// Whether the check found the two rounds of `body` to cross, or left them open; nothing where it did
/// neither.
fn said_of_rounds(body: &Brep, said: &Findings) -> Option<bool> {
    let round = |f: &FaceId| matches!(body.face(*f).unwrap().surface(), Surface::Torus(_));
    let found = |f: &Finding| matches!(f, Finding::FacesCross { a, b, .. } if round(a) && round(b));
    let open = |u: &Undecided| match u {
        Undecided::FacesCross { a, b, .. } | Undecided::SsiRefused { a, b, .. } => {
            round(a) && round(b)
        }
        _ => false,
    };
    if said.list.iter().any(found) {
        return Some(true);
    }
    said.undecided.iter().any(open).then_some(false)
}

/// #649, a control on what the check reads on over a seam beside the crossing, with a dent in either of
/// the two rounds. One that goes less than 1e-5 through the other round is not reported as a crossing.
/// One that goes deeper is found or leaves the pair open, never clean, and a wide one is found.
#[test]
fn a_dent_beside_the_crossing_is_never_clean_past_the_resolution() {
    let body = rounded();
    for k in [0, 1] {
        for (deep, under) in [(9e-6, true), (1.1e-5, false)] {
            let (said, through) = dented(&body, k, deep, (3e-3, 0.6));
            let at = format!("round {k}, {through:e} through: {said:?}");
            assert_eq!(through < 1e-5, under, "{at}");
            assert!((through - 1e-5).abs() < 2e-6, "{at}");
            match said_of_rounds(&body, &said) {
                Some(true) => assert!(!under, "{at}"),
                Some(false) => {}
                None => assert!(under, "{at}"),
            }
        }
        let (said, through) = dented(&body, k, -5e-5, (3e-2, 0.6));
        assert!(through > 5e-4, "{through:e}");
        assert_eq!(
            said_of_rounds(&body, &said),
            Some(true),
            "round {k}: {said:?}"
        );
    }
}
