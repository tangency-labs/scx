// Written for solidcorex. Apache-2.0.
//! A spindle stored as a NURBS net, joined with a net of the same spindle turned about its
//! axis: the two faces lie on one surface, with their seams apart and no control point in
//! common. The spindle is the one of `turned_spindles`: the arc through (0, -10), (3, 0) and
//! (0, 10) in the half plane (distance from the axis, height), turned the whole way round its
//! chord; [`spindle`] takes the arc's middle, 3 there.

#![allow(
    missing_docs,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_make::{Turn, revolve};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Accuracy;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

const H: f64 = 10.0;

/// The arc through (0, -H), (w, 0) and (0, H): its radius, and how far behind the axis its
/// centre stands.
fn arc(w: f64) -> (f64, f64) {
    ((H * H + w * w) / (2.0 * w), (H * H - w * w) / (2.0 * w))
}

/// The volume of the spindle `w` across at its middle: `pi` times the integral over
/// `[-H, H]` of `(sqrt(r^2 - z^2) - c)^2`.
fn spindle_volume(w: f64) -> f64 {
    let (r, c) = arc(w);
    let half = fmath::asin(H / r);
    let root = H * c + r * r * half;
    PI * (2.0 * H * (r * r + c * c) - 2.0 * H * H * H / 3.0 - 2.0 * c * root)
}

/// The spindle on z, `w` across at its middle, as a revolution.
fn spindle(w: f64, doc: Document) -> Brep {
    let (_, c) = arc(w);
    let frame = Frame::new(Point3::ORIGIN, Vec3::new(0.0, -1.0, 0.0), Vec3::X).unwrap();
    let p = Point2::new;
    let region = Region::new(
        vec![
            Segment::line(p(0.0, H), p(0.0, -H)),
            Segment::arc(p(-c, 0.0), p(0.0, -H), p(0.0, H), Sense::Forward),
        ],
        Vec::new(),
        doc.resolution(),
    )
    .unwrap();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    revolve(&region, &frame, Turn::Full, &mut cx).unwrap().body
}

/// One whole period of `d` from the period's start nearest `x`'s, or `d`'s own ends.
fn whole(x: Extent1d, d: ParamDomain) -> Extent1d {
    match d {
        ParamDomain::Periodic { period, base, .. } => {
            let start = base + period * ((x.min() - base) / period).round();
            assert!((start - x.min()).abs() < 1e-9, "the seam is at {}", x.min());
            Extent1d::new(start, start + period).unwrap()
        }
        ParamDomain::Bounded(e) => e,
        _ => x,
    }
}

/// `body` with every face's surface rewritten as its exact net over one whole turn from the
/// face's seam, in the same uv.
fn net(body: &Brep, doc: Document) -> Brep {
    let mut draft = body.edit();
    for f in body.faces() {
        let s = f.surface();
        assert!(!matches!(s, Surface::Nurbs(_)), "a net already");
        let (b, d) = (f.uv_box().unwrap(), s.domain());
        let over = Extent2d::from_intervals(whole(b.x_interval(), d.u), whole(b.y_interval(), d.v));
        let n = s.to_nurbs(&over).unwrap();
        draft.face_mut(f.id()).unwrap().surface = Surface::Nurbs(Arc::new(n));
    }
    draft.finish(&doc).unwrap().0
}

/// `a` turned `flip` degrees about x, then `deg` degrees about z.
fn turned(a: &Brep, flip: f64, deg: f64, doc: Document) -> Brep {
    let mut draft = a.edit();
    for (axis, by) in [(Vec3::X, flip), (Vec3::Z, deg)] {
        let turn = Affine::rotation(Point3::ORIGIN, axis, by.to_radians()).unwrap();
        draft.transform(&turn, &doc).unwrap();
    }
    draft.finish(&doc).unwrap().0
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The one face of `b`: its surface and the box of its uv.
fn wall(b: &Brep) -> (Surface, Extent2d) {
    let f = b.faces().next().unwrap();
    (f.surface().clone(), f.uv_box().unwrap())
}

/// `a` and `b` under `which`, as a volume or the refusal's words.
fn joined(a: &Brep, b: &Brep, which: BooleanOp, doc: Document) -> Result<(f64, usize), String> {
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(a, b, which, &mut cx)
        .map_err(|e| format!("{e} ({})", e.name()))?
        .body;
    if let Err(e) = scx_check::contract(&body, &mut cx, scx_check::Contacts::Refused) {
        panic!("contract {e:?}");
    }
    Ok((volume(&body), body.faces().count()))
}

/// The cases: the second spindle turned end for end by the first figure, then about the axis
/// by the second, and what is asked of the two.
const CASES: [(f64, f64, BooleanOp); 5] = [
    (0.0, 0.0, BooleanOp::Union),
    (0.0, 45.0, BooleanOp::Union),
    (0.0, 90.0, BooleanOp::Union),
    (0.0, 45.0, BooleanOp::Intersect),
    (180.0, 45.0, BooleanOp::Union),
];

/// The nets are the spindle: each has its volume, and a turned net is still a net.
#[test]
fn a_spindle_s_net_is_the_spindle() {
    let doc = Document::default();
    let a = net(&spindle(3.0, doc), doc);
    let b = turned(&a, 0.0, 45.0, doc);
    let want = spindle_volume(3.0);
    for (what, x) in [("net", &a), ("turned net", &b)] {
        assert_eq!(x.faces().count(), 1, "{what}");
        let (s, e) = wall(x);
        assert!(matches!(s, Surface::Nurbs(_)), "{what}");
        let got = volume(x);
        println!("{what}: box {e:?}, volume {got}");
        assert!(
            (got - want).abs() <= 1e-9 * want,
            "{what}: {got}, want {want}"
        );
    }
}

/// The intersector, asked of two nets of one spindle with their seams apart, does not answer
/// that they do not meet: it names the region they share, or refuses.
#[test]
fn two_nets_of_one_spindle_are_not_answered_apart() {
    let doc = Document::default();
    let a = net(&spindle(3.0, doc), doc);
    let res = doc.resolution();
    for (flip, deg, _) in CASES {
        let b = turned(&a, flip, deg, doc);
        let ((sa, ea), (sb, eb)) = (wall(&a), wall(&b));
        let answer = scx_ssi::general::intersect_sampled(
            &sa,
            &ea,
            &sb,
            &eb,
            [Accuracy::ZERO; 2],
            res,
            res.zone(),
            &mut Budget::unlimited(),
            &Stop::new(),
        );
        if let Ok((t, _)) = &answer {
            assert!(
                !t.coincident.is_empty(),
                "flip {flip} turn {deg}: {} curves, {} touches and no region",
                t.branches.len(),
                t.touches.len()
            );
        }
    }
}

/// The revolutions themselves, turned the same ways, join into the spindle.
#[test]
fn the_revolutions_turned_join_into_the_spindle() {
    let doc = Document::default();
    let a = spindle(3.0, doc);
    let want = spindle_volume(3.0);
    for (flip, deg, which) in CASES {
        let b = turned(&a, flip, deg, doc);
        let (got, faces) = joined(&a, &b, which, doc)
            .unwrap_or_else(|e| panic!("flip {flip} turn {deg} {which:?}: {e}"));
        println!("flip {flip} turn {deg} {which:?}: volume {got}, {faces} faces");
        assert!((got - want).abs() <= 1e-7 * want, "{got}, want {want}");
    }
}

/// A spindle a hair wider through the same two ends is another surface: its net and the
/// first's stand 1e-4 apart at the middle and meet at the ends. Joined, they are the wider
/// one or a refusal, never the narrower.
#[test]
fn nets_of_two_spindles_a_hair_apart_are_not_one_surface() {
    let doc = Document::default();
    let wide = 3.0 + 1e-4;
    let a = net(&spindle(3.0, doc), doc);
    let b = turned(&net(&spindle(wide, doc), doc), 0.0, 45.0, doc);
    let want = spindle_volume(wide);
    assert!(want - spindle_volume(3.0) > 1e-5 * want);
    match joined(&a, &b, BooleanOp::Union, doc) {
        Ok((got, _)) => assert!((got - want).abs() <= 1e-7 * want, "{got}, want {want}"),
        Err(e) => println!("refused: {e}"),
    }
}

/// Two nets of the spindle, the second turned as the revolutions above, join into it as they do.
#[test]
fn the_nets_turned_join_into_the_spindle() {
    let doc = Document::default();
    let a = net(&spindle(3.0, doc), doc);
    let want = spindle_volume(3.0);
    for (flip, deg, which) in CASES {
        let b = turned(&a, flip, deg, doc);
        let (got, faces) = joined(&a, &b, which, doc)
            .unwrap_or_else(|e| panic!("flip {flip} turn {deg} {which:?}: {e}"));
        assert_eq!(faces, 1, "flip {flip} turn {deg} {which:?}");
        assert!((got - want).abs() <= 1e-7 * want, "{got}, want {want}");
    }
}

/// Away from the poles, a quarter of the net and the same quarter turned 30 degrees share the
/// strip between their sides, and the intersector names it.
#[test]
fn quarters_of_two_nets_of_one_spindle_share_a_region() {
    let doc = Document::default();
    let a = net(&spindle(3.0, doc), doc);
    let b = turned(&a, 0.0, 30.0, doc);
    let res = doc.resolution();
    let quarter = |body: &Brep| {
        let (s, e) = wall(body);
        let part = |i: Extent1d, [lo, hi]: [f64; 2]| {
            let at = |t: f64| i.min() + t * i.length();
            Extent1d::new(at(lo), at(hi)).unwrap()
        };
        let (u, v) = (e.x_interval(), e.y_interval());
        let e = Extent2d::from_intervals(part(u, [0.0, 0.25]), part(v, [0.25, 0.75]));
        (s, e)
    };
    let ((sa, ea), (sb, eb)) = (quarter(&a), quarter(&b));
    let (t, _) = scx_ssi::general::intersect_sampled(
        &sa,
        &ea,
        &sb,
        &eb,
        [Accuracy::ZERO; 2],
        res,
        res.zone(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    assert_eq!(t.coincident.len(), 1);
    assert!(t.branches.is_empty() && t.touches.is_empty());
}
