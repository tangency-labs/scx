// Written for solidcorex. Apache-2.0.
//! A spindle (an arc turned the whole way round its own chord) joined with itself turned about
//! that chord: the two are one surface under two records, whose seams alone differ (PF7134).
//! Read as two, every point of the one lay on the other within the resolution and the pair was
//! refused as a thin wall.
//!
//! The spindle: the arc of radius 109/6 about (-91/6, 0) in the half plane (distance from the
//! axis, height), from (0, -10) through (3, 0) to (0, 10); its volume in closed form at
//! [`spindle_volume`].
//!
//! The volumes of several spindles through one point have no closed form here; each ray from
//! that point meets a spindle once, farther out the nearer it is to the spindle's axis, so the
//! union is `r^3 / 3` integrated over the cells of the nearest axes (Gauss, 40 points a piece,
//! split where the nearest axis changes), which gives the figures below to 1e-9.

#![allow(
    missing_docs,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, EdgeUse, UseGeom};
use scx_make::{Turn, revolve};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::ParamAxis;
use scx_planar::{Region, Segment};
use scx_surface::Surface;

const R: f64 = 109.0 / 6.0;
const C: f64 = 91.0 / 6.0;
const H: f64 = 10.0;

/// `pi` times the integral over `[-h, h]` of `(sqrt(R^2 - z^2) - c)^2`.
fn spindle_volume() -> f64 {
    let half = fmath::asin(H / R);
    // the integral of sqrt(R^2 - z^2)
    let root = H * C + R * R * half;
    PI * (2.0 * H * (R * R + C * C) - 2.0 * H * H * H / 3.0 - 2.0 * C * root)
}

/// The spindle leaning `lean` degrees from z towards x, then turned `turn` degrees about z, its
/// middle at `at`; `spin` turns it about its own axis and nothing else.
fn spindle(at: Point3, lean: f64, turn: f64, spin: f64, doc: Document) -> Brep {
    revolved(at, lean, turn, spin, Turn::Full, doc)
}

/// [`spindle`], or the part of it `round` the axis from where its profile stands.
fn revolved(at: Point3, lean: f64, turn: f64, spin: f64, round: Turn, doc: Document) -> Brep {
    let (sa, ca) = (fmath::sin(lean.to_radians()), fmath::cos(lean.to_radians()));
    let (st, ct) = (fmath::sin(turn.to_radians()), fmath::cos(turn.to_radians()));
    let (ss, cs) = (fmath::sin(spin.to_radians()), fmath::cos(spin.to_radians()));
    let axis = Vec3::new(sa * ct, sa * st, ca);
    let (e, f) = (Vec3::new(ca * ct, ca * st, -sa), Vec3::new(-st, ct, 0.0));
    let start = e * cs + f * ss;
    // the profile's x is the distance from the axis and its y the axis
    let frame = Frame::new(at, start.cross(axis), start).unwrap();
    let p = Point2::new;
    let region = Region::new(
        vec![
            Segment::line(p(0.0, H), p(0.0, -H)),
            Segment::arc(p(-C, 0.0), p(0.0, -H), p(0.0, H), Sense::Forward),
        ],
        Vec::new(),
        doc.resolution(),
    )
    .unwrap();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    revolve(&region, &frame, round, &mut cx).unwrap().body
}

fn op(a: &Brep, b: &Brep, which: BooleanOp, doc: Document) -> Brep {
    op_in(Settings::new().proofs, a, b, which, doc)
}

/// [`op`] under `proofs`.
fn op_in(proofs: Proofs, a: &Brep, b: &Brep, which: BooleanOp, doc: Document) -> Brep {
    tried(proofs, a, b, which, doc).unwrap_or_else(|e| panic!("{e}"))
}

/// [`op_in`], with what stopped it in words.
fn tried(
    proofs: Proofs,
    a: &Brep,
    b: &Brep,
    which: BooleanOp,
    doc: Document,
) -> Result<Brep, String> {
    let (settings, mut scratch, stop) = (
        Settings::new().with_proofs(proofs),
        Scratch::new(),
        Stop::new(),
    );
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(a, b, which, &mut cx)
        .map_err(|e| format!("{which:?}: {e}"))?
        .body;
    scx_check::contract(&body, &mut cx, scx_check::Contacts::Refused)
        .map_err(|e| format!("{which:?}: contract {e:?}"))?;
    Ok(body)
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

fn is(body: &Brep, faces: usize, want: f64, what: &str) {
    let got = volume(body);
    assert!(
        (got - want).abs() <= 1e-7 * want,
        "{what}: volume {got}, want {want}"
    );
    assert_eq!(body.faces().count(), faces, "{what}: faces");
}

/// Every pole of a net face of `body` is written along the pole's line, by at most a turn the way
/// its loop goes, from where the loop comes to it to where it leaves; and at each of the
/// `tips` the faces' poles make one whole turn between them.
fn poles_close(body: &Brep, tips: usize, what: &str) {
    let place = |u: &EdgeUse, end: bool| match &u.geom {
        UseGeom::Pcurve { curve, interval } => {
            let last = end == (u.sense == Sense::Forward);
            curve.point(if last { interval.max() } else { interval.min() })
        }
        UseGeom::Point(p) => *p,
    };
    let mut turns = std::collections::BTreeMap::new();
    for f in body.faces() {
        for l in &f.record().loops {
            let n = l.uses.len();
            for (i, u) in l.uses.iter().enumerate() {
                let edge = body.edge(u.edge).unwrap();
                if !matches!(edge.shape(), EdgeShape::Collapsed) {
                    continue;
                }
                let (from, to) = (place(u, false), place(u, true));
                let turn = (to.x - from.x).abs();
                assert!(to.y == from.y && turn > 0.0 && turn <= 1.0, "{what}: {u:?}");
                *turns.entry(edge.ends()[0]).or_insert(0.0) += turn;
                for (p, q) in [
                    (place(&l.uses[(i + n - 1) % n], true), from),
                    (to, place(&l.uses[(i + 1) % n], false)),
                ] {
                    let du = p.x - q.x;
                    let off = (du - du.round()).abs().max((p.y - q.y).abs());
                    assert!(off < 1e-9, "{what}: {p:?} {q:?}");
                }
            }
        }
    }
    assert_eq!(turns.len(), tips, "{what}: {turns:?}");
    for t in turns.values() {
        assert!((t - 1.0).abs() < 1e-9, "{what}: {turns:?}");
    }
}

/// The spindle's volume in closed form is the figure the case was reported with.
#[test]
fn the_closed_form_is_the_reported_volume() {
    assert!((spindle_volume() - 309.235_462_178).abs() < 1e-9);
}

/// Joined with itself turned about its own axis, on the origin and off it, about an axis that
/// leans, and drawn the other way up: one spindle of one face. Their common part is it too.
#[test]
fn a_spindle_turned_about_its_own_axis_is_one_body() {
    let doc = Document::default();
    let o = Point3::ORIGIN;
    let off = Point3::new(31.0, -17.0, 8.5);
    let want = spindle_volume();
    for (at, lean) in [(o, 0.0), (off, 0.0), (off, 33.0)] {
        let a = spindle(at, lean, 20.0, 0.0, doc);
        for (flip, spin) in [
            (0.0, 45.0),
            (0.0, 90.0),
            (0.0, 200.0),
            (180.0, 0.0),
            (180.0, 45.0),
        ] {
            let b = spindle(at, lean + flip, 20.0, spin, doc);
            for (p, q) in [(&a, &b), (&b, &a)] {
                for which in [BooleanOp::Union, BooleanOp::Intersect] {
                    is(
                        &op(p, q, which, doc),
                        1,
                        want,
                        &format!("{which:?} at {at:?} lean {lean} flip {flip} spin {spin}"),
                    );
                }
            }
        }
    }
}

/// PF6060: the same with every wall its NURBS image, closed on itself: a net and its turned copy
/// are one surface, in both modes.
#[test]
fn a_spindles_net_turned_about_its_own_axis_is_one_body() {
    let doc = Document::default();
    let o = Point3::ORIGIN;
    // each face's record as the net of its whole turn, closed on itself
    let net = |b: &Brep| {
        let mut draft = b.edit();
        for f in b.faces() {
            let s = f.surface();
            let v = f.uv_box().unwrap().y_interval();
            let turn = Extent2d::from_intervals(Extent1d::new(0.0, 1.0).unwrap(), v);
            let n = s
                .to_nurbs(&turn)
                .unwrap()
                .with_period(ParamAxis::U)
                .unwrap();
            draft.face_mut(f.id()).unwrap().surface = Surface::Nurbs(Arc::new(n));
        }
        draft.finish(&doc).unwrap().0
    };
    let want = spindle_volume();
    let one = |flip: f64, spin: f64| spindle(o, flip, 0.0, spin, doc);
    let star = flat(&[0.0, 45.0, 90.0, 135.0], Settings::new().proofs, doc);
    let two = op(&star, &turned(&star, 45.0, doc), BooleanOp::Union, doc);
    let three = op(&two, &turned(&star, 90.0, doc), BooleanOp::Union, doc);
    let cross = flat(&[0.0, 90.0], Settings::new().proofs, doc);
    let (union, common) = (BooleanOp::Union, BooleanOp::Intersect);
    // the case lab's seven spindles whose copies' seams stand elsewhere
    let cases = [
        ("one, 45", one(0.0, 0.0), one(0.0, 45.0), union, 1, want, 2),
        ("one, 90", one(0.0, 0.0), one(0.0, 90.0), union, 1, want, 2),
        ("common", one(0.0, 0.0), one(0.0, 45.0), common, 1, want, 2),
        (
            "flipped",
            one(0.0, 0.0),
            one(180.0, 45.0),
            union,
            1,
            want,
            2,
        ),
        (
            "crossed",
            cross.clone(),
            turned(&cross, 45.0, doc),
            union,
            6,
            613.154_991_056,
            6,
        ),
        (
            "two stars",
            star.clone(),
            turned(&star, 45.0, doc),
            union,
            14,
            958.578_016_785,
            14,
        ),
        (
            "four stars",
            three,
            turned(&star, 135.0, doc),
            union,
            26,
            1_420.839_188_280,
            26,
        ),
    ];
    let mut failed = Vec::new();
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for (what, a, b, which, faces, want, tips) in &cases {
            let (a, b) = (net(a), net(b));
            for (order, p, q) in [("as given", &a, &b), ("exchanged", &b, &a)] {
                let what = format!("{what}, {proofs:?}, {order}");
                match tried(proofs, p, q, *which, doc) {
                    Ok(body) => {
                        is(&body, *faces, *want, &what);
                        poles_close(&body, *tips, &what);
                    }
                    Err(e) => failed.push(format!("{what}: {e}")),
                }
            }
        }
        let (a, b) = (net(&one(0.0, 0.0)), one(0.0, 45.0));
        let what = format!("a net and a record, {proofs:?}");
        is(&op_in(proofs, &a, &b, union, doc), 1, want, &what);
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}

/// Review 1222yB: a spindle's two halves, each revolved from its own side, share the whole of
/// both meridians they are cut along: joined they are the spindle, and so are a half and a part
/// that overlaps it at one side and meets it at the other. What they have in common is that
/// overlap.
#[test]
fn a_spindles_parts_join_along_both_their_sides() {
    let doc = Document::default();
    let o = Point3::ORIGIN;
    let whole = spindle_volume();
    let part = |spin: f64, deg: f64| {
        let round = Turn::Partial {
            from: 0.0,
            to: deg.to_radians(),
        };
        revolved(o, 0.0, 0.0, spin, round, doc)
    };
    let half = part(0.0, 180.0);
    let rest = part(180.0, 180.0);
    let more = part(150.0, 210.0);
    for (p, q) in [
        (&half, &rest),
        (&rest, &half),
        (&half, &more),
        (&more, &half),
    ] {
        let got = volume(&op(p, q, BooleanOp::Union, doc));
        assert!((got - whole).abs() <= 1e-7 * whole, "{got}, want {whole}");
    }
    let got = volume(&op(&half, &more, BooleanOp::Intersect, doc));
    let want = whole / 12.0;
    assert!((got - want).abs() <= 1e-7 * whole, "{got}, want {want}");
}

/// `a` less `b` is empty, which `scx_check::contract` does not take ([`tried`]).
fn leaves_nothing(a: &Brep, b: &Brep, doc: Document, what: &str) {
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let left = boolean(a, b, BooleanOp::Subtract, &mut cx);
    assert!(
        left.as_ref().is_ok_and(|d| d.body.faces().count() == 0),
        "{what}: {:?}",
        left.map(|d| volume(&d.body)).map_err(|e| e.to_string())
    );
}

/// Nothing is left of a spindle less itself turned.
#[test]
fn a_spindle_less_itself_turned_is_nothing() {
    let doc = Document::default();
    let (a, b) = (
        spindle(Point3::ORIGIN, 0.0, 0.0, 0.0, doc),
        spindle(Point3::ORIGIN, 0.0, 0.0, 45.0, doc),
    );
    leaves_nothing(&a, &b, doc, "turned 45");
}

/// What two spindles on one axis share, the second slid along it by `by`: over the overlap of
/// their heights each parallel is the narrower one's, the same on both sides of the middle:
/// `2 pi` times the integral over `[by / 2, h]` of `(sqrt(R^2 - z^2) - c)^2`.
fn shared_volume(by: f64) -> f64 {
    let whole = |z: f64| {
        let root = z * (R * R - z * z).sqrt() + R * R * fmath::asin(z / R);
        (R * R + C * C) * z - z * z * z / 3.0 - C * root
    };
    2.0 * PI * (whole(H) - whole(0.5 * by))
}

/// PF8441: a spindle and its copy turned about their axis and slid along it are two bodies that
/// cross in a circle, wherever the copy's seam stands: both orders, the copy also the other way
/// up, on the origin and off it about an axis that leans. Read as apart round the axis, a copy
/// turned by more than a radian lost the circle, and the two were joined as one.
#[test]
fn a_spindle_turned_and_slid_along_its_axis_crosses_itself() {
    let doc = Document::default();
    let one = spindle_volume();
    assert!((shared_volume(0.0) - one).abs() <= 1e-9 * one);
    let off = Point3::new(31.0, -17.0, 8.5);
    for (at, lean, by, flip, spin) in [
        (Point3::ORIGIN, 0.0, 2.5, 0.0, 90.0),
        (Point3::ORIGIN, 0.0, 10.0, 180.0, 180.0),
        (off, 33.0, 2.5, 0.0, 137.0),
    ] {
        let (sin, cos) = fmath::sin_cos(f64::to_radians(lean));
        let (st, ct) = fmath::sin_cos(20.0_f64.to_radians());
        let axis = Vec3::new(sin * ct, sin * st, cos);
        let a = spindle(at, lean, 20.0, 0.0, doc);
        let b = spindle(at + axis * by, lean + flip, 20.0, spin, doc);
        let both = shared_volume(by);
        for (p, q) in [(&a, &b), (&b, &a)] {
            for (which, want) in [
                (BooleanOp::Union, 2.0 * one - both),
                (BooleanOp::Intersect, both),
                (BooleanOp::Subtract, one - both),
            ] {
                let what = format!("{which:?} at {at:?} slid {by} flip {flip} spin {spin}");
                is(&op(p, q, which, doc), 2, want, &what);
            }
        }
    }
}

/// PF8463: the same by a hair. A slide under the resolution (1e-5) leaves one spindle, whose seam
/// stands beside its twin's by the slide, and nothing of the one less the other; past it the two
/// cross in a circle at half the slide, though their walls are nowhere farther apart than the
/// slide. Turned, the other way up, and off the origin about an axis that leans, both orders.
/// Not here: slides from 1.1e-5 to 3e-3, refused by name (a seam runs within the resolution of
/// the other wall for a stretch, which no exact reading answers yet).
#[test]
fn a_spindle_slid_by_a_hair_along_its_axis_joins_itself() {
    let doc = Document::default();
    let one = spindle_volume();
    let off = Point3::new(31.0, -17.0, 8.5);
    let (sin, cos) = fmath::sin_cos(33.0_f64.to_radians());
    let (st, ct) = fmath::sin_cos(20.0_f64.to_radians());
    let leaning = Vec3::new(sin * ct, sin * st, cos);
    for (at, axis, lean, flip, spin) in [
        (Point3::ORIGIN, Vec3::Z, 0.0, 0.0, 0.0),
        (off, leaning, 33.0, 180.0, 137.0),
    ] {
        let a = spindle(at, lean, 20.0, 0.0, doc);
        for by in [5e-6, 9e-6, 3e-2] {
            let b = spindle(at + axis * by, lean + flip, 20.0, spin, doc);
            for (p, q) in [(&a, &b), (&b, &a)] {
                let what = |which| format!("{which:?} at {at:?} slid {by}");
                let built = |which| (op(p, q, which, doc), what(which));
                let (union, common) = (built(BooleanOp::Union), built(BooleanOp::Intersect));
                if by < 1e-5 {
                    is(&union.0, 1, one, &union.1);
                    is(&common.0, 1, one, &common.1);
                    leaves_nothing(p, q, doc, &what(BooleanOp::Subtract));
                    continue;
                }
                let less = built(BooleanOp::Subtract);
                // what each has alone, to the volumes' own rounding
                let both = shared_volume(by);
                for ((body, what), want) in [
                    (&union, 2.0 * one - both),
                    (&common, both),
                    (&less, one - both),
                ] {
                    let got = volume(body);
                    assert!(
                        (got - want).abs() <= 1e-9 * one,
                        "{what}: {got}, want {want}"
                    );
                    assert_eq!(body.faces().count(), 2, "{what}: faces");
                }
            }
        }
    }
}

/// `a` turned `deg` degrees about z.
fn turned(a: &Brep, deg: f64, doc: Document) -> Brep {
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::Z, deg.to_radians()).unwrap();
    let mut draft = a.edit();
    draft.transform(&turn, &doc).unwrap();
    draft.finish(&doc).unwrap().0
}

/// Spindles in the plane y = 0 at these leans from z, joined.
fn flat(leans: &[f64], proofs: Proofs, doc: Document) -> Brep {
    leans
        .iter()
        .map(|&lean| spindle(Point3::ORIGIN, lean, 0.0, 0.0, doc))
        .reduce(|s, next| op_in(proofs, &s, &next, BooleanOp::Union, doc))
        .unwrap()
}

/// Two crossed spindles joined with a turned copy of them: 6 faces.
fn crossed(proofs: Proofs) {
    let doc = Document::default();
    let cross = flat(&[0.0, 90.0], proofs, doc);
    for (turn, want) in [(45.0, 613.154_991_056), (90.0, 640.987_070_661)] {
        let copy = turned(&cross, turn, doc);
        let both = op_in(proofs, &cross, &copy, BooleanOp::Union, doc);
        is(&both, 6, want, &format!("{proofs:?}, turned {turn}"));
    }
}

#[test]
fn crossed_spindles_share_the_one_they_turn_about() {
    crossed(Proofs::Prove);
}

#[test]
fn crossed_spindles_share_the_one_they_turn_about_sampled() {
    crossed(Proofs::Sample);
}

/// Stars of four spindles in one plane, turned about the spindle they share: 14 faces for two
/// of them, 26 for all four (13 different spindles, each showing its two tips).
fn stars(proofs: Proofs) {
    let doc = Document::default();
    let star = flat(&[0.0, 45.0, 90.0, 135.0], proofs, doc);
    is(&star, 8, 681.678_882_643, "one star");
    let join =
        |s: &Brep, turn: f64| op_in(proofs, s, &turned(&star, turn, doc), BooleanOp::Union, doc);
    let two = join(&star, 45.0);
    is(&two, 14, 958.578_016_785, "two stars");
    let four = [90.0, 135.0].iter().fold(two, |s, &turn| join(&s, turn));
    is(&four, 26, 1_420.839_188_280, "four stars");
}

#[test]
fn stars_share_the_spindle_they_turn_about() {
    stars(Proofs::Prove);
}

#[test]
fn stars_share_the_spindle_they_turn_about_sampled() {
    stars(Proofs::Sample);
}

/// The star with every seam 30 degrees round from the plane square to it, off the points where the
/// spindles touch: the same body.
#[test]
fn a_star_joins_with_its_seams_off_the_touch() {
    let doc = Document::default();
    let star = [0.0, 45.0, 90.0, 135.0]
        .map(|lean| spindle(Point3::ORIGIN, lean, 0.0, 30.0, doc))
        .into_iter()
        .reduce(|s, next| op_in(Proofs::Sample, &s, &next, BooleanOp::Union, doc))
        .unwrap();
    is(&star, 8, 681.678_882_643, "the star");
}

/// Stars whose next spindle meets one already cut back to its valley, which ends there on its widest
/// circle, through the point where they all touch: the crossing's node is on the end of that face's
/// extent. The volumes are integrated outside the kernel: `r^3 / 3` over the directions nearest each
/// axis (Simpson, 400 and 800 steps, extrapolated).
#[test]
fn a_star_joins_a_spindle_cut_back_to_the_touch() {
    let doc = Document::default();
    let stars: [(&[f64], f64, usize, f64); 3] = [
        (&[0.0, 10.0, 20.0, 30.0], 30.0, 8, 444.404_816_5),
        (&[0.0, 60.0, 120.0, 30.0], 20.0, 8, 660.417_946_6),
        (
            &[0.0, 30.0, 60.0, 90.0, 120.0, 150.0],
            20.0,
            12,
            780.511_942_6,
        ),
    ];
    for (leans, seam, faces, want) in stars {
        let star = (leans.iter())
            .map(|&lean| spindle(Point3::ORIGIN, lean, 0.0, seam, doc))
            .reduce(|s, next| op_in(Proofs::Sample, &s, &next, BooleanOp::Union, doc))
            .unwrap();
        is(&star, faces, want, &format!("{leans:?}, seams at {seam}"));
    }
}

/// Two crossed spindles, and a copy of them turned 10 degrees about the second: the copies of the
/// first touch where each has been cut back to its tips, on the box of a tip and off the tip itself.
/// The volume is integrated outside the kernel as the others here.
#[test]
fn crossed_spindles_leaned_about_the_one_they_share_join() {
    let doc = Document::default();
    let (proofs, union) = (Proofs::Sample, BooleanOp::Union);
    let cross = flat(&[0.0, 90.0], proofs, doc);
    let lean = Affine::rotation(Point3::ORIGIN, Vec3::X, 10f64.to_radians()).unwrap();
    let mut draft = cross.edit();
    draft.transform(&lean, &doc).unwrap();
    let copy = draft.finish(&doc).unwrap().0;
    let both = op_in(proofs, &cross, &copy, union, doc);
    is(&both, 6, 524.430_147, "leaned 10 degrees");
}

/// Known, row PF7136: a star made where it stands at 45 degrees, not turned there as a copy.
/// Its spindles all touch at (-3 / sqrt 2, 3 / sqrt 2, 0), off the coordinate axes, and the
/// general intersector, the proving arm's, leaves a region there undecided once the third joins.
/// Under Sample it joins (the case lab's point `star_made_45`). When it builds here too, this
/// becomes a star like the ones above: 8 faces, 681.678882643.
#[test]
fn a_star_made_at_45_degrees_is_refused_at_the_spindles_touch() {
    let doc = Document::default();
    let mut star = spindle(Point3::ORIGIN, 0.0, 45.0, 0.0, doc);
    let mut refused = None;
    for lean in [45.0, 90.0, 135.0] {
        let next = spindle(Point3::ORIGIN, lean, 45.0, 0.0, doc);
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        match boolean(&star, &next, BooleanOp::Union, &mut cx) {
            Ok(done) => star = done.body,
            Err(e) => {
                refused = Some(e);
                break;
            }
        }
    }
    let e = refused.unwrap_or_else(|| {
        panic!(
            "PF7136 is fixed here: {} faces, volume {}",
            star.faces().count(),
            volume(&star)
        )
    });
    assert_eq!(e.name(), "ssi_pair", "{e}");
}
