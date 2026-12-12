// Written for solidcorex. Apache-2.0.
//! A round on an arc shorter than its diameter turning into the next side's (the pin's #17511,
//! `a_round_on_an_arc_shorter_than_its_diameter_meets_the_next_side_at_its_own_crossing`; row
//! PF3164, `BL14g`): a prism 10 high on the profile (0,0), (30,0), (30,20), a quarter circle of
//! radius 10 about (20,20) to (20,30), (0,24), its five top edges rounded 8 in one ask.
//!
//! On the top, the arc's round is the torus of tube 8 about the circle of radius 2 about the
//! arc's axis at `z = 2`, a spindle torus (2 < 8), and the side's the cylinder 8 about the line 8
//! in from the side at `z = 2`. The two spines cross twice, 2.46 apart; the corner is where the
//! arc's own round meets the side's, the crossing on the arc's side of its end. The turn's
//! mitre stands on that crossing (the rails' crossing on the top) and runs down to the point
//! where both side rails leave across the upright edge at `(20, 30, 2)`.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::TAU;
use scx_blend::{BlendAsk, BlendOptions, InsertError, SetbackWhy, Size, TurnChoice, blend_with};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

/// The prism: the profile swept 10 up.
fn part() -> Brep {
    let doc = Document::default();
    let p = Point2::new;
    let segs = vec![
        Segment::line(p(0.0, 0.0), p(30.0, 0.0)),
        Segment::line(p(30.0, 0.0), p(30.0, 20.0)),
        Segment::arc(p(20.0, 20.0), p(30.0, 20.0), p(20.0, 30.0), Sense::Forward),
        Segment::line(p(20.0, 30.0), p(0.0, 24.0)),
        Segment::line(p(0.0, 24.0), p(0.0, 0.0)),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(10.0));
    made::extrude(&region, &Frame::WORLD, span, &doc)
        .unwrap()
        .body
}

/// The edge through `p`.
fn edge_at(body: &Brep, p: Point3) -> EdgeId {
    body.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => (0..=64).any(|i| {
                let t = interval.min() + interval.length() * f64::from(i) / 64.0;
                (curve.point(t) - p).length() < 1e-6
            }),
            EdgeShape::Collapsed => false,
        })
        .unwrap()
        .id()
}

fn mass(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The five top edges rounded 8, in the order `order` gives them.
fn rounded(body: &Brep, order: [usize; 5]) -> Result<Brep, InsertError> {
    let half = 0.5_f64.sqrt() * 10.0;
    let tops = [
        Point3::new(15.0, 0.0, 10.0),
        Point3::new(30.0, 10.0, 10.0),
        Point3::new(20.0 + half, 20.0 + half, 10.0),
        Point3::new(10.0, 27.0, 10.0),
        Point3::new(0.0, 12.0, 10.0),
    ];
    let ask = BlendAsk {
        edges: order.map(|i| edge_at(body, tops[i])).to_vec(),
        size: Size::Radius(Length::from_mm(8.0)),
        section: Section::Circle,
    };
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let out = blend_with(body, &[ask], &BlendOptions::default(), &mut cx)?
        .done
        .body;
    let report = scx_check::check(&out, &mut cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    assert!(report.list.is_empty(), "{:?}", report.list);
    scx_check::contract(&out, &mut cx, Contacts::Refused).unwrap();
    Ok(out)
}

/// The two crossings on the top of the arc's round's contact circle (radius 2 about (20, 20))
/// and the side's contact line (8 in from it), `sign` -1 on the arc's side of its end.
fn crossing(sign: f64) -> Point3 {
    let len = 436.0_f64.sqrt();
    let (t, n) = ((-20.0 / len, -6.0 / len), (6.0 / len, -20.0 / len));
    let h = 8.0 - 200.0 / len;
    let w = (4.0 - h * h).sqrt();
    Point3::new(
        20.0 + h * n.0 + sign * w * t.0,
        20.0 + h * n.1 + sign * w * t.1,
        10.0,
    )
}

/// The rounded part's volume in closed form. The profile is convex and every top edge is
/// rounded 8, so at height `2 + 8 sin p` the section is the profile set in by
/// `d = 8 (1 - cos p)`: each line moved in by `d`, the arc's radius `10 - d`, the arc's offset
/// ending where it meets the side's (the crossing on the arc's side of its end) and the
/// corners' offsets their lines' crossings. That section's area is exact (a polygon and one
/// circular segment); the volume is its integral over `p` (smooth in `p`, composite Simpson;
/// its 2000- and 200000-panel sums agree to 7e-11) plus the 2 below the rounds.
fn truth() -> f64 {
    let len = 436.0_f64.sqrt();
    let (u, n) = ((-20.0 / len, -6.0 / len), (6.0 / len, -20.0 / len));
    let area = |d: f64| {
        let r = 10.0 - d;
        let off = 200.0 / len - d;
        let w = (r * r - off * off).sqrt();
        let cross = (20.0 - off * n.0 - w * u.0, 20.0 - off * n.1 - w * u.1);
        let pts = [
            (d, d),
            (30.0 - d, d),
            (30.0 - d, 20.0),
            cross,
            (d, 30.0 + (d - (d - 20.0) * n.0) / n.1),
        ];
        let twice: f64 = (0..5)
            .map(|i| {
                let (a, b) = (pts[i], pts[(i + 1) % 5]);
                a.0 * b.1 - b.0 * a.1
            })
            .sum();
        let alpha = fmath::atan2(cross.1 - 20.0, cross.0 - 20.0);
        0.5 * twice + 0.5 * r * r * (alpha - fmath::sin(alpha))
    };
    let f = |p: f64| area(8.0 * (1.0 - fmath::cos(p))) * 8.0 * fmath::cos(p);
    let steps = 2000;
    let h = core::f64::consts::FRAC_PI_2 / f64::from(steps);
    let sum: f64 = (0..=steps)
        .map(|i| {
            let wt = if i == 0 || i == steps {
                1.0
            } else if i % 2 == 1 {
                4.0
            } else {
                2.0
            };
            wt * f(h * f64::from(i))
        })
        .sum();
    2.0 * area(0.0) + sum * h / 3.0
}

fn nearest(b: &Brep, p: Point3) -> f64 {
    b.vertices()
        .map(|v| (v.point() - p).length())
        .fold(f64::INFINITY, f64::min)
}

#[test]
fn a_round_on_an_arc_shorter_than_its_diameter_meets_the_next_side_at_its_own_crossing() {
    let body = part();
    let truth = truth();
    // the pin builds 6846.984561635 (#17511's body), 12 faces
    assert!((truth - 6_846.984_561_635).abs() < 1e-8, "{truth}");
    for order in [[1, 2, 3, 4, 0], [0, 1, 2, 3, 4], [4, 3, 2, 1, 0]] {
        let b = rounded(&body, order).unwrap_or_else(|e| panic!("{order:?}: {e}"));
        let after = mass(&b);
        assert!(
            (after - truth).abs() < 1e-9 * truth,
            "{order:?}: {after} {truth}"
        );
        assert_eq!(b.faces().count(), 12, "{order:?}");
        // on the arc's side of its end (x > 20): a vertex; past it: none
        let near = nearest(&b, crossing(-1.0));
        assert!(near < 1e-6, "{order:?}: {near}");
        let far = nearest(&b, crossing(1.0));
        assert!(far > 1.0, "{order:?}: {far}");
        // where both side rails leave across the upright edge
        let side = nearest(&b, Point3::new(20.0, 30.0, 2.0));
        assert!(side < 1e-6, "{order:?}: {side}");
    }
}

/// One element of a profile: a line, or an arc counter-clockwise about its centre.
#[derive(Clone, Copy)]
enum Piece {
    Line([f64; 2], [f64; 2]),
    Arc([f64; 2], [f64; 2], [f64; 2]),
}

impl Piece {
    fn start(self) -> [f64; 2] {
        match self {
            Self::Line(a, _) | Self::Arc(_, a, _) => a,
        }
    }

    fn end(self) -> [f64; 2] {
        match self {
            Self::Line(_, b) | Self::Arc(_, _, b) => b,
        }
    }

    /// The unit tangent at `p`, one of its ends.
    fn tangent(self, p: [f64; 2]) -> [f64; 2] {
        match self {
            Self::Line(a, b) => {
                let l = fmath::hypot(b[0] - a[0], b[1] - a[1]);
                [(b[0] - a[0]) / l, (b[1] - a[1]) / l]
            }
            Self::Arc(c, a, _) => {
                let r = fmath::hypot(a[0] - c[0], a[1] - c[1]);
                [-(p[1] - c[1]) / r, (p[0] - c[0]) / r]
            }
        }
    }

    fn point(self, t: f64) -> [f64; 2] {
        match self {
            Self::Line(a, b) => [a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])],
            Self::Arc(c, a, b) => {
                let r = fmath::hypot(a[0] - c[0], a[1] - c[1]);
                let t0 = fmath::atan2(a[1] - c[1], a[0] - c[0]);
                let sweep = (fmath::atan2(b[1] - c[1], b[0] - c[0]) - t0).rem_euclid(TAU);
                let u = t0 + t * sweep;
                [c[0] + r * fmath::cos(u), c[1] + r * fmath::sin(u)]
            }
        }
    }
}

/// The arc of radius 10 about (20, 20) from `a0` to `a1` degrees, between the lines from
/// (30, 0) and to (0, `top`), closed through (0, 0).
fn arc_profile(a0: f64, a1: f64, top: f64) -> Vec<Piece> {
    let on = |d: f64| {
        let t = d.to_radians();
        [20.0 + 10.0 * fmath::cos(t), 20.0 + 10.0 * fmath::sin(t)]
    };
    let (p, q) = (on(a0), on(a1));
    vec![
        Piece::Line([0.0, 0.0], [30.0, 0.0]),
        Piece::Line([30.0, 0.0], p),
        Piece::Arc([20.0, 20.0], p, q),
        Piece::Line(q, [0.0, top]),
        Piece::Line([0.0, top], [0.0, 0.0]),
    ]
}

fn prism(profile: &[Piece]) -> Brep {
    let doc = Document::default();
    let p = |x: [f64; 2]| Point2::new(x[0], x[1]);
    let segs = profile
        .iter()
        .map(|s| match *s {
            Piece::Line(a, b) => Segment::line(p(a), p(b)),
            Piece::Arc(c, a, b) => Segment::arc(p(c), p(a), p(b), Sense::Forward),
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(10.0));
    made::extrude(&region, &Frame::WORLD, span, &doc)
        .unwrap()
        .body
}

/// Every top edge of the prism on `profile` rounded `r` in one ask, turning as `turn` says.
fn rounded_with(profile: &[Piece], r: f64, turn: TurnChoice) -> Result<Brep, InsertError> {
    let body = prism(profile);
    let edges = profile
        .iter()
        .map(|s| {
            let [x, y] = s.point(0.5);
            edge_at(&body, Point3::new(x, y, 10.0))
        })
        .collect();
    let ask = BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    };
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let options = BlendOptions {
        turn,
        ..BlendOptions::default()
    };
    let out = blend_with(&body, &[ask], &options, &mut cx)?.done.body;
    let report = scx_check::check(&out, &mut cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    assert!(report.list.is_empty(), "{:?}", report.list);
    Ok(out)
}

/// The volume of the prism 10 high on the counter-clockwise `profile` with every top edge
/// rounded `r`, in closed form section by section: at height `10 - r + r sin p` the section
/// is the profile set in by `d = r (1 - cos p)`, each line moved in by `d` and each arc's
/// radius `d` less. At a convex or tangent vertex the two offsets meet at their crossing
/// (the mitre); at a concave one they meet that way too under `TurnChoice::Mitre`, but under
/// `Auto` the turn is swept (the horn torus about the upright edge, row `PT8b`): each offset
/// ends square to its element at the vertex and an arc of radius `d` about the vertex joins
/// them. The section's area is exact (Green's theorem over lines and circular arcs); the
/// volume is its integral over `p` (composite Simpson, 4000 panels; 8000 agree to 1e-13
/// relative on these profiles).
fn rounded_truth(profile: &[Piece], r: f64, swept: bool) -> f64 {
    let n = profile.len();
    // Green's term of an arc of radius `rad` about `c` from angle `t0` to `t1`
    let arc = |c: [f64; 2], rad: f64, t0: f64, t1: f64| {
        0.5 * (c[0] * rad * (fmath::sin(t1) - fmath::sin(t0))
            - c[1] * rad * (fmath::cos(t1) - fmath::cos(t0))
            + rad * rad * (t1 - t0))
    };
    let left = |t: [f64; 2]| [-t[1], t[0]];
    let area = |d: f64| {
        let mut starts = vec![[0.0; 2]; n];
        let mut ends = vec![[0.0; 2]; n];
        let mut sum = 0.0;
        for i in 0..n {
            let (e, f) = (profile[i], profile[(i + 1) % n]);
            let v = e.end();
            let (to, ti) = (e.tangent(v), f.tangent(v));
            let turn = to[0] * ti[1] - to[1] * ti[0];
            if swept && turn < 0.0 {
                let (ne, nf) = (left(to), left(ti));
                ends[i] = [v[0] + d * ne[0], v[1] + d * ne[1]];
                starts[(i + 1) % n] = [v[0] + d * nf[0], v[1] + d * nf[1]];
                let a0 = fmath::atan2(ne[1], ne[0]);
                let a1 = fmath::atan2(nf[1], nf[0]);
                let step =
                    (a1 - a0 + core::f64::consts::PI).rem_euclid(TAU) - core::f64::consts::PI;
                sum += arc(v, d, a0, a0 + step);
            } else {
                let m = meet(e, f, d, v);
                ends[i] = m;
                starts[(i + 1) % n] = m;
            }
        }
        for (i, e) in profile.iter().enumerate() {
            let (s, t) = (starts[i], ends[i]);
            match *e {
                Piece::Line(..) => sum += 0.5 * (s[0] * t[1] - t[0] * s[1]),
                Piece::Arc(c, a, _) => {
                    let rad = fmath::hypot(a[0] - c[0], a[1] - c[1]) - d;
                    let ts = fmath::atan2(s[1] - c[1], s[0] - c[0]);
                    let te = fmath::atan2(t[1] - c[1], t[0] - c[0]);
                    sum += arc(c, rad, ts, ts + (te - ts).rem_euclid(TAU));
                }
            }
        }
        sum
    };
    let f = |p: f64| area(r * (1.0 - fmath::cos(p))) * r * fmath::cos(p);
    let steps = 4000;
    let h = core::f64::consts::FRAC_PI_2 / f64::from(steps);
    let sum: f64 = (0..=steps)
        .map(|i| {
            let wt = if i == 0 || i == steps {
                1.0
            } else if i % 2 == 1 {
                4.0
            } else {
                2.0
            };
            wt * f(h * f64::from(i))
        })
        .sum();
    (10.0 - r) * area(0.0) + sum * h / 3.0
}

/// Where the offsets of `e` and `f` by `d` cross, nearest their shared vertex `v`.
fn meet(e: Piece, f: Piece, d: f64, v: [f64; 2]) -> [f64; 2] {
    let line = |s: Piece| {
        let t = s.tangent(s.start());
        let a = s.start();
        ([a[0] - d * t[1], a[1] + d * t[0]], t)
    };
    match (e, f) {
        (Piece::Line(..), Piece::Line(..)) => {
            let ((p, u), (q, w)) = (line(e), line(f));
            let den = u[0] * w[1] - u[1] * w[0];
            let t = ((q[0] - p[0]) * w[1] - (q[1] - p[1]) * w[0]) / den;
            [p[0] + t * u[0], p[1] + t * u[1]]
        }
        (Piece::Arc(c, a, _), l) | (l, Piece::Arc(c, a, _)) => {
            let (p, u) = line(l);
            let rad = fmath::hypot(a[0] - c[0], a[1] - c[1]) - d;
            let w = [p[0] - c[0], p[1] - c[1]];
            let b = w[0] * u[0] + w[1] * u[1];
            let cc = w[0] * w[0] + w[1] * w[1] - rad * rad;
            let s = (b * b - cc).max(0.0).sqrt();
            let [x, y] = [-b - s, -b + s].map(|t| [p[0] + t * u[0], p[1] + t * u[1]]);
            let far = |q: [f64; 2]| fmath::hypot(q[0] - v[0], q[1] - v[1]);
            if far(x) <= far(y) { x } else { y }
        }
    }
}

/// An arc whose start meets the side before it at a concave corner (16 deg) and whose end
/// meets the side after it at a convex one: under `Auto` (the default) the concave turn is
/// swept, a horn torus about the upright edge, as the pin's `Turn::Auto` builds it
/// (6850.898708839622, 13 faces); under `Mitre` the two rounds run on past the arc's start to
/// their crossing, as the pin's `Turn::Mitre` would (it refuses, "Fillet Surface Computation
/// Failure"). The convex end is the spindle's mitre either way (row `PF3164`). Both match the
/// closed forms, Full clean.
#[test]
fn a_concave_corner_at_the_arcs_start_is_swept_under_auto_and_mitred_under_mitre() {
    let profile = arc_profile(-15.0, 100.0, 24.0);
    for (turn, swept, faces) in [(TurnChoice::Auto, true, 13), (TurnChoice::Mitre, false, 12)] {
        let truth = rounded_truth(&profile, 8.0, swept);
        let b = rounded_with(&profile, 8.0, turn).unwrap_or_else(|e| panic!("{turn:?}: {e}"));
        let after = mass(&b);
        assert!(
            (after - truth).abs() < 1e-9 * truth,
            "{turn:?}: {after} {truth}"
        );
        assert_eq!(b.faces().count(), faces, "{turn:?}");
    }
    // the swept truth is the pin's Auto body
    let swept = rounded_truth(&profile, 8.0, true);
    assert!((swept - 6_850.898_708_839_622).abs() < 1e-8, "{swept}");
}

/// An arc so short against the round that, with a convex corner at each end, the two sides'
/// rounds cross before its own band has any length (row `PF3164`, `SD380`): no mitre leaves
/// the arc's round a face, and the route says so before any corner is built, as for any turn
/// it does not take (`NotPlanar`). The pin refuses all three too (a failed fillet surface, or
/// `TooLarge` with `BandsOverlap` at 30..60 deg r6).
#[test]
fn a_short_arc_whose_band_vanishes_between_two_turns_is_refused_at_the_route() {
    for (a0, a1, r) in [(30.0, 60.0, 8.0), (30.0, 60.0, 6.0), (40.0, 50.0, 6.0)] {
        let profile = arc_profile(a0, a1, 24.0);
        for turn in [TurnChoice::Auto, TurnChoice::Mitre] {
            let got = rounded_with(&profile, r, turn);
            assert!(
                matches!(
                    got,
                    Err(InsertError::ViaSetback {
                        why: SetbackWhy::NotPlanar,
                        ..
                    })
                ),
                "{a0}..{a1} r{r} {turn:?}: {:?}",
                got.map(|b| mass(&b))
            );
        }
    }
}
