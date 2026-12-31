// Written for solidcorex. Apache-2.0.
//! DX2: DXF entities to geometry, against closed forms.
//!
//! Truth: a bulge `b` is an arc of sweep `4 atan b` for every `b`, `|b| > 1` included; an
//! `ARC` of quadrant angles ends exactly on `(r, 0)` and `(0, r)` from its centre; an
//! `INSERT`'s scale and rotation compose exactly (on dyadic scales and quarter turns); units
//! convert by the reference's table; an object coordinate system of extrusion `(0, 0, -1)`
//! mirrors x; elevation and thickness come back as written.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use proptest::prelude::*;
use scx_dxf::{
    ClosedArc, Drawing, DxfCause, DxfError, Entity, Geometry, Malformed, Normal, RefusalCause,
    SkipReason, SplineSource, TurnEnds, Units, ValueKind, read, value_kind,
};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Sense;
use scx_num::vector2d::Point2;
use scx_nurbs::Approach;
use scx_nurbs::fit::{Param, parameters};
use scx_planar::{EllipseArcError, Segment};

const TAU: f64 = core::f64::consts::TAU;

#[derive(Clone, Debug)]
enum V {
    T(String),
    I(i64),
    R(f64),
}
type G = (i32, V);

fn t(c: i32, s: &str) -> G {
    (c, V::T(s.to_string()))
}
fn r(c: i32, x: f64) -> G {
    (c, V::R(x))
}
fn i(c: i32, n: i64) -> G {
    (c, V::I(n))
}

fn ascii(groups: &[G]) -> Vec<u8> {
    let mut s = String::new();
    for (c, v) in groups {
        s.push_str(&format!("{c}\n"));
        match v {
            V::T(x) => s.push_str(x),
            V::I(n) => s.push_str(&n.to_string()),
            V::R(x) => s.push_str(&format!("{x:?}")),
        }
        s.push('\n');
    }
    s.into_bytes()
}

/// The same groups as binary DXF (wide codes).
fn binary(groups: &[G]) -> Vec<u8> {
    let mut b = b"AutoCAD Binary DXF\r\n\x1a\0".to_vec();
    for (c, v) in groups {
        b.extend(u16::try_from(*c).unwrap().to_le_bytes());
        match (v, value_kind(*c)) {
            (V::T(x), _) => {
                b.extend(x.as_bytes());
                b.push(0);
            }
            (V::R(x), _) => b.extend(x.to_le_bytes()),
            (V::I(n), Some(ValueKind::Int16)) => b.extend(i16::try_from(*n).unwrap().to_le_bytes()),
            (V::I(n), Some(ValueKind::Int32)) => b.extend(i32::try_from(*n).unwrap().to_le_bytes()),
            (V::I(n), Some(ValueKind::Int64)) => b.extend(n.to_le_bytes()),
            (V::I(n), _) => b.push(u8::try_from(*n).unwrap()),
        }
    }
    b
}

fn section(name: &str, body: Vec<G>) -> Vec<G> {
    let mut v = vec![t(0, "SECTION"), t(2, name)];
    v.extend(body);
    v.push(t(0, "ENDSEC"));
    v
}

fn file(header: Vec<G>, blocks: Vec<G>, entities: Vec<G>) -> Vec<G> {
    let mut v = Vec::new();
    if !header.is_empty() {
        v.extend(section("HEADER", header));
    }
    if !blocks.is_empty() {
        v.extend(section("BLOCKS", blocks));
    }
    v.extend(section("ENTITIES", entities));
    v.push(t(0, "EOF"));
    v
}

fn ents(entities: Vec<G>) -> Vec<G> {
    file(vec![], vec![], entities)
}

fn run(groups: &[G]) -> Result<Drawing, DxfError> {
    read(&ascii(groups), &mut Budget::unlimited(), &Stop::new())
}

fn ok(groups: &[G]) -> Drawing {
    run(groups).unwrap()
}

fn cat(parts: Vec<Vec<G>>) -> Vec<G> {
    parts.into_iter().flatten().collect()
}

fn lw(vertices: &[(f64, f64, f64)], closed: bool) -> Vec<G> {
    let mut v = vec![
        t(0, "LWPOLYLINE"),
        t(8, "0"),
        i(90, vertices.len() as i64),
        i(70, closed as i64),
    ];
    for &(x, y, b) in vertices {
        v.push(r(10, x));
        v.push(r(20, y));
        if b != 0.0 {
            v.push(r(42, b));
        }
    }
    v
}

fn line_ent(a: (f64, f64), b: (f64, f64)) -> Vec<G> {
    vec![
        t(0, "LINE"),
        t(8, "0"),
        r(10, a.0),
        r(20, a.1),
        r(30, 0.0),
        r(11, b.0),
        r(21, b.1),
        r(31, 0.0),
    ]
}

fn segs(d: &Drawing, n: usize) -> Vec<Segment> {
    match &d.entities[n].geometry {
        Geometry::Path(p) => p.segments.clone(),
        Geometry::Segment(s) => vec![*s],
        g => panic!("not a path: {g:?}"),
    }
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

// ------------------------------------------------------------------------------------
// Bulges.

/// The counter-clockwise angle in `[0, 2 pi)` from `a` to `b` about the origin.
fn ccw(a: (f64, f64), b: (f64, f64)) -> f64 {
    fmath::atan2(a.0 * b.1 - a.1 * b.0, a.0 * b.0 + a.1 * b.1).rem_euclid(TAU)
}

#[test]
fn a_bulge_is_an_arc_of_sweep_four_atan_b_for_every_b() {
    let bulges = [
        0.001, 0.1, 0.25, 0.5, 0.9, 1.0, 1.0000001, 1.5, 2.0, 3.0, 10.0, 100.0, 1e4, 1e8,
    ];
    let chords = [
        ((0.0, 0.0), (1.0, 0.0)),
        ((3.0, -2.0), (-1.5, 4.25)),
        ((100.0, 100.0), (100.0, 104.0)),
    ];
    for &(a, b) in &chords {
        for &bulge in &bulges {
            for sign in [1.0, -1.0] {
                let bu = bulge * sign;
                let d = ok(&ents(lw(&[(a.0, a.1, bu), (b.0, b.1, 0.0)], false)));
                let s = segs(&d, 0);
                assert_eq!(s.len(), 1);
                let Segment::Arc {
                    centre,
                    start,
                    end,
                    sense,
                } = s[0]
                else {
                    panic!("{:?}", s[0])
                };
                // The ends are the vertices, as given.
                assert_eq!((start.x, start.y), a);
                assert_eq!((end.x, end.y), b);
                assert_eq!(
                    sense,
                    if bu > 0.0 {
                        Sense::Forward
                    } else {
                        Sense::Reversed
                    }
                );
                let chord = fmath::hypot(b.0 - a.0, b.1 - a.1);
                let ra = fmath::hypot(start.x - centre.x, start.y - centre.y);
                let rb = fmath::hypot(end.x - centre.x, end.y - centre.y);
                // The radius is `chord (1 + b^2)/(4|b|)`.
                let radius = chord * (1.0 + bu * bu) / (4.0 * bu.abs());
                let scale = radius.max(chord).max(a.0.abs()).max(a.1.abs());
                assert!(
                    (ra - radius).abs() <= 1e-12 * scale,
                    "b {bu}: {ra} vs {radius}"
                );
                assert!(
                    (rb - radius).abs() <= 1e-12 * scale,
                    "b {bu}: {rb} vs {radius}"
                );
                let va = (start.x - centre.x, start.y - centre.y);
                let vb = (end.x - centre.x, end.y - centre.y);
                let sweep = if bu > 0.0 { ccw(va, vb) } else { ccw(vb, va) };
                let want = 4.0 * fmath::atan(bu.abs());
                // Within the angle conditioning of the centre's rounding at huge radii.
                let tol = 1e-12 + 1e-15 * radius / chord;
                assert!(
                    (sweep - want).abs() <= tol,
                    "b {bu}: sweep {sweep} vs {want}"
                );
            }
        }
    }
}

#[test]
fn b_one_is_a_half_circle_about_the_midpoint_and_b_zero_a_line() {
    let d = ok(&ents(lw(
        &[(0.0, 0.0, 1.0), (4.0, 0.0, -1.0), (4.0, 6.0, 0.0)],
        false,
    )));
    let s = segs(&d, 0);
    assert_eq!(
        s[0],
        Segment::arc(p(2.0, 0.0), p(0.0, 0.0), p(4.0, 0.0), Sense::Forward)
    );
    assert_eq!(
        s[1],
        Segment::arc(p(4.0, 3.0), p(4.0, 0.0), p(4.0, 6.0), Sense::Reversed)
    );
    let d = ok(&ents(lw(&[(0.0, 0.0, 0.0), (4.0, 0.0, 0.0)], false)));
    assert_eq!(segs(&d, 0), vec![Segment::line(p(0.0, 0.0), p(4.0, 0.0))]);
}

#[test]
fn a_closed_polyline_closes_with_the_last_vertex_bulge_and_stays_connected() {
    let d = ok(&ents(lw(
        &[(0.0, 0.0, 0.0), (4.0, 0.0, 0.0), (4.0, 4.0, 1.0)],
        true,
    )));
    let Geometry::Path(path) = &d.entities[0].geometry else {
        panic!()
    };
    assert!(path.closed);
    assert_eq!(path.segments.len(), 3);
    for w in path.segments.windows(2) {
        assert_eq!(w[0].end(), w[1].start());
    }
    assert_eq!(path.segments[2].end(), path.segments[0].start());
    // The last vertex's bulge is on the closing segment.
    assert!(matches!(path.segments[2], Segment::Arc { .. }));
}

#[test]
fn a_bulge_on_coincident_vertices_is_a_typed_refusal_with_its_line() {
    let e = run(&ents(lw(&[(1.0, 1.0, 0.5), (1.0, 1.0, 0.0)], false))).unwrap_err();
    assert_eq!(e.cause, DxfCause::Malformed(Malformed::ZeroChord));
    assert!(e.line > 0);
    // Without a bulge it is a zero-length line, as given.
    let d = ok(&ents(lw(&[(1.0, 1.0, 0.0), (1.0, 1.0, 0.0)], false)));
    assert_eq!(segs(&d, 0), vec![Segment::line(p(1.0, 1.0), p(1.0, 1.0))]);
}

#[test]
fn a_bulge_whose_centre_overflows_is_unsupported_not_a_panic() {
    let e = run(&ents(lw(&[(0.0, 0.0, 1e-300), (1e300, 0.0, 0.0)], false))).unwrap_err();
    assert!(matches!(e.cause, DxfCause::Unsupported(_)), "{e}");
}

#[test]
fn a_polyline_of_fewer_than_two_vertices_is_returned_raw() {
    let d = ok(&ents(lw(&[(1.0, 1.0, 0.0)], false)));
    assert!(d.entities.is_empty());
    assert_eq!(d.skipped.len(), 1);
    assert_eq!(d.skipped[0].reason, SkipReason::Degenerate);
    assert_eq!(d.skipped[0].kind.0, b"LWPOLYLINE");
}

// ------------------------------------------------------------------------------------
// Lines, circles, arcs: exact ends.

#[test]
fn arcs_of_quadrant_angles_end_exactly_on_the_axes_from_the_centre() {
    let (cx, cy, rr) = (1.5, -2.5, 4.0);
    let arc = |a0: f64, a1: f64| {
        vec![
            t(0, "ARC"),
            t(8, "0"),
            r(10, cx),
            r(20, cy),
            r(30, 0.0),
            r(40, rr),
            r(50, a0),
            r(51, a1),
        ]
    };
    let d = ok(&ents(cat(vec![
        arc(0.0, 90.0),
        arc(90.0, 180.0),
        arc(180.0, 270.0),
        arc(270.0, 360.0),
        arc(-90.0, 0.0),
        arc(450.0, 540.0),
    ])));
    let want = [
        (p(cx + rr, cy), p(cx, cy + rr)),
        (p(cx, cy + rr), p(cx - rr, cy)),
        (p(cx - rr, cy), p(cx, cy - rr)),
        (p(cx, cy - rr), p(cx + rr, cy)),
        (p(cx, cy - rr), p(cx + rr, cy)),
        (p(cx, cy + rr), p(cx - rr, cy)),
    ];
    for (k, (a, b)) in want.iter().enumerate() {
        let s = segs(&d, k)[0];
        assert_eq!((s.start(), s.end()), (*a, *b), "arc {k}");
    }
    // Consecutive quadrants share their joint to the bit.
    assert_eq!(segs(&d, 0)[0].end(), segs(&d, 1)[0].start());
    assert_eq!(segs(&d, 1)[0].end(), segs(&d, 2)[0].start());
    assert_eq!(segs(&d, 2)[0].end(), segs(&d, 3)[0].start());
}

/// Some writers store a circle as an `ARC` from 0 to 360 degrees. Its ends meet, and it was skipped
/// as an entity of no length (PF6537). The pin's cases, and angles of many turns.
#[test]
fn an_arc_of_a_whole_turn_is_its_circle() {
    let arc = |a0: f64, a1: f64, x: f64, normal: f64| {
        ents(vec![
            t(0, "ARC"),
            t(8, "0"),
            r(10, x),
            r(20, 2.0),
            r(30, 0.0),
            r(40, 1.5),
            r(50, a0),
            r(51, a1),
            r(210, 0.0),
            r(220, 0.0),
            r(230, normal),
        ])
    };
    let circle = |x: f64, normal: f64| {
        ents(vec![
            t(0, "CIRCLE"),
            t(8, "0"),
            r(10, x),
            r(20, 2.0),
            r(30, 0.0),
            r(40, 1.5),
            r(210, 0.0),
            r(220, 0.0),
            r(230, normal),
        ])
    };
    for (a0, a1) in [
        (0.0, 360.0),
        (90.0, 450.0),
        (30.0, 390.0),
        (360.0, 0.0),
        (0.0, 720.0),
    ] {
        for (x, normal) in [(4.0, 1.0), (-4.0, -1.0)] {
            let (got, want) = (ok(&arc(a0, a1, x, normal)), ok(&circle(x, normal)));
            assert!(got.skipped.is_empty(), "{a0} to {a1}: {:?}", got.skipped);
            assert_eq!(segs(&got, 0), segs(&want, 0), "{a0} to {a1}, z {normal}");
        }
    }
    // One short of a whole turn stays an arc, and so does a very short one across a whole angle or
    // a step past a turn.
    for (a0, a1) in [
        (0.0, 360.000_000_000_000_06),
        (200.0, 560.000_000_000_000_1),
        (0.0, 359.0),
        (359.999_999_999_9, 0.000_000_000_1),
        (179.999_999_999, 180.000_000_001),
        (0.0, 2e-9),
    ] {
        let d = ok(&arc(a0, a1, 4.0, 1.0));
        let s = &segs(&d, 0)[0];
        assert!(matches!(s, Segment::Arc { .. }), "{a0} to {a1}: {s:?}");
        assert_ne!(s.start(), s.end());
    }
    // However many turns an angle holds, it is one direction: 30 degrees, exactly.
    for (far, near) in [
        ((0.0, 360_000_000_000_030.0), (0.0, 30.0)),
        ((360_000_000_000_030.0, 0.0), (30.0, 0.0)),
        ((-f64::MAX, f64::MAX), (-128.0, 128.0)),
    ] {
        let [got, want] = [far, near].map(|(a0, a1)| segs(&ok(&arc(a0, a1, 4.0, 1.0)), 0));
        assert_eq!(got, want, "{far:?}");
        assert!(matches!(got[0], Segment::Arc { .. }), "{far:?}: {got:?}");
    }
}

/// The circle an import makes of `e`, if it does.
fn closed(e: &mut Entity, scale: f64) -> Option<ClosedArc> {
    match e.close_circle(scale) {
        Some(TurnEnds::Closed(c)) => Some(c),
        Some(TurnEnds::Lost(l)) => panic!("{l:?}"),
        None => None,
    }
}

/// An arc over 359 degrees whose ends are under 0.001 mm apart is a circle its writer did not
/// close: read as it is, and made the `CIRCLE` of its own numbers when the import asks, at the
/// import's scale and inside a block's.
#[test]
fn a_nearly_whole_arc_is_closed_when_the_import_asks() {
    // On a radius of 100, ends `gap` apart.
    let turn = |gap: f64| 360.0 - 2.0 * fmath::asin(gap / 200.0).to_degrees();
    let arc = |radius: f64, a0: f64, a1: f64, normal: f64| {
        vec![
            t(0, "ARC"),
            t(8, "0"),
            r(10, 4.0),
            r(20, 2.0),
            r(40, radius),
            r(50, a0),
            r(51, a1),
            r(210, 0.0),
            r(220, 0.0),
            r(230, normal),
        ]
    };
    let circle = |normal: f64| {
        let c = vec![
            t(0, "CIRCLE"),
            t(8, "0"),
            r(10, 4.0),
            r(20, 2.0),
            r(40, 100.0),
        ];
        let up = vec![r(210, 0.0), r(220, 0.0), r(230, normal)];
        segs(&ok(&ents(cat(vec![c, up]))), 0)
    };
    for normal in [1.0, -1.0] {
        for gap in [2e-9, 1e-6, 0.000_99] {
            let mut d = ok(&ents(arc(100.0, 0.0, turn(gap), normal)));
            let read = segs(&d, 0);
            assert!(matches!(read[0], Segment::Arc { .. }), "{gap}: {read:?}");
            let closed = closed(&mut d.entities[0], 1.0).unwrap();
            assert!((closed.gap - gap).abs() < 1e-12, "{gap}: {closed:?}");
            assert_eq!(closed.limit, 1e-3);
            assert_eq!(closed.line, d.entities[0].line);
            assert_eq!(closed.ends, [read[0].start(), read[0].end()]);
            assert_eq!(segs(&d, 0), circle(normal), "{gap}, z {normal}");
            assert_eq!(d.entities[0].close_circle(1.0), None, "closed once");
        }
    }
    // Open: at the limit and past it, on a tiny three quarters of a circle, and a short arc with
    // ends as near; and any at a scale that is none.
    for (radius, a0, a1, scale) in [
        (100.0, 0.0, turn(0.001_01), 1.0),
        (100.0, 0.0, turn(0.000_99), 25.4),
        (0.000_5, 0.0, 270.0, 1.0),
        (100.0, 0.0, 360.0 - turn(0.000_707), 1.0),
        (100.0, 0.0, turn(1e-6), 0.0),
        (100.0, 0.0, turn(1e-6), f64::NAN),
    ] {
        let mut d = ok(&ents(arc(radius, a0, a1, 1.0)));
        let read = segs(&d, 0);
        assert_eq!(d.entities[0].close_circle(scale), None, "{radius} to {a1}");
        assert_eq!(segs(&d, 0), read);
    }
    // A gap of 0.0002 in inches is one of 0.00508 mm; one of 0.00003 is 0.000762.
    for (gap, closes) in [(2e-4, false), (3e-5, true)] {
        let mut d = ok(&ents(arc(100.0, 0.0, turn(gap), 1.0)));
        assert_eq!(closed(&mut d.entities[0], 25.4).is_some(), closes, "{gap}");
    }
}

/// An `ARC` about the origin.
fn plain_arc(radius: f64, a0: f64, a1: f64) -> Vec<G> {
    vec![
        t(0, "ARC"),
        t(8, "0"),
        r(10, 0.0),
        r(20, 0.0),
        r(40, radius),
        r(50, a0),
        r(51, a1),
    ]
}

/// 2e-11 degrees across 0: an arc that long one way round and one that much short of its turn the
/// other. Neither is a circle as read. The long one is closed under a gap of 0.001 mm at the
/// import's scale, with the report; the short one never is.
#[test]
fn a_hair_across_zero_keeps_its_direction() {
    let hair = 359.999_999_999_98_f64;
    // The f64 nearest to `hair` is this far from 360.
    let left = 360.0 - hair;
    for (radius, scale, closes) in [
        (1.5, 1.0, true),
        (1e5, 1.0, true),
        // A chord of 0.0035, and at a quarter of the size 0.00087.
        (1e10, 1.0, false),
        (1e10, 0.25, true),
    ] {
        let at = format!("{radius} at {scale}");
        let gap = radius * left.to_radians();
        let mut d = ok(&ents(plain_arc(radius, hair, 0.0)));
        let short = segs(&d, 0);
        assert!(matches!(short[0], Segment::Arc { .. }), "{at}: {short:?}");
        assert!((short[0].length_bound() - gap).abs() < 1e-6 * gap, "{at}");
        assert_eq!(d.entities[0].close_circle(scale), None, "{at}");
        assert_eq!(segs(&d, 0), short, "{at}");

        let mut d = ok(&ents(plain_arc(radius, 0.0, hair)));
        let long = segs(&d, 0);
        assert!(matches!(long[0], Segment::Arc { .. }), "{at}: {long:?}");
        let got = closed(&mut d.entities[0], scale);
        assert_eq!(got.is_some(), closes, "{at}: {got:?}");
        if let Some(c) = got {
            assert!((c.gap - gap * scale).abs() < 1e-9 * gap, "{at}: {c:?}");
            assert_eq!(c.line, d.entities[0].line);
            let circle = Segment::circle(p(0.0, 0.0), radius, Sense::Forward);
            assert_eq!(segs(&d, 0), [circle], "{at}");
        } else {
            assert_eq!(segs(&d, 0), long, "{at}");
        }
    }
}

/// An end a step past its turn is a short arc, as long as its radius makes it, and one a step short
/// of it is open, or closed with its gap told. Neither is a circle as read. The hairs are the
/// differences of the two numbers as they are.
#[test]
fn a_step_past_a_turn_or_short_of_it_is_measured() {
    for (from, to, hair) in [
        (0.0, 360.000_000_000_000_06, 256.0 * f64::EPSILON),
        (-90.000_000_000_000_01, 270.0, 64.0 * f64::EPSILON),
    ] {
        for (radius, scale) in [(1e7, 1.0), (1e13, 1.0), (1e13, 0.25), (1e13, 0.05)] {
            let at = format!("{from} to {to}, {radius} at {scale}");
            let gap = radius * hair.to_radians();
            let mut d = ok(&ents(plain_arc(radius, from, to)));
            let short = segs(&d, 0);
            assert!(matches!(short[0], Segment::Arc { .. }), "{at}: {short:?}");
            let chord = short[0].start().distance(short[0].end());
            assert!((chord - gap).abs() < 1e-9 * gap, "{at}: {short:?}");
            assert_eq!(d.entities[0].close_circle(scale), None, "{at}");

            let mut d = ok(&ents(plain_arc(radius, to, from)));
            let long = segs(&d, 0);
            assert!(matches!(long[0], Segment::Arc { .. }), "{at}: {long:?}");
            assert_eq!(
                [long[0].start(), long[0].end()],
                [short[0].end(), short[0].start()],
                "{at}"
            );
            let got = closed(&mut d.entities[0], scale);
            assert_eq!(got.is_some(), gap * scale < 1e-3, "{at}: {got:?}");
            if let Some(c) = got {
                assert!((c.gap - gap * scale).abs() < 1e-9 * gap, "{at}: {c:?}");
                let circle = Segment::circle(p(0.0, 0.0), radius, Sense::Forward);
                assert_eq!(segs(&d, 0), [circle], "{at}");
            } else {
                assert_eq!(segs(&d, 0), long, "{at}");
            }
        }
    }
}

/// A full turn converted from radians is written a step short of 360. The pin reads it as the
/// circle at once; here the import closes it, and is told of the gap, 1.5e-15.
#[test]
fn a_turn_a_step_short_of_360_is_closed_with_a_report() {
    for (a0, a1) in [
        (0.0, 359.999_999_999_999_94),
        (360.000_000_000_000_06, 0.0),
        (90.0, 449.999_999_999_999_94),
    ] {
        let mut d = ok(&ents(plain_arc(1.5, a0, a1)));
        assert!(d.skipped.is_empty(), "{a0} to {a1}: {:?}", d.skipped);
        let c = closed(&mut d.entities[0], 1.0).unwrap();
        assert!(c.gap > 0.0 && c.gap < 2e-15, "{c:?}");
        let circle = Segment::circle(p(0.0, 0.0), 1.5, Sense::Forward);
        assert_eq!(segs(&d, 0), [circle], "{a0} to {a1}");
        // In a block of unequal scales it is the whole ellipse, by the same rule.
        let body = plain_arc(1.5, a0, a1);
        let ins = insert("B", (0.0, 0.0), 1.0, 2.0, 0.0, vec![]);
        let x = expand(&ok(&file(vec![], block("B", (0.0, 0.0), body), ins)));
        let mut e = x.entities[0].clone();
        let Geometry::Ellipse(open) = &e.geometry else {
            panic!("{e:?}")
        };
        assert!(open.sweep() < TAU, "{open:?}");
        let c = closed(&mut e, 1.0).unwrap();
        assert!(c.gap > 0.0 && c.gap < 3e-15, "{c:?}");
        let Geometry::Ellipse(whole) = &e.geometry else {
            panic!("{e:?}")
        };
        assert_eq!(whole.sweep(), TAU);
        assert_eq!(e.open_turn, None);
    }
}

/// An `ARC` of radius 10, a tenth of a degree short of a whole turn. At 1e15 a number steps by an
/// eighth, so its two ends, 0.0175 apart, are one point there.
fn tenth_open(centre: (f64, f64), from: f64, normal: f64) -> Vec<G> {
    vec![
        t(0, "ARC"),
        t(8, "0"),
        r(10, centre.0),
        r(20, centre.1),
        r(40, 10.0),
        r(50, from),
        r(51, from + 359.9),
        r(210, 0.0),
        r(220, 0.0),
        r(230, normal),
    ]
}

/// The gap of [`tenth_open`]: its chord.
fn tenth_gap() -> f64 {
    20.0 * fmath::sincosd(0.05).0
}

/// Only the angles make a circle without a word. An open arc whose ends round to one point, far
/// from the origin, is closed by the gap at its scale, with the report, or stays open and is named.
#[test]
fn an_open_arc_whose_ends_round_together_is_closed_only_by_the_gap_rule() {
    for (at, lost) in [(0.0, false), (1e15, true)] {
        let mut d = ok(&ents(tenth_open((at, at), 0.0, 1.0)));
        assert!(d.skipped.is_empty(), "{:?}", d.skipped);
        let read = segs(&d, 0);
        assert!(matches!(read[0], Segment::Arc { .. }), "{read:?}");
        assert_eq!(read[0].start() == read[0].end(), lost);
        match d.entities[0].close_circle(1.0) {
            Some(TurnEnds::Lost(l)) if lost => {
                assert!((l.gap - tenth_gap()).abs() < 1e-12, "{l:?}");
                assert_eq!(l.line, d.entities[0].line);
                assert_eq!(l.ends, [read[0].start(), read[0].end()]);
            }
            None if !lost => {}
            other => panic!("at {at}: {other:?}"),
        }
        assert_eq!(segs(&d, 0), read, "not changed");
        // A hundredth of the size, the gap is under 0.001 mm.
        let c = closed(&mut d.entities[0], 0.01).unwrap();
        assert!((c.gap - 0.01 * tenth_gap()).abs() < 1e-14, "{c:?}");
        assert_eq!(c.limit, 1e-3);
        assert_eq!(
            segs(&d, 0),
            [Segment::circle(p(at, at), 10.0, Sense::Forward)]
        );
    }
    // An arc under a half turn there has no length to keep: its ends are one point.
    let mut short = tenth_open((1e15, 1e15), 0.0, 1.0);
    short[6] = r(51, 0.1);
    let d = ok(&ents(short));
    assert_eq!(d.skipped[0].reason, SkipReason::Degenerate);
}

/// Ends whose rounding has carried them past each other would read as an arc a hair long.
#[test]
fn an_open_arc_whose_ends_passed_each_other_is_named() {
    let mut d = ok(&ents(tenth_open((0.0, 0.0), 0.0, 1.0)));
    for (y, lost) in [(1e-6, true), (-1e-6, false)] {
        d.entities[0].geometry = Geometry::Segment(Segment::arc(
            p(0.0, 0.0),
            p(10.0, 0.0),
            p(10.0, y),
            Sense::Forward,
        ));
        let got = d.entities[0].close_circle(1.0);
        assert_eq!(matches!(got, Some(TurnEnds::Lost(_))), lost, "{got:?}");
        assert_eq!(got.is_some(), lost);
    }
}

/// Two angles written as one, to a writer's rounding, are no arc. The record comes back as skipped,
/// never as a circle nobody drew.
#[test]
fn an_arc_of_equal_angles_is_skipped_as_no_length() {
    for (a0, a1) in [
        (0.0, 0.0),
        (30.0, 30.0),
        (390.0, 390.0),
        (0.0, 1e-11),
        (30.0, 30.0 - 1e-10),
        // The pin's test has this one as an arc: 5e-12 long.
        (179.999_999_999_9, 180.000_000_000_1),
    ] {
        let d = ok(&ents(vec![
            t(0, "ARC"),
            t(8, "0"),
            r(10, 4.0),
            r(20, 2.0),
            r(40, 1.5),
            r(50, a0),
            r(51, a1),
        ]));
        assert!(d.entities.is_empty(), "{a0} to {a1}: {:?}", d.entities);
        let reasons: Vec<_> = d.skipped.iter().map(|s| &s.reason).collect();
        assert_eq!(reasons, [&SkipReason::Degenerate], "{a0} to {a1}");
    }
}

#[test]
fn an_arc_at_other_angles_is_on_its_circle_to_rounding() {
    for a in [10.0, 33.3, 123.456, 271.0] {
        let d = ok(&ents(vec![
            t(0, "ARC"),
            r(10, 0.0),
            r(20, 0.0),
            r(40, 5.0),
            r(50, a),
            r(51, a + 40.0),
        ]));
        let Segment::Arc { start, end, .. } = segs(&d, 0)[0] else {
            panic!()
        };
        let (s, c) = fmath::sincosd(a);
        assert_eq!((start.x, start.y), (5.0 * c, 5.0 * s));
        assert!((fmath::hypot(end.x, end.y) - 5.0).abs() < 1e-14);
        assert!((ccw((start.x, start.y), (end.x, end.y)) - 40.0 * TAU / 360.0).abs() < 1e-14);
    }
}

#[test]
fn lines_circles_points_with_their_layers_and_defaults() {
    let d = ok(&ents(cat(vec![
        line_ent((0.0, 1.0), (2.0, 3.0)),
        vec![
            t(0, "CIRCLE"),
            t(8, "Walls"),
            r(10, 1.0),
            r(20, 2.0),
            r(40, 0.5),
        ],
        vec![t(0, "POINT"), t(8, "walls"), r(10, 7.0), r(20, 8.0)],
    ])));
    assert_eq!(
        d.entities[0].geometry,
        Geometry::Segment(Segment::line(p(0.0, 1.0), p(2.0, 3.0)))
    );
    assert_eq!(
        d.entities[1].geometry,
        Geometry::Segment(Segment::circle(p(1.0, 2.0), 0.5, Sense::Forward))
    );
    assert_eq!(d.entities[2].geometry, Geometry::Point(p(7.0, 8.0)));
    // Layer "0" is first; "Walls" and "walls" are one layer.
    assert_eq!(d.layers.len(), 2);
    assert_eq!(d.entities[0].layer.0, 0);
    assert_eq!(d.entities[1].layer, d.entities[2].layer);
    assert_eq!(d.layer(d.entities[1].layer).unwrap().0, b"Walls");
}

#[test]
fn a_radius_not_above_zero_is_refused() {
    for rad in [0.0, -1.0] {
        let e = run(&ents(vec![
            t(0, "CIRCLE"),
            r(10, 0.0),
            r(20, 0.0),
            r(40, rad),
        ]))
        .unwrap_err();
        assert_eq!(
            e.cause,
            DxfCause::Malformed(Malformed::BadValue { code: 40 })
        );
    }
    let e = run(&ents(vec![t(0, "CIRCLE"), r(10, 0.0), r(20, 0.0)])).unwrap_err();
    assert_eq!(
        e.cause,
        DxfCause::Malformed(Malformed::MissingGroup { code: 40 })
    );
}

// ------------------------------------------------------------------------------------
// OCS, elevation, thickness.

#[test]
fn extrusion_down_mirrors_x_exactly_and_reverses_the_sense() {
    let down = [r(210, 0.0), r(220, 0.0), r(230, -1.0)];
    let mk = |mut v: Vec<G>| {
        v.extend(down.clone());
        v
    };
    let d = ok(&ents(cat(vec![
        mk(vec![t(0, "CIRCLE"), r(10, 3.0), r(20, 2.0), r(40, 1.0)]),
        mk(vec![
            t(0, "ARC"),
            r(10, 3.0),
            r(20, 2.0),
            r(40, 1.0),
            r(50, 0.0),
            r(51, 90.0),
        ]),
        mk(lw(&[(1.0, 0.0, 1.0), (3.0, 0.0, 0.0)], false)),
        mk(vec![t(0, "POINT"), r(10, 3.0), r(20, 2.0)]),
    ])));
    assert_eq!(
        segs(&d, 0)[0],
        Segment::circle(p(-3.0, 2.0), 1.0, Sense::Reversed)
    );
    assert_eq!(
        segs(&d, 1)[0],
        Segment::arc(p(-3.0, 2.0), p(-4.0, 2.0), p(-3.0, 3.0), Sense::Reversed)
    );
    assert_eq!(
        segs(&d, 2)[0],
        Segment::arc(p(-2.0, 0.0), p(-1.0, 0.0), p(-3.0, 0.0), Sense::Reversed)
    );
    assert_eq!(d.entities[3].geometry, Geometry::Point(p(-3.0, 2.0)));
    assert!(d.entities.iter().all(|e| e.normal == Normal::Down));
    // `(0, 0, c)` is a direction, not a length.
    let d = ok(&ents(vec![
        t(0, "POINT"),
        r(10, 1.0),
        r(20, 1.0),
        r(230, -7.5),
    ]));
    assert_eq!(d.entities[0].normal, Normal::Down);
}

#[test]
fn elevation_and_thickness_come_back_in_world_coordinates() {
    let d = ok(&ents(cat(vec![
        vec![
            t(0, "CIRCLE"),
            r(10, 0.0),
            r(20, 0.0),
            r(30, 5.0),
            r(39, 2.5),
            r(40, 1.0),
        ],
        vec![
            t(0, "CIRCLE"),
            r(10, 0.0),
            r(20, 0.0),
            r(30, 5.0),
            r(39, 2.5),
            r(40, 1.0),
            r(230, -1.0),
        ],
        vec![
            t(0, "LINE"),
            r(10, 0.0),
            r(20, 0.0),
            r(30, 7.0),
            r(11, 1.0),
            r(21, 1.0),
            r(31, 7.0),
            r(39, 1.0),
        ],
        {
            let mut v = lw(&[(0.0, 0.0, 0.0), (1.0, 0.0, 0.0)], false);
            v.extend([r(38, 3.0), r(39, 0.25)]);
            v
        },
    ])));
    assert_eq!(
        (d.entities[0].elevation, d.entities[0].thickness),
        (5.0, 2.5)
    );
    // Down: the plane is at world z = -5 and the thickness extrudes down.
    assert_eq!(
        (d.entities[1].elevation, d.entities[1].thickness),
        (-5.0, -2.5)
    );
    assert_eq!(
        (d.entities[2].elevation, d.entities[2].thickness),
        (7.0, 1.0)
    );
    assert_eq!(
        (d.entities[3].elevation, d.entities[3].thickness),
        (3.0, 0.25)
    );
    // None given: zero.
    let d = ok(&ents(line_ent((0.0, 0.0), (1.0, 0.0))));
    assert_eq!(
        (d.entities[0].elevation, d.entities[0].thickness),
        (0.0, 0.0)
    );
}

#[test]
fn a_tilted_extrusion_or_a_sloped_line_is_returned_raw_with_the_reason() {
    let d = ok(&ents(cat(vec![
        vec![
            t(0, "CIRCLE"),
            r(10, 0.0),
            r(20, 0.0),
            r(40, 1.0),
            r(210, 0.0),
            r(220, 1.0),
            r(230, 0.0),
        ],
        vec![
            t(0, "LINE"),
            r(10, 0.0),
            r(20, 0.0),
            r(30, 0.0),
            r(11, 1.0),
            r(21, 1.0),
            r(31, 2.0),
        ],
        line_ent((0.0, 0.0), (1.0, 1.0)),
    ])));
    assert_eq!(d.entities.len(), 1);
    assert_eq!(d.skipped.len(), 2);
    assert_eq!(
        d.skipped[0].reason,
        SkipReason::OutOfPlane {
            normal: [0.0, 1.0, 0.0]
        }
    );
    assert_eq!(d.skipped[1].reason, SkipReason::Sloped);
    // The raw groups are all there, from the `0 KIND` group on.
    assert_eq!(d.skipped[0].groups.len(), 7);
    assert_eq!(d.skipped[0].groups[0].code, 0);
}

#[test]
fn other_entities_are_returned_raw_never_dropped() {
    let d = ok(&ents(cat(vec![
        vec![
            t(0, "TEXT"),
            t(8, "N"),
            r(10, 1.0),
            r(20, 2.0),
            r(40, 3.0),
            t(1, "Hello"),
            i(67, 1),
        ],
        vec![t(0, "HATCH"), t(8, "H"), t(2, "SOLID")],
        line_ent((0.0, 0.0), (1.0, 0.0)),
    ])));
    assert_eq!(d.entities.len(), 1);
    assert_eq!(d.skipped.len(), 2);
    assert_eq!(d.skipped[0].kind.0, b"TEXT");
    assert_eq!(d.skipped[0].reason, SkipReason::NotCurve);
    assert!(d.skipped[0].paper_space);
    assert!(!d.skipped[1].paper_space);
    assert!(d.skipped[0].groups.iter().any(|g| g.code == 1));
}

// ------------------------------------------------------------------------------------
// POLYLINE.

fn vertex(x: f64, y: f64, b: f64) -> Vec<G> {
    let mut v = vec![t(0, "VERTEX"), t(8, "0"), r(10, x), r(20, y), r(30, 0.0)];
    if b != 0.0 {
        v.push(r(42, b));
    }
    v
}

#[test]
fn polyline_vertices_with_bulges_are_the_same_path_as_a_lwpolyline() {
    let pts = [
        (0.0, 0.0, 0.5),
        (4.0, 0.0, -2.0),
        (4.0, 3.0, 0.0),
        (0.0, 3.0, 1.0),
    ];
    let mut v = vec![
        t(0, "POLYLINE"),
        t(8, "0"),
        i(66, 1),
        r(10, 0.0),
        r(20, 0.0),
        r(30, 4.0),
        i(70, 1),
    ];
    for &(x, y, b) in &pts {
        v.extend(vertex(x, y, b));
    }
    v.push(t(0, "SEQEND"));
    let d = ok(&ents(cat(vec![v, lw(&pts, true)])));
    assert_eq!(d.entities[0].geometry, d.entities[1].geometry);
    assert_eq!(d.entities[0].elevation, 4.0);
}

#[test]
fn a_polyline_without_seqend_and_meshes_and_3d_cases() {
    let mut v = vec![t(0, "POLYLINE"), i(66, 1)];
    v.extend(vertex(0.0, 0.0, 0.0));
    let e = run(&ents(v)).unwrap_err();
    assert_eq!(e.cause, DxfCause::Malformed(Malformed::MissingSeqend));
    // A polygon mesh and a fitted polyline are returned raw with their vertices.
    let mut v = vec![t(0, "POLYLINE"), i(66, 1), i(70, 16)];
    v.extend(vertex(0.0, 0.0, 0.0));
    v.extend(vertex(1.0, 0.0, 0.0));
    v.push(t(0, "SEQEND"));
    let d = ok(&ents(v));
    assert_eq!(d.skipped[0].reason, SkipReason::PolylineKind);
    assert_eq!(
        d.skipped[0].groups.iter().filter(|g| g.code == 0).count(),
        4
    );
    // A 3-D polyline at one height is a path at that height; sloped is raw.
    let three = |zs: [f64; 3]| {
        let mut v = vec![t(0, "POLYLINE"), i(66, 1), i(70, 8)];
        for (k, z) in zs.iter().enumerate() {
            v.extend([
                t(0, "VERTEX"),
                r(10, k as f64),
                r(20, 0.0),
                r(30, *z),
                i(70, 32),
            ]);
        }
        v.push(t(0, "SEQEND"));
        v
    };
    let d = ok(&ents(cat(vec![
        three([2.0, 2.0, 2.0]),
        three([0.0, 1.0, 2.0]),
    ])));
    assert_eq!(d.entities[0].elevation, 2.0);
    assert_eq!(d.skipped[0].reason, SkipReason::Sloped);
}

// ------------------------------------------------------------------------------------
// ELLIPSE, SPLINE.

fn ell(c: (f64, f64), m: (f64, f64), ratio: f64, a0: f64, a1: f64, extra: Vec<G>) -> Vec<G> {
    let mut v = vec![
        t(0, "ELLIPSE"),
        r(10, c.0),
        r(20, c.1),
        r(30, 0.0),
        r(11, m.0),
        r(21, m.1),
        r(31, 0.0),
        r(40, ratio),
        r(41, a0),
        r(42, a1),
    ];
    v.extend(extra);
    v
}

#[test]
fn an_ellipse_is_an_ellipse_arc_as_given_and_down_runs_the_other_way() {
    let d = ok(&ents(cat(vec![
        ell((1.0, 2.0), (3.0, 4.0), 0.5, 0.0, TAU, vec![]),
        ell((1.0, 2.0), (3.0, 4.0), 0.5, 0.25, 1.75, vec![]),
        ell(
            (1.0, 2.0),
            (3.0, 4.0),
            0.5,
            0.25,
            1.75,
            vec![r(210, 0.0), r(220, 0.0), r(230, -1.0)],
        ),
    ])));
    let Geometry::Ellipse(full) = &d.entities[0].geometry else {
        panic!()
    };
    assert_eq!(full.sweep(), TAU);
    // The major axis point is the centre plus the vector, exactly.
    assert_eq!(full.start_point(), p(4.0, 6.0));
    assert_eq!(full.ratio(), 0.5);
    let (Geometry::Ellipse(up), Geometry::Ellipse(dn)) =
        (&d.entities[1].geometry, &d.entities[2].geometry)
    else {
        panic!()
    };
    // About a normal that points down, the written parameter t is the point
    // `centre + major cos t - ratio perp(major) sin t`.
    for k in 0..=20 {
        let tt = 0.25 + 1.5 * f64::from(k) / 20.0;
        let (s, c) = fmath::sin_cos(tt);
        // Point on the written curve: major cos t + ratio * (-perp(major)) sin t.
        let (mx, my) = (3.0, 4.0);
        let (px, py) = (-my, mx);
        let x = 1.0 + mx * c - 0.5 * px * s;
        let y = 2.0 + my * c - 0.5 * py * s;
        // It lies on the arc `dn`: its image at parameter -t.
        let q = dn.point(-tt);
        assert!((q.x - x).abs() < 1e-14 && (q.y - y).abs() < 1e-14);
        assert!(dn.residual(Point2::new(x, y)).abs() < 1e-13);
    }
    assert_eq!(up.sweep(), 1.5);
    assert!((dn.sweep() - 1.5).abs() < 1e-15);
    assert!(matches!(d.entities[2].normal, Normal::Down));
}

#[test]
fn a_bad_ellipse_is_a_typed_refusal() {
    for (m, ratio, a0, a1) in [
        ((0.0, 0.0), 0.5, 0.0, 1.0),
        ((1.0, 0.0), 2.0, 0.0, 1.0),
        ((1.0, 0.0), 0.5, 1.0, 1.0),
    ] {
        let e = run(&ents(ell((0.0, 0.0), m, ratio, a0, a1, vec![]))).unwrap_err();
        assert!(
            matches!(e.cause, DxfCause::Malformed(Malformed::Ellipse(_))),
            "{e}"
        );
    }
}

fn spline_ctrl(degree: i64, knots: &[f64], pts: &[(f64, f64)], weights: &[f64]) -> Vec<G> {
    let mut v = vec![
        t(0, "SPLINE"),
        t(8, "0"),
        i(70, if weights.is_empty() { 8 } else { 12 }),
        i(71, degree),
        i(72, knots.len() as i64),
        i(73, pts.len() as i64),
        i(74, 0),
    ];
    v.extend(knots.iter().map(|&k| r(40, k)));
    v.extend(weights.iter().map(|&w| r(41, w)));
    for &(x, y) in pts {
        v.extend([r(10, x), r(20, y), r(30, 0.0)]);
    }
    v
}

#[test]
fn a_spline_keeps_its_control_points_knots_and_weights_as_given() {
    let knots = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    let pts = [(0.0, 0.0), (1.0, 1.0), (2.0, 0.0)];
    let d = ok(&ents(cat(vec![
        spline_ctrl(2, &knots, &pts, &[]),
        spline_ctrl(2, &knots, &pts, &[1.0, 0.5, 1.0]),
    ])));
    let Geometry::Spline(s) = &d.entities[0].geometry else {
        panic!()
    };
    assert_eq!(s.source, SplineSource::Control);
    assert_eq!(s.curve.knots(), &knots);
    assert_eq!(s.curve.points(), &[[0.0, 0.0], [1.0, 1.0], [2.0, 0.0]]);
    assert!(s.curve.weights().is_none());
    // The Bezier parabola at 1/2 is (1, 1/2).
    assert_eq!(s.curve.point(0.5, Approach::Below).unwrap(), [1.0, 0.5]);
    let Geometry::Spline(w) = &d.entities[1].geometry else {
        panic!()
    };
    assert_eq!(w.curve.weights().unwrap(), &[1.0, 0.5, 1.0]);
    // A rational quadratic with weight 1/2 in the middle is a circle arc: (1, 1/2)->... x^2 form.
    let m = w.curve.point(0.5, Approach::Below).unwrap();
    assert!(
        (m[0] - 1.0).abs() < 1e-15 && (m[1] - 1.0 / 3.0).abs() < 1e-15,
        "{m:?}"
    );
}

#[test]
fn a_spline_of_fit_points_is_the_interpolation_and_flagged() {
    let fit = [(0.0, 0.0), (1.0, 2.0), (3.0, 3.0), (4.0, 0.5), (6.0, 1.0)];
    let mut v = vec![
        t(0, "SPLINE"),
        i(70, 8),
        i(71, 3),
        i(72, 0),
        i(73, 0),
        i(74, fit.len() as i64),
    ];
    for &(x, y) in &fit {
        v.extend([r(11, x), r(21, y), r(31, 0.0)]);
    }
    let d = ok(&ents(v));
    let Geometry::Spline(s) = &d.entities[0].geometry else {
        panic!()
    };
    assert_eq!(s.source, SplineSource::FitPoints);
    assert_eq!(s.fit_points.len(), 5);
    let pts: Vec<[f64; 2]> = fit.iter().map(|&(x, y)| [x, y]).collect();
    let tt = parameters(&pts, Param::ChordLength).unwrap();
    for (k, u) in tt.iter().enumerate() {
        let q = s.curve.point(*u, Approach::Below).unwrap();
        assert!(
            (q[0] - pts[k][0]).abs() < 1e-12 && (q[1] - pts[k][1]).abs() < 1e-12,
            "fit point {k}"
        );
    }
    // Two fit points make a line (the degree is capped at the points less one).
    let two = vec![
        t(0, "SPLINE"),
        i(70, 8),
        i(71, 3),
        r(11, 0.0),
        r(21, 0.0),
        r(11, 2.0),
        r(21, 2.0),
    ];
    let d = ok(&ents(two));
    let Geometry::Spline(s) = &d.entities[0].geometry else {
        panic!()
    };
    let m = s.curve.point(0.5, Approach::Below).unwrap();
    assert!((m[0] - 1.0).abs() < 1e-14 && (m[1] - 1.0).abs() < 1e-14);
}

#[test]
fn spline_faults_and_unsupported_kinds_are_typed() {
    // Wrong number of knots for the points.
    let e = run(&ents(spline_ctrl(
        2,
        &[0.0, 0.0, 1.0, 1.0],
        &[(0.0, 0.0), (1.0, 1.0), (2.0, 0.0)],
        &[],
    )))
    .unwrap_err();
    assert!(
        matches!(e.cause, DxfCause::Malformed(Malformed::Spline(_))),
        "{e}"
    );
    // Periodic: raw.
    let mut v = spline_ctrl(
        2,
        &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        &[(0.0, 0.0), (1.0, 1.0), (2.0, 0.0)],
        &[],
    );
    v[2] = i(70, 2);
    let d = ok(&ents(v));
    assert_eq!(d.skipped[0].reason, SkipReason::SplineKind);
}

// ------------------------------------------------------------------------------------
// Units, header, names.

#[test]
fn the_whole_insunits_table_converts_by_its_exact_rationals() {
    // Metres per unit as exact rationals (numerator, denominator).
    let table: [(i64, f64, f64); 24] = [
        (1, 254.0, 10000.0),
        (2, 3048.0, 10000.0),
        (3, 1609344.0, 1000.0),
        (4, 1.0, 1000.0),
        (5, 1.0, 100.0),
        (6, 1.0, 1.0),
        (7, 1000.0, 1.0),
        (8, 254.0, 1.0e10),
        (9, 254.0, 1.0e7),
        (10, 9144.0, 10000.0),
        (11, 1.0, 1.0e10),
        (12, 1.0, 1.0e9),
        (13, 1.0, 1.0e6),
        (14, 1.0, 10.0),
        (15, 10.0, 1.0),
        (16, 100.0, 1.0),
        (17, 1.0e9, 1.0),
        (18, 149597870700.0, 1.0),
        (19, 9460730472580800.0, 1.0),
        (20, 0.0, 1.0), // parsec: checked separately
        (21, 1200.0, 3937.0),
        (22, 100.0, 3937.0),
        (23, 3600.0, 3937.0),
        (24, 6336000.0, 3937.0),
    ];
    for (code, n, dnm) in table {
        let d = ok(&file(vec![t(9, "$INSUNITS"), i(70, code)], vec![], vec![]));
        let Units::Known {
            code: c,
            metres_per_unit,
        } = d.units
        else {
            panic!("{code}: {:?}", d.units)
        };
        assert_eq!(i64::from(c), code);
        if code == 20 {
            // One parsec is 648000/pi astronomical units.
            let want = 149597870700.0 * 648000.0 / core::f64::consts::PI;
            assert!((metres_per_unit - want).abs() <= 1e-12 * want);
        } else {
            assert_eq!(metres_per_unit, n / dnm, "code {code}");
        }
        assert!(d.units.name().is_some());
    }
    // Conversions: 1 inch is 25.4 mm, 1 foot is 12 inches.
    // (Each is a quotient of two doubles that are themselves rounded: within 4 ulp.)
    let near = |a: Option<f64>, b: f64| (a.unwrap() - b).abs() <= 4.0 * f64::EPSILON * b;
    assert!(near(Units::from_code(1).as_millimetres(), 25.4));
    assert!(near(
        Units::from_code(2).factor_to(&Units::from_code(1)),
        12.0
    ));
    assert!(near(
        Units::from_code(6).factor_to(&Units::from_code(4)),
        1000.0
    ));
    assert!(near(
        Units::from_code(3).factor_to(&Units::from_code(2)),
        5280.0
    ));
    // The US survey foot is 1200/3937 m, a little over the international foot.
    assert!(near(
        Units::from_code(21).factor_to(&Units::from_code(2)),
        1200.0 / 3937.0 / 0.3048
    ));
}

#[test]
fn units_are_never_invented() {
    let d = ok(&ents(vec![]));
    assert_eq!(d.units, Units::Unitless);
    let d = ok(&file(vec![t(9, "$INSUNITS"), i(70, 0)], vec![], vec![]));
    assert_eq!(d.units, Units::Unitless);
    for code in [25, 99, -1] {
        let d = ok(&file(vec![t(9, "$INSUNITS"), i(70, code)], vec![], vec![]));
        assert_eq!(d.units, Units::Unknown { code });
        assert_eq!(d.units.as_millimetres(), None);
        assert_eq!(d.units.metres_per_unit(), None);
    }
    assert_eq!(Units::Unitless.as_millimetres(), Some(1.0));
    assert_eq!(Units::Unitless.factor_to(&Units::from_code(4)), None);
}

#[test]
fn names_are_bytes_decoded_on_request_by_the_code_page() {
    let mut f = ascii(&file(
        vec![
            t(9, "$ACADVER"),
            t(1, "AC1015"),
            t(9, "$DWGCODEPAGE"),
            t(3, "ANSI_1252"),
        ],
        vec![],
        vec![
            t(0, "LINE"),
            t(8, "XX"),
            r(10, 0.0),
            r(20, 0.0),
            r(11, 1.0),
            r(21, 0.0),
        ],
    ));
    // "Fa\xE7ade" in Windows 1252.
    let at = f.windows(2).position(|w| w == b"XX").unwrap();
    f.splice(at..at + 2, b"Fa\xE7ade".iter().copied());
    let d = read(&f, &mut Budget::unlimited(), &Stop::new()).unwrap();
    let name = d.layer(d.entities[0].layer).unwrap();
    assert_eq!(name.0, b"Fa\xE7ade");
    assert_eq!(d.decode(name).unwrap(), "Façade");
    // From R2007 the text is UTF-8, whatever the code page says.
    let h = [
        t(9, "$ACADVER"),
        t(1, "AC1021"),
        t(9, "$DWGCODEPAGE"),
        t(3, "ANSI_1252"),
    ];
    let mut f2 = ascii(&file(
        h.to_vec(),
        vec![],
        vec![
            t(0, "LINE"),
            t(8, "ZZ"),
            r(10, 0.0),
            r(20, 0.0),
            r(11, 1.0),
            r(21, 0.0),
        ],
    ));
    let at = f2.windows(2).position(|w| w == b"ZZ").unwrap();
    f2.splice(at..at + 2, "Façade".bytes());
    let d = read(&f2, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert_eq!(
        d.decode(d.layer(d.entities[0].layer).unwrap()).unwrap(),
        "Façade"
    );
    // The escape the format uses for what a code page lacks.
    let d = ok(&ents(vec![
        t(0, "LINE"),
        t(8, "A\\U+00E9B"),
        r(10, 0.0),
        r(20, 0.0),
        r(11, 1.0),
        r(21, 0.0),
    ]));
    assert_eq!(
        d.decode(d.layer(d.entities[0].layer).unwrap()).unwrap(),
        "AéB"
    );
    // No code page: ASCII only, and an unknown code page is said, not guessed.
    let d = ok(&ents(vec![
        t(0, "LINE"),
        t(8, "plain"),
        r(10, 0.0),
        r(20, 0.0),
        r(11, 1.0),
        r(21, 0.0),
    ]));
    assert_eq!(
        d.decode(d.layer(d.entities[0].layer).unwrap()).unwrap(),
        "plain"
    );
    let d = ok(&file(
        vec![t(9, "$DWGCODEPAGE"), t(3, "ANSI_932")],
        vec![],
        vec![],
    ));
    assert!(d.encoding().is_err());
}

// ------------------------------------------------------------------------------------
// Blocks and inserts.

fn block(name: &str, base: (f64, f64), body: Vec<G>) -> Vec<G> {
    let mut v = vec![
        t(0, "BLOCK"),
        t(8, "0"),
        t(2, name),
        i(70, 0),
        r(10, base.0),
        r(20, base.1),
        r(30, 0.0),
        t(3, name),
    ];
    v.extend(body);
    v.push(t(0, "ENDBLK"));
    v
}

fn insert(name: &str, at: (f64, f64), sx: f64, sy: f64, rot: f64, extra: Vec<G>) -> Vec<G> {
    let mut v = vec![
        t(0, "INSERT"),
        t(8, "0"),
        t(2, name),
        r(10, at.0),
        r(20, at.1),
        r(30, 0.0),
        r(41, sx),
        r(42, sy),
        r(43, 1.0),
        r(50, rot),
    ];
    v.extend(extra);
    v
}

fn expand(d: &Drawing) -> scx_dxf::Expanded {
    d.expand(&mut Budget::unlimited(), &Stop::new()).unwrap()
}

fn one_seg(e: &Entity) -> Segment {
    match &e.geometry {
        Geometry::Segment(s) => *s,
        g => panic!("{g:?}"),
    }
}

#[test]
fn an_insert_applies_scale_then_rotation_about_the_base_point_exactly() {
    // The block's line (1,0)-(3,0) with base (1,0); scale 2, a quarter turn, at (10, 20).
    let d = ok(&file(
        vec![],
        block("B", (1.0, 0.0), line_ent((1.0, 0.0), (3.0, 0.0))),
        insert("B", (10.0, 20.0), 2.0, 2.0, 90.0, vec![]),
    ));
    assert!(matches!(d.entities[0].geometry, Geometry::Insert(_)));
    let x = expand(&d);
    assert!(x.refused.is_empty());
    // p -> R S (p - base) + at: (1,0) -> (10, 20); (3,0) -> S gives (4,0), R(90) gives (0,4).
    assert_eq!(
        one_seg(&x.entities[0]),
        Segment::line(p(10.0, 20.0), p(10.0, 24.0))
    );
}

#[test]
fn nested_inserts_compose_exactly_with_quarter_turns_and_dyadic_scales() {
    // inner: a line (1,0)-(2,0); mid: inserts inner at (1,0) turned 90, scale 0.5;
    // the model inserts mid at (100,0), scale 4, turned 180.
    let blocks = cat(vec![
        block("INNER", (0.0, 0.0), line_ent((1.0, 0.0), (2.0, 0.0))),
        block(
            "MID",
            (0.0, 0.0),
            insert("INNER", (1.0, 0.0), 0.5, 0.5, 90.0, vec![]),
        ),
    ]);
    let d = ok(&file(
        vec![],
        blocks,
        insert("MID", (100.0, 0.0), 4.0, 4.0, 180.0, vec![]),
    ));
    let x = expand(&d);
    // inner->mid: (1,0)->(0.5,0)->turn 90 (0,0.5)->+(1,0): (1, 0.5); (2,0)->(1,0)->(0,1)->(1,1).
    // mid->world: scale 4: (4, 2),(4,4); turn 180: (-4,-2),(-4,-4); at (100,0): (96,-2),(96,-4).
    assert_eq!(
        one_seg(&x.entities[0]),
        Segment::line(p(96.0, -2.0), p(96.0, -4.0))
    );
    // Lengths scale by the product of the scales: 1 * 0.5 * 4.
    let l = one_seg(&x.entities[0]);
    assert_eq!((l.end().y - l.start().y).abs(), 2.0);
}

#[test]
fn a_similarity_keeps_arcs_and_circles_and_a_mirror_reverses_their_sense() {
    let body = cat(vec![
        vec![t(0, "CIRCLE"), r(10, 1.0), r(20, 0.0), r(40, 2.0)],
        vec![
            t(0, "ARC"),
            r(10, 0.0),
            r(20, 0.0),
            r(40, 1.0),
            r(50, 0.0),
            r(51, 90.0),
        ],
    ]);
    let blocks = block("B", (0.0, 0.0), body);
    let d = ok(&file(
        vec![],
        blocks.clone(),
        insert("B", (5.0, 0.0), 3.0, 3.0, 90.0, vec![]),
    ));
    let x = expand(&d);
    assert_eq!(
        one_seg(&x.entities[0]),
        Segment::circle(p(5.0, 3.0), 6.0, Sense::Forward)
    );
    assert_eq!(
        one_seg(&x.entities[1]),
        Segment::arc(p(5.0, 0.0), p(5.0, 3.0), p(2.0, 0.0), Sense::Forward)
    );
    // Scale -1 in x only mirrors: the arc runs the other way, the circle's radius is kept.
    let d = ok(&file(
        vec![],
        blocks,
        insert("B", (0.0, 0.0), -1.0, 1.0, 0.0, vec![]),
    ));
    let x = expand(&d);
    assert_eq!(
        one_seg(&x.entities[0]),
        Segment::circle(p(-1.0, 0.0), 2.0, Sense::Reversed)
    );
    assert_eq!(
        one_seg(&x.entities[1]),
        Segment::arc(p(0.0, 0.0), p(-1.0, 0.0), p(0.0, 1.0), Sense::Reversed)
    );
}

#[test]
fn unequal_scales_make_ellipses_that_pass_through_the_image_points() {
    let blocks = block(
        "B",
        (0.0, 0.0),
        cat(vec![
            vec![t(0, "CIRCLE"), r(10, 1.0), r(20, 2.0), r(40, 1.0)],
            vec![
                t(0, "ARC"),
                r(10, 0.0),
                r(20, 0.0),
                r(40, 2.0),
                r(50, 0.0),
                r(51, 90.0),
            ],
        ]),
    );
    for rot in [0.0, 90.0, 30.0] {
        let d = ok(&file(
            vec![],
            blocks.clone(),
            insert("B", (3.0, 1.0), 2.0, 1.0, rot, vec![]),
        ));
        let x = expand(&d);
        let Geometry::Ellipse(e) = &x.entities[0].geometry else {
            panic!()
        };
        // The circle's image: centre moves, the major axis is 2 (the x scale) long and the
        // ratio is 1/2, exactly at quarter turns.
        let (s, c) = fmath::sincosd(rot);
        let centre = p(3.0 + c * 2.0 - s * 2.0, 1.0 + s * 2.0 + c * 2.0);
        assert!((e.centre().x - centre.x).abs() < 1e-14 && (e.centre().y - centre.y).abs() < 1e-14);
        assert!((e.ratio() - 0.5).abs() < 1e-15);
        // Every point of the source circle maps onto the image ellipse.
        for k in 0..16 {
            let a = TAU * f64::from(k) / 16.0;
            let (sa, ca) = fmath::sin_cos(a);
            let (px, py) = (1.0 + ca, 2.0 + sa);
            let q = (3.0 + c * 2.0 * px - s * py, 1.0 + s * 2.0 * px + c * py);
            assert!(e.residual(p(q.0, q.1)).abs() < 1e-13, "rot {rot} k {k}");
        }
        if rot == 0.0 || rot == 90.0 {
            assert_eq!(e.ratio(), 0.5);
            assert_eq!(e.sweep(), TAU);
        }
        // The arc's ends are the images of its ends.
        let Geometry::Ellipse(a) = &x.entities[1].geometry else {
            panic!()
        };
        let end = |px: f64, py: f64| p(3.0 + c * 2.0 * px - s * py, 1.0 + s * 2.0 * px + c * py);
        let (sp, ep) = (a.start_point(), a.end_point());
        let (w0, w1) = (end(2.0, 0.0), end(0.0, 2.0));
        assert!(
            (sp.x - w0.x).abs() < 1e-13 && (sp.y - w0.y).abs() < 1e-13,
            "rot {rot}"
        );
        assert!(
            (ep.x - w1.x).abs() < 1e-13 && (ep.y - w1.y).abs() < 1e-13,
            "rot {rot}"
        );
        assert!((a.sweep() - TAU / 4.0).abs() < 1e-13);
    }
    // Mirroring unequal scales (-2, 1) still makes the same set of points.
    let d = ok(&file(
        vec![],
        blocks,
        insert("B", (0.0, 0.0), -2.0, 1.0, 0.0, vec![]),
    ));
    let x = expand(&d);
    let Geometry::Ellipse(a) = &x.entities[1].geometry else {
        panic!()
    };
    let (sp, ep) = (a.start_point(), a.end_point());
    // The mirror turns the arc round: counter-clockwise it runs from the image of the
    // source's end to the image of its start.
    assert!(sp.x.abs() < 1e-13 && (sp.y - 2.0).abs() < 1e-13, "{sp:?}");
    assert!((ep.x + 4.0).abs() < 1e-13 && ep.y.abs() < 1e-13, "{ep:?}");
}

#[test]
fn arrays_place_each_cell_along_the_rotated_axes() {
    let d = ok(&file(
        vec![],
        block("B", (0.0, 0.0), line_ent((0.0, 0.0), (1.0, 0.0))),
        insert(
            "B",
            (0.0, 0.0),
            1.0,
            1.0,
            90.0,
            vec![i(70, 3), i(71, 2), r(44, 10.0), r(45, 5.0)],
        ),
    ));
    let x = expand(&d);
    assert_eq!(x.entities.len(), 6);
    // Quarter turn: the columns run up y, the rows along -x; each line points up y.
    let want = [
        (0.0, 0.0),
        (0.0, 10.0),
        (0.0, 20.0),
        (-5.0, 0.0),
        (-5.0, 10.0),
        (-5.0, 20.0),
    ];
    for (e, w) in x.entities.iter().zip(want) {
        assert_eq!(one_seg(e), Segment::line(p(w.0, w.1), p(w.0, w.1 + 1.0)));
    }
}

/// A block's arc is as large as its insert makes it: a gap of 0.0004 in the block is 0.0008 in an
/// insert at twice its size, and 0.004 at ten times.
#[test]
fn a_nearly_whole_arc_in_a_block_is_closed_at_its_inserts_scale() {
    let turn = 360.0 - 2.0 * fmath::asin(0.000_4 / 20.0).to_degrees();
    let body = vec![
        t(0, "ARC"),
        t(8, "0"),
        r(10, 1.0),
        r(20, 0.0),
        r(40, 10.0),
        r(50, 0.0),
        r(51, turn),
    ];
    for (sx, sy, closes) in [(2.0, 2.0, true), (-2.0, 2.0, true), (10.0, 10.0, false)] {
        let ins = insert("B", (100.0, 0.0), sx, sy, 0.0, vec![]);
        let d = ok(&file(vec![], block("B", (0.0, 0.0), body.clone()), ins));
        let mut e = expand(&d).entities.remove(0);
        let closed = closed(&mut e, 1.0);
        assert_eq!(closed.is_some(), closes, "{sx} by {sy}: {closed:?}");
        if let Some(closed) = closed {
            assert!((closed.gap - 0.000_8).abs() < 1e-12, "{closed:?}");
            let Segment::Circle { centre, radius, .. } = one_seg(&e) else {
                panic!("{e:?}")
            };
            assert_eq!((centre, radius), (p(100.0 + sx, 0.0), 20.0));
        }
    }
    // Under unequal scales it is an ellipse arc. Its chord in the block, 0.0004 long, leans from the
    // y axis by half the angle left out, whose sine is 0.00002; the scales stretch its two parts.
    for (sx, sy, closes) in [
        (1.0_f64, 2.0, true),
        (-1.0, 2.0, true),
        (10.0, 2.0, true),
        (1.0, 10.0, false),
    ] {
        let lean = 0.000_02_f64;
        let gap = 0.000_4 * fmath::hypot(sx * lean, sy * (1.0 - lean * lean).sqrt());
        let ins = insert("B", (0.0, 0.0), sx, sy, 0.0, vec![]);
        let d = ok(&file(vec![], block("B", (0.0, 0.0), body.clone()), ins));
        let mut e = expand(&d).entities.remove(0);
        let read = e.geometry.clone();
        let Geometry::Ellipse(open) = &read else {
            panic!("{e:?}")
        };
        let ends = [open.start_point(), open.end_point()];
        assert!((ends[0].distance(ends[1]) - gap).abs() < 1e-12);
        let Some(c) = closed(&mut e, 1.0) else {
            assert!(!closes, "{sx} by {sy}");
            assert_eq!(e.geometry, read);
            continue;
        };
        assert!(closes, "{sx} by {sy}: {c:?}");
        assert!((c.gap - gap).abs() < 1e-12, "{c:?}");
        assert_eq!(c.ends, ends);
        let Geometry::Ellipse(whole) = &e.geometry else {
            panic!("{e:?}")
        };
        assert_eq!(whole.sweep(), TAU);
        assert_eq!(
            (whole.centre(), whole.major()),
            (open.centre(), open.major())
        );
    }
}

#[test]
fn a_scaled_arc_closes_the_same_gap_before_and_after_expansion() {
    for (radius, scale) in [(10.0, 1.0), (1e308, 1e-307)] {
        let arc = plain_arc(radius, 0.0, 359.999);
        let mut direct = ok(&ents(arc.clone())).entities.remove(0);
        let ins = insert("B", (0.0, 0.0), scale, scale, 0.0, vec![]);
        let d = ok(&file(vec![], block("B", (0.0, 0.0), arc), ins));
        let mut placed = expand(&d).entities.remove(0);
        let placed_gap = closed(&mut placed, 1.0).unwrap().gap;
        let direct_gap = closed(&mut direct, scale).unwrap().gap;
        assert!((placed_gap - 0.000_174_532_925_2).abs() < 1e-13);
        assert!((direct_gap - placed_gap).abs() < 1e-13);
    }
}

/// Even if the ends round to one point, a bad angle is not a lost gap.
#[test]
fn a_scaled_arc_with_a_nonfinite_angle_is_left_alone() {
    let arc = tenth_open((1e15, 1e15), 0.0, 1.0);
    let good = &ok(&ents(arc)).entities[0];
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        let mut e = good.clone();
        e.open_turn.as_mut().unwrap().left_out = bad;
        assert_eq!(e.close_circle(1.0), None);
        // Compare the angle by its bits, as NaN does not equal itself.
        let turn = e.open_turn.as_mut().unwrap();
        assert_eq!(turn.left_out.to_bits(), bad.to_bits());
        turn.left_out = good.open_turn.unwrap().left_out;
        assert_eq!(&e, good);
    }
}

#[test]
fn a_scaled_arc_with_a_nonfinite_angle_is_refused_on_expansion() {
    let arc = plain_arc(10.0, 0.0, 359.999);
    let mut d = ok(&ents(cat(vec![arc.clone(), arc])));
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        d.entities[0].open_turn.as_mut().unwrap().left_out = bad;
        let x = expand(&d);
        assert_eq!(x.refused.len(), 1);
        assert_eq!(x.refused[0].cause, RefusalCause::NotFinite);
        assert_eq!(x.refused[0].line, d.entities[0].line);
        assert_eq!(x.entities, d.entities[1..]);
    }
}

/// The gap of an open arc is the file's, times the scale of its inserts, wherever they put it.
#[test]
fn an_open_arc_far_away_keeps_its_gap_through_nested_inserts() {
    let nested = |centre: (f64, f64), at: (f64, f64), inner: f64, outer: f64| {
        // Mirrored, inside an insert turned a quarter.
        let blocks = cat(vec![
            block("A", (0.0, 0.0), tenth_open(centre, 0.0, 1.0)),
            block(
                "B",
                (0.0, 0.0),
                insert("A", (0.0, 0.0), -inner, inner, 0.0, vec![]),
            ),
        ]);
        let ins = insert("B", at, outer, outer, 90.0, vec![]);
        let x = expand(&ok(&file(vec![], blocks, ins)));
        assert!(x.refused.is_empty(), "{:?}", x.refused);
        x.entities.into_iter().next().unwrap()
    };
    // (x, y) goes to (-x, y), then to (-y, -x).
    let far = p(-1e15, -1e15);
    for (centre, at) in [
        ((1e15, 1e15), (0.0, 0.0)),
        // Its ends are apart in the block, and one point where the insert puts them.
        ((0.0, 0.0), (-1e15, -1e15)),
    ] {
        let mut e = nested(centre, at, 2.0, 0.5);
        assert!(e.open_turn.is_some());
        let s = one_seg(&e);
        assert_eq!(s.start(), s.end());
        let got = e.close_circle(1.0);
        let Some(TurnEnds::Lost(l)) = got else {
            panic!("{got:?}")
        };
        assert!((l.gap - tenth_gap()).abs() < 1e-12, "{l:?}");
        assert_eq!(one_seg(&e), s);
        // The same at a hundredth, by the import's scale.
        assert!(closed(&mut e, 0.01).is_some());
        assert_eq!(one_seg(&e), Segment::circle(far, 10.0, Sense::Reversed));
    }
    // And by the inserts' scale: a quarter and a sixteenth, a gap of 0.00027.
    let mut e = nested((0.0, 0.0), (-1e15, -1e15), 0.25, 0.0625);
    let c = closed(&mut e, 1.0).unwrap();
    assert!((c.gap - tenth_gap() / 64.0).abs() < 1e-14, "{c:?}");
    assert_eq!(one_seg(&e), Segment::circle(far, 0.15625, Sense::Reversed));
}

/// Under unequal scales an open arc is an ellipse arc as open as it was written, also where its
/// ends round to one point in the block. The block's base point is the arc's centre, so the image
/// lies at the origin.
#[test]
fn an_open_arc_far_away_is_an_open_ellipse_arc_under_unequal_scales() {
    let turn = 359.9_f64.to_radians();
    for (normal, sx) in [(1.0, 1.0), (1.0, -1.0), (-1.0, 1.0), (-1.0, -1.0)] {
        for at in [0.0, 1e15] {
            let arc = tenth_open((normal * at, at), 30.0, normal);
            let ins = insert("B", (0.0, 0.0), sx, 2.0, 0.0, vec![]);
            let x = expand(&ok(&file(vec![], block("B", (at, at), arc), ins)));
            let e = &x.entities[0];
            let Geometry::Ellipse(ellipse) = &e.geometry else {
                panic!("{x:?}")
            };
            assert!((ellipse.sweep() - turn).abs() < 1e-12, "{ellipse:?}");
            // Its gap, 0.0175 by up to twice that, is no mistake, and is one at a hundredth.
            assert_eq!(e.clone().close_circle(1.0), None);
            assert!(closed(&mut e.clone(), 0.01).is_some());
            // The arc's ends at 30 and 29.9 degrees; an ellipse arc runs counter-clockwise, so a
            // mirror changes the two over.
            let side = normal * sx;
            let end = |deg: f64| {
                let (s, c) = fmath::sincosd(deg);
                p(side * 10.0 * c, 20.0 * s)
            };
            let mut want = [end(30.0), end(389.9)];
            if side < 0.0 {
                want.reverse();
            }
            let s = ellipse.start();
            for (t, want) in [s, s + ellipse.sweep()].into_iter().zip(want) {
                let got = ellipse.point(t);
                assert!(got.distance(want) < 1e-12, "{normal} {sx} {at}: {got:?}");
            }
        }
    }
}

/// A bulge of 1e-17 puts the centre 2.5e16 away: its two ends lie in one direction from there. It
/// is refused in a block of unequal scales, and was a whole ellipse.
#[test]
fn an_arc_too_flat_for_an_angle_is_no_whole_ellipse() {
    let path = lw(&[(0.0, 0.0, 1e-17), (1.0, 0.0, 0.0)], false);
    let ins = insert("B", (0.0, 0.0), 1.0, 2.0, 0.0, vec![]);
    let x = expand(&ok(&file(vec![], block("B", (0.0, 0.0), path), ins)));
    assert!(x.entities.is_empty(), "{:?}", x.entities);
    assert_eq!(
        x.refused[0].cause,
        RefusalCause::Ellipse(EllipseArcError::SweepRange)
    );
}

#[test]
fn an_insert_in_a_down_ocs_is_mirrored_and_heights_compose() {
    // A line at z = 1 with thickness 1/2, in a block based at (0, 0); inserted at (10, 0) and
    // OCS height 4, scale 2 in z, with the extrusion down.
    let body = vec![
        t(0, "LINE"),
        r(10, 1.0),
        r(20, 0.0),
        r(30, 1.0),
        r(11, 2.0),
        r(21, 0.0),
        r(31, 1.0),
        r(39, 0.5),
    ];
    let ins = vec![
        t(0, "INSERT"),
        t(2, "B"),
        r(10, 10.0),
        r(20, 0.0),
        r(30, 4.0),
        r(43, 2.0),
        r(230, -1.0),
    ];
    let d = ok(&file(vec![], block("B", (0.0, 0.0), body), ins));
    assert_eq!(d.entities[0].elevation, -4.0);
    let x = expand(&d);
    // OCS (x, y) = (10 + x, y), mirrored: world (-(10 + x), y).
    assert_eq!(
        one_seg(&x.entities[0]),
        Segment::line(p(-11.0, 0.0), p(-12.0, 0.0))
    );
    // The plane is at OCS z = 4 + 2 * 1, world z = -6; the thickness 1/2 scales by 2, down.
    assert_eq!(x.entities[0].elevation, -6.0);
    assert_eq!(x.entities[0].thickness, -1.0);
    assert_eq!(x.entities[0].normal, Normal::Up);
}

#[test]
fn layer_zero_in_a_block_takes_the_inserts_layer() {
    let body = cat(vec![
        vec![
            t(0, "LINE"),
            t(8, "0"),
            r(10, 0.0),
            r(20, 0.0),
            r(11, 1.0),
            r(21, 0.0),
        ],
        vec![
            t(0, "LINE"),
            t(8, "Own"),
            r(10, 0.0),
            r(20, 0.0),
            r(11, 1.0),
            r(21, 0.0),
        ],
    ]);
    let mut ins = insert("B", (0.0, 0.0), 1.0, 1.0, 0.0, vec![]);
    ins[1] = t(8, "Plan");
    let d = ok(&file(vec![], block("B", (0.0, 0.0), body), ins));
    let x = expand(&d);
    let name = |e: &Entity| d.layer(e.layer).unwrap().0.clone();
    assert_eq!(name(&x.entities[0]), b"Plan");
    assert_eq!(name(&x.entities[1]), b"Own");
}

#[test]
fn unresolved_cyclic_and_external_inserts_are_reported_not_fatal() {
    let blocks = cat(vec![
        block(
            "A",
            (0.0, 0.0),
            cat(vec![
                line_ent((0.0, 0.0), (1.0, 0.0)),
                insert("B", (0.0, 0.0), 1.0, 1.0, 0.0, vec![]),
            ]),
        ),
        block(
            "B",
            (0.0, 0.0),
            insert("A", (0.0, 0.0), 1.0, 1.0, 0.0, vec![]),
        ),
        {
            let mut v = block("X", (0.0, 0.0), vec![]);
            v[3] = i(70, 4);
            v
        },
    ]);
    let model = cat(vec![
        insert("a", (0.0, 0.0), 1.0, 1.0, 0.0, vec![]),
        insert("Missing", (0.0, 0.0), 1.0, 1.0, 0.0, vec![]),
        insert("X", (0.0, 0.0), 1.0, 1.0, 0.0, vec![]),
        line_ent((5.0, 5.0), (6.0, 6.0)),
    ]);
    let d = ok(&file(vec![], blocks, model));
    let x = expand(&d);
    // Case-insensitive names: "a" found block "A"; its line and the one model line expand.
    assert_eq!(x.entities.len(), 2);
    let causes: Vec<_> = x.refused.iter().map(|r| r.cause).collect();
    assert_eq!(
        causes,
        vec![
            RefusalCause::Cycle,
            RefusalCause::UnknownBlock,
            RefusalCause::ExternalReference
        ]
    );
    assert_eq!(x.refused[1].block.as_ref().unwrap().0, b"Missing");
}

#[test]
fn attributes_after_an_insert_are_read_and_returned_raw() {
    let mut ins = insert("B", (0.0, 0.0), 1.0, 1.0, 0.0, vec![i(66, 1)]);
    ins.extend([t(0, "ATTRIB"), t(1, "VALUE"), t(2, "TAG")]);
    ins.push(t(0, "SEQEND"));
    let d = ok(&file(
        vec![],
        block("B", (0.0, 0.0), vec![]),
        cat(vec![ins, line_ent((0.0, 0.0), (1.0, 0.0))]),
    ));
    assert_eq!(d.entities.len(), 2);
    assert_eq!(d.skipped.len(), 1);
    assert_eq!(d.skipped[0].kind.0, b"ATTRIB");
}

#[test]
fn a_zero_scale_and_a_duplicate_block_are_refused() {
    let e = run(&file(
        vec![],
        vec![],
        insert("B", (0.0, 0.0), 0.0, 1.0, 0.0, vec![]),
    ))
    .unwrap_err();
    assert_eq!(
        e.cause,
        DxfCause::Malformed(Malformed::BadValue { code: 41 })
    );
    let e = run(&file(
        vec![],
        cat(vec![
            block("B", (0.0, 0.0), vec![]),
            block("b", (0.0, 0.0), vec![]),
        ]),
        vec![],
    ))
    .unwrap_err();
    assert_eq!(e.cause, DxfCause::Malformed(Malformed::DuplicateBlock));
}

#[test]
fn the_expansion_is_on_the_budget_and_the_stop() {
    // A block that inserts itself 2 x 2 cells at each of 12 levels is 4^12 cells; the budget ends it.
    let mut blocks = Vec::new();
    for k in 0..12 {
        let inner = if k == 0 {
            line_ent((0.0, 0.0), (1.0, 0.0))
        } else {
            insert(
                &format!("L{}", k - 1),
                (0.0, 0.0),
                1.0,
                1.0,
                0.0,
                vec![i(70, 2), i(71, 2), r(44, 2.0), r(45, 2.0)],
            )
        };
        blocks.extend(block(&format!("L{k}"), (0.0, 0.0), inner));
    }
    let model = insert(
        "L11",
        (0.0, 0.0),
        1.0,
        1.0,
        0.0,
        vec![i(70, 2), i(71, 2), r(44, 2.0), r(45, 2.0)],
    );
    let d = ok(&file(vec![], blocks, model));
    let e = d
        .expand(&mut Budget::new(10_000), &Stop::new())
        .unwrap_err();
    assert_eq!(e.cause, DxfCause::Exhausted);
    let stop = Stop::new();
    stop.set();
    let mut steps = Budget::unlimited();
    let e = d.expand(&mut steps, &stop).unwrap_err();
    assert_eq!(e.cause, DxfCause::Cancelled);
}

// ------------------------------------------------------------------------------------
// Whole files: binary equals ASCII, errors, the budget, no panic.

fn sample() -> Vec<G> {
    file(
        vec![
            t(9, "$ACADVER"),
            t(1, "AC1027"),
            t(9, "$INSUNITS"),
            i(70, 4),
            t(9, "$DWGCODEPAGE"),
            t(3, "ANSI_1252"),
        ],
        block("B", (0.0, 0.0), line_ent((0.0, 0.0), (1.0, 0.0))),
        cat(vec![
            line_ent((0.0, 0.0), (5.0, 1.0)),
            lw(&[(0.0, 0.0, 0.5), (4.0, 0.0, 0.0), (4.0, 3.0, 2.0)], true),
            vec![
                t(0, "ARC"),
                r(10, 1.0),
                r(20, 1.0),
                r(40, 2.0),
                r(50, 0.0),
                r(51, 90.0),
            ],
            ell((0.0, 0.0), (2.0, 0.0), 0.5, 0.0, TAU, vec![]),
            spline_ctrl(
                2,
                &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
                &[(0.0, 0.0), (1.0, 1.0), (2.0, 0.0)],
                &[],
            ),
            insert("B", (3.0, 3.0), 2.0, 2.0, 45.0, vec![i(70, 2), r(44, 4.0)]),
            vec![t(0, "TEXT"), r(10, 0.0), r(20, 0.0), t(1, "hi")],
        ]),
    )
}

#[test]
fn binary_and_ascii_files_read_to_the_same_drawing() {
    let g = sample();
    let a = read(&ascii(&g), &mut Budget::unlimited(), &Stop::new()).unwrap();
    let b = read(&binary(&g), &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert_eq!(a.units, Units::from_code(4));
    assert_eq!(a.entities.len(), 6);
    assert_eq!(a.skipped.len(), 1);
    assert_eq!(a.blocks.len(), 1);
    // The lines differ between the forms (a text line against a group's place); the rest is equal.
    let strip = |d: &Drawing| -> (Vec<Entity>, Vec<scx_dxf::Skipped>, Vec<Entity>) {
        let mut ents = d.entities.clone();
        ents.iter_mut().for_each(|e| e.line = 0);
        let mut sk = d.skipped.clone();
        sk.iter_mut().for_each(|s| s.line = 0);
        let mut be = d.blocks.get(0).unwrap().entities.clone();
        be.iter_mut().for_each(|e| e.line = 0);
        (ents, sk, be)
    };
    assert_eq!(strip(&a), strip(&b));
    assert_eq!((a.units, &a.layers), (b.units, &b.layers));
    assert_eq!(expand(&a).entities.len(), 6 + 1 - 1 + 1);
    assert_eq!(expand(&a).entities.len(), expand(&b).entities.len());
}

#[test]
fn faults_carry_their_line() {
    // count mismatch
    let mut v = lw(&[(0.0, 0.0, 0.0), (1.0, 0.0, 0.0)], false);
    v[2] = i(90, 3);
    let e = run(&ents(v)).unwrap_err();
    assert_eq!(
        e.cause,
        DxfCause::Malformed(Malformed::VertexCount {
            declared: 3,
            found: 2
        })
    );
    // y before x, a group before the first record
    let e = run(&ents(vec![
        t(0, "LWPOLYLINE"),
        i(90, 1),
        r(20, 1.0),
        r(10, 1.0),
    ]))
    .unwrap_err();
    assert_eq!(e.cause, DxfCause::Malformed(Malformed::VertexOrder));
    let e = run(&section("ENTITIES", vec![r(10, 1.0)])).unwrap_err();
    assert_eq!(
        e.cause,
        DxfCause::Malformed(Malformed::GroupOutsideRecord { code: 10 })
    );
    // duplicate scalar
    let e = run(&ents(vec![
        t(0, "CIRCLE"),
        r(10, 0.0),
        r(20, 0.0),
        r(40, 1.0),
        r(40, 2.0),
    ]))
    .unwrap_err();
    assert_eq!(
        e.cause,
        DxfCause::Malformed(Malformed::DuplicateGroup { code: 40 })
    );
    // The line of the failing entity's `0` group: 2 groups of SECTION, then ENTITIES' record.
    let e = run(&ents(vec![t(0, "CIRCLE"), r(10, 0.0), r(20, 0.0)])).unwrap_err();
    assert_eq!(e.line, 5);
}

#[test]
fn the_budget_and_the_stop_end_a_read_typed() {
    let bytes = ascii(&sample());
    let e = read(&bytes, &mut Budget::new(20), &Stop::new()).unwrap_err();
    assert_eq!(e.cause, DxfCause::Exhausted);
    let stop = Stop::new();
    stop.set();
    // The stop is looked at every 1,024 groups: a file of more than that is cancelled.
    let many = ents(
        (0..1500)
            .flat_map(|k| line_ent((f64::from(k), 0.0), (0.0, 1.0)))
            .collect(),
    );
    let e = read(&ascii(&many), &mut Budget::unlimited(), &stop).unwrap_err();
    assert_eq!(e.cause, DxfCause::Cancelled);
}

fn xorshift(state: &mut u64) -> u64 {
    *state ^= *state << 13;
    *state ^= *state >> 7;
    *state ^= *state << 17;
    *state
}

fn twice(bytes: &[u8]) {
    let run = |b: &[u8]| {
        let mut budget = Budget::new(100_000);
        let d = read(b, &mut budget, &Stop::new());
        if let Ok(d) = &d {
            let _ = d.expand(&mut Budget::new(100_000), &Stop::new());
        }
        d
    };
    assert_eq!(run(bytes), run(bytes));
}

#[test]
fn mutated_files_never_panic_and_read_the_same_twice() {
    let base = [ascii(&sample()), binary(&sample())];
    let mut st = 0x9E37_79B9_7F4A_7C15_u64;
    for round in 0..3000 {
        let mut b = base[round % 2].clone();
        for _ in 0..1 + xorshift(&mut st) % 6 {
            let at = (xorshift(&mut st) % b.len() as u64) as usize;
            match xorshift(&mut st) % 4 {
                0 => b[at] = (xorshift(&mut st) & 0xFF) as u8,
                1 => {
                    b.remove(at);
                }
                2 => b.insert(at, b"0123456789.-eE\n"[(xorshift(&mut st) % 15) as usize]),
                _ => b.truncate(at.max(1)),
            }
            if b.is_empty() {
                b.push(b'0');
            }
        }
        twice(&b);
    }
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(256))]

    #[test]
    fn any_bulge_any_chord_is_an_arc_or_a_typed_refusal(
        ax in -1e6f64..1e6, ay in -1e6f64..1e6, bx in -1e6f64..1e6, by in -1e6f64..1e6,
        b in prop_oneof![-1e3f64..1e3, -1e-3f64..1e-3, Just(0.0), Just(1.0), Just(-1.0)],
    ) {
        match run(&ents(lw(&[(ax, ay, b), (bx, by, 0.0)], false))) {
            Ok(d) => {
                let s = segs(&d, 0)[0];
                prop_assert_eq!(s.start(), p(ax, ay));
                prop_assert_eq!(s.end(), p(bx, by));
                prop_assert_eq!(matches!(s, Segment::Line { .. }), b == 0.0);
            }
            Err(e) => prop_assert!(
                matches!(e.cause, DxfCause::Malformed(Malformed::ZeroChord) | DxfCause::Unsupported(_)),
                "{e}"
            ),
        }
    }
}

#[test]
#[ignore = "a measurement"]
#[allow(clippy::disallowed_types)] // a wall-clock measurement, never run by the gates
fn read_throughput_on_a_generated_file() {
    let mut v = Vec::new();
    let mut k = 0u64;
    let mut ents_g: Vec<G> = Vec::new();
    while ents_g.len() < 1_000_000 {
        k += 1;
        let x = k as f64 * 0.37;
        let layer = format!("L{}", k / 1000 % 40);
        ents_g.extend([
            t(0, "LINE"),
            t(5, &format!("{k:X}")),
            t(8, &layer),
            r(10, x),
            r(20, x * 0.5),
            r(30, 0.0),
            r(11, x + 1.0),
            r(21, x * 0.25),
            r(31, 0.0),
        ]);
        ents_g.extend([
            t(0, "ARC"),
            t(5, &format!("{k:X}")),
            t(8, &layer),
            r(10, x),
            r(20, 1.0),
            r(30, 0.0),
            r(40, 2.5),
            r(50, 10.0),
            r(51, 100.0),
        ]);
        ents_g.extend([
            t(0, "CIRCLE"),
            t(8, &layer),
            r(10, x),
            r(20, 1.0),
            r(40, 2.5),
        ]);
        ents_g.extend(lw(
            &[
                (x, 0.0, 0.3),
                (x + 1.0, 1.0, 0.0),
                (x + 2.0, 0.0, -0.5),
                (x + 3.0, 2.0, 0.0),
            ],
            false,
        ));
    }
    v.extend(ents(ents_g));
    for (name, bytes) in [("ascii", ascii(&v)), ("binary", binary(&v))] {
        let mut best = f64::MAX;
        let mut n = 0;
        for _ in 0..5 {
            let t0 = std::time::Instant::now();
            let d = read(&bytes, &mut Budget::unlimited(), &Stop::new()).unwrap();
            best = best.min(t0.elapsed().as_secs_f64());
            n = d.entities.len();
            std::hint::black_box(&d);
        }
        println!(
            "{name}: {} bytes, {n} entities, {:.1} ms, {:.0} MB/s",
            bytes.len(),
            best * 1e3,
            bytes.len() as f64 / best / 1e6
        );
    }
    // One polyline of 200,000 bulged vertices: each field found by a scan of the record.
    let verts: Vec<(f64, f64, f64)> = (0..200_000)
        .map(|k| {
            (
                f64::from(k),
                f64::from(k % 7),
                if k % 3 == 0 { 0.4 } else { 0.0 },
            )
        })
        .collect();
    let bytes = ascii(&ents(lw(&verts, false)));
    let mut best = f64::MAX;
    for _ in 0..5 {
        let t0 = std::time::Instant::now();
        let d = read(&bytes, &mut Budget::unlimited(), &Stop::new()).unwrap();
        best = best.min(t0.elapsed().as_secs_f64());
        std::hint::black_box(&d);
    }
    println!(
        "one polyline of 200000 vertices: {} bytes, {:.1} ms",
        bytes.len(),
        best * 1e3
    );
    // The expansion of a 50 x 50 array of a block of 10 lines.
    let blocks = block(
        "B",
        (0.0, 0.0),
        (0..10)
            .flat_map(|k| line_ent((f64::from(k), 0.0), (f64::from(k), 1.0)))
            .collect(),
    );
    let d = ok(&file(
        vec![],
        blocks,
        insert(
            "B",
            (0.0, 0.0),
            1.0,
            1.0,
            30.0,
            vec![i(70, 50), i(71, 50), r(44, 12.0), r(45, 12.0)],
        ),
    ));
    let mut best = f64::MAX;
    let mut n = 0;
    for _ in 0..5 {
        let t0 = std::time::Instant::now();
        let x = d.expand(&mut Budget::unlimited(), &Stop::new()).unwrap();
        best = best.min(t0.elapsed().as_secs_f64());
        n = x.entities.len();
        std::hint::black_box(&x);
    }
    println!("expand: {n} entities, {:.1} ms", best * 1e3);
}

/// A block's entities are in the space its insert is in, model or paper, through nested
/// inserts and every cell of an array: the insert that stands in the drawing says it. An
/// entity's own 67 inside a block says nothing.
#[test]
fn a_blocks_entities_are_in_the_space_of_its_insert() {
    let paper = || vec![i(67, 1)];
    let mut own = line_ent((0.0, 0.0), (0.0, 1.0));
    own.insert(1, i(67, 1));
    let blocks = cat(vec![
        block(
            "IN",
            (0.0, 0.0),
            cat(vec![line_ent((0.0, 0.0), (1.0, 0.0)), own]),
        ),
        block(
            "OUT",
            (0.0, 0.0),
            cat(vec![
                line_ent((0.0, 0.0), (2.0, 0.0)),
                insert("IN", (5.0, 0.0), 1.0, 1.0, 0.0, vec![]),
                insert("IN", (6.0, 0.0), 1.0, 1.0, 0.0, paper()),
            ]),
        ),
    ]);
    let cells = |extra: Vec<G>| {
        cat(vec![
            extra,
            vec![i(70, 2), i(71, 3), r(44, 10.0), r(45, 10.0)],
        ])
    };
    for (extra, count, want) in [
        (vec![], 5, false),
        (paper(), 5, true),
        (cells(vec![]), 30, false),
        (cells(paper()), 30, true),
    ] {
        // One insert, between a line of each space: neither takes the other's.
        let mut flagged = line_ent((0.0, 0.0), (9.0, 0.0));
        flagged.insert(1, i(67, 1));
        let body = cat(vec![
            flagged,
            insert("OUT", (0.0, 0.0), 1.0, 1.0, 0.0, extra),
            line_ent((0.0, 0.0), (8.0, 0.0)),
        ]);
        let d = ok(&file(vec![], blocks.clone(), body));
        let e = expand(&d);
        assert!(e.refused.is_empty(), "{:?}", e.refused);
        let spaces: Vec<bool> = e.entities.iter().map(|e| e.paper_space).collect();
        let mut all = vec![want; count];
        all.insert(0, true);
        all.push(false);
        assert_eq!(spaces, all, "{count} entities");
    }
}

/// An ellipse arc, a whole ellipse, a spline of control points (rational), one of fit points and
/// a point placed by an insert, under a similarity, a mirror and unequal scales, turned or not,
/// at one level or two: each is the source's image, point for point where the parameter is
/// kept, and its ends are the images of the source's ends (swapped where the mirror runs the
/// arc the other way round).
#[test]
fn ellipses_splines_and_points_in_a_block_are_their_images() {
    let near = |a: Point2, b: Point2| (a.x - b.x).abs() < 1e-12 && (a.y - b.y).abs() < 1e-12;
    let fit = [(0.0, 0.0), (1.0, 2.0), (3.0, 3.0), (4.0, 0.5)];
    let mut by_fit = vec![t(0, "SPLINE"), i(70, 8), i(71, 3), i(74, 4)];
    by_fit.extend(
        fit.iter()
            .flat_map(|&(x, y)| [r(11, x), r(21, y), r(31, 0.0)]),
    );
    let body = cat(vec![
        ell((1.0, 2.0), (3.0, 4.0), 0.5, 0.25, 1.75, vec![]),
        ell((1.0, 2.0), (3.0, 4.0), 0.5, 0.0, TAU, vec![]),
        spline_ctrl(
            2,
            &[0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0],
            &[(0.0, 0.0), (1.0, 3.0), (2.0, -1.0), (4.0, 0.0)],
            &[1.0, 0.5, 2.0, 1.0],
        ),
        by_fit,
        vec![t(0, "POINT"), r(10, 1.5), r(20, -2.5), r(30, 0.0)],
    ]);
    let source = ok(&ents(body.clone()));
    let (at, base) = ((3.0, 1.0), (0.5, -1.0));
    let scales = [
        (2.0, 2.0),
        (-1.0, 1.0),
        (1.0, -3.0),
        (-2.0, -2.0),
        (2.0, 1.0),
        (-2.0, 1.0),
    ];
    for ((sx, sy), rot, nested) in scales.into_iter().flat_map(|s| {
        [0.0, 90.0, 30.0]
            .into_iter()
            .flat_map(move |rot| [(s, rot, false), (s, rot, true)])
    }) {
        // Nested, an outer insert mirrors y and moves by (10, 0).
        let blocks = cat(vec![
            block("B", base, body.clone()),
            block("O", (0.0, 0.0), insert("B", at, sx, sy, rot, vec![])),
        ]);
        let top = if nested {
            insert("O", (10.0, 0.0), 1.0, -1.0, 0.0, vec![])
        } else {
            insert("B", at, sx, sy, rot, vec![])
        };
        let x = expand(&ok(&file(vec![], blocks, top)));
        let what = format!("scale ({sx}, {sy}), turned {rot}, nested {nested}");
        assert!(x.refused.is_empty(), "{what}: {:?}", x.refused);
        assert_eq!(x.entities.len(), source.entities.len(), "{what}");
        let (s, c) = fmath::sincosd(rot);
        let map = |q: Point2| {
            let (u, v) = (sx * (q.x - base.0), sy * (q.y - base.1));
            let q = p(at.0 + c * u - s * v, at.1 + s * u + c * v);
            if nested { p(10.0 + q.x, -q.y) } else { q }
        };
        let mirror = (sx * sy < 0.0) != nested;
        let mut seen = [0; 3];
        for (from, to) in source.entities.iter().zip(&x.entities) {
            match (&from.geometry, &to.geometry) {
                (Geometry::Ellipse(a), Geometry::Ellipse(b)) => {
                    seen[0] += 1;
                    assert_eq!(b.sweep() == TAU, a.sweep() == TAU, "{what}");
                    for k in 0..=16 {
                        let part = f64::from(k) / 16.0;
                        let q = map(a.point(a.start() + a.sweep() * part));
                        assert!(b.residual(q).abs() < 1e-12, "{what}: {part}");
                        if sx.abs() == sy.abs() {
                            let part = if mirror { 1.0 - part } else { part };
                            let on = b.point(b.start() + b.sweep() * part);
                            assert!(near(on, q), "{what}: {on:?}, not {q:?}");
                        }
                    }
                    if a.sweep() < TAU {
                        let ends = [map(a.start_point()), map(a.end_point())];
                        let got = [b.start_point(), b.end_point()];
                        let want = if mirror { [ends[1], ends[0]] } else { ends };
                        assert!(
                            near(got[0], want[0]) && near(got[1], want[1]),
                            "{what}: {got:?}, not {want:?}"
                        );
                        // The same arc, not the rest of the turn.
                        let mid = map(a.point(a.start() + 0.5 * a.sweep()));
                        let on = (0..=4000)
                            .map(|k| b.point(b.start() + b.sweep() * f64::from(k) / 4000.0))
                            .fold(f64::MAX, |d, q| d.min(q.distance(mid)));
                        assert!(on < 1e-2, "{what}: {on} from the arc's middle");
                    }
                }
                (Geometry::Spline(a), Geometry::Spline(b)) => {
                    seen[1] += 1;
                    assert_eq!(a.curve.knots(), b.curve.knots(), "{what}");
                    assert_eq!(a.curve.weights(), b.curve.weights(), "{what}");
                    assert_eq!((&a.source, a.closed), (&b.source, b.closed), "{what}");
                    for k in 0..=16 {
                        let u = f64::from(k) / 16.0;
                        let [q, on] = [a, b].map(|s| {
                            let q = s.curve.point(u, Approach::Below).unwrap();
                            p(q[0], q[1])
                        });
                        assert!(near(on, map(q)), "{what}: spline at {u}");
                    }
                    assert_eq!(a.fit_points.len(), b.fit_points.len(), "{what}");
                    for (&q, &on) in a.fit_points.iter().zip(&b.fit_points) {
                        assert!(near(on, map(q)), "{what}: fit point {q:?}");
                    }
                }
                (Geometry::Point(a), Geometry::Point(b)) => {
                    seen[2] += 1;
                    assert!(near(*b, map(*a)), "{what}: {b:?}");
                }
                other => panic!("{what}: {other:?}"),
            }
        }
        assert_eq!(seen, [2, 2, 1], "{what}");
    }
}
