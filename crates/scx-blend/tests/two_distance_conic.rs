// Written for solidcorex. Apache-2.0.
//! The two-distance fillet (row `PF1391`, [`scx_blend::two_distance_conic`], the pin's
//! `solidcore-ops` `fillet_two_distances`): the conic tangent to both faces between two
//! setbacks, its middle weight the ball's arc's.
//!
//! Truth: at a square edge the conic is a quarter ellipse with the setbacks `a` (along the top)
//! and `b` (down the side) as semi-axes, so the section removed is its complement in their
//! rectangle, `ab (1 - pi/4)`. Along a straight edge the body loses that area times the edge's
//! length; about a cylinder's rim of radius `R` it loses the area revolved,
//! `2 pi (R A - M)` by Pappus, with `M = a^2 b (5/6 - pi/4)` the first moment about the rim
//! (integrating the removed height `b (1 - sqrt(1 - ((x - a)/a)^2))` over `x` in `[0, a]`
//! inwards). Each body passes the check as a solid and has an edge at each setback. Equal
//! setbacks are the round of their chord.
//!
//! Ported: the pin's `two_distance_fillet_of_a_block_keeps_both_setbacks` and
//! `two_distance_fillet_of_a_cylinder_rim_revolves_the_conic` (`solidcore-ops`
//! tests/blend.rs).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{
    BlendAsk, BlendOptions, Chain, InsertError, Size, SizeError, TraceError, TurnChoice,
    blend_with, trace, two_distance_conic,
};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, face_area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::{Rho, Section};
use scx_testkit::bodies::made;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn solid(b: &Brep) -> bool {
    with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class) == Class::Solid
}

/// The edge whose curve's middle is nearest `q`, within 0.1.
fn edge_near(body: &Brep, q: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 0.1, "no edge near {q:?}: {}", best.0);
    best.1.unwrap()
}

/// Whether some edge of `body` passes through `q` (to 1e-7): each edge sampled, its nearest
/// sample refined by ternary search on the distance.
fn has_edge_through(body: &Brep, q: Point3) -> bool {
    body.edges().any(|e| {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return false;
        };
        let n = 256;
        let h = interval.length() / f64::from(n);
        let d = |t: f64| (curve.point(t) - q).length();
        let best = (0..=n)
            .map(|i| interval.min() + h * f64::from(i))
            .min_by(|a, b| d(*a).total_cmp(&d(*b)))
            .unwrap();
        let (mut lo, mut hi) = (
            (best - h).max(interval.min()),
            (best + h).min(interval.max()),
        );
        for _ in 0..100 {
            let (m1, m2) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
            if d(m1) < d(m2) {
                hi = m2;
            } else {
                lo = m1;
            }
        }
        d(0.5 * (lo + hi)) < 1e-7
    })
}

/// The two-distance fillet of `edges` on `body`, run with the mitre turn as the pin's is.
fn fillet(body: &Brep, edges: &[EdgeId], d: [f64; 2], flip: bool) -> Result<Brep, InsertError> {
    let asks = two_distance_conic(
        body,
        edges,
        [mm(d[0]), mm(d[1])],
        flip,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let opts = BlendOptions {
        turn: TurnChoice::Mitre,
        ..BlendOptions::default()
    };
    with_cx(|cx| blend_with(body, &asks, &opts, cx)).map(|b| b.done.body)
}

fn block() -> Brep {
    made::block(
        &Frame::WORLD,
        [mm(21.0), mm(13.0), mm(9.0)],
        &Document::default(),
    )
    .unwrap()
    .body
}

/// The pin's `two_distance_fillet_of_a_block_keeps_both_setbacks`: the conic at a right wedge
/// is a quarter ellipse with the setbacks as its semi-axes, its complement in their rectangle
/// the removed section; the flip swaps the distances across the same faces; equal setbacks
/// match the round of their chord `a sqrt 2`; and a side setback (10) past the block's height
/// (9) is refused, the body left as it was ([`two_distance_fillet_past_a_face_has_no_room`]
/// names the refusal).
#[test]
fn two_distance_fillet_of_a_block_keeps_both_setbacks() {
    let original = block();
    let edge = edge_near(&original, p(21.0, 6.5, 9.0));
    for (flip, [top, side]) in [(false, [5.0, 2.0]), (true, [2.0, 5.0]), (false, [3.0, 3.0])] {
        let distances = if flip { [side, top] } else { [top, side] };
        let body = fillet(&original, &[edge], distances, flip).unwrap();
        let area = 21.0 * 9.0 - top * side * (1.0 - PI / 4.0);
        let want = 13.0 * area;
        let got = vol(&body);
        assert!(
            (got - want).abs() < 1e-4,
            "{distances:?} {flip}: {got} vs {want}"
        );
        assert!(solid(&body));
        assert!(has_edge_through(&body, p(21.0 - top, 6.5, 9.0)));
        assert!(has_edge_through(&body, p(21.0, 6.5, 9.0 - side)));
        // the end sections: the planar faces square to y
        let mut sections = Vec::new();
        for f in body.faces() {
            if let Surface::Plane(pl) = f.surface()
                && pl.frame().z().as_vec().dot(Vec3::new(0.0, 1.0, 0.0)).abs() > 0.999
            {
                let a = face_area(
                    f,
                    RelAccuracy::new(1e-11).unwrap(),
                    &mut Scratch::new(),
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap()
                .value;
                sections.push(a);
            }
        }
        assert_eq!(sections.len(), 2);
        for a in sections {
            assert!((a - area).abs() < 1e-5, "end section {a} vs {area}");
        }
        if top == side {
            let ask = BlendAsk {
                edges: vec![edge],
                size: Size::ChordWidth(mm(top * core::f64::consts::SQRT_2)),
                section: Section::Circle,
            };
            let chord = with_cx(|cx| scx_blend::blend(&original, &[ask], cx))
                .unwrap()
                .done
                .body;
            assert!((vol(&chord) - got).abs() < 1e-4);
        }
    }
    assert!(asks(&original, edge, [5.0, 10.0], false).is_err());
    assert!((vol(&original) - 21.0 * 13.0 * 9.0).abs() < 1e-9);
}

/// The pin's `two_distance_fillet_of_a_cylinder_rim_revolves_the_conic`: the removed
/// meridian has area `ab (1 - pi/4)` and first moment about the rim `a^2 b (5/6 - pi/4)`.
#[test]
fn two_distance_fillet_of_a_cylinder_rim_revolves_the_conic() {
    let (radius, height, a, b) = (11.0, 17.0, 4.0, 2.0);
    let doc = Document::default();
    let body = scx_make::cylinder(
        &Frame::WORLD,
        mm(radius),
        mm(height),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let edge = edge_near(&body, p(-radius, 0.0, height));
    let got_body = fillet(&body, &[edge], [a, b], false).unwrap();
    let area = a * b * (1.0 - PI / 4.0);
    let moment = a * a * b * (5.0 / 6.0 - PI / 4.0);
    let want = PI * radius * radius * height - 2.0 * PI * (radius * area - moment);
    let got = vol(&got_body);
    assert!((got - want).abs() < 1e-4, "{got} vs {want}");
    assert!(solid(&got_body));
    assert!(has_edge_through(&got_body, p(0.0, radius - a, height)));
    assert!(has_edge_through(&got_body, p(0.0, radius, height - b)));
}

/// Row `SD32` (the pin's exact revolved conic, `fillet_exact`): a conic about a cylinder's
/// rim, of two setbacks or of one radius, is a closed-form run: its rails are the rim's
/// coaxial circles through the feet, nothing marched (no spans), within rounding; its face is
/// the revolution net. A conic along the block's straight edge is still marched.
#[test]
fn a_conic_about_a_cylinder_rim_is_run_in_closed_form() {
    let doc = Document::default();
    let body = scx_make::cylinder(
        &Frame::WORLD,
        mm(11.0),
        mm(17.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let edge = edge_near(&body, p(-11.0, 0.0, 17.0));
    let run_of = |body: &Brep, edge: EdgeId, size: &Size, section: Section| {
        let chain = Chain::new(body, &[edge]).unwrap();
        let t = trace(
            body,
            &chain,
            size,
            section,
            mm(1e-4),
            &mut Budget::new(1_000_000),
            &Stop::new(),
        )
        .unwrap();
        t.runs()[0].clone()
    };
    let ask = asks(&body, edge, [4.0, 2.0], false).unwrap().remove(0);
    let run = run_of(&body, edge, &ask.size, ask.section);
    assert!(run.closed_form() && run.spans().is_empty());
    assert!(run.bound() <= 1e-9, "bound {}", run.bound());
    let rho = Rho::new(0.6).unwrap();
    let run = run_of(&body, edge, &Size::Radius(mm(3.0)), Section::Conic(rho));
    assert!(run.closed_form() && run.spans().is_empty());
    assert!(run.bound() <= 1e-9, "bound {}", run.bound());
    let original = block();
    let straight = edge_near(&original, p(21.0, 6.5, 9.0));
    let ask = asks(&original, straight, [5.0, 2.0], false)
        .unwrap()
        .remove(0);
    assert!(!run_of(&original, straight, &ask.size, ask.section).closed_form());
}

/// The volume a conic section removes from a cylinder's rim when turned about its axis
/// (Pappus): `2 pi` times the first moment about the axis of the region between the
/// rational quadratic `[p0, apex, p2]` (middle weight `w`, meridian `(rho, h)`) and the
/// apex, by Green's theorem (`∮ rho^2 / 2 dh`): the corner's two legs in closed form, the
/// curve over 2^18 equal parameter steps (the integrand is smooth).
fn conic_removed(p0: [f64; 2], apex: [f64; 2], p2: [f64; 2], w: f64) -> f64 {
    let point = |t: f64| {
        let b = [(1.0 - t) * (1.0 - t), 2.0 * w * t * (1.0 - t), t * t];
        let d = b[0] + b[1] + b[2];
        [
            (b[0] * p0[0] + b[1] * apex[0] + b[2] * p2[0]) / d,
            (b[0] * p0[1] + b[1] * apex[1] + b[2] * p2[1]) / d,
        ]
    };
    // rho^2/2 dh along the curve from p0 to p2
    let steps = 1_u32 << 18;
    let mut curve = 0.0;
    for i in 0..steps {
        let (a, b) = (
            f64::from(i) / f64::from(steps),
            f64::from(i + 1) / f64::from(steps),
        );
        let (pa, pb, pm) = (point(a), point(b), point(0.5 * (a + b)));
        // the step: rho^2/2 by Simpson's weights over it, times its dh
        let f = |q: [f64; 2]| 0.5 * q[0] * q[0];
        curve += (f(pa) + 4.0 * f(pm) + f(pb)) / 6.0 * (pb[1] - pa[1]);
    }
    // the legs p2 -> apex -> p0 (straight: rho^2/2 dh in closed form)
    let leg = |a: [f64; 2], b: [f64; 2]| {
        let (r0, r1) = (a[0], b[0]);
        (r0 * r0 + r0 * r1 + r1 * r1) / 6.0 * (b[1] - a[1])
    };
    let moment = curve + leg(p2, apex) + leg(apex, p0);
    2.0 * PI * moment.abs()
}

/// Truth rows (`SD32`): the closed-form runs build Full-clean solids at the closed-form
/// volumes: the two-setback conic ([`two_distance_fillet_of_a_cylinder_rim_revolves_the_conic`]'s
/// Pappus figure) and a conic of radius 3 and rho 0.6 (the quadratic from the top's foot
/// `(8, 17)` by the corner `(11, 17)` to the wall's foot `(11, 14)`, middle weight 1.5).
#[test]
fn conic_rims_in_closed_form_are_full_clean_at_their_volumes() {
    let (radius, height) = (11.0, 17.0);
    let doc = Document::default();
    let body = scx_make::cylinder(
        &Frame::WORLD,
        mm(radius),
        mm(height),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let edge = edge_near(&body, p(-radius, 0.0, height));
    let whole = PI * radius * radius * height;
    let full = |b: &Brep| {
        with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap().class) == Class::Solid
    };
    let two = fillet(&body, &[edge], [4.0, 2.0], false).unwrap();
    let want = whole
        - conic_removed(
            [7.0, 17.0],
            [11.0, 17.0],
            [11.0, 15.0],
            core::f64::consts::FRAC_1_SQRT_2,
        );
    assert!((vol(&two) - want).abs() < 1e-4, "{} vs {want}", vol(&two));
    assert!(full(&two));
    let rho = Rho::new(0.6).unwrap();
    let ask = BlendAsk {
        edges: vec![edge],
        size: Size::Radius(mm(3.0)),
        section: Section::Conic(rho),
    };
    let round = with_cx(|cx| scx_blend::blend(&body, &[ask], cx))
        .unwrap()
        .done
        .body;
    let want = whole - conic_removed([8.0, 17.0], [11.0, 17.0], [11.0, 14.0], 1.5);
    assert!(
        (vol(&round) - want).abs() < 1e-4,
        "{} vs {want}",
        vol(&round)
    );
    assert!(full(&round));
}

/// The pin refuses an edge whose faces are not straight in its section ("the selected edge
/// does not admit an exact conic blend"), and so does scx, typed and naming the edge: here the
/// straight edge where a quarter cylinder's flat face meets its curved side, whose section
/// square to the edge is a circle (the pin, 303f928276, refuses it at the fillet surface).
/// So is a half cylinder's straight edge and the edge of a cylinder sliced off its axis
/// (PF1922): their flat face's far edge lies on the curved side too, where only the empty
/// ball touches both (truth: a ball on the flat face at that edge, inside the side of radius
/// `R` whose axis is `d` from the face on the ball's side, negative past it, has its centre
/// at `|c|^2 = R^2 - 2 d rho + rho^2 > (R - rho)^2` for every `rho > 0` and `d < R`), so it
/// bounds no setback and the room passes. The pin's room
/// check decides that edge by its rounding (`h0 > 0` exactly) and refuses the half cylinder
/// `RailLeavesFace` there, the slice at its fillet surface (docs/12
/// `fit-empty-ball-where-faces-meet-again`).
#[test]
fn two_distance_fillet_refuses_faces_not_straight_in_section() {
    let doc = Document::default();
    let cyl = scx_make::cylinder(
        &Frame::WORLD,
        mm(5.0),
        mm(10.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let cut = made::block(
        &Frame::new(
            p(0.0, -10.0, -1.0),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap(),
        [mm(10.0), mm(20.0), mm(12.0)],
        &doc,
    )
    .unwrap()
    .body;
    let half = with_cx(|cx| scx_boolean::boolean(&cyl, &cut, scx_boolean::BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let edge = edge_near(&half, p(0.0, 5.0, 5.0));
    for d in [[1.0, 2.0], [2.0, 1.0], [1.0, 1.0]] {
        let got = asks(&half, edge, d, false);
        assert!(
            matches!(
                got,
                Err(TraceError::Size {
                    cause: SizeError::ConicNotStraight { .. },
                    ..
                })
            ),
            "half {d:?}: {got:?}"
        );
    }
    // a cylinder of radius 10 sliced 5 off its axis (x <= 5), and 5 past it (x <= -5): the
    // flat face's long edges both lie on the side
    for slice in [5.0, -5.0] {
        let cyl = scx_make::cylinder(
            &Frame::WORLD,
            mm(10.0),
            mm(10.0),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        let cut = made::block(
            &Frame::new(
                p(slice, -11.0, -1.0),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap(),
            [mm(11.0), mm(22.0), mm(12.0)],
            &doc,
        )
        .unwrap()
        .body;
        let sliced =
            with_cx(|cx| scx_boolean::boolean(&cyl, &cut, scx_boolean::BooleanOp::Subtract, cx))
                .unwrap()
                .body;
        let edge = edge_near(&sliced, p(slice, (100.0 - slice * slice).sqrt(), 5.0));
        for d in [[1.0, 2.0], [2.0, 1.0], [1.0, 1.0]] {
            let got = asks(&sliced, edge, d, false);
            assert!(
                matches!(
                    got,
                    Err(TraceError::Size {
                        cause: SizeError::ConicNotStraight { .. },
                        ..
                    })
                ),
                "slice {slice} {d:?}: {got:?}"
            );
        }
    }
    let cyl = scx_make::cylinder(
        &Frame::WORLD,
        mm(10.0),
        mm(10.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    // the quarter of the cylinder in x >= 0, y >= 0
    let cut = |o: Point3, size: [f64; 3]| {
        made::block(
            &Frame::new(o, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap(),
            size.map(mm),
            &doc,
        )
        .unwrap()
        .body
    };
    let minus = |a: &Brep, b: &Brep| {
        with_cx(|cx| scx_boolean::boolean(a, b, scx_boolean::BooleanOp::Subtract, cx))
            .unwrap()
            .body
    };
    let quarter = minus(
        &minus(&cyl, &cut(p(-11.0, -11.0, -1.0), [11.0, 22.0, 12.0])),
        &cut(p(-1.0, -11.0, -1.0), [12.0, 11.0, 12.0]),
    );
    assert!((vol(&quarter) - 250.0 * PI).abs() < 1e-6);
    let edge = edge_near(&quarter, p(0.0, 10.0, 5.0));
    for d in [[1.0, 2.0], [2.0, 1.0], [1.0, 1.0]] {
        let got = asks(&quarter, edge, d, false);
        assert!(
            matches!(
                got,
                Err(TraceError::Size {
                    cause: SizeError::ConicNotStraight { .. },
                    ..
                })
            ),
            "{d:?}: {got:?}"
        );
    }
}

/// The asks of the two-distance fillet of `edge` on `body` with `d`, or why there are none.
fn asks(body: &Brep, edge: EdgeId, d: [f64; 2], flip: bool) -> Result<Vec<BlendAsk>, TraceError> {
    two_distance_conic(
        body,
        &[edge],
        [mm(d[0]), mm(d[1])],
        flip,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
}

/// The pin's `check_conic_room` (#15243, `session/two_offsets.rs`): a setback past the face it
/// runs along puts that rail off its face, refused at the setup naming the face, before the
/// blend can overflow or roll over. Truth: the block's side face is 9 high, so the setbacks
/// scaled together fit while the side one is at most 9 (`[5, 10]` scale 0.9 of the larger, 10:
/// 9 mm; `[4, 9.2]` scale 9/9.2 of 9.2: 9 mm), and an equal pair is the ball of radius `d`
/// (a right wedge), which fits to radius 9: `[10, 10]` is refused naming 9 where main built a
/// round overflowing the side face (the pin refuses it alike). The flip asks the same rails.
/// Pairs within the faces (`[14, 2]`, `[8.9, 8.9]`) are asked as before.
#[test]
fn two_distance_fillet_past_a_face_has_no_room() {
    let body = block();
    let edge = edge_near(&body, p(21.0, 6.5, 9.0));
    let side = body
        .faces()
        .find(|f| {
            matches!(f.surface(), Surface::Plane(pl)
                if pl.frame().z().as_vec().dot(Vec3::new(1.0, 0.0, 0.0)).abs() > 0.999
                    && (pl.frame().origin().x - 21.0).abs() < 1e-9)
        })
        .unwrap()
        .id();
    for (d, flip) in [
        ([5.0, 10.0], false),
        ([10.0, 5.0], true),
        ([4.0, 9.2], false),
        ([10.0, 10.0], false),
    ] {
        match asks(&body, edge, d, flip) {
            Err(TraceError::Size {
                edge: at,
                cause:
                    SizeError::ConicNoRoom {
                        edge: e,
                        face,
                        fits,
                    },
            }) => {
                assert_eq!((at, e, face), (edge, edge, side), "{d:?}");
                assert!((fits.mm() - 9.0).abs() < 1e-9, "{d:?}: fits {}", fits.mm());
            }
            other => panic!("{d:?} {flip}: {other:?}"),
        }
    }
    for d in [[14.0, 2.0], [8.9, 8.9]] {
        assert!(asks(&body, edge, d, false).is_ok(), "{d:?}");
    }
}
