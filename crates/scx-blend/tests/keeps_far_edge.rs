// Written for solidcorex. Apache-2.0.
//! A round bigger than the wall it rolls on keeps the wall's far edge (row `PF3892`, ported
//! from the pin's `round_past_its_wall_on_the_continued_wall.rs`, #30466, #30567): the ball
//! stays tangent to the face it keeps and passes through the wall's bottom edge, so that edge
//! and the face beyond it stay where they are. Rolling past
//! ([`EdgeOverflow::RollPast`]) builds the older result, on the wall continued past the rim
//! and trimmed at its crease, which swallows the bottom edge.
//!
//! The plate is 100 x 100 x 10, its top edge at x = 0 rounded r (L = 100, t = 10). Every
//! expected value is closed form, from the section: up to r = (L² + t²) / 2t = 505 the ball
//! touches the top face at xc = sqrt(r² - (r - t)²) and passes through the bottom edge
//! (0, 0): the material above that arc goes.
//!
//! The 2 mm disc wall (R13 x 2, r 2.5) is the plate's section turned about the disc's axis,
//! by Pappus. The 40 x 30 x 10 box of #30466 is the plate's section on each of its top
//! edges. A round a hair past its wall (within the tolerance) is trimmed at its crease as
//! before. A request of two edges rolls past whatever it asks, as the pin's does.
//!
//! Not ported: the pin's hemisphere (`fillets/5236`), its round breaking into a hollow and its
//! round ending on a curved face are the crease trim's and the fit's, covered where those are
//! ported; its Offset Face reblend is ported in `scx-offset`'s tests.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, Blended, EdgeOverflow, InsertError, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

/// The plate's length across the round, its thickness, and its length along the edge.
const L: f64 = 100.0;
const T: f64 = 10.0;
const W: f64 = 100.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn block(x: f64, y: f64, z: f64) -> Brep {
    made::block(&Frame::WORLD, [mm(x), mm(y), mm(z)], &Document::default())
        .unwrap()
        .body
}

fn disc(radius: f64, height: f64) -> Brep {
    made::cylinder(&Frame::WORLD, mm(radius), mm(height), &Document::default())
        .unwrap()
        .body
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

/// The disc's top rim: the circle edge at height `z`.
fn rim_at(body: &Brep, z: f64) -> EdgeId {
    body.edges()
        .find(|e| {
            matches!(e.shape(), EdgeShape::Curve { curve: scx_curve::Curve::Circle(c), .. }
                if (c.frame().origin().z - z).abs() < 1e-9)
        })
        .expect("a rim")
        .id()
}

/// A round of `r` of `edges`, under `overflow`.
fn round(
    body: &Brep,
    edges: Vec<EdgeId>,
    r: f64,
    overflow: EdgeOverflow,
) -> Result<Blended, InsertError> {
    let opts = BlendOptions {
        edge_overflow: overflow,
        ..BlendOptions::default()
    };
    let asks = [BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }];
    with_cx(|cx| blend_with(body, &asks, &opts, cx))
}

/// A solid of `faces` faces and the volume `want` to `rel`.
fn holds(b: &Brep, faces: usize, want: f64, rel: f64) {
    let class = with_cx(|cx| scx_check::check(b, cx, Scope::Import).unwrap().class);
    assert_eq!(class, Class::Solid);
    assert_eq!(b.faces().count(), faces, "faces");
    let v = vol(b);
    assert!((v - want).abs() <= rel * want, "{v} vs {want}");
}

/// `∫ sqrt(r² - u²) du` from 0 to `u`.
fn quarter(u: f64, r: f64) -> f64 {
    (u * (r * r - u * u).sqrt() + r * r * scx_num::fmath::asin(u / r)) / 2.0
}

/// The regimes' bound, r = (L² + t²) / 2t: the ball touching the top face and the bottom
/// edge touches the top face at its far edge.
fn bound() -> f64 {
    (L * L + T * T) / (2.0 * T)
}

/// The area a section `t` thick loses to a round of `r` past its wall, up to the bound: the
/// ball of centre (xc, t - r), xc = sqrt(r² - (r - t)²), touches the top at xc and passes
/// through the bottom edge (0, 0), and the region above its arc goes: xc r - ∫ from 0 to xc.
fn lost_keeping_the_edge(t: f64, r: f64) -> f64 {
    let xc = (r * r - (r - t) * (r - t)).sqrt();
    xc * r - quarter(xc, r)
}

/// A section `t` thick on the wall continued below it (the crease trim): the ball of centre
/// (r, t - r) crosses the bottom at xm = r - sqrt(r² - (r - t)²); the section loses the
/// whole thickness up to xm and the region above the arc from there to x = r.
fn lost_on_continued_wall(t: f64, r: f64) -> f64 {
    let xm = r - (r * r - (r - t) * (r - t)).sqrt();
    t * xm + r * (r - xm) - quarter(r - xm, r)
}

/// The round's face, the one face not on a plane: an exact cylinder.
fn round_cylinder(b: &Brep) -> scx_surface::Cylinder {
    let mut found = None;
    for f in b.faces() {
        match f.surface() {
            Surface::Plane(_) => {}
            Surface::Cylinder(c) => {
                assert!(found.is_none(), "one round face");
                found = Some(*c);
            }
            s => panic!("a round face on {s:?}"),
        }
    }
    found.expect("a round face")
}

/// The distance from `q` to the axis of `c`.
fn off_axis(c: &scx_surface::Cylinder, q: Point3) -> f64 {
    let z: Vec3 = c.frame().z().into();
    let d = q - c.frame().origin();
    (d - z * d.dot(z)).length()
}

/// The plate up to the bound: the closed form to 1e-9, six faces (the wall is gone), the
/// round an exact cylinder of radius r about (xc, t - r), so tangent to the top face along
/// x = xc and through the bottom edge, which is still an edge of the body.
#[test]
fn a_round_up_to_the_bound_is_tangent_to_the_top_and_keeps_the_bottom_edge() {
    assert!((bound() - 505.0).abs() < 1e-12);
    for r in [20.0, 50.0, 90.0, 100.0, 154.7, 200.0, 400.0, 500.0] {
        let b = block(L, W, T);
        let e = edge_near(&b, p(0.0, 50.0, T));
        let done = round(&b, vec![e], r, EdgeOverflow::KeepEdges)
            .unwrap_or_else(|e| panic!("r {r}: {e}"))
            .done
            .body;
        holds(&done, 6, L * T * W - W * lost_keeping_the_edge(T, r), 1e-9);
        let c = round_cylinder(&done);
        assert!((c.radius().mm() - r).abs() <= 1e-9 * r, "r {r}");
        let xc = (r * r - (r - T) * (r - T)).sqrt();
        for y in [10.0, 50.0, 90.0] {
            // tangent to the top face: the axis r below the line x = xc on the top
            let top = off_axis(&c, p(xc, y, T));
            assert!(
                (top - r).abs() <= 1e-9 * r,
                "r {r}: tangent line off by {top}"
            );
            let above = off_axis(&c, p(xc, y, T + 1.0));
            assert!((above - r - 1.0).abs() <= 1e-9 * r, "r {r}: not tangent");
            // through the bottom edge, which stays
            let bottom = off_axis(&c, p(0.0, y, 0.0));
            assert!(
                (bottom - r).abs() <= 1e-9 * r,
                "r {r}: bottom edge off by {bottom}"
            );
        }
        edge_near(&done, p(0.0, 50.0, 0.0));
    }
}

/// #30466: a 40 x 30 x 10 box, one top edge rounded 1.2, 1.5 and 2 times the box's height,
/// on the long edge (y = 0, 40 long, the top 30 across) and on the short one (x = 0, 30
/// long, the top 40 across). Each keeps its bottom edge: the plate's section over the edge's
/// length, the closed form to 1e-9, six faces, and the bottom edge still an edge of the body.
#[test]
fn a_box_edge_rounded_past_its_height_keeps_the_bottom_edge() {
    let (length, width, height) = (40.0, 30.0, 10.0);
    for r in [12.0, 15.0, 20.0] {
        for (at, bottom, along) in [
            (p(20.0, 0.0, height), p(20.0, 0.0, 0.0), length),
            (p(0.0, 15.0, height), p(0.0, 15.0, 0.0), width),
        ] {
            let b = block(length, width, height);
            let e = edge_near(&b, at);
            let done = round(&b, vec![e], r, EdgeOverflow::KeepEdges)
                .unwrap_or_else(|e| panic!("r {r} at {at:?}: {e}"))
                .done
                .body;
            let want = length * width * height - along * lost_keeping_the_edge(height, r);
            holds(&done, 6, want, 1e-9);
            edge_near(&done, bottom);
            let c = round_cylinder(&done);
            let d = off_axis(&c, bottom);
            assert!(
                (d - r).abs() <= 1e-9 * r,
                "r {r} at {at:?}: bottom edge off by {d}"
            );
        }
    }
}

/// The disc R13 x 2, its top rim rounded r 2.5 (rig `190-fillet-disc-rim-past-its-2mm-wall`):
/// the plate's section turned about the axis. The ball touches the top at
/// sqrt(2rt - t²) = sqrt 6 inside the rim and passes through the bottom rim; the solid loses
/// 2π ∫ ρ dA over the region above that arc: (R - xc)(r xc - ∫₀^xc sqrt(r² - w²) dw) +
/// r xc²/2 + ((r - t)³ - r³)/3. The round is an exact torus. Also r 2.02 (the pin's
/// `a_round_clearly_past_its_wall_keeps_the_bottom_rim`).
#[test]
fn the_disc_round_keeps_its_bottom_rim() {
    let (big, t) = (13.0_f64, 2.0_f64);
    // r 2.02 passes the bottom rim by 9.9e-5 on the wall continued, more than the tolerance
    // (the pin's `issue_2385_crease_along_edge`)
    for r in [2.02_f64, 2.5] {
        let xc = (r * r - (r - t) * (r - t)).sqrt();
        let lost = (big - xc) * (r * xc - quarter(xc, r))
            + r * xc * xc / 2.0
            + ((r - t) * (r - t) * (r - t) - r * r * r) / 3.0;
        let want = PI * big * big * t - 2.0 * PI * lost;
        if r == 2.5 {
            assert!((want - 965.536_758_055_394).abs() < 1e-9, "{want}");
        }
        let b = disc(big, t);
        let e = rim_at(&b, t);
        let done = round(&b, vec![e], r, EdgeOverflow::KeepEdges)
            .unwrap_or_else(|e| panic!("r {r}: {e}"))
            .done
            .body;
        holds(&done, 3, want, 1e-9);
        let tori = done
            .faces()
            .filter(|f| {
                matches!(f.surface(), Surface::Torus(tor)
                    if (tor.major().mm() - (big - xc)).abs() <= 1e-9
                        && (tor.minor().mm() - r).abs() <= 1e-9)
            })
            .count();
        assert_eq!(tori, 1, "r {r}: the round an exact torus");
    }
}

/// Rig `fillets/5158`: #1467's 40 x 20 x 10 box, its top edge on the 10 mm face rounded
/// r 10.01. The round on the continued wall passes 5e-6 inside the bottom edge, within the
/// body's tolerance: the edge is kept, as at any larger radius (row PF8630; the pin rolls past).
#[test]
fn a_round_a_hair_past_its_wall_keeps_the_far_edge() {
    let r = 10.01_f64;
    let inside = (r * r + (r - 10.0) * (r - 10.0)).sqrt() - r;
    assert!(inside < 1e-5, "{inside}");
    let b = block(40.0, 20.0, 10.0);
    let e = edge_near(&b, p(20.0, 0.0, 10.0));
    let done = round(&b, vec![e], r, EdgeOverflow::KeepEdges)
        .unwrap()
        .done
        .body;
    holds(
        &done,
        6,
        8000.0 - 40.0 * lost_keeping_the_edge(10.0, r),
        1e-9,
    );
}

/// Rolling past, the plate's round is on the wall continued below the plate and trimmed at its
/// crease with the bottom, swallowing the bottom edge.
#[test]
fn rolling_past_the_plate_round_is_on_the_continued_wall() {
    for r in [20.0, 50.0, 90.0] {
        let b = block(L, W, T);
        let e = edge_near(&b, p(0.0, 50.0, T));
        let done = round(&b, vec![e], r, EdgeOverflow::RollPast)
            .unwrap()
            .done
            .body;
        holds(&done, 6, L * T * W - W * lost_on_continued_wall(T, r), 1e-9);
    }
}

/// Rolling past, #30466's 40 x 30 x 10 box loses [`lost_on_continued_wall`] over the edge's
/// length, and its bottom edge moves in to xm = r - sqrt(r² - (r - 10)²).
#[test]
fn rolling_past_a_box_edge_swallows_the_bottom_edge() {
    for r in [12.0, 15.0, 20.0] {
        for (at, along, moved) in [
            (p(20.0, 0.0, 10.0), 40.0, Vec3::new(0.0, 1.0, 0.0)),
            (p(0.0, 15.0, 10.0), 30.0, Vec3::new(1.0, 0.0, 0.0)),
        ] {
            let b = block(40.0, 30.0, 10.0);
            let e = edge_near(&b, at);
            let done = round(&b, vec![e], r, EdgeOverflow::RollPast)
                .unwrap()
                .done
                .body;
            holds(
                &done,
                6,
                12000.0 - along * lost_on_continued_wall(10.0, r),
                1e-9,
            );
            let xm = r - (r * r - (r - 10.0) * (r - 10.0)).sqrt();
            edge_near(&done, p(at.x, at.y, 0.0) + moved * xm);
        }
    }
}

/// Rolling past, the disc R13 x 2 rounded r 2.5 is the plate's section on the continued wall
/// turned about the axis (957.6922389452784).
#[test]
fn rolling_past_the_disc_round_is_on_the_continued_wall() {
    let s = 3.125 * PI / 2.0 - (0.5 * 6.0_f64.sqrt() / 2.0 + 3.125 * scx_num::fmath::asin(0.2));
    let removed = PI * (58.75 * 2.0 - 21.0 * s - (12.5 - (15.625 - 0.125) / 3.0));
    let continued = 338.0 * PI - removed;
    assert!(
        (continued - 957.692_238_945_278_4).abs() < 1e-9,
        "{continued}"
    );
    let b = disc(13.0, 2.0);
    let e = rim_at(&b, 2.0);
    let done = round(&b, vec![e], 2.5, EdgeOverflow::RollPast)
        .unwrap()
        .done
        .body;
    holds(&done, 3, continued, 1e-9);
}

/// A request of two edges rolls past whatever it asks (the pin's `blend_session`: only a
/// call of one edge keeps it): the plate's two opposite top edges rounded 20 at once lose the
/// continued wall's section on each side.
#[test]
fn a_request_of_two_edges_rolls_past() {
    let r = 20.0;
    let b = block(L, W, T);
    let edges = vec![edge_near(&b, p(0.0, 50.0, T)), edge_near(&b, p(L, 50.0, T))];
    let done = round(&b, edges, r, EdgeOverflow::KeepEdges)
        .unwrap()
        .done
        .body;
    holds(
        &done,
        6,
        L * T * W - 2.0 * W * lost_on_continued_wall(T, r),
        1e-9,
    );
}
