// Written for solidcorex. Apache-2.0.
//! SolidCraft's `hell_with_a_chamfer` reduced to scx bodies (rows `PF2646`, `PF2647`,
//! `PF2702`, `PF2703`).
//!
//! **PF2646, PF2703.** A disc of radius 24.2 joined to a bar by arcs of radius 21 (Extrude1
//! and Fillet1), cut through along y by an elliptic hole whose wall is one face with its seam
//! at the ellipse's major-axis end (Extrude3). The hole's `-y` rim is three edges: one on the
//! arc's wall and two on the disc's cylinder, split by the wall's seam. Chamfered 5 all round,
//! the pin makes three faces: its fillet geometry is split where a rail crosses an edge of its
//! support (`split_fillet_geom`), a seam edge too. scx makes two (row `PF2703`, docs/12
//! `seam-split-blend-face`): a seam is where the wall's parameter wraps, no edge of its shape,
//! so the two pieces on the cylinder, on the same two supports, are one surface, traced on
//! across the seam with the wall unrolled there (`geom/groups.rs` `on_a_seam`,
//! `trace/joined_run.rs`). The volume is the pin's for the same features (SolidCraft's design
//! with the other features suppressed, run on the pin).
//!
//! **PF2647, PF2702.** A bar `|y| <= 10` ending in a half disc of radius 10, its other end's
//! corners cut 3 at 45 degrees onto a boss `|y| <= 7` (Chamfer2 and Extrude2), `0 <= z <= 20`.
//! The bottom outline past the cuts is chamfered 8, wider than the corner cuts, so its section
//! reaches the boss. The pin cuts the chamfer by its end face carried on (the corner cut's
//! plane `x + y = -70`, SMLib's Nx1 end on the extended end face), and its cap on that plane
//! notches the boss to `x = -68` on the bottom (docs/12 `chamfer-notch-past-narrow-end-face`).
//! scx runs the chamfer on across the corner cut and caps it where the cut ends (row
//! `PF2702`, `narrow_end.rs`): here on the plane `x = -63` square to the edge,
//! rule (2), as the face beyond the cut at its far bottom vertex is the boss's side, along the
//! edge. The cap is the flat triangle `(-63, -7, 0)`, `(-63, -7, 5)`, `(-63, -2, 0)`:
//! SolidCraft's `(-62.83, -6.69, 0)`, `(-62.83, -6.69, 5)`, `(-62.83, -1.69, 0)` in its
//! design's frame. The removed volume is a closed form: the section's triangle (legs 8, area 32)
//! along the two straight edges (60 each) and by Pappus round the half disc
//! (`32 (10 pi - 8 pi / 3)`), and at each end the part of the section in the body between
//! `x = -60` and the cap: `int_0^3 s (8 - s) ds + 3 int_3^8 (8 - s) ds = 129 / 2` (`s = y + 10`).
//! Where the bar's front face survives beside a narrower boss, that face caps the chamfer,
//! rule (1): turned by `theta` about its outer vertex, each end adds `(125 / 6) tan(theta)`.
//! The caps are the blend's faces, made along the edge they end (SolidCraft names faces by
//! that history).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, Blended, Chamfer, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, Origin};
use scx_check::Scope;
use scx_make::{Span, extrude, extrude_joined};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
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

fn at(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn chamfered(body: &Brep, edges: Vec<EdgeId>, d: f64) -> Blended {
    let ask = BlendAsk {
        edges,
        size: Size::Chamfer(Chamfer::Equal(mm(d))),
        section: Section::Chord,
    };
    with_cx(|cx| blend_with(body, &[ask], &BlendOptions::default(), cx)).unwrap()
}

fn full_clean(b: &Brep) {
    let report = with_cx(|cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert!(report.list.is_empty(), "{report:?}");
}

// PF2646 -------------------------------------------------------------------

const R: f64 = 24.207_436_873_820_41;
const W: f64 = 9.690_418_405_122;
const RF: f64 = 21.0;
const X_END: f64 = -62.825_262_008_612_23;

/// Extrude1 and Fillet1: a disc of radius `R` and a bar `|y| <= W` out to `x = -62.8`, the bar's
/// sides joined to the disc by arcs of radius `RF`, `0 <= z <= 44`.
fn disc_bar() -> Brep {
    let doc = Document::default();
    let cy = W + RF;
    let cx = -((R + RF) * (R + RF) - cy * cy).sqrt();
    let k = R / (R + RF);
    let (t1, t2) = (at(cx * k, -cy * k), at(cx * k, cy * k));
    let segs = vec![
        Segment::arc(at(0.0, 0.0), t1, t2, Sense::Forward),
        Segment::arc(at(cx, cy), t2, at(cx, W), Sense::Reversed),
        Segment::line(at(cx, W), at(X_END, W)),
        Segment::line(at(X_END, W), at(X_END, -W)),
        Segment::line(at(X_END, -W), at(cx, -W)),
        Segment::arc(at(cx, -cy), at(cx, -W), t1, Sense::Reversed),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    extrude(
        &region,
        &Frame::WORLD,
        Span::new(mm(0.0), mm(44.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

const EA: f64 = 12.8;
const EB: f64 = 5.216_713_687_266_656;

/// Extrude3: the elliptic hole along y, centre `(x, z) = (-16, 18.8)`, its wall one face with
/// its seam at `x = -3.2`.
fn holed() -> Brep {
    let doc = Document::default();
    let frame = Frame::new(
        Point3::new(0.0, -32.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    // local (u, v) is world (u, -v)
    let c = at(-16.0, -18.8);
    let (p, q) = (at(-16.0 + EA, -18.8), at(-16.0 - EA, -18.8));
    let segs = vec![
        Segment::ellipse(c, Vec2::new(EA, 0.0), EB / EA, [p, q], Sense::Forward),
        Segment::ellipse(c, Vec2::new(EA, 0.0), EB / EA, [q, p], Sense::Forward),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let tool = extrude_joined(
        &region,
        &[vec![true, true]],
        &frame,
        Span::new(mm(0.0), mm(64.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    with_cx(|cx| boolean(&disc_bar(), &tool, BooleanOp::Subtract, cx))
        .unwrap()
        .body
}

/// The hole's rim on the `-y` side.
fn rim_minus_y(b: &Brep) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            (0..=8).all(|i| {
                let p = curve.point(interval.min() + interval.length() * f64::from(i) / 8.0);
                let (u, w) = ((p.x + 16.0) / EA, (p.z - 18.8) / EB);
                p.y < -1.0 && (u * u + w * w - 1.0).abs() < 1e-6
            })
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// The pin's volumes for Extrude1, Fillet1 and Extrude3, and after Chamfer4 (pin 303f928276).
const PIN_HOLED: f64 = 108_467.933_354_975_82;
const PIN_CHAMFERED: f64 = 107_842.485_382_202_74;

#[test]
fn a_chamfer_round_a_rim_split_at_the_walls_seam_is_one_face_across_the_seam() {
    let body = holed();
    assert!((vol(&body) - PIN_HOLED).abs() <= 1e-9 * PIN_HOLED);
    let rim = rim_minus_y(&body);
    assert_eq!(rim.len(), 3);
    let done = chamfered(&body, rim.clone(), 5.0);
    let b = &done.done.body;
    full_clean(b);
    // one face on the arc's wall and one on the disc across the wall's seam (the pin's three
    // split the disc's at the seam)
    let mut faces: Vec<_> = done.made.iter().map(scx_blend::MadeFace::face).collect();
    faces.sort_unstable();
    faces.dedup();
    assert_eq!(faces.len(), 2);
    assert_eq!(b.faces().count(), body.faces().count() + 2);
    let got = vol(b);
    assert!(
        (got - PIN_CHAMFERED).abs() <= 1e-9 * PIN_CHAMFERED,
        "{got} vs {PIN_CHAMFERED}"
    );
}

// PF2647, PF2702 ---------------------------------------------------------------

/// A bar `|y| <= 10` from `x = -60` to a half disc about the origin, its `-x` corners cut 3 at
/// 45 degrees to `(-63, -+7)`, then its front face, turned `theta` about that vertex, out to
/// `|y| = boss`, and a boss `|y| <= boss` out to `x = -73`, `0 <= z <= 20`. With `boss = 7`
/// there is no front face (SolidCraft's design).
fn bar_boss(boss: f64, theta: f64) -> Brep {
    let doc = Document::default();
    let xf = -63.0 - (7.0 - boss) * scx_num::fmath::tan(theta);
    let mut segs = vec![
        Segment::line(at(-60.0, -10.0), at(0.0, -10.0)),
        Segment::arc(at(0.0, 0.0), at(0.0, -10.0), at(0.0, 10.0), Sense::Forward),
        Segment::line(at(0.0, 10.0), at(-60.0, 10.0)),
        Segment::line(at(-60.0, 10.0), at(-63.0, 7.0)),
    ];
    if boss < 7.0 {
        segs.push(Segment::line(at(-63.0, 7.0), at(xf, boss)));
    }
    segs.extend([
        Segment::line(at(xf, boss), at(-73.0, boss)),
        Segment::line(at(-73.0, boss), at(-73.0, -boss)),
        Segment::line(at(-73.0, -boss), at(xf, -boss)),
    ]);
    if boss < 7.0 {
        segs.push(Segment::line(at(xf, -boss), at(-63.0, -7.0)));
    }
    segs.push(Segment::line(at(-63.0, -7.0), at(-60.0, -10.0)));
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    extrude(
        &region,
        &Frame::WORLD,
        Span::new(mm(0.0), mm(20.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The bottom outline's edges past `x = -60`.
fn bottom_chain(b: &Brep) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let p = curve.point(interval.mid());
            p.z.abs() < 1e-9
                && p.x > -59.0
                && (0..=8).all(|i| {
                    curve
                        .point(interval.min() + interval.length() * f64::from(i) / 8.0)
                        .z
                        .abs()
                        < 1e-9
                })
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// The chamfer 8 of [`bar_boss`]'s bottom chain: built Full-clean, the removed volume the
/// closed form with `end` at each end (module docs), its bottom rail's ends at `(x, -+2, 0)`,
/// and every face the blend made made along an asked edge.
fn runs_out(boss: f64, theta: f64, end: f64, x: f64) -> Blended {
    let body = bar_boss(boss, theta);
    let chain = bottom_chain(&body);
    assert_eq!(chain.len(), 3);
    let done = chamfered(&body, chain.clone(), 8.0);
    let b = &done.done.body;
    full_clean(b);
    let removed = 2.0 * (32.0 * 60.0 + end) + 32.0 * (10.0 * PI - 8.0 * PI / 3.0);
    let got = vol(&body) - vol(b);
    assert!(
        (got - removed).abs() <= 1e-9 * removed,
        "{got} vs {removed}"
    );
    for y in [-2.0, 2.0] {
        assert!(
            b.vertices().any(|v| {
                let p = v.point();
                (p.x - x).abs() < 1e-9 && (p.y - y).abs() < 1e-9 && p.z.abs() < 1e-9
            }),
            "no rail end at ({x}, {y}, 0)"
        );
    }
    for (f, os) in &done.done.changes.faces.created {
        if os.iter().all(|o| matches!(o, Origin::Face(_))) {
            continue;
        }
        assert!(
            os.iter()
                .any(|o| matches!(o, Origin::Edge(e) if chain.contains(e))),
            "{f:?} {os:?}"
        );
    }
    done
}

#[test]
fn a_chamfer_wider_than_its_end_face_runs_on_across_it_to_a_flat_cap() {
    // rule (2): the face beyond the corner cut is the boss's side, along the edge
    let done = runs_out(7.0, 0.0, 129.0 / 2.0, -63.0);
    let b = &done.done.body;
    // the corner cuts stay the only faces on their planes: nothing is cut on them past the
    // cut (the pin's cap there notches the boss to x = -68)
    let on_cuts = b
        .faces()
        .filter(|f| match f.surface() {
            Surface::Plane(p) => {
                let n = Vec3::from(p.normal(Point2::new(0.0, 0.0)));
                (n.x.abs() - core::f64::consts::FRAC_1_SQRT_2).abs() < 1e-12 && n.y.abs() > 0.7
            }
            _ => false,
        })
        .count();
    assert_eq!(on_cuts, 2);
    // each cap the flat triangle in x = -63 from the boss's side to the rail's end
    for y in [-7.0, 7.0] {
        assert!(b.vertices().any(|v| {
            let p = v.point();
            (p.x + 63.0).abs() < 1e-9 && (p.y - y).abs() < 1e-9 && (p.z - 5.0).abs() < 1e-9
        }));
    }
    let caps: Vec<_> = b
        .faces()
        .filter(|f| match f.surface() {
            Surface::Plane(p) => {
                let n = Vec3::from(p.normal(Point2::new(0.0, 0.0)));
                (n.x.abs() - 1.0).abs() < 1e-12 && (p.frame().origin().x + 63.0).abs() < 1e-9
            }
            _ => false,
        })
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(caps.len(), 2);
    for c in &caps {
        assert!(
            !done.made.iter().any(|m| m.face() == *c),
            "a cap is no round"
        );
    }
}

#[test]
fn a_chamfer_wider_than_its_end_face_is_capped_flush_on_the_square_front_face_past_it() {
    // rule (1) on a front face square to the edge: the same plane as rule (2)
    runs_out(4.0, 0.0, 129.0 / 2.0, -63.0);
}

#[test]
fn a_chamfer_wider_than_its_end_face_is_capped_on_the_turned_front_face_past_it() {
    // rule (1): the front face beyond the cut, turned 10 degrees, caps the chamfer on its
    // own plane, `x = -63 - (y + 7) tan(theta)`, flush with it; rule (2)'s square cap would
    // leave a sliver of the corner standing proud of it
    let theta = 10_f64.to_radians();
    runs_out(
        4.0,
        theta,
        129.0 / 2.0 + 125.0 / 6.0 * scx_num::fmath::tan(theta),
        -63.0 - 5.0 * scx_num::fmath::tan(theta),
    );
}

/// A bar `|x| <= 60`, `|y| <= 10`, its four corners cut 3 at 45 degrees onto a boss
/// `|y| <= 7` out to `|x| = 73` at each end, `0 <= z <= 20`.
fn bar_two_bosses() -> Brep {
    let doc = Document::default();
    let pts = [
        (-60.0, -10.0),
        (60.0, -10.0),
        (63.0, -7.0),
        (73.0, -7.0),
        (73.0, 7.0),
        (63.0, 7.0),
        (60.0, 10.0),
        (-60.0, 10.0),
        (-63.0, 7.0),
        (-73.0, 7.0),
        (-73.0, -7.0),
        (-63.0, -7.0),
    ];
    let segs = (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(at(a.0, a.1), at(b.0, b.1))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    extrude(
        &region,
        &Frame::WORLD,
        Span::new(mm(0.0), mm(20.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

#[test]
fn a_straight_chamfer_wider_than_its_end_faces_runs_on_to_flat_caps_at_both_ends() {
    // one straight edge between two planes, ended at both ends on a corner cut narrower than
    // the chamfer: rule (2) at each end, as on the chain above
    let body = bar_two_bosses();
    let edge: Vec<EdgeId> = bottom_chain(&body)
        .into_iter()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = body.edge(*e).unwrap().shape() else {
                return false;
            };
            let p = curve.point(interval.mid());
            (p.y + 10.0).abs() < 1e-9
        })
        .collect();
    assert_eq!(edge.len(), 1);
    let done = chamfered(&body, edge, 8.0);
    let b = &done.done.body;
    full_clean(b);
    let removed = 32.0 * 120.0 + 2.0 * 129.0 / 2.0;
    let got = vol(&body) - vol(b);
    assert!(
        (got - removed).abs() <= 1e-9 * removed,
        "{got} vs {removed}"
    );
    for x in [-63.0, 63.0] {
        assert!(b.vertices().any(|v| {
            let p = v.point();
            (p.x - x).abs() < 1e-9 && (p.y + 2.0).abs() < 1e-9 && p.z.abs() < 1e-9
        }));
    }
}
