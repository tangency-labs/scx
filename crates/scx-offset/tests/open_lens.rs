// Written for solidcorex. Apache-2.0.
//! An inset shell's step along a round tangent to the open face, carried on past an edge
//! whose offsets part (the pin's #24625, `offset_executive/open_lens.rs`).
//!
//! A box 23.9 x 14.3 x 11, its top edge at y = 7.15 rounded `big`, with a boss r `r` (seam at
//! [`SEAM`]) standing from z = 10.5 to 19.8 at (16.5, 0), shelled -1.1 open at the top. Where
//! the boss's wall crosses the round's tangent edge on the top, the boss's wall and the round
//! meet along an edge E; inset by the wall their offsets part, so E has no offset, and the
//! step from the top down to the round's inset runs on past E along the tangent line.
//!
//! **Truth** (the pin's test, hand-worked):
//! - the part: the box, less the round's corner `23.9 (1 - pi/4) big^2`, plus the boss
//!   `pi r^2 9.3`, less the boss inside the box over 10.5..11 (its disc less the segment past
//!   the round's section at each height);
//! - less the main cavity, the box inset by 1.1 below the open top, its round inset to
//!   `big - 1.1`: `21.7 (12.1 9.9 - (w big - pi/4 w^2))`, `w = big - 1.1`;
//! - less the boss's column of radius `r - 1.1` from the open top to 1.1 under the boss's top.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_blend::{BlendAsk, Size as AskSize, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, FaceId, Given, UseGeom};
use scx_check::{Class, Scope};
use scx_curve::Curve;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath::{acos, cos, sin, tan};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::ParamAxis;
use scx_offset::{Join, OffsetError, shell};
use scx_surface::Surface;
use scx_surface::blend::Section;

/// Where the pin's `turned_cylinder` starts its circles, radians off +X.
const SEAM: f64 = 0.6131;

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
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

fn rel(got: f64, want: f64) -> f64 {
    (got - want).abs() / want.abs()
}

/// The pin's 5-point Gauss-Legendre rule in 400 pieces, smoothstepped at the ends.
fn integral(a: f64, b: f64, f: impl Fn(f64) -> f64) -> f64 {
    let inner = (5.0 - 2.0 * (10.0_f64 / 7.0).sqrt()).sqrt() / 3.0;
    let outer = (5.0 + 2.0 * (10.0_f64 / 7.0).sqrt()).sqrt() / 3.0;
    let w_inner = (322.0 + 13.0 * 70.0_f64.sqrt()) / 900.0;
    let w_outer = (322.0 - 13.0 * 70.0_f64.sqrt()) / 900.0;
    let nodes = [
        (0.0, 128.0 / 225.0),
        (inner, w_inner),
        (-inner, w_inner),
        (outer, w_outer),
        (-outer, w_outer),
    ];
    let pieces = 400;
    let h = 1.0 / f64::from(pieces);
    let mut sum = 0.0;
    for i in 0..pieces {
        let mid = (f64::from(i) + 0.5) * h;
        for (x, w) in nodes {
            let u = mid + 0.5 * h * x;
            let at = a + (b - a) * u * u * (3.0 - 2.0 * u);
            sum += 0.5 * h * w * f(at) * (b - a) * 6.0 * u * (1.0 - u);
        }
    }
    sum
}

/// The box with its top edge at y = 7.15 rounded `big`, and the boss r `r` joined on.
fn part(big: f64, r: f64) -> Brep {
    let f = Frame::new(Point3::new(11.2, -7.15, 0.0), Vec3::Z, Vec3::X).unwrap();
    let b = with_cx(|cx| scx_make::block(&f, [23.9, 14.3, 11.0].map(mm), cx))
        .unwrap()
        .body;
    let edges = b
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                [interval.min(), interval.mid()].iter().all(|&t| {
                    let p = curve.point(t);
                    (p.z - 11.0).abs() < 1e-9 && (p.y - 7.15).abs() < 1e-9
                })
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    let ask = BlendAsk {
        edges,
        size: AskSize::Radius(mm(big)),
        section: Section::Circle,
    };
    let b = with_cx(|cx| blend(&b, &[ask], cx)).unwrap().done.body;
    let x = Vec3::new(cos(SEAM), sin(SEAM), 0.0);
    let f = Frame::new(Point3::new(16.5, 0.0, 10.5), Vec3::Z, x).unwrap();
    let boss = with_cx(|cx| scx_make::cylinder(&f, mm(r), mm(9.3), cx))
        .unwrap()
        .body;
    with_cx(|cx| boolean(&b, &boss, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// The plane face of `b` lying on z = 11 (the box's top).
fn top(b: &Brep) -> FaceId {
    b.faces()
        .find(|f| {
            matches!(f.surface(), Surface::Plane(p)
                if p.frame().z().z.abs() > 0.5 && (p.frame().origin().z - 11.0).abs() < 1e-9)
        })
        .unwrap()
        .id()
}

/// The pin's `a_boss_crossing_a_rounds_edge_on_the_open_face_shells_to_its_closed_form`.
#[test]
fn a_boss_crossing_a_rounds_edge_on_the_open_face_shells_to_its_closed_form() {
    let mut fails = Vec::new();
    for (big, r) in [
        (3.3_f64, 3.7_f64),
        (3.3, 3.85),
        (3.3, 4.3),
        (3.0, 4.0),
        (3.0, 4.5),
        (2.0, 5.1),
    ] {
        let segment = |c: f64| {
            if c >= r {
                0.0
            } else {
                r * r * acos(c / r) - c * (r * r - c * c).sqrt()
            }
        };
        let inside = integral(10.5, 11.0, |z| {
            let dz = z - (11.0 - big);
            let y_max = if dz <= 0.0 {
                7.15
            } else {
                (7.15 - big) + (big * big - dz * dz).max(0.0).sqrt()
            };
            PI * r * r - segment(y_max)
        });
        let whole =
            23.9 * 14.3 * 11.0 - 23.9 * (1.0 - PI / 4.0) * big * big + PI * r * r * 9.3 - inside;
        let b = part(big, r);
        let got = vol(&b);
        if rel(got, whole) >= 1e-9 {
            fails.push(format!("R {big} r {r}: part {got} vs {whole}"));
            continue;
        }
        let w = big - 1.1;
        let main = 21.7 * (12.1 * 9.9 - (w * big - PI / 4.0 * w * w));
        let column = PI * (r - 1.1) * (r - 1.1) * (18.7 - 11.0);
        let want = whole - main - column;
        let open = [top(&b)];
        match with_cx(|cx| shell(&b, &open, mm(-1.1), Join::Extend, cx)) {
            Ok(done) => {
                let s = done.body;
                let class = with_cx(|cx| scx_check::check(&s, cx, Scope::Import))
                    .unwrap()
                    .class;
                let got = vol(&s);
                if class != Class::Solid || rel(got, want) >= 1e-9 {
                    fails.push(format!("R {big} r {r}: {class:?} {got} vs {want}"));
                }
            }
            Err(e) => fails.push(format!("R {big} r {r}: {e:?}")),
        }
    }
    assert!(fails.is_empty(), "{fails:#?}");
}

/// The box and round of [`part`], with a drafted boss: a frustum from r `r0` at z = 10.5
/// leaning in `draft` radians to z = 19.8.
fn drafted_part(big: f64, r0: f64, draft: f64) -> Brep {
    let r1 = r0 - 9.3 * tan(draft);
    let b = part_without_boss(big);
    let x = Vec3::new(cos(SEAM), sin(SEAM), 0.0);
    let f = Frame::new(Point3::new(16.5, 0.0, 10.5), Vec3::Z, x).unwrap();
    let boss = with_cx(|cx| scx_make::cone(&f, [mm(r0), mm(r1)], mm(9.3), cx))
        .unwrap()
        .body;
    with_cx(|cx| boolean(&b, &boss, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// The box with its top edge at y = 7.15 rounded `big`.
fn part_without_boss(big: f64) -> Brep {
    let f = Frame::new(Point3::new(11.2, -7.15, 0.0), Vec3::Z, Vec3::X).unwrap();
    let b = with_cx(|cx| scx_make::block(&f, [23.9, 14.3, 11.0].map(mm), cx))
        .unwrap()
        .body;
    let edges = b
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                [interval.min(), interval.mid()].iter().all(|&t| {
                    let p = curve.point(t);
                    (p.z - 11.0).abs() < 1e-9 && (p.y - 7.15).abs() < 1e-9
                })
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    let ask = BlendAsk {
        edges,
        size: AskSize::Radius(mm(big)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(&b, &[ask], cx)).unwrap().done.body
}

/// A drafted boss (a cone column) crossing the round's edge on the open face, leaning in 3
/// degrees or out 3 degrees: the truth as [`a_boss_crossing_a_rounds_edge_on_the_open_face_shells_to_its_closed_form`]'s,
/// the boss and its column frustums (the column's wall moved in 1.1 along its normal, its
/// radius `1.1 / cos(draft)` less at each height). R 2 r0 5.1 leaning in stays clear of the
/// round's edge on the top (5.07 < 5.15), so no lens: it shells by the plain path.
#[test]
fn a_drafted_boss_crossing_a_rounds_edge_on_the_open_face_shells_to_its_closed_form() {
    let mut fails = Vec::new();
    for (big, r0, degrees) in [
        (3.3_f64, 4.3_f64, 3.0_f64),
        (3.0, 4.5, 3.0),
        (2.0, 5.1, 3.0),
        (3.3, 3.9, -3.0),
        (3.0, 4.4, -3.0),
    ] {
        let draft = degrees.to_radians();
        let k = tan(draft);
        let rz = |z: f64| r0 - (z - 10.5) * k;
        let segment = |c: f64, r: f64| {
            if c >= r {
                0.0
            } else {
                r * r * acos(c / r) - c * (r * r - c * c).sqrt()
            }
        };
        let inside = integral(10.5, 11.0, |z| {
            let dz = z - (11.0 - big);
            let y_max = if dz <= 0.0 {
                7.15
            } else {
                (7.15 - big) + (big * big - dz * dz).max(0.0).sqrt()
            };
            let r = rz(z);
            PI * r * r - segment(y_max, r)
        });
        let frustum =
            |a: f64, b: f64, ra: f64, rb: f64| PI * (b - a) / 3.0 * (ra * ra + ra * rb + rb * rb);
        let whole = 23.9 * 14.3 * 11.0 - 23.9 * (1.0 - PI / 4.0) * big * big
            + frustum(10.5, 19.8, rz(10.5), rz(19.8))
            - inside;
        let b = drafted_part(big, r0, draft);
        let got = vol(&b);
        if rel(got, whole) >= 1e-9 {
            fails.push(format!("R {big} r0 {r0} {degrees}: part {got} vs {whole}"));
            continue;
        }
        let w = big - 1.1;
        let main = 21.7 * (12.1 * 9.9 - (w * big - PI / 4.0 * w * w));
        // the column's wall moved in 1.1 along its normal: its radius 1.1 / cos(draft) less
        let ri = |z: f64| rz(z) - 1.1 / cos(draft);
        let column = frustum(11.0, 18.7, ri(11.0), ri(18.7));
        let want = whole - main - column;
        let open = [top(&b)];
        match with_cx(|cx| shell(&b, &open, mm(-1.1), Join::Extend, cx)) {
            Ok(done) => {
                let s = done.body;
                let class = with_cx(|cx| scx_check::check(&s, cx, Scope::Import))
                    .unwrap()
                    .class;
                let got = vol(&s);
                if class != Class::Solid || rel(got, want) >= 1e-9 {
                    fails.push(format!(
                        "R {big} r0 {r0} {degrees}: {class:?} {got} vs {want}"
                    ));
                }
            }
            Err(e) => fails.push(format!("R {big} r0 {r0} {degrees}: {e:?}")),
        }
    }
    assert!(fails.is_empty(), "{fails:#?}");
}

/// The box and round of [`part`], with a leaning boss: a cylinder r `r` whose axis passes
/// through (16.5, 0, 10.5) leaning `lean` radians towards +X, cut to the slab 10.5..19.8,
/// its seam on -Y.
fn leaning_part(big: f64, r: f64, lean: f64) -> Brep {
    let b = part_without_boss(big);
    let dir = Vec3::new(sin(lean), 0.0, cos(lean));
    let base = Point3::new(16.5, 0.0, 10.5) - dir * 3.0;
    // The seam on -Y, away from the round (a seam across E would split it).
    let f = Frame::new(base, dir, -Vec3::Y).unwrap();
    let rod = with_cx(|cx| scx_make::cylinder(&f, mm(r), mm(9.3 / cos(lean) + 6.0), cx))
        .unwrap()
        .body;
    let s = Frame::new(Point3::new(5.0, -15.0, 10.5), Vec3::Z, Vec3::X).unwrap();
    let slab = with_cx(|cx| scx_make::block(&s, [30.0, 30.0, 9.3].map(mm), cx))
        .unwrap()
        .body;
    let boss = with_cx(|cx| boolean(&rod, &slab, BooleanOp::Intersect, cx))
        .unwrap()
        .body;
    with_cx(|cx| boolean(&b, &boss, BooleanOp::Union, cx))
        .unwrap()
        .body
}

/// A leaning boss (a cylinder column off the open face's normal, no closed form deciding it)
/// crossing the round's edge on the open face: decided as the pin decides any column, by
/// whether its offset meets the round's or the step's wall, and its edges with the top are
/// arcs of one ellipse. Truth as [`a_boss_crossing_a_rounds_edge_on_the_open_face_shells_to_its_closed_form`]'s
/// with every horizontal section of the boss and its column an ellipse, its semi-axes
/// `r / cos(lean)` along X and `r` along Y: the areas `1 / cos(lean)` times the upright
/// boss's at each height (the segment past the round's section is cut along X).
#[test]
fn a_leaning_boss_crossing_a_rounds_edge_on_the_open_face_shells_to_its_closed_form() {
    let mut fails = Vec::new();
    for (big, r, degrees) in [
        (3.3_f64, 4.3_f64, 5.0_f64),
        (3.0, 4.5, 10.0),
        (3.0, 4.0, -8.0),
    ] {
        let lean = degrees.to_radians();
        let stretch = 1.0 / cos(lean);
        let segment = |c: f64| {
            if c >= r {
                0.0
            } else {
                r * r * acos(c / r) - c * (r * r - c * c).sqrt()
            }
        };
        let inside = stretch
            * integral(10.5, 11.0, |z| {
                let dz = z - (11.0 - big);
                let y_max = if dz <= 0.0 {
                    7.15
                } else {
                    (7.15 - big) + (big * big - dz * dz).max(0.0).sqrt()
                };
                PI * r * r - segment(y_max)
            });
        let whole = 23.9 * 14.3 * 11.0 - 23.9 * (1.0 - PI / 4.0) * big * big
            + stretch * PI * r * r * 9.3
            - inside;
        let b = leaning_part(big, r, lean);
        let got = vol(&b);
        if rel(got, whole) >= 1e-9 {
            fails.push(format!("R {big} r {r} {degrees}: part {got} vs {whole}"));
            continue;
        }
        let w = big - 1.1;
        let main = 21.7 * (12.1 * 9.9 - (w * big - PI / 4.0 * w * w));
        let column = stretch * PI * (r - 1.1) * (r - 1.1) * (18.7 - 11.0);
        let want = whole - main - column;
        let open = [top(&b)];
        match with_cx(|cx| shell(&b, &open, mm(-1.1), Join::Extend, cx)) {
            Ok(done) => {
                let s = done.body;
                let class = with_cx(|cx| scx_check::check(&s, cx, Scope::Import))
                    .unwrap()
                    .class;
                let got = vol(&s);
                if class != Class::Solid || rel(got, want) >= 1e-9 {
                    fails.push(format!(
                        "R {big} r {r} {degrees}: {class:?} {got} vs {want}"
                    ));
                }
            }
            Err(e) => fails.push(format!("R {big} r {r} {degrees}: {e:?}")),
        }
    }
    assert!(fails.is_empty(), "{fails:#?}");
}

/// [`part`] with the boss's wall given as its exact NURBS image before the boss is joined
/// on: a column the closed forms do not decide, its edges with the top the boolean's
/// sections of a NURBS surface.
fn nurbs_part(big: f64, r: f64) -> Brep {
    let b = part_without_boss(big);
    let x = Vec3::new(cos(SEAM), sin(SEAM), 0.0);
    let f = Frame::new(Point3::new(16.5, 0.0, 10.5), Vec3::Z, x).unwrap();
    let boss = with_cx(|cx| scx_make::cylinder(&f, mm(r), mm(9.3), cx))
        .unwrap()
        .body;
    let wall = boss
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap();
    let id = wall.id();
    // Closed across its seam, as a NURBS cylinder from a file is read.
    let image = wall
        .surface()
        .to_nurbs(&wall.uv_box().unwrap())
        .unwrap()
        .with_period(ParamAxis::U)
        .unwrap();
    // The image keeps the cylinder's parameters, so its pcurves stand.
    let mut d = boss.clone().into_draft();
    d.face_mut(id).unwrap().surface = Surface::Nurbs(Arc::new(image));
    let boss = d
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0;
    let joined = with_cx(|cx| boolean(&b, &boss, BooleanOp::Union, cx))
        .unwrap()
        .body;
    // The Boolean writes a NURBS wall that is its cylinder as that cylinder (row PF4669, the
    // pin's merge copy `copy_and_add_analytics`), so the boss's wall, the one cylinder of
    // radius `r`, is turned into its exact NURBS image again after it (periodic, closed across
    // its seam), pcurves fitted: the column these tests read.
    let wall = joined
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(c) if (c.radius().mm() - r).abs() < 1e-9))
        .unwrap();
    let id = wall.id();
    let image =
        Arc::new(wall.surface().to_nurbs(&wall.uv_box().unwrap()).unwrap()).with_smooth_periods();
    let doc = Document::default();
    let mut d = joined.clone().into_draft();
    d.face_mut(id).unwrap().surface = Surface::Nurbs(image);
    d.write_pcurves_fitting(
        id,
        &doc,
        scx_brep::op::Proofs::Prove,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// [`nurbs_part`] with its column's edges on the top one closed NURBS curve, the circle's
/// exact NURBS form round one turn, each edge an interval of it (the pin's `whole_of` reads
/// an offset edge's whole closed curve): a column section no circle or ellipse states.
fn nurbs_rim_part(big: f64, r: f64) -> Brep {
    let b = nurbs_part(big, r);
    let o = top(&b);
    let wall = b
        .faces()
        .find(|f| matches!(f.surface(), Surface::Nurbs(_)))
        .unwrap()
        .id();
    let rims: Vec<_> = b
        .edges()
        .filter(|e| {
            let fs: Vec<FaceId> = e.uses().map(|u| u.face().id()).collect();
            fs.contains(&o) && fs.contains(&wall)
        })
        .map(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => (e.id(), curve.clone(), *interval),
            EdgeShape::Collapsed => panic!("collapsed rim"),
        })
        .collect();
    assert!(rims.len() >= 2, "{}", rims.len());
    let circle = rims[0].1.clone();
    assert!(matches!(circle, Curve::Circle(_)) && rims.iter().all(|(_, c, _)| *c == circle));
    let from = rims
        .iter()
        .map(|(_, _, i)| i.min())
        .fold(f64::INFINITY, f64::min);
    let over = Extent1d::new(from, from + 2.0 * PI).unwrap();
    let form = circle.nurbs_form(over).unwrap();
    let whole = Curve::Nurbs(Arc::clone(&form.curve));
    let mut d = b.clone().into_draft();
    for (e, _, i) in &rims {
        assert!(i.max() <= over.max() + 1e-12);
        let g = d.edge_mut(*e).unwrap();
        g.shape = EdgeShape::Curve {
            curve: whole.clone(),
            interval: Extent1d::new(form.map.to_form(i.min()), form.map.to_form(i.max())).unwrap(),
        };
    }
    let doc = Document::default();
    d.write_pcurves(o, &doc).unwrap();
    let rim_edges: Vec<_> = rims.iter().map(|(e, _, _)| *e).collect();
    let view = d.face(wall).unwrap();
    let surface = view.surface().clone();
    let loops: Vec<Vec<_>> = view
        .record()
        .loops
        .iter()
        .map(|l| l.uses.iter().map(|u| (u.edge, u.sense)).collect())
        .collect();
    let given: Vec<Given> = view
        .record()
        .loops
        .iter()
        .flat_map(|l| &l.uses)
        .filter(|u| !rim_edges.contains(&u.edge))
        .filter_map(|u| match &u.geom {
            UseGeom::Pcurve { curve, interval } => Some(Given {
                edge: u.edge,
                sense: u.sense,
                pcurve: curve.clone(),
                interval: *interval,
                bound: u.bound.clone(),
            }),
            UseGeom::Point(_) => None,
        })
        .collect();
    let (records, fitted) = d
        .fitted_loops(
            &surface,
            &loops,
            &given,
            &doc,
            scx_brep::op::Proofs::Prove,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
    assert!(fitted.iter().all(|u| u.proved && u.raise.is_none()));
    d.edit_face(wall, |rec| rec.loops = records).unwrap();
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

/// The pin's column decided by mating (`note_open_lenses`) for a column whose offset is no
/// closed form: [`a_boss_crossing_a_rounds_edge_on_the_open_face_shells_to_its_closed_form`]'s
/// boss with its wall a NURBS cylinder. The part and the truth are the cylinder's.
#[test]
fn a_nurbs_boss_crossing_a_rounds_edge_on_the_open_face_shells_to_its_closed_form() {
    let mut fails = Vec::new();
    for (big, r, rim) in [
        (3.3_f64, 4.3_f64, false),
        (3.0, 4.5, false),
        (3.3, 4.3, true),
        (3.0, 4.5, true),
    ] {
        let segment = |c: f64| {
            if c >= r {
                0.0
            } else {
                r * r * acos(c / r) - c * (r * r - c * c).sqrt()
            }
        };
        let inside = integral(10.5, 11.0, |z| {
            let dz = z - (11.0 - big);
            let y_max = if dz <= 0.0 {
                7.15
            } else {
                (7.15 - big) + (big * big - dz * dz).max(0.0).sqrt()
            };
            PI * r * r - segment(y_max)
        });
        let whole =
            23.9 * 14.3 * 11.0 - 23.9 * (1.0 - PI / 4.0) * big * big + PI * r * r * 9.3 - inside;
        let b = if rim {
            nurbs_rim_part(big, r)
        } else {
            nurbs_part(big, r)
        };
        let got = vol(&b);
        if rel(got, whole) >= 1e-9 {
            fails.push(format!("R {big} r {r} rim {rim}: part {got} vs {whole}"));
            continue;
        }
        let w = big - 1.1;
        let main = 21.7 * (12.1 * 9.9 - (w * big - PI / 4.0 * w * w));
        let column = PI * (r - 1.1) * (r - 1.1) * (18.7 - 11.0);
        let want = whole - main - column;
        let open = [top(&b)];
        match with_cx(|cx| shell(&b, &open, mm(-1.1), Join::Extend, cx)) {
            Ok(done) => {
                let s = done.body;
                let class = with_cx(|cx| scx_check::check(&s, cx, Scope::Import))
                    .unwrap()
                    .class;
                let got = vol(&s);
                if class != Class::Solid || rel(got, want) >= 1e-9 {
                    fails.push(format!(
                        "R {big} r {r} rim {rim}: {class:?} {got} vs {want}"
                    ));
                }
            }
            Err(e) => fails.push(format!("R {big} r {r} rim {rim}: {e:?}")),
        }
    }
    assert!(fails.is_empty(), "{fails:#?}");
}

/// #652: the ends of the lens are merged, and a pcurve fitted where the column is a net, on the
/// shell's own balance: a list of runs of another point there is in its report run for run, one unit
/// short ends it as a spent budget, and what it had spent is noted.
#[test]
fn the_runs_at_a_lens_and_its_fit_are_in_the_shells_work() {
    const RUNS: u32 = 40_000;
    let run = |i: u32| {
        let wall = |x: f64, r: f64| {
            let f = Frame::new(Point3::new(x, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
            scx_surface::Cylinder::new(f, mm(r), scx_num::frame::Sense::Forward).unwrap()
        };
        let walls = [wall(0.0, 5.0), wall(f64::from(i), 4.0)];
        scx_brep::CrossingRun::new(Point3::new(1.0, 2.0, 3.0), walls, mm(1e-4)).unwrap()
    };
    let runs: Vec<_> = (1..=RUNS).map(run).collect();
    let shelled = |b: &Brep, grant: u64| {
        // a net stays one: read as its cylinder it would need no fit
        let settings = Settings::new().with_budget(grant);
        let settings = settings.with_geometry_promotion_disabled(true);
        let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let made = shell(b, &[top(b)], mm(-1.1), Join::Extend, &mut cx);
        let noted = scratch.charged() + scratch.unreported();
        (made.map(|d| d.report.work), noted)
    };
    let (big, r) = (3.3, 4.3);
    let bodies = [part(big, r), nurbs_part(big, r), nurbs_rim_part(big, r)];
    for (k, b) in bodies.iter().enumerate() {
        // the lens's ends: on the top, where the boss crosses the round's tangent edge
        let ends: Vec<_> = b
            .vertices()
            .filter(|v| {
                let (p, y) = (v.point(), 7.15 - big);
                let out = ((p.x - 16.5) * (p.x - 16.5) + p.y * p.y).sqrt();
                (p.z - 11.0).abs() < 1e-6 && (p.y - y).abs() < 1e-6 && (out - r).abs() < 1e-6
            })
            .map(scx_brep::Vertex::id)
            .collect();
        assert_eq!(ends.len(), 2);
        let mut d = b.edit();
        for v in ends {
            let runs = runs.iter().copied().collect();
            d.vertex_mut(v).unwrap().set_crossing_runs(runs);
        }
        let long = d.finish(&Document::default()).unwrap().0;
        let (plain, few) = shelled(b, u64::MAX);
        let (whole, many) = shelled(&long, u64::MAX);
        // the cylinder's shell is built, a net's refused past the lens: its work is noted all the same
        assert_eq!(whole.is_ok(), k == 0, "{k}: {whole:?}");
        if let (Ok(plain), Ok(whole)) = (&plain, &whole) {
            assert_eq!(*whole, plain + u64::from(RUNS));
        } else {
            assert_eq!((&plain, many), (&whole, few + u64::from(RUNS)), "{k}");
        }
        // the least grant that is enough is the lens's own: past the runs, whatever the other steps
        // take; every one below it is a spent budget
        let (mut short, mut enough) = (u64::from(RUNS), 2 * u64::from(RUNS));
        assert_eq!(shelled(&long, enough).0, whole, "{k}");
        while enough - short > 1 {
            let grant = short + (enough - short) / 2;
            let got = shelled(&long, grant).0;
            if got == whole {
                enough = grant;
            } else {
                assert_eq!(got, Err(OffsetError::Exhausted), "{k} {grant}");
                short = grant;
            }
        }
        let (ended, noted) = shelled(&long, short);
        assert_eq!(ended, Err(OffsetError::Exhausted), "{k}");
        assert!(noted >= enough, "{k}: {noted} of {enough}");
    }
}
