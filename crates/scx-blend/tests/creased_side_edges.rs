// Written for solidcorex. Apache-2.0.
//! Row `PF2725`, its review: a side edge reads smooth past the rounding only where its crease
//! is unresolved where the round meets it, with the round's real reach, and never between flat
//! walls however they are stored.
//!
//! - SolidCraft's thin groove (`tests/data/groove_floor_chamfer.txt`, the reshaped body of
//!   PF2615's groove-chamfer capture): the chamfer 0.3 of its floor loop builds Full-clean
//!   (refused `JoinUncrossed` before PF2725). Its wall side edges fold 4e-8 to 1e-7 rad; the
//!   rail leaving a wall reads them as seams where it crosses them.
//! - A prism lofted with one bottom side edge whose fold runs from 1e-4 rad at its foot to
//!   about minus that at its top (so about 1e-6 at its middle): the round of the two bottom
//!   edges at its foot reads the fold at the vertex, sharp, and builds as before PF2725 (a
//!   reading at the edge's middle read it smooth and refused `Rib`).
//! - A plate whose two walls meet at a kink of 3e-4 and 5e-4 degrees, the walls stored as
//!   NURBS images of their planes: the mitred round and chamfer of the two top edges build
//!   Full-clean with the exact mitre's volume (closed form), as with plane walls (a test of
//!   the surface's kind read them as curved walls, smooth, and refused `Rib`).
//! - A plate whose line wall runs on into a cylinder wall of radius 1e6, kinked at their
//!   vertical side edge by 0.5 and 0.99 of the unseen bound of a round 0.3: the round and
//!   chamfer of the two top edges build Full-clean (the second build's leave fence read the
//!   side edge as a seam where the rail crosses it at the joint itself, and the roll-on piece
//!   past the joint was empty: refused `RollOn`; main refuses the convex round at 0.99
//!   `RibNeedsGeneral`).
//! - The third review: a plate whose line wall, short arc wall and long arc wall fold at their
//!   two vertical side edges by up to 0.99 of the unseen bound each, a short wall apart. The
//!   two turns add, so the bound is split between the creases near each other and these build
//!   as on main (they had built a vertex that was not manifold, an undecided torus pair, a
//!   volume 1.2e-5 off, or refused `End(AtSmooth)` and `SsiPair`).
//! - The fourth review: a chain of short arc walls whose creases all stand within the rounds'
//!   reach shares the bound along the whole chain, not only over the side edge's own faces;
//!   and a plain Join's section gap on the second face is recorded, so a thin plate's volume
//!   no longer depends on where the body stands.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::sync::Arc;

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, TurnChoice, blend, blend_with};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, Edge, EdgeId, EdgeShape, Entity, FaceId};
use scx_check::{Class, Scope, Undecided};
use scx_make::Span;
use scx_make::loft::{Loft, LoftRules, Section, loft};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::fmath::{atan, atan2, cos, hypot, sin, tan};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::Section as BlendSection;

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    with_settings(&Settings::new(), f)
}

fn with_settings<T>(settings: &Settings, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// The volume and its estimated error.
fn vol(b: &Brep) -> (f64, f64) {
    let v = volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    (v.value, v.error)
}

/// `out` checked Full: clean and solid.
fn assert_clean(out: &Brep, what: &str) {
    let found = with_cx(|cx| scx_check::check(out, cx, Scope::Full).unwrap());
    assert!(found.is_clean(), "{what}: {:?}", found.list);
    assert_eq!(found.class, Class::Solid, "{what}");
}

#[test]
fn the_groove_floor_chamfer_builds_full_clean() {
    let text = include_str!("data/groove_floor_chamfer.txt");
    let part =
        scx_record::read_text(text, &Document::default(), scx_record::Limits::default()).unwrap();
    let doc = Document::with_resolution(part.resolution());
    let edges = [199, 200, 198, 193, 197, 194, 196, 195]
        .map(EdgeId::from_raw)
        .to_vec();
    let asks = [BlendAsk {
        edges,
        size: Size::Chamfer(Chamfer::Equal(Length::from_mm(0.3))),
        section: BlendSection::Chord,
    }];
    let mut plain = PlainCx::with_budget(1 << 30);
    let out = blend_with(&part, &asks, &BlendOptions::default(), &mut plain.cx(&doc))
        .unwrap()
        .done
        .body;
    assert_clean(&out, "groove floor chamfer");
    // the chamfer stands proud of the rod past the walls' rims: it adds material, at most its
    // triangle (half 0.3 squared) along a loop shorter than 80
    let added = vol(&out).0 - vol(&part).0;
    assert!(added > 0.0 && added < 0.5 * 0.09 * 80.0, "added {added}");
}

/// A prism lofted from z = 0 to z = 20: its bottom side kinks at (0, -5) by `f0` at the base
/// and `fh` at the top (wall B twisted between), so the vertical side edge between wall A (a
/// plane) and wall B folds by `f0` at its foot.
fn twisted(f0: f64, fh: f64) -> (Brep, FaceId, [FaceId; 2]) {
    let p = Point2::new;
    let sec = |z: f64, f: f64| {
        let at = Frame::new(
            Point3::new(0.0, 0.0, z),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let q = p(10.0, -5.0 + 10.0 * tan(f));
        Section::new(
            at,
            vec![
                Segment::line(p(-10.0, -5.0), p(0.0, -5.0)),
                Segment::line(p(0.0, -5.0), q),
                Segment::line(q, p(10.0, 5.0)),
                Segment::line(p(10.0, 5.0), p(-10.0, 5.0)),
                Segment::line(p(-10.0, 5.0), p(-10.0, -5.0)),
            ],
        )
    };
    let m = with_cx(|cx| {
        loft(
            &[sec(0.0, f0), sec(20.0, fh)],
            &Loft::new(LoftRules::as_saved()),
            cx,
        )
    })
    .unwrap();
    let base = m.faces.start.unwrap();
    (m.body, base, [m.faces.walls[0], m.faces.walls[1]])
}

/// The edge `f` and `g` share.
fn common(body: &Brep, f: FaceId, g: FaceId) -> EdgeId {
    body.edges()
        .find(|e| e.fins().any(|x| x.face == f) && e.fins().any(|x| x.face == g))
        .map(Edge::id)
        .unwrap()
}

#[test]
fn a_side_edge_folded_at_its_foot_is_read_there() {
    for f0 in [1e-4, 3e-4] {
        let (part, base, [a, b]) = twisted(f0, 2e-6 - f0);
        let asks = [BlendAsk {
            edges: vec![common(&part, base, a), common(&part, base, b)],
            size: Size::Radius(Length::from_mm(0.3)),
            section: BlendSection::Chord,
        }];
        let out = with_cx(|cx| blend(&part, &asks, cx)).unwrap().done.body;
        assert_clean(&out, &format!("fold {f0}"));
        // a chord of a right wedge's ball cuts half the radius squared along the two bottom
        // edges, 10 and (to first order) 10 long; wall B, twisted by about `2 f0` over its
        // height of 20, leans from square to the base by up to `f0` along its 10, which moves
        // the cut by less than `f0` in all (0.45 `f0` here)
        let removed = vol(&part).0 - vol(&out).0;
        let want = 0.5 * 0.09 * 20.0;
        assert!((removed - want).abs() < f0, "fold {f0}: removed {removed}");
    }
}

/// The profile with a kink `f` at (0, -5), its edges moved in by `d` (a wall leaning in by
/// `d` over the loft's height).
fn inset(f: f64, d: f64) -> Vec<Segment> {
    let q = (10.0, -5.0 + 10.0 * tan(f));
    let v = [(-10.0, -5.0), (0.0, -5.0), q, (10.0, 5.0), (-10.0, 5.0)];
    let n = v.len();
    let unit = |a: (f64, f64), b: (f64, f64)| {
        let (x, y) = (b.0 - a.0, b.1 - a.1);
        let l = hypot(x, y);
        (x / l, y / l)
    };
    let left = |e: (f64, f64)| (-e.1, e.0);
    let w: Vec<Point2> = (0..n)
        .map(|i| {
            let (a, b, c) = (v[(i + n - 1) % n], v[i], v[(i + 1) % n]);
            let (ni, no) = (left(unit(a, b)), left(unit(b, c)));
            let s = d / (1.0 + ni.0 * no.0 + ni.1 * no.1);
            Point2::new(b.0 + s * (ni.0 + no.0), b.1 + s * (ni.1 + no.1))
        })
        .collect();
    (0..n)
        .map(|i| Segment::line(w[i], w[(i + 1) % n]))
        .collect()
}

/// A side edge whose fold changes sign along it (review gc-review-2): the prism of [`inset`]
/// lofted 2 high, its walls leaning in by `lean` (the base's wedges at its bottom edges
/// `90 - lean` degrees), wall B twisted so the side edge's fold runs from `f` at its foot to
/// `-f` at its top, `f` just under the acute wedge's bound. Its faces cross each other on the
/// edge, a crease no round's sections continue over: it is not read smooth, and at 50 degrees
/// the round of the two bottom edges is refused, in either order, as before PF2725 (read smooth,
/// it built with a Full fault between the two walls above the blend). At 60 degrees it builds
/// since PF7642 with one pair undecided ([`round_with_its_walls_undecided`]). The chamfer builds
/// Full-clean, at 60 degrees since PF3655, at 50 since PF1992: the two bottom edges are one line to
/// 1e-5 of fold and each has its chamfer, so there is nothing to refuse, and its feet run on to the
/// side edge that leans away from the end. Its volume is the walls' and the base's own (see below).
#[test]
fn a_side_edge_whose_fold_changes_sign_is_not_smooth() {
    let r = 0.3;
    for lean in [50.0_f64, 60.0] {
        let lean = lean.to_radians();
        let wedge = core::f64::consts::FRAC_PI_2 - lean;
        let reach = (hypot(1.0 / tan(wedge / 2.0), 1.0) + 1.0) * r;
        let f = 0.99 * 2.0 * atan(1e-5 / (2.0 * reach));
        let sec = |z: f64, f: f64, d: f64| {
            let at = Frame::new(
                Point3::new(0.0, 0.0, z),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap();
            Section::new(at, inset(f, d))
        };
        let m = with_cx(|cx| {
            loft(
                &[sec(0.0, f, 0.0), sec(2.0, -f, 2.0 * tan(lean))],
                &Loft::new(LoftRules::as_saved()),
                cx,
            )
        })
        .unwrap();
        let base = m.faces.start.unwrap();
        let (ea, eb) = (
            common(&m.body, base, m.faces.walls[0]),
            common(&m.body, base, m.faces.walls[1]),
        );
        for size in [
            Size::Radius(Length::from_mm(r)),
            Size::Chamfer(Chamfer::Equal(Length::from_mm(r))),
        ] {
            for edges in [vec![ea, eb], vec![eb, ea]] {
                let asks = [BlendAsk {
                    edges,
                    size: size.clone(),
                    section: BlendSection::Chord,
                }];
                if lean > 55_f64.to_radians() && matches!(size, Size::Radius(_)) {
                    let walls = [m.faces.walls[0], m.faces.walls[1]];
                    round_with_its_walls_undecided(&m.body, walls, &asks, (r, lean));
                    continue;
                }
                let got = with_cx(|cx| blend(&m.body, &asks, cx));
                // The chamfer at 60 degrees builds Full-clean since PF3655: a crossing on the
                // twisted wall runs within 1e-7 of its cell's side along it, a graph so steep
                // over one parameter that it is now traced over the other. At 50 it does since
                // its feet are held at their distances and run on to the side edge (PF1992).
                if matches!(size, Size::Chamfer(_)) {
                    let out = got.unwrap().done.body;
                    assert_clean(&out, &format!("lean {lean}: {size:?}"));
                    // each foot `r` from its edge along the base and along the wall, the section
                    // is a triangle of area `r^2 sin(wedge) / 2`, its centroid `r sin(wedge) / 3`
                    // up, over the two edges' 20 less what the end walls, leaning in as well,
                    // take at that height: `tan(lean)` of it at each end. The fold and wall B's
                    // twist move the walls' lean by a few `f`, and the volume by less than `2 f`
                    let (s, c) = (sin(wedge), cos(wedge));
                    let want = 0.5 * r * r * s * (20.0 - 2.0 * r * c / 3.0);
                    let removed = vol(&m.body).0 - vol(&out).0;
                    assert!(
                        (removed - want).abs() < 2.0 * f,
                        "lean {lean}: removed {removed} for {want}, f {f}"
                    );
                } else {
                    assert!(got.is_err(), "lean {lean}: {size:?} built");
                }
            }
        }
    }
}

/// The round `r` of the 60 degree prism's two bottom edges, in both proof modes: the volume it
/// removes, no finding, and exactly one pair the Full check leaves open, the two `walls`:
/// undecided under Prove, both faces listed as owing the pair's proof under Sample. They
/// run on into each other within 1e-5 rad over their whole width, and the check asks them whole
/// there, where the fold passes through zero. The body is not proved clean: once the check
/// decides the pair, this asks for a clean body.
///
/// The chord cuts a triangle off the wedge of `90 - lean` degrees, its two sides the setback
/// `r / tan(wedge / 2)`. Its length at height z is `20 - 2 z tan(lean)`, both end walls leaning
/// in, so the volume is the area times that length at the triangle's centroid. The twist moves
/// wall B by at most 7e-5 at its far end (4.2e-5 mm3 here).
fn round_with_its_walls_undecided(
    part: &Brep,
    walls: [FaceId; 2],
    asks: &[BlendAsk],
    (r, lean): (f64, f64),
) {
    let wedge = core::f64::consts::FRAC_PI_2 - lean;
    let side = r / tan(wedge / 2.0);
    let area = 0.5 * side * side * sin(wedge);
    let want = area * (20.0 - 2.0 * tan(lean) * side * sin(wedge) / 3.0);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let settings = Settings::new().with_proofs(proofs);
        let out = with_settings(&settings, |cx| blend(part, asks, cx))
            .unwrap()
            .done
            .body;
        let removed = vol(part).0 - vol(&out).0;
        assert!(
            (removed - want).abs() < 1e-4,
            "{proofs:?}: removed {removed}, not {want}"
        );
        let found = with_settings(&settings, |cx| {
            scx_check::check(&out, cx, Scope::Full).unwrap()
        });
        assert_eq!(found.class, Class::Solid, "{proofs:?}");
        assert!(found.list.is_empty(), "{proofs:?}: {:?}", found.list);
        assert!(!found.is_proved(), "{proofs:?}: proved");
        let open: Vec<FaceId> = match proofs {
            Proofs::Sample => {
                assert!(found.undecided.is_empty(), "{:?}", found.undecided);
                let owing = found.unchecked.iter().filter_map(|u| match u {
                    (Entity::Face(f), Owed::CrossPairs) => Some(*f),
                    _ => None,
                });
                owing.collect()
            }
            _ => match found.undecided.as_slice() {
                [Undecided::SsiRefused { a, b, .. }] => vec![*a, *b],
                other => panic!("{proofs:?}: undecided {other:?}"),
            },
        };
        let on = |b: &Brep, f: FaceId| b.face(f).unwrap().surface().clone();
        let open: Vec<Surface> = open.into_iter().map(|f| on(&out, f)).collect();
        assert_eq!(
            open,
            walls.map(|w| on(part, w)),
            "{proofs:?}: open on other faces than the two walls"
        );
    }
}

/// The prism of `pts` from z = 0 to z = 2.
fn prism(pts: &[(f64, f64)]) -> Brep {
    let doc = Document::default();
    let p = |q: (f64, f64)| Point2::new(q.0, q.1);
    let segs: Vec<Segment> = (0..pts.len())
        .map(|i| Segment::line(p(pts[i]), p(pts[(i + 1) % pts.len()])))
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    scx_make::extrude(
        &region,
        &frame,
        Span::new(Length::from_mm(0.0), Length::from_mm(2.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The edge whose middle is `q`.
fn edge_at(b: &Brep, q: Point3) -> EdgeId {
    b.edges()
        .find(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            let (p0, p1) = (curve.point(interval.min()), curve.point(interval.max()));
            (p0 + (p1 - p0) * 0.5 - q).length() < 1e-6
        })
        .unwrap()
        .id()
}

/// `body` with `faces` stored as NURBS images of their surfaces over their boxes.
fn as_nurbs(body: &Brep, faces: &[FaceId]) -> Brep {
    let mut draft = body.clone().into_draft();
    for &f in faces {
        let face = body.face(f).unwrap();
        let image = face.surface().to_nurbs(&face.uv_box().unwrap()).unwrap();
        draft.face_mut(f).unwrap().surface = Surface::Nurbs(Arc::new(image));
    }
    draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

#[test]
fn flat_walls_stored_as_nets_keep_the_exact_mitre() {
    for kink in [3e-4_f64, 5e-4] {
        for round in [true, false] {
            // walls 50 and 40 long meeting at (50, 0), the second turned out by `kink`
            // degrees (convex)
            let t = -kink.to_radians();
            let (c, s) = (cos(t), sin(t));
            let (u, n) = ([c, s], [s, -c]);
            let local = [
                (0.0, 0.0),
                (50.0, 0.0),
                (50.0 + 40.0 * u[0], 40.0 * u[1]),
                (50.0 + 40.0 * u[0] + 30.0 * n[0], 40.0 * u[1] + 30.0 * n[1]),
                (0.0, -30.0),
            ];
            let area = (0..local.len())
                .map(|i| {
                    let (a, b) = (local[i], local[(i + 1) % local.len()]);
                    a.0 * b.1 - b.0 * a.1
                })
                .sum::<f64>()
                .abs()
                / 2.0;
            let flat = prism(&local);
            let side = edge_at(&flat, Point3::new(50.0, 0.0, 1.0));
            let walls: Vec<FaceId> = flat.edge(side).unwrap().fins().map(|f| f.face).collect();
            let part = as_nurbs(&flat, &walls);
            let ask = BlendAsk {
                edges: vec![
                    edge_at(&part, Point3::new(25.0, 0.0, 2.0)),
                    edge_at(&part, Point3::new(50.0 + 20.0 * u[0], 20.0 * u[1], 2.0)),
                ],
                size: if round {
                    Size::Radius(Length::from_mm(1.0))
                } else {
                    Size::Chamfer(Chamfer::Equal(Length::from_mm(1.0)))
                },
                section: if round {
                    BlendSection::Circle
                } else {
                    BlendSection::Chord
                },
            };
            let options = BlendOptions {
                turn: TurnChoice::Mitre,
                ..BlendOptions::default()
            };
            let what = format!("kink {kink} round {round}");
            let out = with_cx(|cx| blend_with(&part, &[ask], &options, cx))
                .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                .done
                .body;
            assert_clean(&out, &what);
            // the section's area along the 90 of edge, less the mitre's wedge at the convex
            // kink: twice the section's first moment about the edge times tan(kink / 2)
            let quarter = core::f64::consts::PI / 4.0;
            let (a, m) = if round {
                (1.0 - quarter, 5.0 / 6.0 - quarter)
            } else {
                (0.5, 1.0 / 6.0)
            };
            let want = 90.0 * a - 2.0 * m * tan(kink.to_radians() / 2.0);
            let off = 2.0 * area - vol(&out).0;
            assert!(
                ((off - want) / want).abs() < 1e-11,
                "{what}: off {off} want {want}"
            );
        }
    }
}

/// A plate 2 high: a line wall from (0, 0) to P = (50, 0), then a wall of radius 1e6 leaving P
/// at `t` radians from +x, 40 long, convex (centre inside) when `convex`, ended by a radial
/// wall and closed back to (0, 0). Returns the body and its two top edges, the line's first.
fn kinked_into_cylinder(t: f64, convex: bool) -> (Brep, [EdgeId; 2]) {
    let big = 1e6;
    let p = Point2::new;
    let pp = p(50.0, 0.0);
    let right = (sin(t), -cos(t));
    let phi = 40.0 / big;
    let (c, sense, a1) = if convex {
        let c = p(pp.x + big * right.0, pp.y + big * right.1);
        (c, Sense::Reversed, atan2(pp.y - c.y, pp.x - c.x) - phi)
    } else {
        let c = p(pp.x - big * right.0, pp.y - big * right.1);
        (c, Sense::Forward, atan2(pp.y - c.y, pp.x - c.x) + phi)
    };
    let e = p(c.x + big * cos(a1), c.y + big * sin(a1));
    let inward = if convex {
        ((c.x - e.x) / big, (c.y - e.y) / big)
    } else {
        ((e.x - c.x) / big, (e.y - c.y) / big)
    };
    let f = p(e.x + 30.0 * inward.0, e.y + 30.0 * inward.1);
    let segs = vec![
        Segment::line(p(0.0, 0.0), pp),
        Segment::arc(c, pp, e, sense),
        Segment::line(e, f),
        Segment::line(f, p(0.0, -30.0)),
        Segment::line(p(0.0, -30.0), p(0.0, 0.0)),
    ];
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let part = scx_make::extrude(
        &region,
        &frame,
        Span::new(Length::from_mm(0.0), Length::from_mm(2.0)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let top = |a: Point2, b: Point2| {
        let (a, b) = (Point3::new(a.x, a.y, 2.0), Point3::new(b.x, b.y, 2.0));
        part.edges()
            .find(|x| {
                let EdgeShape::Curve { curve, interval } = x.shape() else {
                    return false;
                };
                let (p0, p1) = (curve.point(interval.min()), curve.point(interval.max()));
                ((p0 - a).length() < 1e-6 && (p1 - b).length() < 1e-6)
                    || ((p0 - b).length() < 1e-6 && (p1 - a).length() < 1e-6)
            })
            .unwrap()
            .id()
    };
    let edges = [top(p(0.0, 0.0), pp), top(pp, e)];
    (part, edges)
}

#[test]
fn a_wall_kinked_into_a_cylinder_is_crossed_at_its_joint() {
    let r = 0.3;
    // the unseen bound of #16627 at a right wedge: reach (sqrt 2 + 1) r, zone 1e-5
    let bound = 2.0 * atan(1e-5 / (2.0 * (2.0_f64.sqrt() + 1.0) * r));
    for k in [0.5, 0.99] {
        for convex in [true, false] {
            let (part, edges) = kinked_into_cylinder(k * bound, convex);
            for round in [true, false] {
                let what = format!("kink {k} of the bound, convex wall {convex}, round {round}");
                let (size, section) = if round {
                    (Size::Radius(Length::from_mm(r)), BlendSection::Circle)
                } else {
                    (
                        Size::Chamfer(Chamfer::Equal(Length::from_mm(r))),
                        BlendSection::Chord,
                    )
                };
                let asks = [BlendAsk {
                    edges: edges.to_vec(),
                    size,
                    section,
                }];
                let out = with_cx(|cx| blend_with(&part, &asks, &BlendOptions::default(), cx))
                    .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                    .done
                    .body;
                assert_clean(&out, &what);
                // the section's area along the line and the arc's centroid path; the mitre's
                // wedge at a kink this slight is under 1e-8
                let quarter = core::f64::consts::PI / 4.0;
                let (a, m) = if round {
                    (1.0 - quarter, 5.0 / 6.0 - quarter)
                } else {
                    (0.5, 1.0 / 6.0)
                };
                let phi = 40.0 / 1e6;
                let c = m / a * r;
                let along = if convex {
                    phi * (1e6 - c)
                } else {
                    phi * (1e6 + c)
                };
                let want = a * r * r * (50.0 + along);
                let off = vol(&part).0 - vol(&out).0;
                // within the zone over a unit of the blend's area (measured within 1.3e-6)
                assert!((off - want).abs() < 1e-5, "{what}: off {off} want {want}");
            }
        }
    }
}

/// One top segment of [`curved_plate`]: its length, its radius (infinite for a line), whether
/// it bends toward the material, and its kink from the segment before (+ turns left).
#[derive(Clone, Copy)]
struct Seg {
    len: f64,
    big: f64,
    convex: bool,
    kink: f64,
}

/// A plate of height `h` whose top outline runs from (0, 0) along +x through `segs`, material
/// on the right, closed by a wall square to the last segment and back to (0, -30). Returns the
/// body and its top edges in order.
fn curved_plate(segs: &[Seg], h: f64) -> (Brep, Vec<EdgeId>) {
    plate_drawn(segs, h, false)
}

/// [`curved_plate`], its outline given to the region the other way round where `back`: the
/// same body, its rims running the other way, so a chain through its top edges runs from the
/// last wall back to the line.
fn plate_drawn(segs: &[Seg], h: f64, back: bool) -> (Brep, Vec<EdgeId>) {
    let p = Point2::new;
    let mut cur = p(0.0, 0.0);
    let mut head = 0.0_f64;
    let mut out = vec![];
    let mut tops = vec![];
    for s in segs {
        head += s.kink;
        let right = (sin(head), -cos(head));
        let e = if s.big.is_finite() {
            let phi = s.len / s.big;
            let (c, sense, a1) = if s.convex {
                let c = p(cur.x + s.big * right.0, cur.y + s.big * right.1);
                (c, Sense::Reversed, atan2(cur.y - c.y, cur.x - c.x) - phi)
            } else {
                let c = p(cur.x - s.big * right.0, cur.y - s.big * right.1);
                (c, Sense::Forward, atan2(cur.y - c.y, cur.x - c.x) + phi)
            };
            let e = p(c.x + s.big * cos(a1), c.y + s.big * sin(a1));
            out.push(Segment::arc(c, cur, e, sense));
            head += if s.convex { -phi } else { phi };
            e
        } else {
            let e = p(cur.x + s.len * cos(head), cur.y + s.len * sin(head));
            out.push(Segment::line(cur, e));
            e
        };
        tops.push([cur, e]);
        cur = e;
    }
    let f = p(cur.x + 30.0 * sin(head), cur.y - 30.0 * cos(head));
    out.push(Segment::line(cur, f));
    out.push(Segment::line(f, p(0.0, -30.0)));
    out.push(Segment::line(p(0.0, -30.0), p(0.0, 0.0)));
    if back {
        out = out.iter().rev().map(Segment::reversed).collect();
    }
    let doc = Document::default();
    let region = Region::new(out, vec![], doc.resolution()).unwrap();
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let part = scx_make::extrude(
        &region,
        &frame,
        Span::new(Length::from_mm(0.0), Length::from_mm(h)),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let edges = tops
        .iter()
        .map(|[a, b]| {
            let (a, b) = (Point3::new(a.x, a.y, h), Point3::new(b.x, b.y, h));
            part.edges()
                .find(|x| {
                    let EdgeShape::Curve { curve, interval } = x.shape() else {
                        return false;
                    };
                    let (p0, p1) = (curve.point(interval.min()), curve.point(interval.max()));
                    ((p0 - a).length() < 1e-6 && (p1 - b).length() < 1e-6)
                        || ((p0 - b).length() < 1e-6 && (p1 - a).length() < 1e-6)
                })
                .unwrap()
                .id()
        })
        .collect();
    (part, edges)
}

/// The material a blend of size `r` along `segs`' top edges takes: the section's area along
/// each segment's centroid path, plus the mitre's wedge at each kink.
fn plate_want(segs: &[Seg], r: f64, round: bool) -> f64 {
    let quarter = core::f64::consts::PI / 4.0;
    let (a, m) = if round {
        ((1.0 - quarter) * r * r, (5.0 / 6.0 - quarter) * r * r * r)
    } else {
        (0.5 * r * r, r * r * r / 6.0)
    };
    let c = m / a;
    segs.iter()
        .enumerate()
        .map(|(i, s)| {
            let along = if s.big.is_finite() {
                let phi = s.len / s.big;
                if s.convex {
                    phi * (s.big - c)
                } else {
                    phi * (s.big + c)
                }
            } else {
                s.len
            };
            a * along
                + if i > 0 {
                    2.0 * m * tan(s.kink / 2.0)
                } else {
                    0.0
                }
        })
        .sum()
}

/// The third review's counterexamples: a line wall, a short arc wall and a long arc wall
/// whose two vertical side edges fold by `k1` and `k2` of the unseen bound, a short wall
/// apart. Each fold alone is under the bound, but the two turn the rounds' sections by their
/// sum, so the bound is split between them (`chain::share`), and these build as on main:
/// Full-clean, within the zone over the blend's area of the closed form.
#[test]
fn two_creases_a_short_wall_apart_share_the_bound() {
    // (r, R, convex, s, k1, k2, round, edges asked)
    let cases = [
        // a vertex that was not manifold
        (1.0, 5.0, true, 3e-5, 0.99, -0.99, true, 3),
        // an undecided torus pair, a wall 3 long
        (1.0, 5.0, true, 3.0, -0.99, -0.99, true, 3),
        // a volume 1.2e-5 off the closed form
        (1.0, 50.0, false, 3e-2, -0.99, -0.99, true, 3),
        // refused (End(AtSmooth), SsiPair) where main builds
        (1.0, 1e3, true, 3e-2, 0.5, 0.5, true, 2),
        (0.3, 5.0, false, 3e-5, 0.99, -0.99, true, 3),
    ];
    for (r, big, convex, s, k1, k2, round, n) in cases {
        // the unseen bound of #16627 at a right wedge: reach (sqrt 2 + 1) r, zone 1e-5
        let bound = 2.0 * atan(1e-5 / (2.0 * (2.0_f64.sqrt() + 1.0) * r));
        let segs = [
            Seg {
                len: 50.0,
                big: f64::INFINITY,
                convex: false,
                kink: 0.0,
            },
            Seg {
                len: s,
                big,
                convex,
                kink: k1 * bound,
            },
            Seg {
                len: 20.0_f64.min(big),
                big: big.max(50.0),
                convex: !convex,
                kink: k2 * bound,
            },
        ];
        for back in [false, true] {
            let (part, edges) = plate_drawn(&segs, 2.0 * r + 1.0, back);
            let what =
                format!("r {r} R {big} convex {convex} s {s} k {k1} {k2} edges {n} back {back}");
            let (size, section) = if round {
                (Size::Radius(Length::from_mm(r)), BlendSection::Circle)
            } else {
                (
                    Size::Chamfer(Chamfer::Equal(Length::from_mm(r))),
                    BlendSection::Chord,
                )
            };
            let asks = [BlendAsk {
                edges: edges[..n].to_vec(),
                size,
                section,
            }];
            let out = with_cx(|cx| blend_with(&part, &asks, &BlendOptions::default(), cx))
                .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                .done
                .body;
            assert_clean(&out, &what);
            let want = plate_want(&segs[..n], r, round);
            let off = vol(&part).0 - vol(&out).0;
            // within the zone over a unit of the blend's area (main within 1.6e-12 on these)
            assert!((off - want).abs() < 1e-5, "{what}: off {off} want {want}");
        }
    }
}

/// The fourth review's counterexamples: a line wall, a chain of `n` short arc walls `s` long
/// and a long arc wall, every crease between them folded `k` of the unseen bound (alternate
/// signs where `alt`). Each crease's own faces hold at most two others, but the chain's
/// creases all stand within the rounds' reach, so their turns add: the bound is split by the
/// square of the count of creases the walk across the chain finds (`chain::share`; split by
/// the count alone, three radius-1 creases 0.3 of the bound each were still refused or left
/// undecided). These build as on main
/// (Full-clean, within the zone over the blend's area of the closed form), or refuse where main
/// refuses: never a body a Full check leaves undecided.
#[test]
fn a_chain_of_short_walls_shares_the_bound_along_it() {
    // (r, n, s, k, alt, R, convex, built on main, built the same drawn the other way)
    let cases = [
        // Full undecided where main is clean
        (0.3, 2, 1e-3, 0.34, true, 5.0, true, true, true),
        (0.3, 2, 1e-3, 0.49, false, 5.0, false, true, true),
        // refused (SsiPair) where main is clean; built the same both ways since PF5059 (drawn
        // back, the Full check's crossing of two neighbouring tori was left `Unresolved` at a
        // corner past the field torus's angle)
        (0.3, 3, 1e-4, 0.3, true, 5.0, false, true, true),
        (0.3, 5, 1e-3, 0.3, false, 5.0, false, true, true),
        (0.3, 2, 3e-2, 0.34, false, 5.0, true, true, true),
        // built with Full undecided where main refuses (refused `SsiPair` before the general
        // intersector searched undecided pairs; now built at the closed form with the check's
        // crossing of one wall pair `Unresolved`)
        (0.3, 2, 9e-2, 0.49, false, 50.0, false, false, true),
        // refused (SsiPair) or Full undecided where main is clean, under a split by the count
        (1.0, 2, 3e-5, 0.3, false, 5.0, false, true, true),
        (1.0, 2, 1e-4, 0.3, true, 5.0, false, true, true),
    ];
    for (r, n, s, k, alt, big, convex, built, both) in cases {
        let bound = 2.0 * atan(1e-5 / (2.0 * (2.0_f64.sqrt() + 1.0) * r));
        let mut segs = vec![Seg {
            len: 50.0,
            big: f64::INFINITY,
            convex: false,
            kink: 0.0,
        }];
        for i in 0..=n {
            let sign = if alt && i % 2 == 1 { -1.0 } else { 1.0 };
            segs.push(Seg {
                len: if i < n { s } else { 20.0_f64.min(big) },
                big: if i < n { big } else { big.max(50.0) },
                convex: if i < n { convex } else { !convex },
                kink: sign * k * bound,
            });
        }
        // drawn the other way the chain runs from the last wall back to the line, and each
        // Join across a side edge is the other link's section (row PF4846); that link's wall
        // rail meets the side edge at the vertex, a tie its march reads either way, and ends
        // on the Join all the same (row PF4916: it left the wall, and the rounds of r.3 n5,
        // r.3 n2 s.03 and r1 n2 were left Full undecided or refused)
        for back in [false, true].into_iter().filter(|&b| !b || both) {
            let (part, edges) = plate_drawn(&segs, 2.0 * r + 1.0, back);
            let what =
                format!("r {r} n {n} s {s} k {k} alt {alt} R {big} convex {convex} back {back}");
            let asks = [BlendAsk {
                edges,
                size: Size::Radius(Length::from_mm(r)),
                section: BlendSection::Circle,
            }];
            match with_cx(|cx| blend_with(&part, &asks, &BlendOptions::default(), cx)) {
                Ok(d) => {
                    let out = d.done.body;
                    if built {
                        assert_clean(&out, &what);
                    } else {
                        let found = with_cx(|cx| scx_check::check(&out, cx, Scope::Full).unwrap());
                        assert!(found.list.is_empty(), "{what}: {:?}", found.list);
                        assert!(
                            found.undecided.iter().all(|u| matches!(
                                u,
                                Undecided::SsiRefused {
                                    cause: scx_ssi::SsiError::Unresolved { .. },
                                    ..
                                }
                            )),
                            "{what}: {:?}",
                            found.undecided
                        );
                    }
                    let want = plate_want(&segs, r, true);
                    let off = vol(&part).0 - vol(&out).0;
                    assert!((off - want).abs() < 1e-5, "{what}: off {off} want {want}");
                }
                Err(e) => assert!(!built, "{what}: {e:?}"),
            }
        }
    }
}

/// Row PF2876 (the fourth review's long chains): a line wall, `n` arc walls `5 r` long of
/// radius 50 and a long arc wall the other way, every crease between them folded 0.6 of the
/// unseen bound. The plan reads each crease smooth (the bound split with those near) and
/// joins the links there plainly; the march read the second link's rail, which starts just
/// past the crease, as leaving onto the face before, and the crease trim refused `SsiPair`
/// where main built. Each builds Full-clean, within the zone over the blend's area of the
/// closed form.
#[test]
fn a_convex_chain_of_arc_walls_runs_on_across_its_plain_joins() {
    for (r, n) in [(1.0, 2), (0.3, 4), (0.3, 8), (0.3, 12)] {
        let bound = 2.0 * atan(1e-5 / (2.0 * (2.0_f64.sqrt() + 1.0) * r));
        let (big, k) = (50.0, 0.6);
        let mut segs = vec![Seg {
            len: 50.0,
            big: f64::INFINITY,
            convex: false,
            kink: 0.0,
        }];
        for i in 0..=n {
            segs.push(Seg {
                len: if i < n { 5.0 * r } else { 20.0 },
                big,
                convex: i < n,
                kink: k * bound,
            });
        }
        for back in [false, true] {
            let (part, edges) = plate_drawn(&segs, 2.0 * r + 1.0, back);
            let what = format!("r {r} n {n} back {back}");
            let asks = [BlendAsk {
                edges,
                size: Size::Radius(Length::from_mm(r)),
                section: BlendSection::Circle,
            }];
            let out = with_cx(|cx| blend_with(&part, &asks, &BlendOptions::default(), cx))
                .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                .done
                .body;
            assert_clean(&out, &what);
            let want = plate_want(&segs, r, true);
            let off = vol(&part).0 - vol(&out).0;
            assert!((off - want).abs() < 1e-5, "{what}: off {off} want {want}");
        }
    }
}

/// `body` with its faces laid again in the order `order` gives (by their ids): the same solid,
/// each edge's faces listed in that order, so its blends' supports may come the other way.
fn faces_relaid(body: &Brep, order: &[u32]) -> Brep {
    let doc = Document::default();
    let mut d = body.edit();
    let records: Vec<_> = order
        .iter()
        .map(|&f| d.remove_face(FaceId::from_raw(f)).unwrap())
        .collect();
    for r in records {
        d.add_face(r).unwrap();
    }
    d.finish(&doc).unwrap().0
}

/// The kinds of `b`'s face surfaces, sorted.
fn kinds(b: &Brep) -> Vec<String> {
    let mut k: Vec<String> = b
        .faces()
        .map(|f| {
            let s = format!("{:?}", f.surface());
            s.split('(').next().unwrap_or_default().to_owned()
        })
        .collect();
    k.sort();
    k
}

/// Row PF5047: the arc walls' round takes the same route whichever order the plate's faces
/// and edges were laid in: as made here, with its faces laid again reversed, and as PF4826's
/// extrude lays it (`tests/data/arc_walls_plate_laid_top_first.txt`, that branch's
/// `plate_drawn` for r 1 n 2 written as a record: the top face first, each top edge run the
/// other way). Laid that last way, the first arc wall's rail is its run's second, its march
/// stopped 3e-12 inside the line wall's end cap, and the leave read from there widened past the
/// rail's middle to the far join (the wall stands within the tolerance of the next one's
/// cylinder all along): the crease trim rebuilt the round as general surfaces, which the full
/// check left undecided. Read on its own end's side, every order builds the same exact round.
#[test]
fn a_round_takes_the_same_route_whichever_way_its_supports_are_listed() {
    let (r, n) = (1.0, 2);
    let bound = 2.0 * atan(1e-5 / (2.0 * (2.0_f64.sqrt() + 1.0) * r));
    let mut segs = vec![Seg {
        len: 50.0,
        big: f64::INFINITY,
        convex: false,
        kink: 0.0,
    }];
    for i in 0..=n {
        segs.push(Seg {
            len: if i < n { 5.0 * r } else { 20.0 },
            big: 50.0,
            convex: i < n,
            kink: 0.6 * bound,
        });
    }
    let (part, edges) = plate_drawn(&segs, 2.0 * r + 1.0, false);
    let text = include_str!("data/arc_walls_plate_laid_top_first.txt");
    let laid =
        scx_record::read_text(text, &Document::default(), scx_record::Limits::default()).unwrap();
    let laid_edges = [0, 6, 5, 4].map(EdgeId::from_raw).to_vec();
    let bodies = [
        (part.clone(), edges.clone()),
        (faces_relaid(&part, &[8, 7, 6, 5, 4, 3, 2, 1, 0]), edges),
        (laid, laid_edges),
    ];
    let want = plate_want(&segs, r, true);
    let built = bodies.map(|(body, edges)| {
        let asks = [BlendAsk {
            edges,
            size: Size::Radius(Length::from_mm(r)),
            section: BlendSection::Circle,
        }];
        let out = with_cx(|cx| blend_with(&body, &asks, &BlendOptions::default(), cx))
            .unwrap()
            .done
            .body;
        let off = vol(&body).0 - vol(&out).0;
        (out, off)
    });
    for (k, (out, off)) in built.iter().enumerate() {
        let what = format!("laid {k}");
        assert_clean(out, &what);
        assert!((off - want).abs() < 1e-5, "{what}: off {off} want {want}");
        assert_eq!(kinds(out), kinds(&built[0].0), "{what}");
    }
}

/// `b`'s volume moved by `v`.
fn vol_at(b: &Brep, v: Vec3) -> f64 {
    let doc = Document::default();
    let mut d = b.edit();
    d.transform(&scx_num::math::Affine::translation(v), &doc)
        .unwrap();
    vol(&d.finish(&doc).unwrap().0).0
}

/// The fourth review's thin plate: a line wall running on into an arc wall of radius 20 bent
/// toward the material, folded at their side edge by 0.99 of the unseen bound, 2.2 high. The
/// round's or chamfer's plain Join there is the line wall's section; the arc wall's own section
/// meets it 4.3e-6 apart. Left unrecorded, that gap leaked the volume differently for each
/// origin (2.6e-6 between placements); recorded, the volume is the closed form wherever the
/// body stands.
#[test]
fn a_joins_section_gap_leaves_the_volume_where_the_body_stands() {
    let (r, h) = (1.0, 2.2);
    let bound = 2.0 * atan(1e-5 / (2.0 * (2.0_f64.sqrt() + 1.0) * r));
    let segs = [
        Seg {
            len: 50.0,
            big: f64::INFINITY,
            convex: false,
            kink: 0.0,
        },
        Seg {
            len: 20.0,
            big: 20.0,
            convex: true,
            kink: -0.99 * bound,
        },
    ];
    let (part, edges) = curved_plate(&segs, h);
    for round in [true, false] {
        let (size, section) = if round {
            (Size::Radius(Length::from_mm(r)), BlendSection::Circle)
        } else {
            (
                Size::Chamfer(Chamfer::Equal(Length::from_mm(r))),
                BlendSection::Chord,
            )
        };
        let asks = [BlendAsk {
            edges: edges.clone(),
            size,
            section,
        }];
        let out = with_cx(|cx| blend_with(&part, &asks, &BlendOptions::default(), cx))
            .unwrap()
            .done
            .body;
        let what = format!("round {round}");
        assert_clean(&out, &what);
        let want = plate_want(&segs, r, round);
        for v in [
            Vec3::new(0.0, 0.0, 0.0),
            Vec3::new(-50.0, 0.0, -1.2),
            Vec3::new(100.0, 100.0, 100.0),
        ] {
            let off = vol_at(&part, v) - vol_at(&out, v);
            assert!(
                (off - want).abs() < 1e-9,
                "{what} at {v:?}: off {off} want {want}"
            );
        }
    }
}
