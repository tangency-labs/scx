// Written for solidcorex. Apache-2.0.
//! Blends of both convexities whose rails cross before their corner (research 80
//! "`BL35j` as built"): rounds rolled over at the cusp (row `PF22`), chamfers built in turns
//! (rows `PF36`, `PF889`).
//!
//! The tangent peg: a bar 40 × 16 × 10 joined with a cylinder `R = 8` about `(40, 8)`,
//! 20 high, so the bar's front face `y = 0` runs tangent into the cylinder along `x = 40`.
//! The front top edge (convex) and the concave arc where the bar's top meets the cylinder
//! both leave `V = (40, 0, 10)` along `-x`: the top closes to a cusp at `V`, and blends of
//! size `d` on the two edges have rails on the top, `y = d` and the circle of radius `8 + d`,
//! that cross at `X = (40 - sqrt(32 d), d, 10)`, before `V`. For rounds the cusp rolls over
//! (row `PF22`, the pin's #23442) in two passes. Chamfers are built in turns, the convex edge
//! first, whether of one distance (pin #24186) or by sides (pin #24756).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::sync::Arc;

use scx_blend::{BlendAsk, Blended, Chamfer, InsertError, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, WarningKind, sampled_warnings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId, UseGeom};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Cert, Claim, Owed, Proofs, Recorded};
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};
use scx_testkit::relations::{Map, agree, maps, measure, moved};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn q(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn extrude(segs: Vec<Segment>, z0: f64, z1: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(z0), mm(z1)), &doc)
        .unwrap()
        .body
}

/// The tangent peg.
pub(crate) fn peg() -> Brep {
    let c = [q(0.0, 0.0), q(40.0, 0.0), q(40.0, 16.0), q(0.0, 16.0)];
    let bar = extrude(
        (0..4)
            .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
            .collect(),
        0.0,
        10.0,
    );
    let cyl = extrude(
        vec![Segment::circle(q(40.0, 8.0), 8.0, Sense::Forward)],
        0.0,
        20.0,
    );
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(&bar, &cyl, BooleanOp::Union, &mut cx).unwrap().body
}

/// The edge whose curve passes nearest `at` at its middle.
fn edge_at(body: &Brep, at: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - at).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge at {at:?}");
    best.1.unwrap()
}

fn run(body: &Brep, asks: &[BlendAsk]) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(body, asks, &mut cx)
}

fn asks_of(body: &Brep, size: &Size, section: Section) -> [BlendAsk; 1] {
    let front = edge_at(body, Point3::new(20.0, 0.0, 10.0));
    let arc = edge_at(body, Point3::new(32.0, 8.0, 10.0));
    [BlendAsk {
        edges: vec![front, arc],
        size: size.clone(),
        section,
    }]
}

/// The cusp rolls over (row `PF22`, the pin's #23442): the front edge rounded first, then
/// the arc's concave remnant with the front round's end arc. The pin's volumes for the same
/// part and asks are its records of the cases `report-peg-front-and-concave-rounds-together-r2`
/// and `-r5`. The second pass's rib at the vanishing end arc is the rib machinery's own
/// Sampled tangent end; the Roll-over adds no Sampled step of its own.
fn rolls_over_at_the_cusp(r: f64, pin: f64) {
    let body = peg();
    let asks = asks_of(&body, &Size::Radius(mm(r)), Section::Circle);
    let out = run(&body, &asks).unwrap();
    let v = vol(&out.done.body);
    assert!((v - pin).abs() < 1e-3, "r{r}: {v}");
    let owed: Vec<_> = sampled_warnings(&out.done.body)
        .into_iter()
        .map(|w| w.kind)
        .collect();
    assert!(
        // the edge march the fold decision chose without its proof owes `FoldUnproved` (row
        // `PF2590` (c)); the recorded rib owes `RibTangentEnd`; a ball grown from the edge owes
        // that growth (row `PF7410`)
        owed.iter().all(
            |k| [Owed::RibTangentEnd, Owed::FoldUnproved, Owed::EndBallGrown]
                .into_iter()
                .any(|o| *k == WarningKind::Sampled { owed: o })
        ),
        "r{r}: {owed:?}"
    );
}

#[test]
fn the_peg_s_front_edge_and_concave_arc_rounded_together_at_r2_roll_over_at_the_cusp() {
    rolls_over_at_the_cusp(2.0, 9399.383181);
}

#[test]
fn the_peg_s_front_edge_and_concave_arc_rounded_together_at_r5_roll_over_at_the_cusp() {
    rolls_over_at_the_cusp(5.0, 9305.429136);
}

/// The peg's front edge rounded, then its concave arc with the first round's end arc, each
/// step its own ask: the second round's tangent chain runs on down the first round's end.
/// The pin's `fork_9bebf34_tangent_end_cases`, its two front-first cases.
///
/// The volumes are those of the shape itself, integrated apart from any kernel: the peg less
/// the front round's cut outside the cylinder, with the fill under the ball rolled along
/// the arc summed in columns (steady to 3e-7 between 60 and 160 nodes a side).
///
/// The round down the end arc is one face: where the arc's edge hands over to the end arc's the
/// links meet at the crossing's section, as the pin's join (88, "PF1017 as built"); before,
/// the roll-on's piece was a face of its own (research 80 `BL47b`). It is no sliver.
#[test]
fn the_peg_s_front_edge_rounded_then_its_concave_arc_runs_on_down_the_first_round_s_end() {
    for (front, concave, end, want) in [
        (1.5, 3.0, Point3::new(37.6, 0.4, 9.47), 9_432.862_229_5),
        (2.0, 2.0, Point3::new(37.3, 0.5, 9.3), 9_399.383_265_9),
    ] {
        let body = peg();
        let round = |x: &Brep, edges: Vec<EdgeId>, r: f64| {
            let ask = BlendAsk {
                edges,
                size: Size::Radius(mm(r)),
                section: Section::Circle,
            };
            run(x, &[ask])
                .map(|o| o.done.body)
                .map_err(|e| format!("{e:?}"))
        };
        let edge = edge_at(&body, Point3::new(20.0, 0.0, 10.0));
        let one = round(&body, vec![edge], front).unwrap();
        let chain = [Point3::new(32.3, 10.0, 10.0), end].map(|p| edge_near(&one, p));
        let b = &round(&one, chain.to_vec(), concave).unwrap();
        let v = vol(b);
        assert!((v - want).abs() < 1e-5, "r{front}, r{concave}: {v}");
        let here = measure(b).unwrap_or_else(|e| panic!("r{front}, r{concave}: {e}"));
        for map in maps() {
            let there = round(
                &moved(&one, &map).unwrap(),
                chain.to_vec(),
                map.length(concave),
            )
            .and_then(|b| measure(&b))
            .and_then(|m| agree(&here.mapped(&map), &m, map.rounding(&here), true));
            assert_eq!(there, Ok(()), "r{front}, r{concave} {}", map.name);
        }
        let net: Vec<f64> = b
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Procedural(_)))
            .map(area)
            .collect();
        assert_eq!((b.faces().len(), b.edges().len(), net.len()), (10, 23, 1));
        assert!(net.iter().all(|a| *a > front * concave), "{net:?}");
        // the end arc is exact here, so is the rib (a recorded body's, fitted, owes
        // `RibTangentEnd`)
        let owed = sampled_warnings(b);
        assert!(owed.is_empty(), "r{front}, r{concave}: {owed:?}");
    }
}

fn area(f: scx_brep::Face<'_>) -> f64 {
    scx_mass::face_area(
        f,
        RelAccuracy::new(1e-8).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The edge whose curve passes nearest `at` at its middle, within a millimetre.
fn edge_near(body: &Brep, at: Point3) -> EdgeId {
    body.edges()
        .filter_map(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                Some(((curve.point(interval.mid()) - at).length(), e.id()))
            }
            EdgeShape::Collapsed => None,
        })
        .filter(|(d, _)| *d < 1.0)
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .unwrap()
        .1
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

/// The bar's top: the face both asked edges bound.
fn top_face(body: &Brep) -> FaceId {
    let faces =
        |e: EdgeId| -> Vec<FaceId> { body.edge(e).unwrap().fins().map(|f| f.face).collect() };
    let front = faces(edge_at(body, Point3::new(20.0, 0.0, 10.0)));
    let arc = faces(edge_at(body, Point3::new(32.0, 8.0, 10.0)));
    *front.iter().find(|f| arc.contains(f)).unwrap()
}

/// One chamfer of the front edge and the concave arc, of one distance (pin #24186), two equal
/// ones or one at 45 degrees (pin #24756), which are the same in a right angle: the convex edge
/// turns over into the concave one at `V`, so they are built in two turns, the front edge
/// first and the arc on what it leaves. The body is the two edges chamfered one at a time,
/// to the same bytes, with nothing Sampled (no Mixed corner), a solid under the contract.
/// At `d = 2` its volume is the case `report-peg-front-and-concave-chamfers-together-d2`'s
/// integration of that rule (research 80 "PM1-5 as built"), 9374.142833 to the case's 4e-5.
#[test]
fn the_peg_s_front_edge_and_concave_arc_in_one_chamfer_are_the_edges_chamfered_one_at_a_time() {
    let body = peg();
    let along = top_face(&body);
    let sizes = |d: f64| {
        [
            Chamfer::Equal(mm(d)),
            Chamfer::Distances {
                first: mm(d),
                second: mm(d),
                along,
            },
            Chamfer::DistanceAngle {
                distance: mm(d),
                angle: core::f64::consts::FRAC_PI_4,
                along,
            },
        ]
    };
    for (d, size) in [2.0_f64, 5.0]
        .into_iter()
        .flat_map(|d| sizes(d).map(|s| (d, s)))
    {
        let size = Size::Chamfer(size);
        let [both] = asks_of(&body, &size, Section::Chord);
        let together = run(&body, std::slice::from_ref(&both)).unwrap();
        let a = together.done.body;
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let report = scx_check::check(&a, &mut cx, Scope::Import).unwrap();
        assert_eq!(report.class, Class::Solid, "d = {d}: {report:?}");
        scx_check::contract(&a, &mut cx, Contacts::Refused).unwrap();
        assert!(sampled_warnings(&a).is_empty(), "d = {d}");
        assert_eq!(together.made.len(), 2, "d = {d}");
        assert!(together.made.iter().all(|m| m.ask() == 0));
        let one = |edge: EdgeId| BlendAsk {
            edges: vec![edge],
            size: size.clone(),
            section: Section::Chord,
        };
        let first = run(&body, &[one(both.edges[0])]).unwrap().done.body;
        let second = run(&first, &[one(both.edges[1])]).unwrap().done.body;
        assert_eq!(
            scx_record::encode(&a).unwrap(),
            scx_record::encode(&second).unwrap(),
            "d = {d}"
        );
        if d == 2.0 {
            let got = vol(&a);
            assert!((got - 9374.142833).abs() <= 4e-5, "volume {got}");
        }
    }
}

/// The body's largest distance between an edge's curve and one of its pcurves on its
/// surface, at one parameter, less the edge's record (row `PF841`): at 4097 stations an edge,
/// and how many edges it read, Sampled or marched from a tangent end and certified on both
/// surfaces.
fn past_record(b: &Brep) -> (f64, usize) {
    let (mut worst, mut marched) = (f64::NEG_INFINITY, 0);
    for e in b.edges() {
        let Some(Recorded {
            basis:
                Basis::Sampled { .. }
                | Basis::Certified(Cert {
                    claim: Claim::CurveOnSurfaces,
                    ..
                }),
            acc,
        }) = e.accuracy()
        else {
            continue;
        };
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        marched += 1;
        for u in e.uses() {
            let UseGeom::Pcurve { curve: on, .. } = u.geom() else {
                continue;
            };
            for i in 0..=4096 {
                let t = interval.min() + f64::from(i) / 4096.0 * interval.length();
                let off = (curve.point(t) - u.face().surface().point(on.point(t))).length();
                worst = worst.max(off - acc.length().mm());
            }
        }
    }
    (worst, marched)
}

/// The concave arc rounded alone (row `PF841`; the fix is row `PF791`'s): the round fades out
/// at the cusp on each side of the bar, so it ends in two ribs from a tangent end. On the
/// cylinder's peg the bar's sides touch the round's torus on its inner equator, and the ribs
/// are exact arcs of that section (row `PF895`). On the cone's they are marched: a rib's curve
/// runs evenly along its chords and its supports' parameters do not, so pcurves straight
/// between the stations lie off the curve by more than the edge's record. The bodies pass the
/// check, in place and turned, mirrored and scaled, and no pcurve is further from its curve
/// than the edge records.
#[test]
fn a_peg_s_concave_arc_rounded_alone_ends_in_ribs_their_pcurves_follow() {
    let cylinder = (peg(), 32.0, [2.0, 3.0], 0);
    let cone = turned_peg(Wall::Line, [10.0, 9.0], [8.0, 20.0]);
    for (body, x, radii, marched) in [cylinder, (cone, 31.0, [1.0, 2.0], 2)] {
        let arc = edge_at(&body, Point3::new(x, 8.0, 10.0));
        for r in radii {
            let round = |x: &Brep, map: &Map| {
                let ask = BlendAsk {
                    edges: vec![arc],
                    size: Size::Radius(mm(map.length(r))),
                    section: Section::Circle,
                };
                run(x, &[ask])
                    .map(|o| o.done.body)
                    .map_err(|e| format!("{e:?}"))
            };
            let out = round(&body, &Map::IDENTITY).unwrap();
            let (past, ribs) = past_record(&out);
            assert!(
                ribs == marched && past <= 1e-12,
                "x{x} r{r}: {past:e} of {ribs}"
            );
            let here = measure(&out).unwrap_or_else(|e| panic!("x{x} r{r}: {e}"));
            for map in maps() {
                let there = round(&moved(&body, &map).unwrap(), &map)
                    .and_then(|b| measure(&b))
                    .and_then(|m| agree(&here.mapped(&map), &m, map.rounding(&here), true));
                assert_eq!(there, Ok(()), "x{x} r{r} {}", map.name);
            }
        }
    }
}

/// Rounds as large as the bar is high (row `PF5830`): the front round takes the whole front
/// wall, and the second pass's fill, its middle off the top, touches the top further along.
/// The volumes are the shape's own, apart from any kernel: the peg less the front round's cut
/// outside the cylinder, with the fill under the ball rolled along the arc (on the top, then on
/// the front round) summed in columns; two grids agree to 8e-5, and the sum gives
/// 9399.383264 at 2, where the test above has 9399.383266. The pin's 8961.163130 is 2e-3 off.
#[test]
fn the_peg_s_front_edge_and_concave_arc_rounded_together_as_high_as_the_bar_roll_over() {
    let body = peg();
    for (r, want) in [(9.0, 9_048.358_953), (10.0, 8_961.165_304)] {
        let asks = asks_of(&body, &Size::Radius(mm(r)), Section::Circle);
        let made = run(&body, &asks).unwrap().done.body;
        let v = vol(&made);
        assert!((v - want).abs() < 2e-5, "r{r}: {v}");
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let found = scx_check::check(&made, &mut cx, Scope::Full).unwrap();
        assert!(found.is_clean(), "r{r}: {found:?}");
        assert_eq!(made.faces().len(), 10, "r{r}");
    }
}

/// How the end face of [`turned_peg`] stands over its height.
#[derive(Debug, Clone, Copy)]
enum Wall {
    /// The straight line: a cone.
    Line,
    /// The arc about `(rho, z)`: a sphere with `rho = 0`, a torus otherwise.
    Arc([f64; 2]),
}

/// The peg with a wall of any form: the half-section from `(foot, 0)` through `(waist, 10)` to
/// the top `(head, top)`, turned about the vertical axis at `(40, 8)`, and the same section up
/// to `z = 10` drawn along `x` from 0 to that axis. The bar's sides are tangent to the turned
/// wall along its half-sections at `x = 40`, so the bar's top closes to a cusp there at either
/// side.
///
/// A Boolean of a torus and a cylinder tangent along an arc is refused, so the wall's faces,
/// the bar's sides and the two planes of a cone's peg (whose rims are the same circles and
/// lines) are stitched.
fn turned_peg(wall: Wall, foot: [f64; 2], head: [f64; 2]) -> Brep {
    turned_peg_from(wall, foot, head, Vec3::new(0.0, 1.0, 0.0))
}

/// [`turned_peg`] with the wall's seam on the side `seam` of the axis.
fn turned_peg_from(wall: Wall, [foot, waist]: [f64; 2], [head, top]: [f64; 2], seam: Vec3) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let side = |s: f64, a: [f64; 2], b: [f64; 2]| {
        let (a, b) = (q(s * a[0], a[1]), q(s * b[0], b[1]));
        match wall {
            Wall::Line => Segment::line(a, b),
            Wall::Arc([rho, z]) => {
                let sense = if s > 0.0 {
                    Sense::Forward
                } else {
                    Sense::Reversed
                };
                Segment::arc(q(s * rho, z), a, b, sense)
            }
        }
    };
    let region = |segs| Region::new(segs, vec![], doc.resolution()).unwrap();
    // the section's plane: x across (the world's y), y up
    let across = |x: f64| {
        Frame::from_axes(
            Point3::new(x, 8.0, 0.0),
            Vec3::new(0.0, 1.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap()
    };
    let half = region(vec![
        Segment::line(q(0.0, 0.0), q(foot, 0.0)),
        side(1.0, [foot, 0.0], [head, top]),
        Segment::line(q(head, top), q(0.0, top)),
        Segment::line(q(0.0, top), q(0.0, 0.0)),
    ]);
    let up = Vec3::new(0.0, 0.0, 1.0);
    let about = Frame::from_axes(Point3::new(40.0, 8.0, 0.0), seam, seam.cross(up)).unwrap();
    let post = scx_make::revolve(&half, &about, scx_make::Turn::Full, &mut cx)
        .unwrap()
        .body;
    let whole = region(vec![
        Segment::line(q(-foot, 0.0), q(foot, 0.0)),
        side(1.0, [foot, 0.0], [waist, 10.0]),
        Segment::line(q(waist, 10.0), q(-waist, 10.0)),
        side(-1.0, [foot, 0.0], [waist, 10.0]).reversed(),
    ]);
    let span = scx_make::Span::new(mm(0.0), mm(40.0));
    let bar = scx_make::extrude(&whole, &across(0.0), span, &mut cx)
        .unwrap()
        .body;
    if matches!(wall, Wall::Line) {
        return boolean(&bar, &post, BooleanOp::Union, &mut cx)
            .unwrap()
            .body;
    }
    // the planes of the cone's peg on the same rims, the bar's sides and the post off the bar
    let cone = turned_peg(Wall::Line, [foot, waist], [2.0 * waist - foot, 20.0]);
    let at = |x: f64, y: f64, z: f64| {
        Frame::new(
            Point3::new(x, y, z),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
    };
    let room = scx_make::block(
        &at(-40.0, -40.0, -30.0).unwrap(),
        [80.0, 96.0, 40.0].map(mm),
        &mut cx,
    )
    .unwrap()
    .body;
    let post = boolean(&post, &room, BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body;
    let mut keep = |b: &Brep, wanted: &dyn Fn(Option<(Point3, Vec3)>) -> bool| {
        let gone: Vec<_> = b
            .faces()
            .filter(|f| {
                !wanted(match f.surface() {
                    Surface::Plane(p) => Some((p.frame().origin(), p.frame().z().as_vec())),
                    _ => None,
                })
            })
            .map(scx_brep::Face::id)
            .collect();
        scx_local::remove_faces(b, &gone, &mut cx)
            .unwrap()
            .done
            .body
    };
    let level = |z: &'static [f64]| {
        move |p: Option<(Point3, Vec3)>| {
            p.is_some_and(|(o, n)| n.z.abs() > 0.5 && z.iter().any(|z| (o.z - z).abs() < 1e-9))
        }
    };
    let planes = keep(&cone, &level(&[0.0, 10.0]));
    let wall = keep(&post, &|p| p.is_none_or(|(o, _)| (o.z - top).abs() < 1e-9));
    let sides = keep(&bar, &|p| {
        p.is_none_or(|(o, n)| n.x.abs() > 0.5 && o.x.abs() < 1e-9)
    });
    scx_stitch::stitch(&[&wall, &sides, &planes], scx_stitch::Want::Solid, &mut cx)
        .unwrap()
        .done
        .body
}

/// The front edge and the arc of a [`turned_peg`] in one round of radius 1.
fn turned_peg_rounded(wall: Wall, ends: [[f64; 2]; 2]) -> Result<Blended, InsertError> {
    let body = turned_peg(wall, ends[0], ends[1]);
    let w = ends[0][1];
    let ask = BlendAsk {
        edges: vec![
            edge_at(&body, Point3::new(20.0, 8.0 - w, 10.0)),
            edge_at(&body, Point3::new(40.0 - w, 8.0, 10.0)),
        ],
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    };
    run(&body, &[ask])
}

/// A cusp on a sphere or a torus is not rolled over, as the pin's is not: the seam between the
/// two rounds' other faces must be straight (its `classify_mixed`), and neither face holds a
/// line.
#[test]
fn a_cusp_whose_seam_is_not_straight_is_not_rolled_over() {
    let sphere = (
        Wall::Arc([0.0, 4.0]),
        [[128f64.sqrt(), 108f64.sqrt()], [23f64.sqrt(), 15.0]],
    );
    let torus = (
        Wall::Arc([10.0, 6.0]),
        [
            [10.0 + 45f64.sqrt(), 10.0 + 65f64.sqrt()],
            [10.0 + 17f64.sqrt(), 14.0],
        ],
    );
    for (wall, ends) in [sphere, torus] {
        let refused = turned_peg_rounded(wall, ends);
        assert!(
            matches!(refused, Err(InsertError::RailsCross { rolled: None, .. })),
            "{refused:?}"
        );
    }
}

/// On a cone the cusp rolls over: the wall's own seam ends at the cusp, and is turned away
/// first (row `PF915`). The volume is from neither kernel: the cone and the bar in closed form,
/// less the front round's strip outside the cone, plus the concave round's section turned about
/// the axis and cut at the bar's back side, and the concave ball's fill over the front round by
/// its centre's path. It is good to 1e-7, and the same rule on the cylinder's peg gives the
/// volumes above at r 2 and 5.
#[test]
fn the_cone_s_peg_rolls_over_at_the_cusp() {
    let out = turned_peg_rounded(Wall::Line, [[10.0, 9.0], [8.0, 20.0]]).unwrap();
    let got = measure(&out.done.body).unwrap();
    assert!((got.volume - 11288.786414).abs() < 1e-5, "{got:?}");
    assert!(sampled_warnings(&out.done.body).iter().all(|w| {
        [Owed::RibTangentEnd, Owed::FoldUnproved, Owed::EndBallGrown]
            .into_iter()
            .any(|o| w.kind == WarningKind::Sampled { owed: o })
    }));
}

/// `body` with its one turned wall's surface started `degrees` from the wall's seam: the same
/// face cut open along the same edge, its angle measured from elsewhere, as merging the pieces
/// of a wall leaves it where the cut that goes last is not at the surface's `u = 0`.
fn seam_off_the_start(body: &Brep, degrees: f64) -> Brep {
    let doc = Document::default();
    let wall = body
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_) | Surface::Cone(_)))
        .unwrap();
    let on = |f: &Frame| {
        let (s, c) = scx_num::fmath::sincosd(degrees);
        let x = f.x().as_vec() * c + f.y().as_vec() * s;
        Frame::new(f.origin(), f.z().as_vec(), x).unwrap()
    };
    let moved = match wall.surface() {
        Surface::Cylinder(c) => Surface::Cylinder(
            scx_surface::Cylinder::new(on(c.frame()), c.radius(), c.sense()).unwrap(),
        ),
        Surface::Cone(c) => Surface::Cone(
            scx_surface::Cone::new(on(c.frame()), c.radius(), c.half_angle(), c.sense()).unwrap(),
        ),
        s => panic!("{s:?}"),
    };
    let id = wall.id();
    let mut draft = body.edit();
    draft.edit_face(id, |r| r.surface = moved).unwrap();
    draft.write_pcurves(id, &doc).unwrap();
    draft.finish_checking_all(&doc).unwrap().0
}

/// The wall's seam at the cusp and its surface's angle measured from anywhere (row `PF6373`): a
/// tapered stadium's cone, cut at its seam and at both cusps and merged again, was left cut at
/// one cusp a quarter turn from its `u = 0`, the turn off the cusp was read from `u = 0`, and
/// the cusp was refused. The solid is one wherever the angle starts, so each volume is the
/// peg's own, from neither kernel: the cone's at r 1 as in
/// [`the_cone_s_peg_rolls_over_at_the_cusp`], the cylinder's at r 2 as in
/// [`the_peg_s_front_edge_rounded_then_its_concave_arc_runs_on_down_the_first_round_s_end`].
#[test]
fn a_cusp_at_the_wall_s_seam_rolls_over_wherever_the_wall_s_angle_starts() {
    let cone = ([[10.0, 9.0], [8.0, 20.0]], 1.0, 11_288.786_414);
    let cylinder = ([[8.0, 8.0], [8.0, 20.0]], 2.0, 9_399.383_265_9);
    for (([foot, head], r, want), proofs, degrees) in [
        (cone, Proofs::Prove, 90.0),
        (cone, Proofs::Sample, 163.0),
        (cylinder, Proofs::Prove, 341.5),
        (cylinder, Proofs::Sample, 270.0),
    ] {
        let name = format!("{proofs:?} {foot:?} r{r} {degrees}");
        let off = seam_off_the_start(&turned_peg(Wall::Line, foot, head), degrees);
        let out = rounded_under(&off, foot[1], r, proofs);
        clean(&name, &out.done.body);
        let got = measure(&out.done.body).unwrap().volume;
        assert!((got - want).abs() < 1e-5, "{name}: {got} {want}");
    }
}

/// `body`'s front edge and arc (the wall `w` off its axis at the bar's top) rounded `r` under
/// `proofs`.
fn rounded_under(body: &Brep, w: f64, r: f64, proofs: Proofs) -> Blended {
    let ask = BlendAsk {
        edges: vec![
            edge_at(body, Point3::new(20.0, 8.0 - w, 10.0)),
            edge_at(body, Point3::new(40.0 - w, 8.0, 10.0)),
        ],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    blended_under(body, ask, proofs)
}

/// `body` with `ask` blended under `proofs`.
fn blended_under(body: &Brep, ask: BlendAsk, proofs: Proofs) -> Blended {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(body, &[ask], &mut cx).unwrap()
}

/// The full check calls `body` a solid, and its contract holds.
fn clean(name: &str, body: &Brep) {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(body, &mut cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{name}: {report:?}");
    scx_check::contract(body, &mut cx, Contacts::Refused).unwrap();
}

/// The wall's seam in the middle of the concave arc parts it in two edges, one of them at the
/// cusp and neither at another (row `PF6455`). The first pass was given the far piece, ran it on
/// across the seam into the piece at the cusp, and so met the same cusp with the same asks,
/// without end. The solid is the whole arc's, so each volume is the peg's own, from neither
/// kernel ([`the_cone_s_peg_rolls_over_at_the_cusp`], and at r 2 on the cylinder
/// [`the_peg_s_front_edge_rounded_then_its_concave_arc_runs_on_down_the_first_round_s_end`]),
/// whichever of the arc's pieces is asked.
#[test]
fn a_cusp_s_arc_parted_at_the_wall_s_seam_rolls_over_whole() {
    let cone = ([[10.0, 9.0], [8.0, 20.0]], 1.0, 11_288.786_414);
    let cylinder = ([[8.0, 8.0], [8.0, 20.0]], 2.0, 9_399.383_265_9);
    let half = core::f64::consts::FRAC_1_SQRT_2;
    for ([foot, head], r, want) in [cone, cylinder] {
        let body = turned_peg_from(Wall::Line, foot, head, Vec3::new(-1.0, 0.0, 0.0));
        let w = foot[1];
        let front = edge_at(&body, Point3::new(20.0, 8.0 - w, 10.0));
        let [near, far] = [-1.0, 1.0].map(|s: f64| {
            edge_at(
                &body,
                Point3::new(40.0 - w * half, 8.0 + s * w * half, 10.0),
            )
        });
        for proofs in [Proofs::Prove, Proofs::Sample] {
            for arc in [vec![near, far], vec![near], vec![far]] {
                let name = format!("{proofs:?} {foot:?} r{r} {arc:?}");
                let ask = BlendAsk {
                    edges: [vec![front], arc].concat(),
                    size: Size::Radius(mm(r)),
                    section: Section::Circle,
                };
                let out = blended_under(&body, ask, proofs);
                clean(&name, &out.done.body);
                let got = measure(&out.done.body).unwrap().volume;
                assert!((got - want).abs() < 1e-5, "{name}: {got} {want}");
            }
        }
    }
}

/// Clear of the cusp, its front edge not asked, a concave arc parted at the wall's seam is still
/// one round (row `PF6455`): either piece asked alone makes the body the whole arc makes.
#[test]
fn a_parted_arc_alone_is_rounded_as_the_whole_one() {
    let half = core::f64::consts::FRAC_1_SQRT_2;
    let arc = |body: &Brep, at: Point3| BlendAsk {
        edges: vec![edge_at(body, at)],
        size: Size::Radius(mm(2.0)),
        section: Section::Circle,
    };
    let whole = turned_peg(Wall::Line, [8.0, 8.0], [8.0, 20.0]);
    let ask = arc(&whole, Point3::new(32.0, 8.0, 10.0));
    let want = measure(&blended_under(&whole, ask, Proofs::Prove).done.body)
        .unwrap()
        .volume;
    let seam = Vec3::new(-1.0, 0.0, 0.0);
    let parted = turned_peg_from(Wall::Line, [8.0, 8.0], [8.0, 20.0], seam);
    for side in [-1.0, 1.0] {
        let at = Point3::new(40.0 - 8.0 * half, 8.0 + side * 8.0 * half, 10.0);
        let out = blended_under(&parted, arc(&parted, at), Proofs::Prove);
        clean("the parted arc", &out.done.body);
        let got = measure(&out.done.body).unwrap().volume;
        assert!((got - want).abs() < 1e-5, "{side}: {got} {want}");
    }
}

/// The peg with its cylinder as its NURBS image.
fn net_peg() -> Brep {
    let body = peg();
    let face = body
        .faces()
        .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
        .unwrap();
    // a whole turn, to the rounding of its ends
    let b = face.uv_box().unwrap();
    let turn = face.surface().domain().u.period().unwrap();
    let over = Extent2d::from_bounds(
        b.min().x.max(0.0),
        b.min().y,
        b.max().x.min(turn),
        b.max().y,
    )
    .unwrap();
    let image = face.surface().to_nurbs(&over).unwrap();
    let id = face.id();
    let mut draft = body.clone().into_draft();
    draft.face_mut(id).unwrap().surface = Surface::Nurbs(Arc::new(image));
    draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// A cusp on a net that is its cylinder's image rolls over as on the cylinder: the net is
/// proved the cylinder it is (research 88 `quadric_face`, the pin's
/// `BlendQuadric::from_surface`), so the rounds are the cylinder's exact ones and the made
/// body is the analytic peg's, to the volume. It was refused before the net stood for its
/// cylinder, the rib of a tangent end on a net not being traced.
#[test]
fn a_cusp_on_a_cylinder_s_net_rolls_over_as_on_the_cylinder() {
    let (net, plain) = (net_peg(), peg());
    for r in [1.0, 2.0] {
        let size = Size::Radius(mm(r));
        let got = run(&net, &asks_of(&net, &size, Section::Circle)).unwrap();
        let want = run(&plain, &asks_of(&plain, &size, Section::Circle)).unwrap();
        let (v, w) = (vol(&got.done.body), vol(&want.done.body));
        assert!((v - w).abs() < 1e-6 * w, "r{r}: {v} against {w}");
    }
}

/// After the concave round `r`: a point on its end on the front face, the torus's section at
/// 45 degrees (the pin's `peg_concave_end`).
fn concave_end(r: f64) -> Point3 {
    let c = 0.5_f64.sqrt();
    let rho = 8.0 + r * (1.0 - c);
    Point3::new(40.0 - (rho * rho - 64.0).sqrt(), 0.0, 10.0 + r - r * c)
}

/// The edge of `body` that passes within 0.1 of `at` (the pin's pick tolerance), nearest it.
fn pick(body: &Brep, at: Point3) -> EdgeId {
    body.edges()
        .filter_map(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let d = (0..=2000)
                    .map(|i| {
                        let s = f64::from(i) / 2000.0;
                        let t = interval.min() + (interval.max() - interval.min()) * s;
                        (curve.point(t) - at).length()
                    })
                    .fold(f64::INFINITY, f64::min);
                Some((d, e.id()))
            }
            EdgeShape::Collapsed => None,
        })
        .filter(|(d, _)| *d < 0.1)
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .unwrap()
        .1
}

/// The peg's concave arc rounded, then its front edge with the first round's end on the
/// front face, each step its own ask: the second round runs up the first round's end and
/// vanishes where the torus turns tangent to the front face, at (40, 0, 10 + r). The pin's
/// `fork_9bebf34_tangent_end_cases`, its two concave-first cases, on scx's own exact peg
/// (row PF998; the recorded bodies are `t_fillets`'s).
///
/// The volumes are the shape's own, integrated apart from any kernel (research 88, `PF840b`
/// as built: the peg with its torus fill, less the front's ball cut, in columns). The run
/// closes on the vertex itself: its closing piece ends at the vertex's feet, where the faces
/// touch, not at the feet of the centre spine's last centre, a step short of the end.
///
/// Each frame builds the same round, three times the size too (row PF1800): the centre
/// spine ends on the ball touching both supports at the vertex, so the stations run on to
/// the end and the closing piece is short at any size. Before, the spine ended at its last
/// marched centre, up to a step (a share of the edge's length) short, and at three times
/// the size the closing piece from there stood off tangent by 8.7e-6 against the
/// tolerance's 5e-6.
#[test]
fn the_peg_s_concave_arc_rounded_then_its_front_edge_runs_on_up_the_first_round_s_end() {
    for (front, concave, want, owed) in [
        (2.0, 2.0, 9_404.789_811_5, 2),
        (1.5, 3.0, 9_440.033_708_5, 0),
    ] {
        let body = peg();
        let round = |x: &Brep, edges: Vec<EdgeId>, r: f64| {
            let ask = BlendAsk {
                edges,
                size: Size::Radius(mm(r)),
                section: Section::Circle,
            };
            run(x, &[ask])
                .map(|o| o.done.body)
                .map_err(|e| format!("{e:?}"))
        };
        let arc = edge_at(&body, Point3::new(32.0, 8.0, 10.0));
        let one = round(&body, vec![arc], concave).unwrap();
        let chain = [Point3::new(20.0, 0.0, 10.0), concave_end(concave)].map(|p| pick(&one, p));
        let b = &round(&one, chain.to_vec(), front).unwrap();
        let v = vol(b);
        assert!((v - want).abs() < 1e-5, "r{concave}, r{front}: {v}");
        assert_eq!((b.faces().len(), b.edges().len()), (10, 23));
        // the r 2 run's trace held its box test under the rails' steps: its net is the
        // pin's sampled fit (`TraceContraction`), as on the recorded body. Which ball a run ends
        // on is owed besides where it was grown from the edge (row `PF7410`)
        let grown = WarningKind::Sampled {
            owed: Owed::EndBallGrown,
        };
        let mut kinds: Vec<_> = sampled_warnings(b).into_iter().map(|w| w.kind).collect();
        kinds.retain(|k| *k != grown);
        assert_eq!(kinds.len(), owed, "r{concave}, r{front}: {kinds:?}");
        assert!(
            kinds.iter().all(|k| *k
                == WarningKind::Sampled {
                    owed: Owed::TraceContraction
                }),
            "r{concave}, r{front}: {kinds:?}"
        );
        let here = measure(b).unwrap_or_else(|e| panic!("r{concave}, r{front}: {e}"));
        for map in maps() {
            let there = round(
                &moved(&one, &map).unwrap(),
                chain.to_vec(),
                map.length(front),
            )
            .and_then(|b| measure(&b))
            .and_then(|m| agree(&here.mapped(&map), &m, map.rounding(&here), true));
            assert_eq!(there, Ok(()), "r{concave}, r{front} {}", map.name);
        }
    }
}
