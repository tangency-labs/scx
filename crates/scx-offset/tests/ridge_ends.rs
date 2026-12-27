// Written for solidcorex. Apache-2.0.
//! A round or a bevel whose foot ends on a crease of the part, deleted (PF9491).
//!
//! A log of radius 20 along x carries a block 20 wide, and beside the block's wall it is filled up
//! to the plane that touches it where the wall stands, at `(y, z) = (10, 10 sqrt 3)`. The wall's
//! foot and the fill's edge on the log are then one line, cut where the block ends. A round of the
//! block's upright edge there stops on the fill, and its foot leaves the line `r` before the
//! block's end: deleted, the corner slides along the line to the block's end. It used to stay, with
//! a new edge from it to the block's end on top of the fill's, and the next operation was refused.
//!
//! The same on a round crease: half a disc on the top of a cone frustum of its radius, whose wall
//! stands on the top's rim.
//!
//! The volumes are the hand sums, not the sharp body's.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{
    BlendAsk, BlendOptions, Size, SurfaceExtension, blend_with, delete_faces_past_later_round,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath::{asin, atan, tan};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, direct, offset_faces};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

const LOG: f64 = 20.0;
const HALF: f64 = 10.0;
const LONG: f64 = 100.0;
const TOP: f64 = 40.0;

const EACH: [(Proofs, bool); 3] = [
    (Proofs::Prove, false),
    (Proofs::Sample, false),
    // geometry promotion off: a net stays the net it is
    (Proofs::Prove, true),
];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn p(q: [f64; 3]) -> Point3 {
    Point3::new(q[0], q[1], q[2])
}

fn under<T>((proofs, bare): (Proofs, bool), f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new()
        .with_proofs(proofs)
        .with_geometry_promotion_disabled(bare);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    under(EACH[0], f)
}

fn block(at: [f64; 3], size: [f64; 3]) -> Brep {
    let (z, x) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
    let f = Frame::new(p(at), z, x).unwrap();
    with_cx(|cx| scx_make::block(&f, size.map(mm), cx).unwrap().body)
}

fn joined(a: &Brep, b: &Brep, how: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, how, cx).unwrap().body)
}

/// The height the wall stands at on the log.
fn foot() -> f64 {
    (LOG * LOG - HALF * HALF).sqrt()
}

/// The log, `on` longer than its block, filled up to the plane through the wall's foot that
/// touches it there, or one steeper by `tilt` degrees.
fn filled(on: f64, tilt: f64) -> Brep {
    let (x, y) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
    let f = Frame::new(p([0.0; 3]), x, y).unwrap();
    let z = foot();
    let q = Point2::new;
    let corners = [q(0.0, 0.0), q(HALF, z), q(0.0, z + HALF * slope(tilt))];
    let outline = (0..3)
        .map(|i| Segment::line(corners[i], corners[(i + 1) % 3]))
        .collect();
    let fill = with_cx(|cx| {
        let region = Region::new(outline, vec![], cx.doc.resolution()).unwrap();
        let span = scx_make::Span::new(mm(0.0), mm(LONG + on));
        scx_make::extrude(&region, &f, span, cx).unwrap().body
    });
    let log = with_cx(|cx| {
        scx_make::cylinder(&f, mm(LOG), mm(LONG + on), cx)
            .unwrap()
            .body
    });
    let b = block([0.0, -HALF, 0.0], [LONG, 2.0 * HALF, TOP]);
    joined(&joined(&log, &b, BooleanOp::Union), &fill, BooleanOp::Union)
}

fn slope(tilt: f64) -> f64 {
    tan(atan(HALF / foot()) + tilt * PI / 180.0)
}

/// The volume of [`filled`]: the log, the block over it, and past the block the fill's triangle
/// over the log's 30 degrees.
fn by_hand(on: f64, tilt: f64) -> f64 {
    long_by_hand(LONG, on, tilt)
}

/// [`by_hand`] with the block `long`.
fn long_by_hand(long: f64, on: f64, tilt: f64) -> f64 {
    let z = foot();
    let under = 2.0 * (HALF * z / 2.0 + LOG * LOG * (PI / 6.0) / 2.0);
    let over = HALF * (z + HALF * slope(tilt)) / 2.0 - LOG * LOG * (PI / 6.0) / 2.0;
    PI * LOG * LOG * (long + on) + long * (2.0 * HALF * TOP - under) + on * over
}

fn mass(b: &Brep) -> f64 {
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let accuracy = RelAccuracy::new(1e-11).unwrap();
    volume(b, accuracy, &mut scratch, &mut Budget::unlimited(), &stop)
        .unwrap()
        .value
}

/// How `b` misses a clean solid of volume `want`.
fn off(b: &Brep, want: f64) -> Option<String> {
    let report = with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
    if !(report.is_clean() && report.class == Class::Solid) {
        return Some(format!("{report:?}").chars().take(300).collect());
    }
    let v = mass(b);
    ((v - want).abs() > 1e-8 * want).then(|| format!("{v:.7}, not {want:.7}"))
}

fn at(b: &Brep, e: EdgeId, q: [f64; 3]) -> f64 {
    let Some(EdgeShape::Curve { curve, interval }) = b.edge(e).map(|e| e.shape().clone()) else {
        return f64::MAX;
    };
    (0..=64)
        .map(|i| interval.min() + interval.length() * f64::from(i) / 64.0)
        .map(|t| (curve.point(t) - p(q)).length())
        .fold(f64::MAX, f64::min)
}

fn edge_at(b: &Brep, q: [f64; 3]) -> EdgeId {
    b.edges()
        .map(scx_brep::Edge::id)
        .min_by(|x, y| at(b, *x, q).total_cmp(&at(b, *y, q)))
        .unwrap()
}

/// `b` with its edges at `picks` blended by `r`, and the faces that made.
fn blended(
    b: &Brep,
    picks: &[[f64; 3]],
    (section, r): (Section, f64),
    law: SurfaceExtension,
) -> (Brep, Vec<FaceId>) {
    let opts = BlendOptions {
        surface_extension: law,
        ..BlendOptions::default()
    };
    let ask = BlendAsk {
        edges: picks.iter().map(|&q| edge_at(b, q)).collect(),
        size: Size::Radius(mm(r)),
        section,
    };
    let made = with_cx(|cx| blend_with(b, &[ask], &opts, cx).unwrap().done.body);
    let new: Vec<FaceId> = made
        .faces()
        .map(scx_brep::Face::id)
        .filter(|f| b.face(*f).is_none())
        .collect();
    assert_eq!(new.len(), picks.len());
    (made, new)
}

/// The runs along x of the edges on the line at the wall's foot, `y` 10.
fn on_the_foot(b: &Brep) -> Vec<[i64; 2]> {
    let z = foot();
    let mut out: Vec<[i64; 2]> = b
        .edges()
        .filter_map(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return None;
            };
            let ends = [interval.min(), interval.max()].map(|t| curve.point(t));
            let on = |q: &Point3| (q.y - HALF).abs() < 1e-6 && (q.z - z).abs() < 1e-6;
            let [a, b] = ends.map(|q| (q.x * 1e3).round() as i64);
            (ends.iter().all(on) && a != b).then(|| [a.min(b), a.max(b)])
        })
        .collect();
    out.sort_unstable();
    out
}

/// Every mode, both delete calls: `faces` of `b` deleted give a clean body of `want`, with
/// `edges` edges.
fn deleted(what: &str, (b, faces): &(Brep, Vec<FaceId>), want: f64, edges: usize) -> Vec<String> {
    let mut missed = Vec::new();
    for mode in EACH {
        let by_direct = under(mode, |cx| {
            direct::delete_faces(b, faces, cx)
                .map(|x| x.body)
                .map_err(|e| format!("{e:?}"))
        });
        let by_local = under(mode, |cx| {
            delete_faces_past_later_round(b, faces, cx)
                .map(|x| x.body)
                .map_err(|e| format!("{e:?}"))
        });
        for made in [by_direct, by_local] {
            missed.extend(match made {
                Ok(a) if a.edges().count() != edges => {
                    Some(format!("{what} {mode:?}: {} edges", a.edges().count()))
                }
                Ok(a) => off(&a, want).map(|m| format!("{what} {mode:?}: {m}")),
                Err(e) => Some(format!("{what} {mode:?}: {e}")),
            });
        }
    }
    missed
}

/// The reported body: the two edges along the wall's foot are the sharp body's again, and what is
/// done next, away from the round, builds.
#[test]
fn the_edge_along_the_flat_is_used_once() {
    let sharp = filled(5.0, 0.0);
    let want = by_hand(5.0, 0.0);
    assert_eq!(off(&sharp, want), None);
    assert_eq!(on_the_foot(&sharp), [[0, 100_000], [100_000, 105_000]]);
    for law in [SurfaceExtension::Tangent, SurfaceExtension::Follow] {
        let (b, round) = blended(&sharp, &[[LONG, HALF, 30.0]], (Section::Circle, 5.0), law);
        assert_eq!(on_the_foot(&b), [[0, 95_000], [95_000, 105_000]]);
        let a = with_cx(|cx| direct::delete_faces(&b, &round, cx).unwrap().body);
        assert_eq!(on_the_foot(&a), [[0, 100_000], [100_000, 105_000]]);
        let cut = joined(
            &a,
            &block([20.0, -5.0, 30.0], [5.0, 5.0, 20.0]),
            BooleanOp::Subtract,
        );
        assert_eq!(off(&cut, want - 5.0 * 5.0 * (TOP - 30.0)), None);
        let over = joined(
            &a,
            &block([90.0, 5.0, 30.0], [15.0, 10.0, 5.0]),
            BooleanOp::Union,
        );
        assert_eq!(off(&over, want + (15.0 * 10.0 - 10.0 * 5.0) * 5.0), None);
    }
}

/// Rounds and bevels of every size, a short and a long run past the block, a crease in place of the
/// tangent, and the body as nets.
#[test]
fn a_blend_that_ends_on_the_flat_comes_off_whole() {
    let mut missed = Vec::new();
    let corner = [LONG, HALF, 30.0];
    let mut each = |what: String, sharp: &Brep, want: f64, how: (Section, f64)| {
        let b = blended(sharp, &[corner], how, SurfaceExtension::Tangent);
        missed.extend(deleted(&what, &b, want, sharp.edges().count()));
    };
    let sharp = filled(5.0, 0.0);
    for section in [Section::Circle, Section::Chord] {
        for r in [0.5, 3.0, 9.0] {
            let how = (section, r);
            each(format!("{section} {r}"), &sharp, by_hand(5.0, 0.0), how);
        }
    }
    for (on, tilt) in [(0.5, 0.0), (20.0, 0.0), (5.0, 0.01), (5.0, 1.0)] {
        let what = format!("{on} on, {tilt} steeper");
        let how = (Section::Circle, 5.0);
        each(what, &filled(on, tilt), by_hand(on, tilt), how);
    }
    let nets = scx_bodyq::nurbs_twin(&sharp, &[]).unwrap().body;
    each(
        "nets".into(),
        &nets,
        by_hand(5.0, 0.0),
        (Section::Circle, 5.0),
    );
    assert!(missed.is_empty(), "{missed:#?}");
}

/// The area under the log's top from its axis to `y`.
fn under_log(y: f64) -> f64 {
    f64::midpoint(y * (LOG * LOG - y * y).sqrt(), LOG * LOG * asin(y / LOG))
}

/// What a round of `r` takes off the block's upright edge with its wall at `y = w`: down to the
/// fill up to y 10, down to the log beyond, summed over the round's width.
fn taken(r: f64, w: f64) -> f64 {
    let n = 200_000_u32;
    let step = r / f64::from(n);
    let sum: f64 = (0..n)
        .map(|i| {
            let u = (f64::from(i) + 0.5) * step;
            let y = w - u;
            let floor = if y < HALF {
                foot() + (HALF - y) * slope(0.0)
            } else {
                (LOG * LOG - y * y).sqrt()
            };
            (r - (r * r - (r - u) * (r - u)).sqrt()) * (TOP - floor)
        })
        .sum();
    sum * step
}

/// The rounded block's end and its wall offset: both take the round off and put it back, so both
/// were refused over the doubled edge.
#[test]
fn a_face_beside_the_round_moves() {
    let sharp = filled(5.0, 0.0);
    let law = SurfaceExtension::Follow;
    let mut missed = Vec::new();
    for r in [3.0, 5.0] {
        let (b, _) = blended(&sharp, &[[LONG, HALF, 30.0]], (Section::Circle, r), law);
        let mut moves = Vec::new();
        for d in [-2.0, 2.0] {
            let want = long_by_hand(LONG + d, 5.0 - d, 0.0) - taken(r, HALF);
            moves.push(("end", [LONG, 0.0, 35.0], d, want));
        }
        let gained = LONG * (2.0 * TOP - under_log(HALF + 2.0) + under_log(HALF));
        let want = by_hand(5.0, 0.0) + gained - taken(r, HALF + 2.0);
        moves.push(("wall", [50.0, HALF, 35.0], 2.0, want));
        for (what, q, d, want) in moves {
            let f = face_at(&b, q);
            for mode in [EACH[0], EACH[1]] {
                let made = under(mode, |cx| {
                    offset_faces(&b, &[(f, mm(d))], Join::Extend, cx)
                        .map(|x| x.body)
                        .map_err(|e| format!("{e:?}"))
                });
                let miss = match made {
                    Ok(a) => off(&a, want),
                    Err(e) => Some(e),
                };
                missed.extend(miss.map(|m| format!("{what} {d}, r {r} {mode:?}: {m}")));
            }
        }
    }
    assert!(missed.is_empty(), "{missed:#?}");
}

/// The face through `q`.
fn face_at(b: &Brep, q: [f64; 3]) -> FaceId {
    let on = |f: &FaceId| {
        with_cx(|cx| {
            scx_bodyq::closest_to_point(b, &[*f], &[], p(q), &mut cx.budget(), cx.stop)
                .unwrap()
                .is_some_and(|n| n.distance.mm() < 1e-6)
        })
    };
    b.faces().map(scx_brep::Face::id).find(on).unwrap()
}

/// Half a disc of radius 10, its upright edges at `picks` blended, on a frustum with that top
/// whose seam is at `(sx, sy)`; and the blends' faces on the joined body.
fn half_disc([sx, sy]: [f64; 2], picks: &[[f64; 3]], how: (Section, f64)) -> (Brep, Vec<FaceId>) {
    let up = Vec3::new(0.0, 0.0, 1.0);
    let foot = with_cx(|cx| {
        let f = Frame::new(p([0.0, 0.0, -5.0]), up, Vec3::new(sx, sy, 0.0)).unwrap();
        scx_make::cone(&f, [15.0, 10.0].map(mm), mm(5.0), cx)
            .unwrap()
            .body
    });
    let disc = with_cx(|cx| {
        let f = Frame::new(p([0.0, 0.0, -2.0]), up, Vec3::new(1.0, 0.0, 0.0)).unwrap();
        scx_make::cylinder(&f, mm(10.0), mm(12.0), cx).unwrap().body
    });
    let half = block([-20.0, 0.0, -2.0], [40.0, 20.0, 12.0]);
    let half = joined(&disc, &half, BooleanOp::Intersect);
    let (b, faces) = blended(&half, picks, how, SurfaceExtension::Tangent);
    let at: Vec<Point3> = faces
        .iter()
        .map(|f| b.face(*f).unwrap().inner_point().unwrap())
        .collect();
    let b = joined(&foot, &b, BooleanOp::Union);
    let faces = at.iter().map(|q| face_at(&b, [q.x, q.y, 5.0])).collect();
    (b, faces)
}

/// The rim's two pieces are one circle: the corner slides round it, on nets too. Where the cone's
/// seam meets the rim at the sharp corner itself, the piece past the corner would go whole: that
/// is refused, where it came back with two corners in one place.
#[test]
fn a_corner_slides_round_a_circle() {
    let want = PI * 5.0 / 3.0 * (225.0 + 150.0 + 100.0) + 0.5 * PI * 100.0 * 10.0;
    let ends = [[10.0, 0.0, 5.0], [-10.0, 0.0, 5.0]];
    let mut missed = Vec::new();
    for how in [
        (Section::Circle, 1.0),
        (Section::Circle, 3.0),
        (Section::Chord, 1.0),
    ] {
        for n in [1, 2] {
            let what = format!("{} {}, {n} ends", how.0, how.1);
            let (b, faces) = half_disc([0.6, -0.8], &ends[..n], how);
            let nets = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
            missed.extend(deleted(&what, &(b, faces.clone()), want, 10));
            missed.extend(deleted(&format!("{what}, nets"), &(nets, faces), want, 10));
        }
    }
    assert!(missed.is_empty(), "{missed:#?}");
    let (b, faces) = half_disc([1.0, 0.0], &ends[..1], (Section::Circle, 1.0));
    let made = with_cx(|cx| direct::delete_faces(&b, &faces, cx).map(|x| x.body));
    let said = format!("{:?}", made.unwrap_err());
    assert!(said.contains("GapDoesNotClose"), "{said}");
}

/// How far apart the closed corner's two edges may lie and still be one curve.
const APART: f64 = 2e-5;

/// The outline `at`, each side a line but the one after corner `arc.0`, a clockwise arc about
/// `arc.1`, drawn on `f` and extruded over `span`.
fn prism(f: &Frame, at: &[[f64; 2]], arc: Option<(usize, [f64; 2])>, span: [f64; 2]) -> Brep {
    let q = |a: [f64; 2]| Point2::new(a[0], a[1]);
    let outline = (0..at.len())
        .map(|i| {
            let (a, b) = (q(at[i]), q(at[(i + 1) % at.len()]));
            match arc {
                Some((n, about)) if n == i => Segment::arc(q(about), a, b, Sense::Reversed),
                _ => Segment::line(a, b),
            }
        })
        .collect();
    with_cx(|cx| {
        let region = Region::new(outline, vec![], cx.doc.resolution()).unwrap();
        let span = scx_make::Span::new(mm(span[0]), mm(span[1]));
        scx_make::extrude(&region, f, span, cx).unwrap().body
    })
}

/// The radius whose arc leaves a chord of 5 by `sag`.
fn bow(sag: f64) -> f64 {
    (2.5 * 2.5 + sag * sag) / (2.0 * sag)
}

/// How the block's wall runs: along `y = 10` turned by a slope about the corner at `x = 95`, or an
/// arc through the crease at 95 and at 100 that leaves it by a sag between them.
#[derive(Clone, Copy, Debug)]
enum Wall {
    Turned(f64),
    Bowed(f64),
}

impl Wall {
    /// The wall's `y` past 10 at `x`.
    fn past(self, x: f64) -> f64 {
        match self {
            Self::Turned(k) => (95.0 - x) * k,
            Self::Bowed(sag) => {
                let (r, d) = (bow(sag), x - 97.5);
                (d * d - 2.5 * 2.5) / ((r * r - 2.5 * 2.5).sqrt() + (r * r - d * d).sqrt())
            }
        }
    }

    /// What the block gains over the one with its wall at 10: the sum over its 100 (Simpson) of
    /// `over` the wall's way from there.
    fn gained(self, over: impl Fn(f64) -> f64) -> f64 {
        let h = 0.5;
        let at = |x: f64| over(self.past(x));
        (0..100_u32)
            .map(f64::from)
            .map(|x| h / 3.0 * (at(x) + 4.0 * at(x + h) + at(x + 1.0)))
            .sum()
    }

    /// `under` with a block 100 long on it from `y = low`, its wall this one and its upright edge
    /// cut off from `(95, 10)` to `(100, 5)`, or not.
    fn on(self, under: &Brep, low: f64, cut: bool) -> Brep {
        let (z, x) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
        let f = Frame::new(p([0.0; 3]), z, x).unwrap();
        let end = if cut { 95.0 } else { 100.0 };
        let mut at = vec![[0.0, low], [100.0, low]];
        if cut {
            at.push([100.0, 5.0]);
        }
        at.push([end, 10.0 + self.past(end)]);
        at.push([0.0, 10.0 + self.past(0.0)]);
        let arc = match self {
            Self::Turned(_) => None,
            Self::Bowed(sag) => {
                let r = bow(sag);
                Some((at.len() - 2, [97.5, 10.0 + (r * r - 2.5 * 2.5).sqrt()]))
            }
        };
        joined(under, &prism(&f, &at, arc, [-2.0, TOP]), BooleanOp::Union)
    }
}

/// A corner whose two edges leave it as good as opposite but part before the block's end is a
/// corner: it stays, with an edge of its own to the block's end, as the body drawn sharp has it. It
/// slid wherever the two agreed a tenth of the way, and the deletion was refused.
///
/// On a prism with a crease and on the filled log, exact and as nets.
#[test]
fn a_corner_whose_edges_part_before_the_end_stays() {
    let (x, y) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
    let f = Frame::new(p([0.0; 3]), x, y).unwrap();
    let crease = [
        [0.0, -5.0],
        [20.0, -5.0],
        [20.0, 0.0],
        [10.0, 0.0],
        [0.0, 10.0],
    ];
    let ramp = prism(&f, &crease, None, [0.0, 105.0]);
    let log = with_cx(|cx| scx_make::cylinder(&f, mm(LOG), mm(105.0), cx).unwrap().body);
    let z = foot();
    let fill = [[0.0, 0.0], [HALF, z], [0.0, z + HALF * slope(0.0)]];
    let log = joined(
        &log,
        &prism(&f, &fill, None, [0.0, 105.0]),
        BooleanOp::Union,
    );
    // each foot: the block's low side, the volume with the wall on the crease, and the room under
    // the block's top between the crease and a wall `w` past it
    let over_ramp: fn(f64) -> f64 = |w| TOP * w;
    let over_log: fn(f64) -> f64 = |w| TOP * w - (under_log(HALF + w) - under_log(HALF));
    let feet = [
        ("ramp", ramp, 0.0, 50_750.0, over_ramp),
        ("log", log, -HALF, by_hand(5.0, 0.0), over_log),
    ];
    let walls = [0.0, 1e-6, 5e-6, 9e-6, 19e-6, 21e-6]
        .map(Wall::Turned)
        .into_iter()
        .chain([Wall::Bowed(3e-5)]);
    let mut missed = Vec::new();
    for wall in walls {
        for (name, under, low, flat, room) in &feet {
            let what = format!("{name} {wall:?}");
            let b = wall.on(under, *low, true);
            let bevel = face_at(&b, [97.5, 7.5, 30.0]);
            let want = flat + wall.gained(room);
            // the edges of the body drawn sharp; within the tolerance, those on the crease itself
            let far = (950..=1000)
                .map(|i| wall.past(f64::from(i) / 10.0).abs())
                .fold(0.0, f64::max);
            let drawn = if far > APART { wall } else { Wall::Turned(0.0) };
            let mut edges = drawn.on(under, *low, false).edges().count();
            if matches!(wall, Wall::Bowed(_)) {
                // Drawn sharp, the block's end cuts the crease, which it meets within the
                // tolerance; the corner that stays leaves the crease whole.
                edges -= 1;
            }
            let nets = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
            missed.extend(deleted(&what, &(b, vec![bevel]), want, edges));
            // refused as nets on the log, as it was
            if !(matches!(wall, Wall::Bowed(_)) && *name == "log") {
                let what = format!("{what}, nets");
                missed.extend(deleted(&what, &(nets, vec![bevel]), want, edges));
            }
        }
    }
    assert!(missed.is_empty(), "{missed:#?}");
}

/// The block's top falls toward its far end and would meet the crease 50 past that, as it would the
/// ramp: the block's top and the ramp are not the pair to close the gap for that, so far from it.
/// As nets the deletion is refused, `MeetsOtherFaces`, slide or no slide.
#[test]
fn a_top_that_meets_the_crease_past_its_far_end_is_not_in_the_way() {
    let o = p([0.0; 3]);
    let (x, y) = (Vec3::new(1.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0));
    let (along, across) = (Frame::new(o, x, y).unwrap(), Frame::new(o, y, x).unwrap());
    let up = Frame::new(o, Vec3::new(0.0, 0.0, 1.0), x).unwrap();
    let ramp = [
        [0.0, -5.0],
        [20.0, -5.0],
        [20.0, 0.0],
        [10.0, 0.0],
        [0.0, 10.0],
    ];
    let ramp = prism(&along, &ramp, None, [0.0, 105.0]);
    // the side seen along y, z down: the top from (0, 40 / 3) to (100, 40)
    let side = [[0.0, -TOP / 3.0], [LONG, -TOP], [LONG, 2.0], [0.0, 2.0]];
    let whole = prism(&across, &side, None, [0.0, HALF]);
    let corner = [[94.0, 11.0], [101.0, 4.0], [110.0, 4.0], [110.0, 11.0]];
    let cut = joined(
        &whole,
        &prism(&up, &corner, None, [-5.0, 50.0]),
        BooleanOp::Subtract,
    );
    let sharp = joined(&ramp, &whole, BooleanOp::Union);
    let b = joined(&ramp, &cut, BooleanOp::Union);
    // the ramp's section 150 over 105; on it 10 of the top's 80 / 3 on average, less the ramp's 50
    let want = 150.0 * 105.0 + LONG * (HALF * 2.0 * TOP / 3.0 - 50.0);
    assert_eq!(off(&sharp, want), None);
    let edges = sharp.edges().count();
    let bevel = vec![face_at(&b, [97.5, 7.5, 20.0])];
    let missed = deleted("exact", &(b, bevel), want, edges);
    assert!(missed.is_empty(), "{missed:#?}");
}

/// A skew prism with one long edge rounded and the round's end bevelled: the bevel leaves a small
/// triangle on each side. Deleted alone, it would close where the end and the round meet, at the
/// triangles' far corners, which takes the triangles away with nothing said of them. The triangles run on
/// along the round meet too, 15.7 from the bevel of 0.04, and that body came back, 0.64 short. The
/// triangles are the bevel's own ends (row `PF9234`): taken with it, the end and the round meet where
/// they did before the bevel, and the rounded prism comes back. As nets nothing
/// proves that the end and the round cover them (row `PF9761`): one stays, and the refusal names it.
#[test]
fn a_bevel_across_a_round_s_end_does_not_close_along_the_round() {
    let (z, x) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
    let f = Frame::new(p([0.0; 3]), z, x).unwrap();
    let base = [
        [-11.5, -12.0],
        [11.5, -12.0],
        [11.5, 12.0],
        [-11.758_75, 12.27],
    ];
    let b = prism(&f, &base, None, [-9.0, 9.0]);
    let law = SurfaceExtension::Tangent;
    let side = [-11.629_375, 0.135, -9.0];
    let (rounded, _) = blended(&b, &[side], (Section::Circle, 0.35), law);
    let round = rounded
        .faces()
        .find(|f| b.face(f.id()).is_none())
        .unwrap()
        .id();
    let end = rounded
        .edges()
        .filter(|e| e.fins().any(|f| f.face == round))
        .max_by(|a, b| {
            let y = |e: &scx_brep::Edge<'_>| e.start().point().y + e.end().point().y;
            y(a).total_cmp(&y(b))
        })
        .unwrap()
        .id();
    let ask = BlendAsk {
        edges: vec![end],
        size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(0.04))),
        section: Section::Chord,
    };
    let opts = BlendOptions::default();
    let b = with_cx(|cx| blend_with(&rounded, &[ask], &opts, cx).unwrap().done.body);
    let strips: Vec<FaceId> = b
        .faces()
        .filter(|f| rounded.face(f.id()).is_none() && f.uses().count() > 3)
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(strips.len(), 1);
    let ends: Vec<FaceId> = b
        .faces()
        .filter(|f| rounded.face(f.id()).is_none() && f.uses().count() == 3)
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(ends.len(), 2);
    let nets = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
    let want = mass(&rounded);
    for (b, net) in [(&b, false), (&nets, true)] {
        for mode in EACH {
            let direct = under(mode, |cx| {
                direct::delete_faces(b, &strips, cx).map_err(|e| format!("{e:?}"))
            });
            let local = under(mode, |cx| {
                delete_faces_past_later_round(b, &strips, cx).map_err(|e| format!("{e:?}"))
            });
            for made in [direct, local] {
                match made {
                    Err(e) => {
                        let named = |f: &FaceId| {
                            let by = strips[0];
                            let why = scx_local::DeleteUnsupported::BevelEndStays { face: *f, by };
                            e.contains(&format!("{why:?}"))
                        };
                        assert!(net && ends.iter().any(named), "{mode:?}: {e}");
                    }
                    Ok(made) => {
                        assert!(!net, "{mode:?}");
                        let has = mass(&made.body);
                        assert!((has - want).abs() < 1e-7, "{mode:?}: {has} for {want}");
                        assert_eq!(made.body.faces().count(), rounded.faces().count());
                        assert_eq!(made.body.edges().count(), rounded.edges().count());
                        let said = made.report.warnings.iter().filter(|w| {
                            matches!(w.kind, WarningKind::EndWentWithBlend { blend } if strips.contains(&blend))
                        });
                        assert_eq!(said.count(), 2, "{mode:?}");
                    }
                }
            }
        }
    }
}
