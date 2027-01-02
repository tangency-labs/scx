// Written for solidcorex. Apache-2.0.
//! An open chain with a peak, swept round a corner beside an arc (issue 4008): the two runs' cuts
//! on the corner's plane cross there, and the faces that fill the gap between them end where they
//! do. The areas are worked out by hand from where a line and an arc carry a point to the plane.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_2, SQRT_2, TAU};

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, FaceId, VertexId};
use scx_check::Scope;
use scx_make::{
    Made, MakeError, Path, PathFrame, Piece, Shape, SweepFaces, Unsupported, sweep_open,
};
use scx_mass::{RelAccuracy, face_area};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::{Polycurve, Segment};

/// From 3 to 5 to 7 left of the path, the middle 2 lower.
const PEAK: [[f64; 2]; 3] = [[3.0, 0.0], [5.0, -2.0], [7.0, 0.0]];

fn p3(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

/// The corner at `(0, 30, 0)`: along `y` into it, 90 degrees to the left, and out along `-x`. What
/// stands `u` left of the path there reaches the corner's plane `carried(u, piece)` from the corner.
#[derive(Clone, Copy)]
enum Beside {
    Line,
    /// A quarter of a circle of this radius, bending to the right.
    Arc(f64),
}

/// A line carries `u` to `(-u, 30 - u)`. An arc's circle of radius `r + u` about `(0, 30 + r)`, the one
/// leaving, meets the plane `y = 30 + x` where `2 x^2 - 2 r x = 2 r u + u^2`.
fn carried(u: f64, by: Beside) -> f64 {
    match by {
        Beside::Line => SQRT_2 * u,
        Beside::Arc(r) => SQRT_2 * ((0.25 * r * r + r * u + 0.5 * u * u).sqrt() - 0.5 * r),
    }
}

/// The path into and out of the corner, and the plane at its start: `x` to the path's left, `y` up.
fn path(into: Beside, out: Beside) -> (Vec<Piece>, Frame) {
    let corner = p3(0.0, 30.0, 0.0);
    let (first, start) = match into {
        Beside::Line => (
            Piece::Line {
                from: Point3::ORIGIN,
                to: corner,
            },
            Frame::new(Point3::ORIGIN, Vec3::Y, -Vec3::X),
        ),
        Beside::Arc(r) => {
            let start = p3(r, 30.0 - r, 0.0);
            (
                Piece::Arc {
                    centre: p3(r, 30.0, 0.0),
                    axis: -UnitVec3::Z,
                    start,
                    angle: FRAC_PI_2,
                },
                Frame::new(start, -Vec3::X, -Vec3::Y),
            )
        }
    };
    let last = match out {
        Beside::Line => Piece::Line {
            from: corner,
            to: p3(-30.0, 30.0, 0.0),
        },
        Beside::Arc(r) => Piece::Arc {
            centre: p3(0.0, 30.0 + r, 0.0),
            axis: -UnitVec3::Z,
            start: corner,
            angle: FRAC_PI_2,
        },
    };
    (vec![first, last], start.unwrap())
}

fn chain(points: &[[f64; 2]]) -> Polycurve {
    let at = |p: &[f64; 2]| Point2::new(p[0], p[1]);
    let lines = points
        .windows(2)
        .map(|w| Segment::line(at(&w[0]), at(&w[1])))
        .collect();
    Polycurve::new(lines, Document::default().resolution()).unwrap()
}

fn swept(
    points: &[[f64; 2]],
    (pieces, plane): (Vec<Piece>, Frame),
) -> Result<Made<SweepFaces>, MakeError> {
    let doc = Document::default();
    sweep_open(
        &chain(points),
        &plane,
        &Path::new(&pieces, doc.resolution()).unwrap(),
        &PathFrame::Shaped(Shape::PLAIN),
        &mut PlainCx::new().cx(&doc),
    )
}

/// What the two cuts enclose: at each height, the lengths the loop along the one and back along the
/// other goes round, whichever way. It goes round what lies between two crossing cuts' peaks twice,
/// once each way, which is not at all.
fn between(points: &[[f64; 2]], into: Beside, out: Beside) -> f64 {
    const STEPS: u32 = 4000;
    let mut levels: Vec<f64> = points.iter().map(|p| p[1]).collect();
    levels.sort_by(f64::total_cmp);
    levels.dedup();
    let mut sum = 0.0;
    for band in levels.windows(2) {
        let step = (band[1] - band[0]) / f64::from(STEPS);
        for k in 0..STEPS {
            let height = band[0] + step * (f64::from(k) + 0.5);
            let mut met = Vec::new();
            for w in points.windows(2) {
                let (p, q) = (w[0], w[1]);
                if (p[1] - height) * (q[1] - height) < 0.0 {
                    let u = p[0] + (q[0] - p[0]) * (height - p[1]) / (q[1] - p[1]);
                    let up = if q[1] > p[1] { 1 } else { -1 };
                    met.push((carried(u, into), up));
                    met.push((carried(u, out), -up));
                }
            }
            met.sort_by(|a, b| a.0.total_cmp(&b.0));
            let mut round = 0;
            for w in met.windows(2) {
                round += w[0].1;
                sum += step * (w[1].0 - w[0].0) * f64::from(i32::abs(round));
            }
        }
    }
    sum
}

#[track_caller]
fn sound(body: &Brep) {
    let doc = Document::default();
    let found = scx_check::check(body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert!(found.is_clean(), "{found:?}");
    assert!(body.noted().is_empty(), "{:?}", body.noted());
}

/// The sheet is sound, owes nothing, and its faces on the corner's plane are `faces` with the area of
/// what the cuts enclose.
#[track_caller]
fn filled(points: &[[f64; 2]], into: Beside, out: Beside, faces: usize) -> (Brep, Vec<FaceId>) {
    let made = swept(points, path(into, out)).unwrap();
    sound(&made.body);
    let mitre = made.faces.corners[0].mitre.clone();
    assert_eq!(mitre.len(), faces);
    let area = |f: &FaceId| {
        face_area(
            made.body.face(*f).unwrap(),
            RelAccuracy::new(1e-9).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value
    };
    let (got, want) = (
        mitre.iter().map(area).sum::<f64>(),
        between(points, into, out),
    );
    assert!((got - want).abs() < 1e-5, "{got} for {want}");
    (made.body, mitre)
}

const ARC: Beside = Beside::Arc(20.0);

/// Round `at`, where two cuts cross, the faces go once: a wall, a face of the gap, the other run's wall, the
/// other face, and back to the first, each joined to the next by an edge.
fn joined_round(body: &Brep, at: VertexId, mitre: &[FaceId]) {
    let beside: Vec<[FaceId; 2]> = (body.edges())
        .filter(|e| [e.start().id(), e.end().id()].contains(&at))
        .map(|e| {
            let faces: Vec<_> = e.uses().map(|u| u.face().id()).collect();
            <[FaceId; 2]>::try_from(faces).unwrap()
        })
        .collect();
    assert_eq!(beside.len(), 4);
    let mut left = beside[1..].to_vec();
    let (first, mut now) = (beside[0][0], beside[0][1]);
    let mut round = vec![first];
    while now != first {
        round.push(now);
        let next = left.iter().position(|e| e.contains(&now)).unwrap();
        let [f, g] = left.swap_remove(next);
        now = if f == now { g } else { f };
    }
    assert!(left.is_empty());
    let of_gap: Vec<bool> = round.iter().map(|f| mitre.contains(f)).collect();
    assert_eq!(of_gap.len(), 4);
    assert!(of_gap.windows(2).all(|w| w[0] != w[1]), "{of_gap:?}");
}

/// The issue's path and the same the other way round: the two faces share the point where the cuts
/// cross and nothing else, and every other edge of theirs has a wall on its other side but for
/// the two at the chain's ends.
#[test]
fn a_peak_swept_round_a_corner_beside_an_arc_is_filled_up_to_where_the_cuts_cross() {
    for (into, out) in [(Beside::Line, ARC), (ARC, Beside::Line)] {
        let (body, mitre) = filled(&PEAK, into, out, 2);
        let ends = |f: FaceId| {
            let uses = body.face(f).unwrap().uses().collect::<Vec<_>>();
            uses.iter().map(|u| u.start().id()).collect::<Vec<_>>()
        };
        let first = ends(mitre[0]);
        let shared: Vec<_> = (ends(mitre[1]).into_iter())
            .filter(|v| first.contains(v))
            .collect();
        assert_eq!(shared.len(), 1);
        // there the line's cut, still going down, meets the arc's on its way up
        let at = body.vertex(shared[0]).unwrap().point();
        let away = at.distance(p3(0.0, 30.0, at.z));
        assert!(
            (carried(3.0 - at.z, Beside::Line) - away).abs() < 1e-5,
            "{at:?}"
        );
        assert!((carried(7.0 + at.z, ARC) - away).abs() < 1e-5, "{at:?}");
        joined_round(&body, shared[0], &mitre);
        let free = |f: &FaceId| {
            let uses = body.face(*f).unwrap().uses();
            uses.filter(|u| u.edge().uses().len() == 1).count()
        };
        assert_eq!(mitre.iter().map(free).collect::<Vec<_>>(), [1, 1]);
    }
}

#[test]
fn a_peak_swept_round_a_corner_beside_an_arc_turned_over_is_the_same() {
    let over = PEAK.map(|[u, h]| [u, -h]);
    for (into, out) in [(Beside::Line, ARC), (ARC, Beside::Line)] {
        filled(&over, into, out, 2);
    }
}

#[test]
fn a_peak_swept_round_a_corner_between_two_arcs_is_filled_up_to_where_the_cuts_cross() {
    for (into, out) in [(Beside::Arc(35.0), ARC), (ARC, Beside::Arc(35.0))] {
        filled(&PEAK, into, out, 2);
    }
}

/// The face in the middle runs from crossing to crossing.
#[test]
fn two_peaks_swept_round_a_corner_beside_an_arc_cross_twice() {
    let two = [[3.0, 0.0], [5.0, -2.0], [7.0, 0.0], [9.0, -2.0]];
    for (into, out) in [(Beside::Line, ARC), (ARC, Beside::Line)] {
        filled(&two, into, out, 3);
    }
}

/// A chain without a peak keeps the straight edge between its two faces at the bend.
#[test]
fn a_bend_swept_round_a_corner_beside_an_arc_is_filled_as_before() {
    let bend = [[3.0, 0.0], [5.0, -2.0], [7.0, -3.0]];
    for (into, out) in [(Beside::Line, ARC), (ARC, Beside::Line)] {
        let (body, mitre) = filled(&bend, into, out, 2);
        let edges = |f: FaceId| {
            let uses = body.face(f).unwrap().uses();
            uses.map(|u| u.edge().id()).collect::<Vec<_>>()
        };
        let first = edges(mitre[0]);
        assert_eq!(
            edges(mitre[1]).iter().filter(|e| first.contains(e)).count(),
            1
        );
    }
}

/// A closed chain beside the path: its two cuts cross at the lowest and at the highest point, and the
/// gap is a crescent on either side, in two faces each.
#[test]
fn a_closed_chain_swept_round_a_corner_beside_an_arc_crosses_at_both_its_peaks() {
    let tube = [[3.0, 0.0], [5.0, -2.0], [7.0, 0.0], [5.0, 2.0], [3.0, 0.0]];
    for (into, out) in [(Beside::Line, ARC), (ARC, Beside::Line)] {
        filled(&tube, into, out, 4);
    }
}

/// A finely drawn circle, 3 round 6 from the path, its legs shorter than the arc carries them: at its top and
/// at its bottom the cuts cross several legs away from where they pass each other, and only the
/// crossings there and the vertices both cuts pass between them part the gap.
#[test]
fn a_ring_of_short_legs_swept_round_a_corner_beside_an_arc_crosses_at_its_top_and_bottom() {
    let n = 120_u32;
    let at = |k: u32| {
        let turn = TAU * f64::from(k % n) / f64::from(n) + 0.3;
        [6.0 + 3.0 * fmath::cos(turn), 3.0 * fmath::sin(turn)]
    };
    let ring: Vec<[f64; 2]> = (0..=n).map(at).collect();
    for (into, out) in [(Beside::Line, ARC), (ARC, Beside::Line)] {
        // at either crossing one cut is four legs ahead of the other (it crosses 26.26 legs from the start
        // and the other 22.29, then 82.29 and 86.26): those eight vertices part no faces, the 112 others do,
        // and so do the two crossings
        filled(&ring, into, out, 114);
    }
}

/// So near to the path that the gap is some hundred-thousandths of a millimetre wide, a crossing isn't told from
/// the vertex beside it, and no faces from crossing to crossing fill the gap. No overlap is found
/// either: the faces are made as without a crossing, and the body says that it isn't decided.
#[test]
fn a_gap_too_narrow_to_tell_its_crossings_is_filled_and_owes_it() {
    let thin = [
        [0.02, 2.0],
        [0.06, -2.0],
        [0.09, -0.6],
        [0.024, 2.2],
        [0.02, 2.0],
    ];
    for (into, out) in [
        (Beside::Line, ARC),
        (ARC, Beside::Line),
        (Beside::Arc(35.0), ARC),
    ] {
        let made = swept(&thin, path(into, out)).unwrap();
        let owed = Owed::CrossingUndecided;
        assert!(made.body.noted().contains(&Basis::Sampled { owed }));
    }
}

/// At 5 from the path the arc carries a point 0.598 nearer than the line does. A chain narrower than that is
/// carried past all of its own width: its cuts lie beside each other and never cross, and faces between them
/// would lie over each other. That is refused by name; a wider one is built.
#[test]
fn a_chain_carried_past_its_own_width_is_refused_by_name() {
    let peak = |w: f64| vec![[5.0 - w, 0.0], [5.0, -2.0], [5.0 + w, 0.0]];
    let uneven = |w: f64| vec![[5.0 - w, 0.1], [5.0, -2.0], [5.0 + w, 0.0]];
    // its last leg alone is that narrow: the cuts cross, and the last face would lie over itself
    let hook = |w: f64| vec![[3.0, 1.0], [4.5, -2.0], [5.0, 1.0], [5.0 + w, 0.2]];
    let tube = |w: f64| [peak(w), vec![[5.0, 2.0], [5.0 - w, 0.0]]].concat();
    for (into, out) in [(Beside::Line, ARC), (ARC, Beside::Line)] {
        for (narrow, wide, faces) in [
            (peak(0.1), peak(0.4), 2),
            (uneven(0.1), uneven(0.4), 2),
            (hook(0.1), hook(1.5), 3),
            (tube(0.1), tube(0.4), 4),
        ] {
            let made = swept(&narrow, path(into, out)).map(|_| ());
            assert!(
                matches!(
                    made,
                    Err(MakeError::Unsupported(Unsupported::CornerOnArc { .. }))
                ),
                "{narrow:?}: {made:?}"
            );
            filled(&wide, into, out, faces);
        }
    }
}

/// Five legs on a leaning plane, whose cuts on the arc's side are splines that end where their edges do. A
/// piece past a crossing ends there too, not a rounding further on.
#[test]
fn a_cut_split_at_a_crossing_keeps_to_its_curve() {
    let points = [
        [-4.237605761012372, 1.754929000351984],
        [-3.738153496263659, -2.397903524045089],
        [-3.2470454013744514, -2.2795386314579096],
        [-2.770649821925499, -1.214453836497067],
        [-2.7302858769649685, -2.325106571506038],
        [-2.5352102950838273, 0.7202412081041802],
    ];
    let end = p3(30.0, 0.0, 0.0);
    let pieces = vec![
        Piece::Line {
            from: Point3::ORIGIN,
            to: end,
        },
        {
            // 1.3977 to the right at the corner, then 1.5141 round to the right
            let (sin, cos) = fmath::sin_cos(-1.3976653988717243);
            Piece::Arc {
                centre: end + Vec3::new(sin, -cos, 0.0) * 36.34460676239707,
                axis: -UnitVec3::Z,
                start: end,
                angle: 1.5140886196055932,
            }
        },
    ];
    let (sin, cos) = fmath::sin_cos(-0.4158040596268854);
    let (x, y) = (Vec3::new(cos, sin, 0.0), Vec3::new(-sin, cos, 0.0));
    let plane = Frame::new(Point3::ORIGIN, x, y).unwrap();
    let made = swept(&points, (pieces, plane)).unwrap();
    sound(&made.body);
    assert_eq!(made.faces.corners[0].mitre.len(), 5);
}

/// On a plane that leans further to the path than the corner's own, 45 degrees, the chain reaches the
/// corner's plane short of the corner on the one run and past it on the other. Both runs reach one point where
/// the chain passes under the path, in the middle of a segment, and the cuts cross there: the gap is
/// filled in two faces that share it, not in one pinched there.
#[test]
fn a_chain_that_passes_under_the_path_on_a_leaning_plane_is_filled_on_both_sides() {
    for under in [[[-2.6, -1.7], [1.6, -2.4]], [[-4.0, -1.7], [3.0, -2.4]]] {
        for (into, out) in [(ARC, Beside::Arc(35.0)), (Beside::Arc(35.0), ARC)] {
            for lean in [0.9, -0.9] {
                let (pieces, plane) = path(into, out);
                let (x, y) = (Vec3::from(plane.x()), Vec3::from(plane.y()));
                let x = x * fmath::cos(lean) + y.cross(x) * fmath::sin(lean);
                let plane = Frame::new(plane.origin(), x.cross(y), x).unwrap();
                let made = swept(&under, (pieces, plane)).unwrap();
                sound(&made.body);
                let mitre = &made.faces.corners[0].mitre;
                assert_eq!(mitre.len(), 2, "{under:?} {lean}");
                let at = |f: &FaceId| {
                    let uses = made.body.face(*f).unwrap().uses();
                    uses.map(|u| u.start().id()).collect::<Vec<_>>()
                };
                let (one, other) = (at(&mitre[0]), at(&mitre[1]));
                let shared: Vec<_> = one.iter().filter(|v| other.contains(v)).collect();
                assert_eq!(shared.len(), 1);
                // under the corner, as deep as the chain is where it passes the path
                let [[u, low], [v, lower]] = under;
                let depth = low - u * (lower - low) / (v - u);
                let p = made.body.vertex(*shared[0]).unwrap().point();
                assert!(p.distance(p3(0.0, 30.0, depth)) < 1e-5, "{p:?}");
            }
        }
    }
}
