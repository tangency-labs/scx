// Written for solidcorex. Apache-2.0.
//! A sheet that bridges two closed rims, offset (row PF7493): one B-spline face, a cubic
//! through 41 stations round each rim, straight up between them. The lower rim is the
//! imported kind, two half circles of radius 8 whose axes stand 1e-6 apart, so the arcs end
//! 1e-6 apart at the seam the stations start and end at; the upper is one circle. The face is
//! the cylinder between the rims to that gap, so its offset by `d` has the area
//! `2 pi (8 + d) 10`, to the corner the cubic makes at its seam.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use core::f64::consts::{PI, TAU};
use std::sync::Arc;

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, Use};
use scx_check::{Class, Finding, Findings, Scope};
use scx_mass::{RelAccuracy, area};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Recorded};
use scx_num::fmath::{cos, sin};
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_nurbs::fit::{End, interpolate};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_offset::{OffsetSheetsError, offset_sheets};
use scx_surface::{Flaw, Surface, crossings_beside, procedural_health};

const STATIONS: usize = 41;
const R: f64 = 8.0;
const HEIGHT: f64 = 10.0;
/// How far apart the lower rim's half circles end.
const GAP: f64 = 1e-6;

/// The point of the lower rim's half circles at the angle `a` in `[0, 2 pi]`: the second
/// half's centre `gap` along x.
fn lower(a: f64, gap: f64) -> [f64; 2] {
    let c = if a < PI { 0.0 } else { gap };
    [c + R * cos(a), R * sin(a)]
}

/// The bridge between the rims, its first and last station at `seam`.
fn bridge(gap: f64, seam: [f64; 2]) -> Brep {
    let n = STATIONS - 1;
    let t: Vec<f64> = (0..STATIONS).map(|i| i as f64 / n as f64).collect();
    let mut rows = Vec::new();
    let mut knots = None;
    for j in 0..4 {
        let h = f64::from(j) / 3.0;
        // the cross-section leaves both rims straight up: two control points on each
        let low = if j < 2 { 1.0 } else { 0.0 };
        let data: Vec<[f64; 3]> = t
            .iter()
            .enumerate()
            .map(|(i, t)| {
                let top = [R * cos(TAU * t), R * sin(TAU * t)];
                let foot = if i == 0 || i == n {
                    seam
                } else {
                    lower(TAU * t, gap)
                };
                let top = if i == n { [R, 0.0] } else { top };
                let at = |k: usize| low * foot[k] + (1.0 - low) * top[k];
                [at(0), at(1), 10.0 + HEIGHT * h]
            })
            .collect();
        let c = interpolate(&data, &t, 3, &End::Point, &End::Point).unwrap();
        knots.get_or_insert_with(|| c.knot_vector().clone());
        rows.push(c.points().to_vec());
    }
    let net = (0..STATIONS)
        .flat_map(|i| rows.iter().map(move |r| r[i]))
        .collect();
    let across = KnotVector::new(3, [vec![0.0; 4], vec![1.0; 4]].concat()).unwrap();
    let s = NurbsSurface::new(
        knots.unwrap(),
        across,
        Net::new(STATIONS, 4, net).unwrap(),
        None,
    )
    .unwrap();
    let doc = Document::default();
    scx_make::nurbs_sheet(s, None, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

fn area_of(b: &Brep) -> f64 {
    let (mut s, mut u) = (Scratch::new(), Budget::unlimited());
    let acc = RelAccuracy::new(1e-7).unwrap();
    area(b, acc, &mut s, &mut u, &Stop::new()).unwrap().value
}

/// The turn at the bridge's seam, half way up: the angle from the tangent the stations end
/// with to the one they start with, about +z. The cubic does not close smoothly there.
fn seam_turn(b: &Brep) -> f64 {
    let face = b.faces().next().unwrap();
    let along = |u: f64, side| {
        let jet = face.surface().jet::<1>(Point2::new(u, 0.5), [side; 2]);
        jet.get(1, 0).unwrap()
    };
    let (from, to) = (along(1.0, Approach::Below), along(0.0, Approach::Above));
    from.cross(to).z / (from.length() * to.length())
}

/// The bridge offset by `d`, stitched at `aim`.
fn offset(b: &Brep, d: f64, aim: f64) -> Result<Brep, OffsetSheetsError> {
    let doc = Document::default();
    let asks: Vec<_> = b.faces().map(|f| (f.id(), Length::from_mm(d))).collect();
    let made = offset_sheets(b, &asks, aim, &mut PlainCx::new().cx(&doc))?;
    Ok(made.done.body)
}

fn full(b: &Brep) -> Findings {
    let doc = Document::default();
    scx_check::check(b, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap()
}

/// The bridge offset by `d`, stitched at `aim`: a clean sheet with `edges` edges, 3 where its
/// seam is one edge and 4 where the sheet is open along it. The surface turns by `2 pi` less the
/// corner's turn at the seam, so it is `d` times that turn shorter round than the cylinder. An open
/// sheet has that area; one joined has its two sides closed onto the one seam edge (row PF7143),
/// what they lap or leave open there among them, and so the whole cylinder's.
///
/// Moved outward, the two sides of the seam pass each other by about `|d turn|`: they cross half
/// that far from each, inside the joined edge's accuracy, which is no crossing of the sheet's.
fn offsets_to(b: &Brep, d: f64, aim: f64, edges: usize) {
    let what = format!("offset {d} at {aim:e}");
    let made = offset(b, d, aim).unwrap_or_else(|e| panic!("{what}: {e}: {e:?}"));
    let report = full(&made);
    assert_eq!(report.class, Class::Sheet, "{what}: {report:?}");
    assert!(
        report.undecided.is_empty() && report.list.is_empty(),
        "{what}: {report:?}"
    );
    assert_eq!(made.edges().count(), edges, "{what}");
    let turn = seam_turn(b);
    let parted = (d * turn).abs();
    // to half the zone: the seam's curve is a fit of its image
    for e in made.edges().filter(|e| e.fins().count() == 2) {
        let uses = made.faces().flat_map(|f| f.uses().collect::<Vec<_>>());
        let own = uses.filter(|u| u.edge().id() == e.id()).map(Use::bound);
        let acc = own
            .chain([e.accuracy()])
            .flatten()
            .map(|r| r.acc.length().mm())
            .fold(0.0, f64::max);
        assert!(
            (acc - parted).abs() <= 5e-6,
            "{what}: the seam records {acc:e}, its sides {parted:e} apart"
        );
    }
    // the cubic through 41 stations is 4e-7 of the circle's length short
    let left_out = if edges == 3 { 0.0 } else { d * turn };
    let (got, want) = (area_of(&made), (TAU * (R + d) - left_out) * HEIGHT);
    assert!(
        (got - want).abs() < 2e-6 * want,
        "{what}: area {got}, expected {want}, the seam's turn {turn:e}"
    );
}

/// `b` with its seam edge stating `mm`, its uses still stating their own gaps.
fn seam_stating(b: &Brep, mm: f64) -> Brep {
    let seam = b.edges().find(|e| e.fins().count() == 2).unwrap().id();
    let mut d = b.edit();
    d.edge_mut(seam).unwrap().accuracy = Some(Arc::new(Recorded {
        acc: Accuracy::new(Length::from_mm(mm)).unwrap(),
        basis: Basis::Measured,
    }));
    d.finish(&Document::default()).unwrap().0
}

/// SolidCraft's case: a hair of an offset, stitched at its 0.01, keeps the seam one edge.
#[test]
fn a_bridge_between_imported_rims_is_offset() {
    let b = bridge(GAP, [R + GAP, 0.0]);
    // under two zones apart the seam is one edge from the start; past them it is joined
    for d in [0.001, 0.008, 0.012, 0.02, 0.2] {
        offsets_to(&b, d, 1e-2, 3);
        offsets_to(&b, -d, 1e-2, 3);
    }
}

/// The two arcs' gap has no part in it: whole circles' bridge turns as much at its seam.
#[test]
fn a_bridge_between_whole_circles_is_offset() {
    offsets_to(&bridge(0.0, [R, 0.0]), 0.02, 1e-2, 3);
}

/// Moved by 1 the seam's sides stand 1.4e-3 apart: one edge at 0.01. At 1e-3 they are two:
/// moved inward the sheet is open there; moved outward the two would run through each other,
/// and the offset is refused by name.
#[test]
fn a_seam_the_offset_opens_past_the_tolerance_stays_open_or_is_refused() {
    let b = bridge(GAP, [R + GAP, 0.0]);
    offsets_to(&b, 1.0, 1e-2, 3);
    offsets_to(&b, -1.0, 1e-3, 4);
    let e = offset(&b, 1.0, 1e-3).unwrap_err();
    assert!(
        matches!(e, OffsetSheetsError::SidesCross { .. }),
        "{e}: {e:?}"
    );
    assert_eq!(e.name(), "offset_sheets_sides_cross");
}

/// The crossing is read at the seam edge's own accuracy, by a bound: the two sides stand
/// `|d turn|` apart and cross half that far from the edge. An edge that states a quarter
/// more than the half holds the crossing, one that states a little less does not, on the one
/// sheet.
#[test]
fn a_crossing_past_the_seams_accuracy_is_named() {
    let b = bridge(GAP, [R + GAP, 0.0]);
    let made = offset(&b, 1.0, 1e-2).unwrap();
    let half = 0.5 * seam_turn(&b).abs();
    let Surface::Procedural(p) = made.faces().next().unwrap().surface() else {
        panic!("an offset of a net is procedural")
    };
    for depth in crossings_beside(p, ParamAxis::U).unwrap() {
        // an upper bound, read no finer than about 0.55 of the lap
        assert!(
            (half * 0.999..1.25 * half).contains(&depth),
            "{depth:e}, {half:e}"
        );
    }
    assert!(crossings_beside(p, ParamAxis::V).is_none());
    assert!(!named_crossing(&seam_stating(&made, 1.25 * half)));
    assert!(named_crossing(&seam_stating(&made, 0.95 * half)));
}

/// Whether Full names a crossing of a face's surface with itself.
fn named_crossing(b: &Brep) -> bool {
    full(b).list.iter().any(|f| {
        matches!(
            f,
            Finding::SurfaceFlaw {
                flaw: Flaw::SelfIntersecting { .. },
                ..
            }
        )
    })
}

/// How far the tangents at the dumbbell's seam rise, over 2 along: they turn by 1.4e-3.
const TILT: f64 = 1.4e-3;

/// How far the dumbbell is moved inward.
const INWARD: f64 = 0.1;

/// A dumbbell whose waist is `waist` either side of the middle, straight up by 1: a cubic with
/// even knots, its outline from the bottom up the right side and back. Two lobes, no bend of it
/// tighter than 0.5, and a slight corner at the bottom, where it starts and ends, that laps
/// when it is moved inward.
fn dumbbell(waist: f64) -> Brep {
    // the waist is the middle of the span on the points (3, -1.5), (w, -0.8), (w, 0.8), (3, 1.5):
    // 1/48 of each outer one and 23/48 of each inner one
    let w = (waist - 0.125) * 24.0 / 23.0;
    let outline = [
        [0.0, -4.0],
        [2.0, -4.0 + TILT],
        [3.0, -3.0],
        [3.0, -1.5],
        [w, -0.8],
        [w, 0.8],
        [3.0, 1.5],
        [3.0, 3.0],
        [1.5, 4.0],
        [-1.5, 4.0],
        [-3.0, 3.0],
        [-3.0, 1.5],
        [-w, 0.8],
        [-w, -0.8],
        [-3.0, -1.5],
        [-3.0, -3.0],
        [-2.0, -4.0 + TILT],
        [0.0, -4.0],
    ];
    let n = outline.len();
    let inner = (1..n - 3).map(|k| k as f64 / (n - 3) as f64);
    let round: Vec<f64> = [0.0; 4].into_iter().chain(inner).chain([1.0; 4]).collect();
    let net = outline
        .iter()
        .flat_map(|&[x, y]| [[x, y, 0.0], [x, y, 1.0]])
        .collect();
    let s = NurbsSurface::new(
        KnotVector::new(3, round).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(n, 2, net).unwrap(),
        None,
    )
    .unwrap();
    let doc = Document::default();
    scx_make::nurbs_sheet(s, None, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// The crossing at the seam is the seam edge's; a second place where the sheet meets itself is
/// not, and keeps the finding. The same dumbbell moved inward by the same distance, its seam
/// lapping alike, only its waist narrower: with the waist's sides left 0.4 or 0.1 apart the
/// seam's crossing is all there is, and is held; with them 2e-6 apart, or through each other,
/// it is named.
#[test]
fn a_held_seam_clears_no_other_near_overlap() {
    for (left, named) in [(0.2, false), (0.05, false), (1e-6, true), (-0.05, true)] {
        let what = format!("half the waist left: {left}");
        let b = dumbbell(INWARD + left);
        let at = b.faces().next().unwrap().surface();
        let at = at.point(Point2::new(3.5 / 15.0, 0.5));
        assert!((at.x - INWARD - left).abs() < 1e-12, "{what}: {at:?}");
        // the outline runs anticlockwise: its normal, along by up, is outward
        let made = offset(&b, -INWARD, 1e-2).unwrap();
        assert_eq!(made.edges().count(), 3, "{what}: the seam is one edge");
        let Surface::Procedural(p) = made.faces().next().unwrap().surface() else {
            panic!("an offset of a net is procedural")
        };
        let crosses = |f: &Flaw| matches!(f, Flaw::SelfIntersecting { .. });
        assert!(procedural_health(p).flaws.iter().any(crosses), "{what}");
        assert_eq!(crossings_beside(p, ParamAxis::U).is_none(), named, "{what}");
        assert_eq!(named_crossing(&made), named, "{what}");
        if !named {
            let report = full(&made);
            assert!(report.list.is_empty(), "{what}: {report:?}");
        }
    }
}
