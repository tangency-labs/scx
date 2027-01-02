// Written for solidcorex. Apache-2.0.
//! `imprint_curves` on a block's top face and a cylinder's cap, judged against closed forms
//! (75 §13, BO13b): the regions' count and areas, the body's counts and volume, determinism,
//! and the typed refusals. The pin's `split_face_by_curves` cases (a closed curve cuts a
//! sheet in two, a line across it in two, a slit inside it is refused) are the first of them.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::{PI, TAU};
use std::sync::Arc;

use scx_boolean::{
    BooleanError, BooleanOp, BooleanRefusal, BooleanUnsupported, Cut, CutRefusal, CutUnsupported,
    Imprinted, boolean, imprint_curves,
};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_curve::{Circle, Curve, Ellipse, Line};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cylinder, sphere};

fn frame(o: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap()
}

/// The unit cube and its top face (z = 1).
fn cube() -> (Brep, FaceId) {
    let doc = Document::default();
    let made = block(&frame([0.0; 3]), [1.0; 3].map(Length::from_mm), &doc).unwrap();
    (made.body, made.faces.top)
}

/// The cylinder of radius 1, height 1, and its top cap.
fn can() -> (Brep, FaceId) {
    let doc = Document::default();
    let made = cylinder(
        &frame([0.0; 3]),
        Length::from_mm(1.0),
        Length::from_mm(1.0),
        &doc,
    )
    .unwrap();
    (made.body, made.faces.top)
}

fn line(a: [f64; 3], b: [f64; 3]) -> Cut {
    Cut::whole(Curve::Line(
        Line::through(Point3::new(a[0], a[1], a[2]), Point3::new(b[0], b[1], b[2])).unwrap(),
    ))
}

fn circle(c: [f64; 3], r: f64) -> Cut {
    Cut::whole(Curve::Circle(
        Circle::new(frame(c), Length::from_mm(r), Sense::Forward).unwrap(),
    ))
}

fn run(body: &Brep, face: FaceId, cuts: &[Cut]) -> Result<Imprinted, BooleanError> {
    let doc = Document::default();
    let settings = Settings::new();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    imprint_curves(body, face, cuts, &mut cx)
}

fn volume(body: &Brep) -> f64 {
    scx_mass::volume(
        body,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn area(body: &Brep, face: FaceId) -> f64 {
    scx_mass::face_area(
        body.face(face).unwrap(),
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The regions' areas, ascending.
fn areas(r: &Imprinted) -> Vec<f64> {
    let mut v: Vec<f64> = r
        .regions
        .iter()
        .map(|g| area(&r.done.body, g.face))
        .collect();
    v.sort_by(f64::total_cmp);
    v
}

fn assert_areas(r: &Imprinted, want: &[f64]) {
    let got = areas(r);
    assert_eq!(got.len(), want.len(), "{got:?} against {want:?}");
    for (g, w) in got.iter().zip(want) {
        assert!(
            (g - w).abs() <= 1e-7 * w.max(1.0),
            "{got:?} against {want:?}"
        );
    }
}

/// `(vertices, edges, faces)`.
fn counts(body: &Brep) -> (usize, usize, usize) {
    (
        body.vertices().len(),
        body.edges().len(),
        body.faces().len(),
    )
}

/// The regions' points lie in the plane and apart, and the smallest region's is within
/// `near` of `at` (the point of a disc cut from a face).
fn assert_inside(r: &Imprinted, z: f64, at: Option<([f64; 2], f64)>) {
    for (i, g) in r.regions.iter().enumerate() {
        assert!((g.inside.z - z).abs() < 1e-9, "{g:?}");
        for h in &r.regions[i + 1..] {
            assert!(g.inside.distance(h.inside) > 1e-6, "{g:?} {h:?}");
        }
    }
    if let Some((c, near)) = at {
        let small = r
            .regions
            .iter()
            .min_by(|p, q| area(&r.done.body, p.face).total_cmp(&area(&r.done.body, q.face)))
            .unwrap();
        let d = fmath::hypot(small.inside.x - c[0], small.inside.y - c[1]);
        assert!(d < near, "{small:?}");
    }
}

#[test]
fn a_circle_inside_a_face_cuts_a_disc_from_it() {
    let (body, top) = cube();
    let r = run(&body, top, &[circle([0.5, 0.5, 1.0], 0.25)]).unwrap();
    assert_areas(&r, &[PI / 16.0, 1.0 - PI / 16.0]);
    assert_inside(&r, 1.0, Some(([0.5, 0.5], 0.25)));
    // 6 faces + 1; 12 edges + the circle; 8 vertices + the circle's start.
    assert_eq!(counts(&r.done.body), (9, 13, 7));
    assert!((volume(&r.done.body) - 1.0).abs() < 1e-9);
    assert!(!r.done.changes.is_empty());
}

#[test]
fn a_line_across_a_face_cuts_it_in_two_and_the_edges_it_meets_in_two() {
    let (body, top) = cube();
    let r = run(&body, top, &[line([0.5, -3.0, 1.0], [0.5, 4.0, 1.0])]).unwrap();
    assert_areas(&r, &[0.5, 0.5]);
    assert_inside(&r, 1.0, None);
    // The line's piece is one edge; the two edges it meets are cut, and so are the side
    // faces' uses of them: 8 + 2 vertices, 12 + 2 + 1 edges, 6 + 1 faces.
    assert_eq!(counts(&r.done.body), (10, 15, 7));
    assert!((volume(&r.done.body) - 1.0).abs() < 1e-9);
}

#[test]
fn two_lines_crossing_in_a_face_cut_it_in_four() {
    let (body, top) = cube();
    let r = run(
        &body,
        top,
        &[
            line([0.5, -1.0, 1.0], [0.5, 2.0, 1.0]),
            line([-1.0, 0.5, 1.0], [2.0, 0.5, 1.0]),
        ],
    )
    .unwrap();
    assert_areas(&r, &[0.25; 4]);
    assert_inside(&r, 1.0, None);
    // 8 + 4 edge cuts + the crossing; 12 + 4 + 4 pieces; 5 + 4 faces: Euler 13 - 20 + 9 = 2.
    assert_eq!(counts(&r.done.body), (13, 20, 9));
}

#[test]
fn a_circle_crossing_the_boundary_cuts_a_disc_and_four_corners() {
    let (body, top) = cube();
    let (rad, d) = (0.6_f64, 0.5_f64);
    let r = run(&body, top, &[circle([0.5, 0.5, 1.0], rad)]).unwrap();
    let segment = rad * rad * fmath::acos(d / rad) - d * (rad * rad - d * d).sqrt();
    let disc = PI * rad * rad - 4.0 * segment;
    let corner = (1.0 - disc) / 4.0;
    assert_areas(&r, &[corner, corner, corner, corner, disc]);
    assert_inside(&r, 1.0, None);
    // 8 + 8 vertices where the circle crosses the four edges twice each; 12 + 8 cuts + 4
    // arcs edges; 6 - 1 + 5 faces: Euler 16 - 24 + 10 = 2.
    assert_eq!(counts(&r.done.body), (16, 24, 10));
    assert!((volume(&r.done.body) - 1.0).abs() < 1e-9);
}

#[test]
fn nested_circles_cut_a_disc_a_ring_and_the_rest() {
    let (body, top) = cube();
    let r = run(
        &body,
        top,
        &[circle([0.5, 0.5, 1.0], 0.1), circle([0.5, 0.5, 1.0], 0.3)],
    )
    .unwrap();
    assert_areas(&r, &[PI * 0.01, PI * (0.09 - 0.01), 1.0 - PI * 0.09]);
    assert_inside(&r, 1.0, None);
}

#[test]
fn a_chord_cuts_a_disc_cap_into_a_segment_and_the_rest() {
    let (body, top) = can();
    let r = run(&body, top, &[line([0.5, -3.0, 1.0], [0.5, 3.0, 1.0])]).unwrap();
    let segment = fmath::acos(0.5) - 0.5 * 0.75_f64.sqrt();
    assert_areas(&r, &[segment, PI - segment]);
    assert_inside(&r, 1.0, None);
    assert!((volume(&r.done.body) - PI).abs() < 1e-9);
}

#[test]
fn a_bounded_curve_ending_on_the_boundary_cuts_like_the_whole_line() {
    let (body, top) = cube();
    let whole = run(&body, top, &[line([0.5, -3.0, 1.0], [0.5, 4.0, 1.0])]).unwrap();
    let l = Line::through(Point3::new(0.5, 0.0, 1.0), Point3::new(0.5, 1.0, 1.0)).unwrap();
    let cut = Cut::over(Curve::Line(l), Extent1d::new(0.0, 1.0).unwrap());
    let part = run(&body, top, &[cut]).unwrap();
    assert_areas(&part, &[0.5, 0.5]);
    assert_eq!(counts(&part.done.body), counts(&whole.done.body));
}

#[test]
fn the_same_curves_give_the_same_answer() {
    let (body, top) = cube();
    let cuts = [
        circle([0.5, 0.5, 1.0], 0.6),
        line([0.5, -1.0, 1.0], [0.5, 2.0, 1.0]),
    ];
    let one = run(&body, top, &cuts).unwrap();
    let two = run(&body, top, &cuts).unwrap();
    assert_eq!(one.regions, two.regions);
    assert_eq!(one.done.report.work, two.done.report.work);
    assert_eq!(counts(&one.done.body), counts(&two.done.body));
    assert_eq!(areas(&one), areas(&two));
}

#[test]
fn refusals_are_typed() {
    let (body, top) = cube();
    let cut = |c: &[Cut]| run(&body, top, c).err().unwrap();
    assert_eq!(
        cut(&[]),
        BooleanError::Refused(BooleanRefusal::Cut(CutRefusal::NoCurves))
    );
    // Off the face's plane.
    assert_eq!(
        cut(&[line([0.5, -1.0, 0.5], [0.5, 2.0, 0.5])]),
        BooleanError::Refused(BooleanRefusal::Cut(CutRefusal::OffFace(0)))
    );
    // On the plane, far from the face.
    assert_eq!(
        cut(&[line([5.0, -1.0, 1.0], [5.0, 2.0, 1.0])]),
        BooleanError::Refused(BooleanRefusal::Cut(CutRefusal::Misses(0)))
    );
    // A slit: an end inside the face that meets nothing.
    let l = Line::through(Point3::new(0.2, 0.5, 1.0), Point3::new(0.8, 0.5, 1.0)).unwrap();
    assert_eq!(
        cut(&[Cut::over(Curve::Line(l), Extent1d::new(0.0, 1.0).unwrap())]),
        BooleanError::Refused(BooleanRefusal::Cut(CutRefusal::Dangles(0)))
    );
    // The same line twice.
    assert_eq!(
        cut(&[
            line([0.5, -1.0, 1.0], [0.5, 2.0, 1.0]),
            line([0.5, -2.0, 1.0], [0.5, 3.0, 1.0]),
        ]),
        BooleanError::Refused(BooleanRefusal::Cut(CutRefusal::Overlap([0, 1])))
    );
    // A line along the boundary cuts nothing.
    assert_eq!(
        cut(&[line([0.0, -1.0, 1.0], [0.0, 2.0, 1.0])]),
        BooleanError::Refused(BooleanRefusal::Cut(CutRefusal::Misses(0)))
    );
    // A face of another body.
    assert_eq!(
        run(
            &body,
            FaceId::from_raw(999),
            &[circle([0.5, 0.5, 1.0], 0.2)]
        )
        .err()
        .unwrap(),
        BooleanError::Refused(BooleanRefusal::Cut(CutRefusal::NoFace(FaceId::from_raw(
            999
        ))))
    );
}

#[test]
fn what_has_no_exact_pcurve_here_is_unsupported() {
    let (body, top) = cube();
    let ellipse = Cut::whole(Curve::Ellipse(
        Ellipse::new(
            frame([0.5, 0.5, 1.0]),
            Length::from_mm(0.3),
            Length::from_mm(0.2),
            Sense::Forward,
        )
        .unwrap(),
    ));
    assert_eq!(
        run(&body, top, &[ellipse]).err().unwrap(),
        BooleanError::Unsupported(BooleanUnsupported::Cut(CutUnsupported::Curve(0)))
    );
}

#[test]
fn a_cylinder_wall_is_split_by_a_circle_round_it() {
    // Unsupported before PF105 (a face that is not a plane): the uv route cuts the wall of
    // radius 1 and height 1 into two bands of height 1/2, each of area pi.
    let (can, _) = can();
    let wall = can
        .faces()
        .find(|f| matches!(f.surface(), scx_surface::Surface::Cylinder(_)))
        .unwrap()
        .id();
    let r = run(&can, wall, &[circle([0.0, 0.0, 0.5], 1.0)]).unwrap();
    assert_areas(&r, &[PI, PI]);
    assert!((volume(&r.done.body) - PI).abs() <= 1e-9);
}

/// `circle` as its rational spline over one turn, given as a cut over that turn: a closed
/// curve whose interval is given, as a drop fitted round a wall comes (PF2963).
fn spline_loop(circle: Circle) -> Cut {
    let turn = Extent1d::new(0.0, TAU).unwrap();
    let spline = Curve::Circle(circle).nurbs_over(turn).unwrap();
    Cut::over(Curve::Nurbs(Arc::new(spline)), turn)
}

/// A closed spline round the wall at half height, starting on the seam or anywhere else,
/// parts it into two bands of area pi across its seam (PF2978: refused `Misses` on the seam,
/// `Dangles` off it, so a dropped ring round a tube did not cut). The body passes the contract
/// and keeps its volume.
#[test]
fn a_closed_spline_round_a_wall_parts_it_across_its_seam() {
    let (can, _) = can();
    let wall = can
        .faces()
        .find(|f| matches!(f.surface(), scx_surface::Surface::Cylinder(_)))
        .unwrap()
        .id();
    for start in [0.0, 1.0, PI, 5.0] {
        let axes = Frame::new(
            Point3::new(0.0, 0.0, 0.5),
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(fmath::cos(start), fmath::sin(start), 0.0),
        )
        .unwrap();
        let ring = Circle::new(axes, Length::from_mm(1.0), Sense::Forward).unwrap();
        let r = run(&can, wall, &[spline_loop(ring)]).unwrap();
        assert_areas(&r, &[PI, PI]);
        assert!((volume(&r.done.body) - PI).abs() <= 1e-9, "{start}");
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        scx_check::contract(&r.done.body, &mut cx, scx_check::Contacts::Refused)
            .unwrap_or_else(|e| panic!("{start}: contract {e:?}"));
    }
}

/// A closed spline 2e-5 under a wall's rim parts a band that tall from it, the wall as it
/// stands and turned (row PF7665, a chamfer that leaves such a wall): twice the zone apart all
/// round, the two are told apart in the wall's own axes; in the turned body's, by boxes no
/// longer than the gap, they were not (`Undecided`). Bands of area `2 pi h` and the rest.
#[test]
fn a_spline_beside_a_rim_parts_a_low_band_however_the_wall_is_turned() {
    let doc = Document::default();
    let h = 2e-5;
    let ring = Circle::new(
        frame([0.0, 0.0, 1.0 - h]),
        Length::from_mm(1.0),
        Sense::Forward,
    )
    .unwrap();
    let turn = Affine::rotation(
        Point3::ORIGIN,
        Vec3::new(1.0, 2.0, 3.0),
        37_f64.to_radians(),
    )
    .unwrap();
    for by in [Affine::IDENTITY, turn] {
        let mut draft = can().0.edit();
        draft.transform(&by, &doc).unwrap();
        let can = draft.finish(&doc).unwrap().0;
        let wall = can
            .faces()
            .find(|f| matches!(f.surface(), scx_surface::Surface::Cylinder(_)))
            .unwrap()
            .id();
        let (Curve::Circle(at), _) = Curve::Circle(ring).transformed(&by).unwrap() else {
            panic!("a circle turned is a circle");
        };
        let r = run(&can, wall, &[spline_loop(at)]).unwrap_or_else(|e| panic!("{by:?}: {e:?}"));
        assert_areas(&r, &[TAU * h, TAU * (1.0 - h)]);
        assert!((volume(&r.done.body) - PI).abs() <= 1e-9, "{by:?}");
    }
}

/// A spline that comes to an edge of its face at a slope of 0.03 and stops 6e-7 short of it cuts
/// the face there: its end is on the edge, though the curve run on would meet the edge 2e-5
/// further along, more than the zone (row PF7665; refused `Dangles` before). The triangle under
/// the edge is `0.5 (0.015 + 6e-7) / 2`; one that stops 1e-3 short hangs still. So does one that
/// stops 9.8e-6 short and 4e-6 over the face: its image on the face is within the coincidence of
/// the edge, but the curve itself ends 1.06e-5 from it (t2 1276K). Each written either way.
#[test]
fn a_spline_that_stops_a_hair_short_of_an_edge_ends_on_it() {
    let (cube, top) = cube();
    let to = |short: f64, over: f64, back: bool| {
        let mut ends = [
            Point3::new(0.0, 0.985, 1.0),
            Point3::new(0.5, 1.0 - short, 1.0 + over),
        ];
        if back {
            ends.reverse();
        }
        let l = Line::through(ends[0], ends[1]).unwrap();
        let over = Extent1d::new(0.0, 1.0).unwrap();
        Cut::over(
            Curve::Nurbs(Arc::new(Curve::Line(l).nurbs_over(over).unwrap())),
            over,
        )
    };
    for back in [false, true] {
        let r = run(&cube, top, &[to(6e-7, 0.0, back)]).unwrap();
        let under = 0.25 * (0.015 + 6e-7);
        let got = areas(&r);
        assert_eq!(got.len(), 2, "{got:?}");
        assert!((got[0] - under).abs() <= 1e-6, "{got:?} {under}");
        assert!((got[1] - (1.0 - under)).abs() <= 1e-6, "{got:?}");
        assert!((volume(&r.done.body) - 1.0).abs() <= 1e-6);
        for (short, over) in [(1e-3, 0.0), (9.8e-6, 4e-6)] {
            let got = run(&cube, top, &[to(short, over, back)]).map(|r| areas(&r));
            assert!(
                matches!(
                    got,
                    Err(BooleanError::Refused(BooleanRefusal::Cut(
                        CutRefusal::Dangles(0)
                    )))
                ),
                "{short} {over} {back}: {got:?}"
            );
        }
    }
}

/// A line that comes to a spline edge at a small slope and stops short of it by no more than the
/// coincidence ends on it, as on a straight edge. No foot was looked for on a spline of degree 2
/// or more, so the line hung where the two meet further along than the zone (refused `Dangles`,
/// #4492). The edge is the parabola `y = 5 + k x (10 - x)`, on a plane and on the plane as a
/// spline surface. Two lines go from its end at `x = 10` by the place `g` under it at `10 - w` to
/// the place `d` under it at `10 - 2 w`: between them and it lie `k w^3 / 3 + g w + d w / 2`, and
/// `50 + 500 k / 3` under all of it. One that stops 2e-5 short, twice the coincidence, hangs
/// still. Each written either way.
#[test]
fn a_line_that_stops_a_hair_short_of_a_spline_edge_ends_on_it() {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    for (name, body, face) in bowed_tops() {
        for (w, slope) in [1.0, 0.1, 0.01]
            .into_iter()
            .flat_map(|w| [0.1, 0.01, 0.003].map(|slope| (w, slope)))
        {
            for back in [false, true] {
                for d in [0.0, 1e-9, 1e-7, 9e-7, 5e-6, 9e-6] {
                    let what = format!("{name}, {w} at {slope}, {d} short, back {back}");
                    let r = run(&body, face, &to_the_bow(w, slope * w, d, back))
                        .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                    let cut = BOW * w * w * w / 3.0 + slope * w * w + 0.5 * d * w;
                    let got = areas(&r);
                    assert_eq!(got.len(), 2, "{what}: {got:?}");
                    // each corner may move by the coincidence
                    assert!(
                        (got[0] - cut).abs() <= 1e-5 * w,
                        "{what}: {got:?} for {cut}"
                    );
                    let rest = 50.0 + 500.0 * BOW / 3.0 - cut;
                    assert!((got[1] - rest).abs() <= 1e-5, "{what}: {got:?}");
                    assert!((volume(&r.done.body) - 1000.0).abs() <= 1e-5, "{what}");
                    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                    scx_check::contract(&r.done.body, &mut cx, scx_check::Contacts::Refused)
                        .unwrap_or_else(|e| panic!("{what}: contract {e:?}"));
                }
            }
        }
        for back in [false, true] {
            let got = run(&body, face, &to_the_bow(1.0, 0.01, 2e-5, back)).map(|r| areas(&r));
            let hangs = usize::from(!back);
            assert!(
                matches!(
                    got,
                    Err(BooleanError::Refused(BooleanRefusal::Cut(
                        CutRefusal::Dangles(i)
                    ))) if i == hangs
                ),
                "{name}, {back}: {got:?}"
            );
        }
    }
}

/// The search for the foot on a spline edge runs under the operation's budget: with less than the
/// whole imprint takes, however little is missing, the answer is the spent budget and never that
/// the line hangs (#4492).
#[test]
fn a_spent_budget_is_not_read_as_an_end_that_hangs() {
    for (name, body, face) in bowed_tops() {
        assert_spent(name, &body, face, &to_the_bow(1.0, 0.01, 9e-7, false), 2);
    }
}

/// `cuts` part `face` in `regions` with enough of a budget, and with any less the answer is the spent budget.
/// The least that is enough.
fn assert_spent(name: &str, body: &Brep, face: FaceId, cuts: &[Cut], regions: usize) -> u64 {
    let doc = Document::default();
    let under = |limit: u64| {
        let settings = Settings::new().with_budget(limit);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        imprint_curves(body, face, cuts, &mut cx).map(|r| r.regions.len())
    };
    // the least that is enough
    let (mut less, mut enough) = (0, 1 << 24);
    assert_eq!(under(enough), Ok(regions), "{name}");
    while enough - less > 1 {
        let mid = less.midpoint(enough);
        *(if under(mid).is_ok() {
            &mut enough
        } else {
            &mut less
        }) = mid;
    }
    let near = enough.saturating_sub(300)..enough;
    for limit in (0..64).map(|i| i * enough / 64).chain(near) {
        let got = under(limit);
        assert!(
            matches!(got, Err(BooleanError::Exhausted { .. })),
            "{name}, {limit} of {enough}: {got:?}"
        );
    }
    enough
}

/// How far a [`bowed_tops`] edge bows: `k` in `y = 5 + k x (10 - x)`.
const BOW: f64 = 0.01;

/// The top of a cube of 10, under the parabola `y = 5 + k x (10 - x)`: on its plane, and on the
/// plane as a spline surface.
fn bowed_tops() -> [(&'static str, Brep, FaceId); 2] {
    let doc = Document::default();
    let made = block(&frame([0.0; 3]), [10.0; 3].map(Length::from_mm), &doc).unwrap();
    let knots = scx_nurbs::KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let hull = vec![
        [0.0, 5.0, 10.0],
        [5.0, 5.0 + 50.0 * BOW, 10.0],
        [10.0, 5.0, 10.0],
    ];
    let bow = scx_nurbs::NurbsCurve::new(knots, hull, None).unwrap();
    let cut = Cut::whole(Curve::Nurbs(Arc::new(bow)));
    let parted = run(&made.body, made.faces.top, &[cut]).unwrap();
    let under = 50.0 + 500.0 * BOW / 3.0;
    assert_areas(&parted, &[100.0 - under, under]);
    let body = parted.done.body;
    let mut faces = parted.regions.iter().map(|g| g.face);
    let face = faces
        .find(|f| (area(&body, *f) - under).abs() <= 1e-6)
        .unwrap();
    let twin = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
    [("plane", body, face), ("spline surface", twin, face)]
}

/// Two lines on [`bowed_tops`]: from the bow's end at `x = 10` by the place `g` under it at
/// `10 - w` to the place `d` under it at `10 - 2 w`.
fn to_the_bow(w: f64, g: f64, d: f64, back: bool) -> [Cut; 2] {
    let at = |x: f64, under: f64| Point3::new(x, 5.0 + BOW * x * (10.0 - x) - under, 10.0);
    let mut by = [at(10.0, 0.0), at(10.0 - w, g), at(10.0 - 2.0 * w, d)];
    if back {
        by.reverse();
    }
    let over = Extent1d::new(0.0, 1.0).unwrap();
    [[by[0], by[1]], [by[1], by[2]]]
        .map(|[a, b]| Cut::over(Curve::Line(Line::through(a, b).unwrap()), over))
}

/// A closed spline round the wall of a mirrored cylinder, just each side of the coincidence
/// (1e-5) under its rim: 1.1e-5 under, it parts a band that tall from the wall; 0.9e-5 under, it
/// is on the rim all round, which is no cut.
#[test]
fn a_spline_beside_a_mirrored_walls_rim_parts_it_past_the_coincidence_only() {
    let doc = Document::default();
    let mirror = Affine::reflection(Point3::ORIGIN, Vec3::new(1.0, 2.0, 3.0)).unwrap();
    let mut draft = can().0.edit();
    draft.transform(&mirror, &doc).unwrap();
    let can = draft.finish(&doc).unwrap().0;
    let wall = can
        .faces()
        .find(|f| matches!(f.surface(), scx_surface::Surface::Cylinder(_)))
        .unwrap()
        .id();
    let under = |h: f64| {
        let ring = Circle::new(
            frame([0.0, 0.0, 1.0 - h]),
            Length::from_mm(1.0),
            Sense::Forward,
        )
        .unwrap();
        let (Curve::Circle(at), _) = Curve::Circle(ring).transformed(&mirror).unwrap() else {
            panic!("a circle mirrored is a circle");
        };
        run(&can, wall, &[spline_loop(at)])
    };
    let r = under(1.1e-5).unwrap();
    assert_areas(&r, &[TAU * 1.1e-5, TAU * (1.0 - 1.1e-5)]);
    assert!((volume(&r.done.body) - PI).abs() <= 1e-9);
    let got = under(0.9e-5).map(|r| areas(&r));
    assert!(
        matches!(
            got,
            Err(BooleanError::Unsupported(BooleanUnsupported::Cut(
                CutUnsupported::Undecided(0)
            )))
        ),
        "{got:?}"
    );
}

/// An arc on the wall of radius 1 and height 1, up from the bottom rim and back to it, about
/// every 15th degree of the wall: the plane `z = x' / 2 - 1/4` (`x'` along that direction) cuts
/// the wall over 60 degrees either way. It crosses the wall's seam where it reaches it, and at
/// 60 and 300 degrees starts or ends on it, where one rounding decides which period its image
/// is written in: it bounds the same region everywhere (PF7147: `pcurve_loop_winds`, the arc's
/// other end not met on the rim a period away). The region under it is the integral of
/// `cos(a) / 2 - 1/4` over the arc, `sqrt(3) / 2 - pi / 6`, in one piece or cut by the seam.
#[test]
fn an_arc_on_a_wall_cuts_it_wherever_the_seam_lies() {
    let (can, _) = can();
    let wall = can
        .faces()
        .find(|f| matches!(f.surface(), scx_surface::Surface::Cylinder(_)))
        .unwrap()
        .id();
    let under = 0.5 * 3.0_f64.sqrt() - PI / 6.0;
    for deg in (0..360).step_by(15) {
        let a = f64::from(deg).to_radians();
        let (c, s) = (fmath::cos(a), fmath::sin(a));
        let axes = Frame::new(
            Point3::new(0.0, 0.0, -0.25),
            Vec3::new(-0.5 * c, -0.5 * s, 1.0),
            Vec3::new(c, s, 0.5),
        )
        .unwrap();
        let arc = Ellipse::new(
            axes,
            Length::from_mm(1.25_f64.sqrt()),
            Length::from_mm(1.0),
            Sense::Forward,
        )
        .unwrap();
        let over = Extent1d::new(-PI / 3.0, PI / 3.0).unwrap();
        let r = run(&can, wall, &[Cut::over(Curve::Ellipse(arc), over)])
            .unwrap_or_else(|e| panic!("{deg}: {e:?}"));
        let (mut low, mut rest) = (0.0, 0.0);
        for g in &r.regions {
            let at = area(&r.done.body, g.face);
            let p = g.inside;
            if p.z < 0.5 * (c * p.x + s * p.y) - 0.25 {
                low += at;
            } else {
                rest += at;
            }
        }
        assert!((low - under).abs() <= 1e-7, "{deg}: {low} {under}");
        assert!((rest - (TAU - under)).abs() <= 1e-7, "{deg}: {rest}");
        assert!((volume(&r.done.body) - PI).abs() <= 1e-9, "{deg}");
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        scx_check::contract(&r.done.body, &mut cx, scx_check::Contacts::Refused)
            .unwrap_or_else(|e| panic!("{deg}: contract {e:?}"));
    }
}

/// A closed spline inside a plane face cuts a disc from it, as the circle it traces does; the
/// same spline short of a turn has an end hanging inside the face and is refused.
#[test]
fn a_closed_spline_inside_a_face_cuts_a_disc_from_it() {
    let (body, top) = cube();
    let disc = Circle::new(frame([0.5, 0.5, 1.0]), Length::from_mm(0.3), Sense::Forward).unwrap();
    let r = run(&body, top, &[spline_loop(disc)]).unwrap();
    let a = 0.09 * PI;
    assert_areas(&r, &[a, 1.0 - a]);
    assert!((volume(&r.done.body) - 1.0).abs() <= 1e-9);
    let short = Extent1d::new(0.0, 1.5 * PI).unwrap();
    let arc = Curve::Circle(disc).nurbs_over(short).unwrap();
    assert_eq!(
        run(&body, top, &[Cut::over(Curve::Nurbs(Arc::new(arc)), short)]).unwrap_err(),
        BooleanError::Refused(BooleanRefusal::Cut(CutRefusal::Dangles(0)))
    );
}

/// The wall of radius 1 and height 1 with its upper half gone from asin 0.3 round to a
/// quarter turn. A line up the wall to the notch there runs on in the notch's side: the two
/// share an end and nothing else, so the line cuts the wall (`PF937`; `Undecided` before).
/// One that goes on along the side shares a stretch with it and stays undecided.
#[test]
fn a_line_that_a_boundary_edge_carries_on_cuts_a_wall() {
    let doc = Document::default();
    let (can, _) = can();
    let tool = block(&frame([0.0, 0.3, 0.5]), [2.0; 3].map(Length::from_mm), &doc).unwrap();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let notched = boolean(&can, &tool.body, BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body;
    let wall = notched
        .faces()
        .find(|f| matches!(f.surface(), scx_surface::Surface::Cylinder(_)))
        .unwrap()
        .id();
    let up = |x: f64, y: f64, top: f64| {
        let l = Line::through(Point3::new(x, y, 0.0), Point3::new(x, y, 1.0)).unwrap();
        Cut::over(Curve::Line(l), Extent1d::new(0.0, top).unwrap())
    };
    let r = run(&notched, wall, &[up(0.0, 1.0, 0.5), up(-1.0, 0.0, 1.0)]).unwrap();
    let gone = 0.5 * (0.5 * PI - fmath::asin(0.3));
    // the wall's seam at angle 0 bounds too
    assert_areas(&r, &[0.5 * PI - gone, 0.5 * PI, PI]);
    assert!((volume(&r.done.body) - volume(&notched)).abs() <= 1e-9);
    assert_eq!(
        run(&notched, wall, &[up(0.0, 1.0, 0.75)]).unwrap_err(),
        BooleanError::Unsupported(BooleanUnsupported::Cut(CutUnsupported::Undecided(0)))
    );
}

/// A 10 by 10 by 1 block turned `deg` degrees about z, and its top face; and the point of
/// the top at `(u, v)` in the block's own axes.
fn turned(deg: u32) -> (Brep, FaceId, impl Fn(f64, f64) -> Point3) {
    let t = f64::from(deg).to_radians();
    let (c, s) = (fmath::cos(t), fmath::sin(t));
    let doc = Document::default();
    let axes = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(c, s, 0.0),
    )
    .unwrap();
    let made = block(&axes, [10.0, 10.0, 1.0].map(Length::from_mm), &doc).unwrap();
    let at = move |u: f64, v: f64| Point3::new(c * u - s * v, s * u + c * v, 1.0);
    (made.body, made.faces.top, at)
}

#[test]
fn curves_ending_on_others_cut_them_at_any_turn() {
    // Turned, a segment's end on an edge or on another cut, or a meet at a circle's touch,
    // lands a rounding off it: the meet is the end, and the end cuts what it lies on
    // (81 §12). Each case at every 5 degrees; before, a third of them were refused as
    // dangling or lost their cuts.
    for deg in (0..360).step_by(5) {
        let (body, top, at) = turned(deg);
        let seg = |a: (f64, f64), b: (f64, f64)| {
            let l = Line::through(at(a.0, a.1), at(b.0, b.1)).unwrap();
            Cut::over(Curve::Line(l), Extent1d::new(0.0, 1.0).unwrap())
        };
        let across = |v: f64| {
            Cut::whole(Curve::Line(
                Line::through(at(-1.0, v), at(11.0, v)).unwrap(),
            ))
        };
        let ring = |r: f64| {
            let o = at(5.0, 5.0);
            Cut::whole(Curve::Circle(
                Circle::new(frame([o.x, o.y, o.z]), Length::from_mm(r), Sense::Forward).unwrap(),
            ))
        };
        let third = 10.0 / 3.0;
        let cases: [(&str, Vec<Cut>, Vec<f64>); 5] = [
            (
                "end on an edge",
                vec![seg((third, 0.0), (third, 10.0))],
                vec![100.0 / 3.0, 200.0 / 3.0],
            ),
            (
                "vee",
                vec![seg((0.0, 5.0), (5.0, 5.0)), seg((5.0, 5.0), (5.0, 10.0))],
                vec![25.0, 75.0],
            ),
            (
                "tee",
                vec![across(5.0), seg((third, 5.0), (third, 10.0))],
                vec![50.0 / 3.0, 100.0 / 3.0, 50.0],
            ),
            (
                "touching r 0.5",
                vec![ring(0.5), across(5.5)],
                vec![0.25 * PI, 45.0, 55.0 - 0.25 * PI],
            ),
            (
                "touching r 4",
                vec![ring(4.0), across(9.0)],
                vec![16.0 * PI, 10.0, 90.0 - 16.0 * PI],
            ),
        ];
        for (name, cuts, mut want) in cases {
            let r = run(&body, top, &cuts).unwrap_or_else(|e| panic!("{name} at {deg}: {e:?}"));
            want.sort_by(f64::total_cmp);
            assert_areas(&r, &want);
            let doc = Document::default();
            let settings = Settings::new();
            let mut scratch = Scratch::new();
            let stop = Stop::new();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            scx_check::contract(&r.done.body, &mut cx, scx_check::Contacts::Refused)
                .unwrap_or_else(|e| panic!("{name} at {deg}: {e:?}"));
        }
    }
}

#[test]
fn touching_circles_are_traced_at_their_touch() {
    // Two circles touching, outside or inside: each is parted at the touch (a closed form),
    // and stage 5 orders the four edges leaving it in one direction by their curvatures
    // (PF1453; this test refused both before). At every turn of the face and direction of the
    // touch, the face's pieces against their closed forms, and the body sound.
    for deg in (0..360).step_by(5) {
        let (body, top, at) = turned(deg);
        let ring = |u: f64, v: f64, r: f64| {
            let o = at(u, v);
            Cut::whole(Curve::Circle(
                Circle::new(frame([o.x, o.y, o.z]), Length::from_mm(r), Sense::Forward).unwrap(),
            ))
        };
        for dir in [0.0_f64, 17.0, 45.0] {
            let (c, s) = (fmath::cos(dir.to_radians()), fmath::sin(dir.to_radians()));
            let outside = [
                ring(5.0 - 1.5 * c, 5.0 - 1.5 * s, 1.5),
                ring(5.0 + 2.0 * c, 5.0 + 2.0 * s, 2.0),
            ];
            let inside = [ring(5.0, 5.0, 4.0), ring(5.0 + 3.0 * c, 5.0 + 3.0 * s, 1.0)];
            let cases = [
                ("outside", outside, [2.25 * PI, 4.0 * PI, 100.0 - 6.25 * PI]),
                ("inside", inside, [PI, 15.0 * PI, 100.0 - 16.0 * PI]),
            ];
            for (name, cuts, mut want) in cases {
                let r = run(&body, top, &cuts)
                    .unwrap_or_else(|e| panic!("{name} {dir} at {deg}: {e:?}"));
                want.sort_by(f64::total_cmp);
                assert_areas(&r, &want);
                let doc = Document::default();
                let settings = Settings::new();
                let mut scratch = Scratch::new();
                let stop = Stop::new();
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                scx_check::contract(&r.done.body, &mut cx, scx_check::Contacts::Refused)
                    .unwrap_or_else(|e| panic!("{name} {dir} at {deg}: {e:?}"));
            }
        }
    }
}

/// A whole circle or ellipse from `from` round to it again, about `c` in the plane across `n`, its zero along `x`,
/// with the half axes `r`, run through the one way or the other.
fn whole_turn(c: [f64; 3], [n, x]: [[f64; 3]; 2], r: [f64; 2], from: f64, way: Sense) -> Cut {
    let f = Frame::new(
        Point3::from_array(c),
        Vec3::from_array(n),
        Vec3::from_array(x),
    )
    .unwrap();
    let [a, b] = r.map(Length::from_mm);
    let curve = if r[0] == r[1] {
        Curve::Circle(Circle::new(f, a, way).unwrap())
    } else {
        Curve::Ellipse(Ellipse::new(f, a, b, way).unwrap())
    };
    Cut::over(curve, Extent1d::new(from, from + TAU).unwrap())
}

/// A whole circle or ellipse that another curve crosses is cut there wherever it starts, whichever way it
/// runs and whichever of the two comes first, on a plane and on a ball as on their spline copies (#4791). On the
/// copies its pcurve is fitted over the one turn from its own start, and the piece across that start left it:
/// refused as `Pcurve`, unless the other curve crossed it right there.
#[test]
fn a_whole_turn_on_a_spline_face_is_cut_wherever_it_starts() {
    let doc = Document::default();
    let size = [10.0, 10.0, 1.0].map(Length::from_mm);
    let plate = block(&frame([0.0; 3]), size, &doc).unwrap();
    let (big, small) = (60.0_f64, 10.0_f64);
    let ball = sphere(&frame([0.0; 3]), Length::from_mm(big), &doc).unwrap();
    let (x, z) = ([1.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
    let across = |a: [f64; 3], b: [f64; 3]| {
        let l = Line::through(Point3::from_array(a), Point3::from_array(b)).unwrap();
        Cut::over(Curve::Line(l), Extent1d::new(0.0, 1.0).unwrap())
    };
    let lens = 8.0 * PI / 3.0 - 2.0 * 3.0_f64.sqrt();
    let out = (big * big - small * small).sqrt();
    let (half, whole) = (PI * big * (big - out), 4.0 * PI * big * big);
    let (top, round) = (
        (&plate.body, plate.faces.top),
        (&ball.body, ball.faces.face),
    );
    for (from, way) in [0.0, 0.3, 1.0, PI, 4.0]
        .into_iter()
        .flat_map(|from| [(from, Sense::Forward), (from, Sense::Reversed)])
    {
        let flat = |at: f64, r| whole_turn([at, 5.0, 1.0], [z, x], r, from, way);
        let cases = [
            (
                "a line over a circle",
                top,
                [
                    flat(5.0, [2.0; 2]),
                    across([0.0, 5.0, 1.0], [10.0, 5.0, 1.0]),
                ],
                [2.0 * PI, 2.0 * PI, 50.0 - 2.0 * PI, 50.0 - 2.0 * PI],
            ),
            (
                "a circle over a circle",
                top,
                [flat(4.0, [2.0; 2]), flat(6.0, [2.0; 2])],
                [
                    lens,
                    4.0 * PI - lens,
                    4.0 * PI - lens,
                    100.0 - 8.0 * PI + lens,
                ],
            ),
            (
                "a line over an ellipse",
                top,
                [
                    flat(5.0, [3.0, 2.0]),
                    across([5.0, 0.0, 1.0], [5.0, 10.0, 1.0]),
                ],
                [3.0 * PI, 3.0 * PI, 50.0 - 3.0 * PI, 50.0 - 3.0 * PI],
            ),
            (
                "the equator over a circle",
                round,
                [
                    whole_turn(
                        [-out, 0.0, 0.0],
                        [[-1.0, 0.0, 0.0], z],
                        [small; 2],
                        from,
                        way,
                    ),
                    whole_turn([0.0; 3], [z, x], [big; 2], 0.0, Sense::Forward),
                ],
                [half, half, 0.5 * whole - half, 0.5 * whole - half],
            ),
        ];
        for (name, (body, face), mut cuts, mut want) in cases {
            want.sort_by(f64::total_cmp);
            let all: f64 = want.iter().sum();
            assert!((all - area(body, face)).abs() < 1e-9 * all, "{name}: {all}");
            let copy = scx_bodyq::nurbs_twin(body, &[]).unwrap().body;
            for (kind, body) in [("as made", body), ("as a spline", &copy)] {
                // an ellipse on a plane has no exact pcurve and is unsupported there
                if name == "a line over an ellipse" && kind == "as made" {
                    continue;
                }
                for order in ["first", "second"] {
                    let name = format!("{name}, {kind}, from {from}, {way:?}, {order}");
                    let r = run(body, face, &cuts).unwrap_or_else(|e| panic!("{name}: {e:?}"));
                    assert_areas(&r, &want);
                    assert_eq!(r.done.body.faces().len(), body.faces().len() + 3, "{name}");
                    let mut scratch = Scratch::new();
                    let (settings, stop) = (Settings::new(), Stop::new());
                    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                    let full = scx_check::check(&r.done.body, &mut cx, scx_check::Scope::Full);
                    let full = full.unwrap();
                    assert!(full.is_clean(), "{name}: {full:?}");
                    cuts.reverse();
                }
            }
        }
    }
}

/// A whole turn on a closed spline face that starts at the seam, a hair to either side of it or a quarter on, whichever
/// way it runs (#4791): the equator of a ball with a small circle over it, and a circle round a post with a line up its
/// wall. The turn meets the seam, which is at `+x`, as well as the other curve.
#[test]
fn a_whole_turn_that_starts_at_a_seam_is_cut_as_on_the_analytic_face() {
    let doc = Document::default();
    let (r, small, high) = (60.0_f64, 10.0_f64, 50.0_f64);
    let mm = Length::from_mm;
    let ball = sphere(&frame([0.0; 3]), mm(r), &doc).unwrap();
    let post = cylinder(&frame([0.0; 3]), mm(r), mm(high), &doc).unwrap();
    let (x, y, z) = ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
    let out = (r * r - small * small).sqrt();
    let (half, whole) = (PI * r * (r - out), 4.0 * PI * r * r);
    let up = Line::through(Point3::new(0.0, r, 0.0), Point3::new(0.0, r, high)).unwrap();
    let up = Cut::over(Curve::Line(up), Extent1d::new(0.0, 1.0).unwrap());
    for (from, way) in [0.0, 1e-10, -1e-10, 1e-6, -1e-6, 0.5 * PI]
        .into_iter()
        .flat_map(|from| [(from, Sense::Forward), (from, Sense::Reversed)])
    {
        let round = |at: f64| whole_turn([0.0, 0.0, at], [z, x], [r; 2], from, way);
        let cap = whole_turn([0.0, out, 0.0], [y, z], [small; 2], 0.7, Sense::Forward);
        let cases = [
            (
                "over the equator",
                (&ball.body, ball.faces.face),
                [round(0.0), cap],
                vec![half, half, 0.5 * whole - half, 0.5 * whole - half],
            ),
            (
                "up the post",
                (&post.body, post.faces.wall),
                [round(20.0), up.clone()],
                [20.0, 30.0, 60.0, 90.0].map(|h| 0.5 * PI * r * h).to_vec(),
            ),
        ];
        for (name, (body, face), mut cuts, want) in cases {
            let copy = scx_bodyq::nurbs_twin(body, &[]).unwrap().body;
            for (kind, body) in [("as made", body), ("as a spline", &copy)] {
                for order in ["first", "second"] {
                    let name = format!("{name}, {kind}, from {from}, {way:?}, {order}");
                    let r = run(body, face, &cuts).unwrap_or_else(|e| panic!("{name}: {e:?}"));
                    assert_areas(&r, &want);
                    let (mut scratch, settings, stop) =
                        (Scratch::new(), Settings::new(), Stop::new());
                    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                    let full = scx_check::check(&r.done.body, &mut cx, scx_check::Scope::Full);
                    let full = full.unwrap();
                    assert!(full.is_clean(), "{name}: {full:?}");
                    cuts.reverse();
                }
            }
        }
    }
}

/// The turn read again from its first meet is paid for as the first reading is: with any less than the whole takes,
/// the answer is the spent budget. One that starts at the meet is read once and takes less.
#[test]
fn a_turn_read_again_is_paid_for() {
    let (cube, top) = cube();
    let body = scx_bodyq::nurbs_twin(&cube, &[]).unwrap().body;
    let (x, z) = ([1.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
    let least = |from: f64| {
        let l = Line::through(Point3::new(0.0, 0.5, 1.0), Point3::new(1.0, 0.5, 1.0)).unwrap();
        let cuts = [
            whole_turn([0.5, 0.5, 1.0], [z, x], [0.2; 2], from, Sense::Forward),
            Cut::over(Curve::Line(l), Extent1d::new(0.0, 1.0).unwrap()),
        ];
        assert_spent(&format!("from {from}"), &body, top, &cuts, 4)
    };
    let (once, twice) = (least(0.0), least(0.3));
    assert!(once < twice, "{once} {twice}");
}

// A NURBS patch split by curves on it (PF105, the pin's `split_face_by_curves` on a B-spline
// face): the biquadratic Bezier patch `S` over `[0, 1]^2`, doubly curved, its pieces'
// areas judged against Gauss quadrature of `|S_u x S_v|` over their uv quadrilaterals, from
// the patch's own Bernstein form here (independent of the kernel's evaluation).

/// The patch's control points: a 2 by 2 square lifted into a saddle-dome.
const POLES: [[[f64; 3]; 3]; 3] = [
    [[0.0, 0.0, 0.0], [0.0, 1.0, 0.6], [0.0, 2.0, 0.1]],
    [[1.0, 0.0, 0.5], [1.0, 1.0, 1.2], [1.0, 2.0, 0.4]],
    [[2.0, 0.0, -0.2], [2.0, 1.0, 0.7], [2.0, 2.0, 0.3]],
];

fn bern2(t: f64) -> [f64; 3] {
    [(1.0 - t) * (1.0 - t), 2.0 * t * (1.0 - t), t * t]
}

fn dbern2(t: f64) -> [f64; 3] {
    [-2.0 * (1.0 - t), 2.0 - 4.0 * t, 2.0 * t]
}

/// `|S_u x S_v|` at `(u, v)`.
fn speed(u: f64, v: f64) -> f64 {
    let (bu, bv, du, dv) = (bern2(u), bern2(v), dbern2(u), dbern2(v));
    let (mut su, mut sv) = ([0.0; 3], [0.0; 3]);
    for i in 0..3 {
        for j in 0..3 {
            for k in 0..3 {
                su[k] += du[i] * bv[j] * POLES[i][j][k];
                sv[k] += bu[i] * dv[j] * POLES[i][j][k];
            }
        }
    }
    let n = [
        su[1] * sv[2] - su[2] * sv[1],
        su[2] * sv[0] - su[0] * sv[2],
        su[0] * sv[1] - su[1] * sv[0],
    ];
    (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt()
}

/// Gauss-Legendre nodes and weights on `[0, 1]`, `n` of them (Newton on `P_n`).
fn gauss(n: usize) -> Vec<(f64, f64)> {
    (1..=n)
        .map(|i| {
            let mut x = fmath::cos(PI * (i as f64 - 0.25) / (n as f64 + 0.5));
            let mut dp = 0.0;
            for _ in 0..100 {
                let (mut p0, mut p1) = (1.0, x);
                for k in 2..=n {
                    let p2 = ((2 * k - 1) as f64 * x * p1 - (k - 1) as f64 * p0) / k as f64;
                    (p0, p1) = (p1, p2);
                }
                dp = n as f64 * (x * p1 - p0) / (x * x - 1.0);
                let dx = p1 / dp;
                x -= dx;
                if dx.abs() < 1e-16 {
                    break;
                }
            }
            let w = 2.0 / ((1.0 - x * x) * dp * dp);
            (0.5 * (x + 1.0), 0.5 * w)
        })
        .collect()
}

/// The patch's area over the uv quadrilateral `q` (counter-clockwise), by Gauss quadrature
/// through its bilinear map from the unit square.
fn quad_area(q: [[f64; 2]; 4]) -> f64 {
    let g = gauss(40);
    let mut sum = 0.0;
    for &(s, ws) in &g {
        for &(t, wt) in &g {
            let at = |k: usize| {
                q[0][k] * (1.0 - s) * (1.0 - t)
                    + q[1][k] * s * (1.0 - t)
                    + q[2][k] * s * t
                    + q[3][k] * (1.0 - s) * t
            };
            let ds = |k: usize| (q[1][k] - q[0][k]) * (1.0 - t) + (q[2][k] - q[3][k]) * t;
            let dt = |k: usize| (q[3][k] - q[0][k]) * (1.0 - s) + (q[2][k] - q[1][k]) * s;
            let jac = ds(0) * dt(1) - ds(1) * dt(0);
            sum += ws * wt * jac.abs() * speed(at(0), at(1));
        }
    }
    sum
}

fn patch_surface() -> scx_nurbs_surface::NurbsSurface<3> {
    let k = || scx_nurbs::KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let pts = POLES.iter().flatten().copied().collect();
    scx_nurbs_surface::NurbsSurface::new(
        k(),
        k(),
        scx_nurbs_surface::Net::new(3, 3, pts).unwrap(),
        None,
    )
    .unwrap()
}

/// The patch as a one-face sheet: four iso edges, pcurves the uv square's sides.
fn patch() -> (Brep, FaceId) {
    use scx_brep::{
        Draft, EdgeGeom, EdgeShape, EdgeUse, FaceRecord, LoopRecord, RegionId, ShellRecord,
        UseGeom, VertexRecord,
    };
    use scx_curve::{Curve2, Line2};
    use scx_num::vector2d::{Point2, Vec2};
    use scx_nurbs_surface::ParamAxis;
    use std::sync::Arc;
    let n = patch_surface();
    let surface = scx_surface::Surface::Nurbs(Arc::new(n.clone()));
    let doc = Document::default();
    let mut draft = Draft::new();
    let shell = draft
        .add_shell(ShellRecord::new(RegionId::OUTSIDE))
        .unwrap();
    let corners = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
    let vs: Vec<_> = corners
        .iter()
        .map(|c| {
            draft
                .add_vertex(VertexRecord::new(surface.point(Point2::new(c[0], c[1]))))
                .unwrap()
        })
        .collect();
    let unit = Extent1d::new(0.0, 1.0).unwrap();
    // (iso axis, at, origin, direction, sense, ends): v = 0, u = 1, v = 1, u = 0.
    let sides = [
        (
            ParamAxis::V,
            0.0,
            [0.0, 0.0],
            [1.0, 0.0],
            Sense::Forward,
            [vs[0], vs[1]],
        ),
        (
            ParamAxis::U,
            1.0,
            [1.0, 0.0],
            [0.0, 1.0],
            Sense::Forward,
            [vs[1], vs[2]],
        ),
        (
            ParamAxis::V,
            1.0,
            [0.0, 1.0],
            [1.0, 0.0],
            Sense::Reversed,
            [vs[3], vs[2]],
        ),
        (
            ParamAxis::U,
            0.0,
            [0.0, 0.0],
            [0.0, 1.0],
            Sense::Reversed,
            [vs[0], vs[3]],
        ),
    ];
    let mut uses = Vec::new();
    for (axis, t, o, d, sense, ends) in sides {
        let iso = n.iso(axis, t).unwrap();
        let edge = draft
            .add_edge(EdgeGeom::new(
                EdgeShape::Curve {
                    curve: Curve::Nurbs(Arc::new(iso)),
                    interval: unit,
                },
                ends,
            ))
            .unwrap();
        let line = Line2::new(Point2::new(o[0], o[1]), Vec2::new(d[0], d[1])).unwrap();
        uses.push(EdgeUse::new(
            edge,
            sense,
            UseGeom::Pcurve {
                curve: Curve2::Line(line),
                interval: unit,
            },
        ));
    }
    let face = draft
        .add_face(FaceRecord::new(
            surface,
            [shell, shell],
            vec![LoopRecord::new(uses)],
        ))
        .unwrap();
    let (body, _) = draft.finish(&doc).map_err(|e| e.cause).unwrap();
    (body, face)
}

/// The image on the patch of the uv polyline `uv` (closed when its ends agree): one
/// quartic Bezier piece per side, exact (the patch's Bernstein form along a uv line,
/// blossomed), joined into one B-spline.
fn image(uv: &[[f64; 2]]) -> Cut {
    // B_i(x(t)) along x from a to b as quadratic Bernstein coefficients in t: the blossom
    // of B_i at (a, a), (a, b), (b, b).
    let blossom = |a: f64, b: f64| -> [[f64; 3]; 3] {
        let f = |x: f64, y: f64| [(1.0 - x) * (1.0 - y), x * (1.0 - y) + y * (1.0 - x), x * y];
        let (p, q, r) = (f(a, a), f(a, b), f(b, b));
        [[p[0], q[0], r[0]], [p[1], q[1], r[1]], [p[2], q[2], r[2]]]
    };
    let binom = [[1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [1.0, 2.0, 1.0]];
    let b4 = [1.0, 4.0, 6.0, 4.0, 1.0];
    let mut points: Vec<[f64; 3]> = Vec::new();
    for w in uv.windows(2) {
        let (bu, bv) = (blossom(w[0][0], w[1][0]), blossom(w[0][1], w[1][1]));
        let mut seg = [[0.0; 3]; 5];
        for i in 0..3 {
            for j in 0..3 {
                for a in 0..3 {
                    for b in 0..3 {
                        let c = binom[2][a] * binom[2][b] / b4[a + b] * bu[i][a] * bv[j][b];
                        for k in 0..3 {
                            seg[a + b][k] += c * POLES[i][j][k];
                        }
                    }
                }
            }
        }
        let skip = usize::from(!points.is_empty());
        points.extend(seg.iter().skip(skip));
    }
    let pieces = uv.len() - 1;
    let mut knots = vec![0.0; 5];
    for p in 1..pieces {
        knots.extend([p as f64; 4]);
    }
    knots.extend([pieces as f64; 5]);
    let kv = scx_nurbs::KnotVector::new(4, knots).unwrap();
    Cut::whole(Curve::Nurbs(Arc::new(
        scx_nurbs::NurbsCurve::new(kv, points, None).unwrap(),
    )))
}

/// The regions' areas sum to the patch's (to rounding: the pieces share each cut), and each
/// matches its quadrature `want` to within the cut's length (under 3) times the zone: a
/// fitted pcurve lies within the zone of its curve.
fn assert_patch(r: &Imprinted, want: &[f64]) {
    let whole = quad_area([[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]]);
    let got = areas(r);
    let sum: f64 = got.iter().sum();
    assert!(
        (sum - whole).abs() <= 1e-9 * whole,
        "{got:?} sum {sum} against {whole}"
    );
    let mut want = want.to_vec();
    want.sort_by(f64::total_cmp);
    assert_eq!(got.len(), want.len(), "{got:?} against {want:?}");
    for (g, w) in got.iter().zip(&want) {
        assert!((g - w).abs() <= 3.0 * 1e-5, "{got:?} against {want:?}");
    }
}

#[test]
fn a_nurbs_patch_is_split_by_an_iso_curve() {
    let (body, face) = patch();
    let iso = patch_surface()
        .iso(scx_nurbs_surface::ParamAxis::U, 0.4)
        .unwrap();
    let cut = Cut::whole(Curve::Nurbs(Arc::new(iso)));
    let r = run(&body, face, &[cut]).unwrap();
    assert_eq!(r.regions.len(), 2);
    assert_patch(
        &r,
        &[
            quad_area([[0.0, 0.0], [0.4, 0.0], [0.4, 1.0], [0.0, 1.0]]),
            quad_area([[0.4, 0.0], [1.0, 0.0], [1.0, 1.0], [0.4, 1.0]]),
        ],
    );
    // Two new vertices on the v = 0 and v = 1 edges, which split: 6 vertices, 7 edges.
    assert_eq!(counts(&r.done.body), (6, 7, 2));
}

#[test]
fn a_nurbs_patch_is_split_by_a_general_curve() {
    let (body, face) = patch();
    let cut = image(&[[0.0, 0.2], [1.0, 0.7]]);
    let r = run(&body, face, &[cut]).unwrap();
    assert_patch(
        &r,
        &[
            quad_area([[0.0, 0.0], [1.0, 0.0], [1.0, 0.7], [0.0, 0.2]]),
            quad_area([[0.0, 0.2], [1.0, 0.7], [1.0, 1.0], [0.0, 1.0]]),
        ],
    );
    assert_eq!(counts(&r.done.body), (6, 7, 2));
    // The same curve over a stretch of it that ends inside the patch hangs.
    let half = Cut::over(
        image(&[[0.0, 0.2], [1.0, 0.7]]).curve().clone(),
        Extent1d::new(0.0, 0.5).unwrap(),
    );
    assert_eq!(
        run(&body, face, &[half]).err().unwrap(),
        BooleanError::Refused(BooleanRefusal::Cut(CutRefusal::Dangles(0)))
    );
}

#[test]
fn a_nurbs_patch_is_split_by_a_closed_loop() {
    let (body, face) = patch();
    let q = [[0.3, 0.3], [0.7, 0.35], [0.65, 0.7], [0.25, 0.6]];
    let cut = image(&[q[0], q[1], q[2], q[3], q[0]]);
    let r = run(&body, face, &[cut]).unwrap();
    let whole = quad_area([[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]]);
    let inner = quad_area(q);
    assert_patch(&r, &[inner, whole - inner]);
    // The loop is one edge on one new vertex, a loop of the outer face.
    assert_eq!(counts(&r.done.body), (5, 5, 2));
}

/// A cubic spline lying on the cube's top, from its x = 0 edge to its x = 1 edge, its control
/// points evenly spaced in x (row PF101: a round's rail on a planar wall): read in the face's
/// uv, it cuts the face in two. With `x` linear in the parameter, the area under it is the
/// mean of its control points' `y` (each Bernstein basis integrates to 1/4): 0.45 and 0.55,
/// each within the cut's length (under 2) times the zone.
#[test]
fn a_spline_lying_on_a_plane_face_cuts_it_in_two() {
    let (body, top) = cube();
    let ys = [0.3, 0.7, 0.2, 0.6];
    let points: Vec<[f64; 3]> = ys
        .iter()
        .enumerate()
        .map(|(i, &y)| [i as f64 / 3.0, y, 1.0])
        .collect();
    let kv = scx_nurbs::KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let cut = Cut::whole(Curve::Nurbs(Arc::new(
        scx_nurbs::NurbsCurve::new(kv, points, None).unwrap(),
    )));
    let r = run(&body, top, &[cut]).unwrap();
    assert_eq!(r.regions.len(), 2);
    let got = areas(&r);
    let sum: f64 = got.iter().sum();
    assert!((sum - 1.0).abs() <= 1e-9, "{got:?}");
    for (g, w) in got.iter().zip([0.45, 0.55]) {
        assert!((g - w).abs() <= 2.0 * 1e-5, "{got:?}");
    }
    // the two side edges it meets are cut: 10 vertices, 15 edges, 7 faces
    assert_eq!(counts(&r.done.body), (10, 15, 7));
    assert!((volume(&r.done.body) - 1.0).abs() <= 1e-9);
}

/// Row PF8635: an arc on a cap from one vertex of its rim to another, tangent to the rim at
/// both and bending off it into the cap, as a base cuts the round of a wall's top edge that runs
/// past it. The arc and each piece of the rim share both ends and leave them along one line: the
/// piece round the back the opposite way, the one beside it the same way, told apart by their
/// bends alone. Truth: the lune between them is the rim's segment less the cubic's, whose areas
/// over their chord are `a - sin a cos a` and an integral of the cubic, with `a` half its angle.
#[test]
fn an_arc_tangent_to_a_rim_at_both_ends_cuts_a_lune_from_its_cap() {
    let (can, top) = can();
    let wall = can
        .faces()
        .find(|f| matches!(f.surface(), scx_surface::Surface::Cylinder(_)))
        .unwrap()
        .id();
    let a = 0.6_f64;
    let (sin, cos) = (fmath::sin(a), fmath::cos(a));
    // `middle` 0 leaves the wall's seam between the ends, a vertex of the rim there
    for (middle, back) in [(2.0, 0.7), (0.0, 0.7), (2.0, 0.95)] {
        let rim = |t: f64, z: f64| [fmath::cos(middle + t), fmath::sin(middle + t), z];
        let up = |t: f64| {
            let [p, q] = [rim(t, 0.0), rim(t, 1.0)].map(|[x, y, z]| Point3::new(x, y, z));
            let over = Extent1d::new(0.0, 1.0).unwrap();
            Cut::over(Curve::Line(Line::through(p, q).unwrap()), over)
        };
        let split = run(&can, wall, &[up(-a), up(a)]).unwrap().done.body;
        // the cubic nearest the rim has handles 4/3 tan(a/2): shorter ones bend off it inside
        let h = back * 4.0 / 3.0 * fmath::tan(0.5 * a);
        let handle = |t: f64, way: f64| {
            let p = rim(t, 1.0);
            [p[0] - way * h * p[1], p[1] + way * h * p[0], 1.0]
        };
        let points = vec![rim(-a, 1.0), handle(-a, 1.0), handle(a, -1.0), rim(a, 1.0)];
        let kv =
            scx_nurbs::KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let cut = Cut::whole(Curve::Nurbs(Arc::new(
            scx_nurbs::NurbsCurve::new(kv, points, None).unwrap(),
        )));
        let r = run(&split, top, &[cut]).unwrap();
        let cubic = 9.0 * h * sin * (h * cos / 10.0 + 4.0 * (sin - h * cos) / 30.0);
        let lune = a - sin * cos - cubic;
        assert_areas(&r, &[lune, PI - lune]);
        assert!((volume(&r.done.body) - PI).abs() <= 1e-9);
    }
}

/// PF8341: a line along a net wall, inside it by the zone itself. A net's points are read more
/// coarsely than the pcurve's fit asks, so whether the line is on the face is undecided, and the
/// imprint says that, not that the line is off the face. A thousandth past the zone it is off the
/// face; at half the zone it is on it, and splits it there and at its seam into
/// two halves.
#[test]
fn a_line_the_zone_off_a_net_wall_is_undecided_not_off_the_face() {
    let doc = Document::default();
    let (r, h) = (5.0, 60.0);
    let made = cylinder(
        &frame([0.0; 3]),
        Length::from_mm(r),
        Length::from_mm(h),
        &doc,
    )
    .unwrap();
    let body = scx_bodyq::nurbs_twin(&made.body, &[]).unwrap().body;
    let side = made.faces.wall;
    assert!(matches!(
        body.face(side).unwrap().surface(),
        scx_surface::Surface::Nurbs(_)
    ));
    let zone = doc.resolution().zone().mm();
    let cut = |off: f64| {
        let l =
            Line::through(Point3::new(off - r, 0.0, 0.0), Point3::new(off - r, 0.0, h)).unwrap();
        let c = Cut::over(Curve::Line(l), Extent1d::new(0.0, 1.0).unwrap());
        run(&body, side, &[c])
    };
    assert_eq!(
        cut(zone).err().unwrap(),
        BooleanError::Unsupported(BooleanUnsupported::Cut(CutUnsupported::Undecided(0)))
    );
    assert_eq!(
        cut(1.001 * zone).err().unwrap(),
        BooleanError::Refused(BooleanRefusal::Cut(CutRefusal::OffFace(0)))
    );
    let on = cut(0.5 * zone).unwrap();
    // opposite the seam: half the wall either side
    assert_areas(&on, &[PI * r * h, PI * r * h]);
}

/// A curve that cuts nothing of the face is refused after it was read against the boundary: that
/// work is noted, on a plane's route (a line inside a hole) and on the uv route (the same line as a
/// spline), so a caller that drops the curve and asks again can charge it.
#[test]
fn the_work_of_a_refused_imprint_is_noted() {
    let doc = Document::default();
    let (body, top) = cube();
    let holed = run(&body, top, &[circle([0.5, 0.5, 1.0], 0.3)]).unwrap();
    // the ring round the disc
    let ring = holed
        .regions
        .iter()
        .map(|r| r.face)
        .find(|f| holed.done.body.face(*f).unwrap().loops().len() == 2)
        .unwrap();
    let ends = [[0.4, 0.5, 1.0], [0.6, 0.5, 1.0]].map(|p| Point3::new(p[0], p[1], p[2]));
    let straight = Curve::Line(Line::through(ends[0], ends[1]).unwrap());
    let long = Extent1d::new(0.0, 1.0).unwrap();
    let spline = Curve::Nurbs(Arc::new(straight.nurbs_over(long).unwrap()));
    for (name, curve) in [("line", straight), ("spline", spline)] {
        let cut = Cut::over(curve, long);
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let refused = imprint_curves(&holed.done.body, ring, &[cut], &mut cx).unwrap_err();
        assert!(
            matches!(
                refused,
                BooleanError::Refused(BooleanRefusal::Cut(CutRefusal::Misses(0)))
            ),
            "{name}: {refused}"
        );
        assert!(cx.scratch.unreported() > 0, "{name}");
        assert_eq!(cx.scratch.charged(), 0, "{name}");
    }
}

/// Two pieces of one curve may share an end a rounding over each other: they are one curve, in all as
/// long as the resolution. Past it they overlap, however many of a curve's quarters the stretch lies
/// in: the circle's is centred on the end of one, less than the resolution on either side.
#[test]
fn two_pieces_of_a_curve_share_at_most_the_resolution() {
    let (body, top) = cube();
    let zone = body.resolution().zone().mm();
    let drawn = |shared: f64| {
        let l = Line::through(Point3::new(0.3, 0.0, 1.0), Point3::new(0.3, 1.0, 1.0)).unwrap();
        let over = |a: f64, b: f64| Cut::over(Curve::Line(l), Extent1d::new(a, b).unwrap());
        run(&body, top, &[over(-1.0, 0.5), over(0.5 - shared, 2.0)])
    };
    let r = 0.2;
    let c = Circle::new(frame([0.5, 0.5, 1.0]), Length::from_mm(r), Sense::Forward).unwrap();
    let round = |shared: f64| {
        let over = |a: f64, b: f64| Cut::over(Curve::Circle(c), Extent1d::new(a, b).unwrap());
        let half = 0.5 * shared / r;
        run(
            &body,
            top,
            &[over(0.0, 0.5 * PI + half), over(0.5 * PI - half, TAU)],
        )
    };
    let hole = PI * r * r;
    for k in [0.0, 0.9] {
        assert_areas(&drawn(k * zone).unwrap(), &[0.3, 0.7]);
        assert_areas(&round(k * zone).unwrap(), &[hole, 1.0 - hole]);
    }
    let overlap = BooleanError::Refused(BooleanRefusal::Cut(CutRefusal::Overlap([0, 1])));
    for k in [1.1, 1.8] {
        assert_eq!(drawn(k * zone).err().unwrap(), overlap, "{k}");
        assert_eq!(round(k * zone).err().unwrap(), overlap, "{k}");
    }
}

/// The same on circles down to twice the resolution, in either order: a stretch shared by the two arcs at
/// one end is as long as it is, though they join within the resolution at the other. At the limit and
/// under it they close the circle; past it they are drawn twice; a gap wider than it leaves an end that
/// meets nothing. So does a line of two pieces, square to the block or not.
#[test]
fn two_arcs_of_a_tiny_circle_share_at_most_the_resolution() {
    let (body, top) = cube();
    let zone = body.resolution().zone().mm();
    let refused = |c| BooleanError::Refused(BooleanRefusal::Cut(c));
    for size in [2.0, 10.0, 100.0] {
        let r = size * zone;
        let c = Circle::new(frame([0.5, 0.5, 1.0]), Length::from_mm(r), Sense::Forward).unwrap();
        let over = |a: f64, b: f64| Cut::over(Curve::Circle(c), Extent1d::new(a, b).unwrap());
        // `k` of the resolution shared about the angle a half pi, a gap under 0
        let arcs = |k: f64, swap: bool| {
            let half = 0.5 * k * zone / r;
            let mut cuts = [over(0.0, 0.5 * PI + half), over(0.5 * PI - half, TAU)];
            if swap {
                cuts.reverse();
            }
            run(&body, top, &cuts)
        };
        for swap in [false, true] {
            for k in [-0.9, 0.0, 0.9, 0.999] {
                let made = arcs(k, swap).unwrap();
                assert_eq!(made.regions.len(), 2, "{size} {k}");
            }
            for k in [1.001, 1.00125, 1.1, 1.8, 5.0] {
                assert_eq!(
                    arcs(k, swap).err(),
                    Some(refused(CutRefusal::Overlap([0, 1]))),
                    "{size} {k}"
                );
            }
            assert!(
                matches!(
                    arcs(-1.9, swap),
                    Err(BooleanError::Refused(BooleanRefusal::Cut(
                        CutRefusal::Dangles(_)
                    )))
                ),
                "{size}"
            );
        }
        // half the overlap at either end of the two: what they share is the sum
        let both = |k: f64| {
            let half = 0.25 * k * zone / r;
            run(
                &body,
                top,
                &[over(-half, PI + half), over(PI - half, TAU + half)],
            )
        };
        assert_eq!(both(0.9).unwrap().regions.len(), 2);
        assert_eq!(both(1.1).err(), Some(refused(CutRefusal::Overlap([0, 1]))));
    }
    // drawn the other way round, both or one: the circle seen from below, and the reversed one
    let (at, u) = (Point3::new(0.5, 0.5, 1.0), Vec3::new(1.0, 0.0, 0.0));
    let up = Vec3::new(0.0, 0.0, 1.0);
    for size in [2.0, 10.0, 100.0] {
        let r = size * zone;
        let arc = |z: Vec3, sense: Sense, r: f64, a: f64, b: f64| {
            let c = Circle::new(Frame::new(at, z, u).unwrap(), Length::from_mm(r), sense).unwrap();
            Cut::over(Curve::Circle(c), Extent1d::new(a, b).unwrap())
        };
        for (k, builds) in [(-0.9, true), (0.9, true), (1.1, false), (1.8, false)] {
            let half = 0.5 * k * zone / r;
            let (first, rest) = ([0.0, 0.5 * PI + half], [0.5 * PI - half, TAU]);
            for (what, cuts) in [
                (
                    "from below",
                    [first, rest].map(|[a, b]| arc(-up, Sense::Forward, r, a, b)),
                ),
                (
                    "reversed",
                    [first, rest].map(|[a, b]| arc(up, Sense::Reversed, r, a, b)),
                ),
                (
                    "one from below",
                    [
                        arc(up, Sense::Forward, r, first[0], first[1]),
                        arc(-up, Sense::Forward, r, 0.0, 1.5 * PI + half),
                    ],
                ),
            ] {
                let made = run(&body, top, &cuts);
                if builds {
                    assert_eq!(made.unwrap().regions.len(), 2, "{what} {size} {k}");
                } else {
                    let want = Some(refused(CutRefusal::Overlap([0, 1])));
                    assert_eq!(made.err(), want, "{what} {size} {k}");
                }
            }
        }
        // radii 0.6 of the resolution apart: where one ends and the other starts is not told so closely
        let near = [
            arc(up, Sense::Forward, r, 0.0, PI),
            arc(up, Sense::Forward, r + 0.6 * zone, PI, TAU),
        ];
        let want = Some(refused(CutRefusal::Overlap([0, 1])));
        assert_eq!(run(&body, top, &near).err(), want, "{size}");
    }
    // a line over the face in two, the first piece short
    for turn in [0.0, 0.3, 1.1] {
        let u = Vec3::new(fmath::cos(turn), fmath::sin(turn), 0.0);
        let at = |t: f64| Point3::new(0.5, 0.5, 1.0) + u * t;
        let piece = |a: f64, b: f64| {
            let line = Line::through(at(a), at(b)).unwrap();
            Cut::over(Curve::Line(line), Extent1d::new(0.0, 1.0).unwrap())
        };
        let lines = |k: f64, swap: bool| {
            let mut cuts = [piece(-1.0, 0.0), piece(-k * zone, 1.0)];
            if swap {
                cuts.reverse();
            }
            run(&body, top, &cuts)
        };
        for swap in [false, true] {
            for k in [0.0, 0.9] {
                assert_eq!(lines(k, swap).unwrap().regions.len(), 2, "{turn} {k}");
            }
            for k in [1.1, 1.8] {
                assert_eq!(
                    lines(k, swap).err(),
                    Some(refused(CutRefusal::Overlap([0, 1]))),
                    "{turn} {k}"
                );
            }
        }
    }
}

/// A circle of ten resolutions tilted to the face, all of it within the resolution of it, in two arcs that
/// share `k` of the resolution at one end and leave a gap of 0.6 at the other. Which way the second arc's
/// frame is turned in the circle's own plane, or that it is seen from below, tells nothing else: the
/// tilted circle, seen from above, is an oval, on which the angles are not the parameters'.
#[test]
fn arcs_of_a_tilted_circle_share_what_they_do_on_the_circle() {
    let (body, top) = cube();
    let zone = body.resolution().zone().mm();
    let r = 10.0 * zone;
    let y = Vec3::new(0.0, 1.0, 0.0);
    for (tilt, ks) in [
        (0.08, vec![(0.5, true), (0.995, true), (1.005, false)]),
        (
            1e-4,
            vec![(0.5, true), (0.999_999_99, true), (1.000_000_01, false)],
        ),
    ] {
        let n = Vec3::new(fmath::sin(tilt), 0.0, fmath::cos(tilt));
        let u = Vec3::new(fmath::cos(tilt), 0.0, -fmath::sin(tilt));
        let arc = |n: Vec3, phi: f64, a: f64, b: f64| {
            let x = u * fmath::cos(phi) + y * fmath::sin(phi);
            let f = Frame::new(Point3::new(0.5, 0.5, 1.0), n, x).unwrap();
            let c = Circle::new(f, Length::from_mm(r), Sense::Forward).unwrap();
            Cut::over(Curve::Circle(c), Extent1d::new(a, b).unwrap())
        };
        for (k, joins) in ks {
            for phi in [0.0, 0.25 * PI, 0.5 * PI, 2.0] {
                let first = || arc(n, 0.0, 0.0, 0.88 + 0.1 * k);
                let above = arc(n, phi, 0.88 - phi, TAU - 0.06 - phi);
                let below = arc(-n, phi, 0.06 - TAU + phi, phi - 0.88);
                for cuts in [
                    [first(), above.clone()],
                    [above, first()],
                    [first(), below.clone()],
                    [below, first()],
                ] {
                    let made = run(&body, top, &cuts);
                    let what = format!("{tilt} {k} {phi}");
                    if joins {
                        assert_eq!(made.map(|m| m.regions.len()).ok(), Some(2), "{what}");
                    } else {
                        let twice = BooleanRefusal::Cut(CutRefusal::Overlap([0, 1]));
                        assert_eq!(made.err(), Some(BooleanError::Refused(twice)), "{what}");
                    }
                }
            }
        }
    }
}

/// Two half circles that go on as one another, bent opposite ways or the same way, and a line closing
/// them: tangent at the join, where neither passes from one side of the other to the other. In all
/// directions, so that the ends are rounded either way.
#[test]
fn arcs_of_two_circles_go_on_as_one_another() {
    let (body, top) = cube();
    for k in 0..12 {
        let turn = 0.37 * f64::from(k);
        let u = Vec3::new(fmath::cos(turn), fmath::sin(turn), 0.0);
        let at = |t: f64| Point3::new(0.5, 0.5, 1.0) + u * t;
        let half = |c: f64, r: f64, from: f64| {
            let f = Frame::new(at(c), Vec3::Z, u).unwrap();
            let c = Circle::new(f, Length::from_mm(r), Sense::Forward).unwrap();
            Cut::over(Curve::Circle(c), Extent1d::new(from, from + PI).unwrap())
        };
        let line = |a: f64, b: f64| {
            let l = Line::through(at(a), at(b)).unwrap();
            Cut::over(Curve::Line(l), Extent1d::new(0.0, 1.0).unwrap())
        };
        for (what, cuts) in [
            // an S between -0.2 and 0.2 through the middle, over a line that crosses it there
            (
                "S",
                vec![half(-0.1, 0.1, 0.0), half(0.1, 0.1, PI), line(-0.2, 0.2)],
            ),
            // a spiral: a half of 0.2 on into a half of 0.1
            (
                "spiral",
                vec![half(0.0, 0.2, 0.0), half(-0.1, 0.1, PI), line(0.0, 0.2)],
            ),
        ] {
            let made = run(&body, top, &cuts);
            assert!(made.is_ok(), "{what} {k}: {:?}", made.err());
        }
    }
}

/// A square with rounded corners, its lines and quarter arcs end to end, wherever its arcs start: the
/// pieces are smooth where they meet, and one arc runs over the angle 0.
#[test]
fn lines_and_arcs_drawn_end_to_end_cut_the_shape_they_close() {
    let (body, top) = cube();
    let (h, r) = (0.3, 0.1);
    let k = h - r;
    for turn in [0.0, 0.25 * PI, 0.75 * PI, 1.0] {
        let (sin, cos) = (fmath::sin(turn), fmath::cos(turn));
        let at =
            |x: f64, y: f64| Point3::new(0.5 + cos * x - sin * y, 0.5 + sin * x + cos * y, 1.0);
        let cuts: Vec<Cut> = (0..4_u32)
            .flat_map(|i| {
                let corner = [(k, k), (-k, k), (-k, -k), (k, -k)][i as usize];
                let from = 0.5 * PI * f64::from(i);
                let (s, c) = (fmath::sin(from), fmath::cos(from));
                let side = |t: f64| at(c * h - s * t, s * h + c * t);
                let (p, q) = (side(-k), side(k));
                let line = Line::new(p, (q - p) * (0.5 / k)).unwrap();
                let c = at(corner.0, corner.1);
                let arc = Circle::new(frame([c.x, c.y, c.z]), Length::from_mm(r), Sense::Forward);
                let start = from + turn;
                [
                    Cut::over(Curve::Line(line), Extent1d::new(0.0, 2.0 * k).unwrap()),
                    Cut::over(
                        Curve::Circle(arc.unwrap()),
                        Extent1d::new(start, start + 0.5 * PI).unwrap(),
                    ),
                ]
            })
            .collect();
        let inside = 4.0 * h * h - (4.0 - PI) * r * r;
        assert_areas(&run(&body, top, &cuts).unwrap(), &[inside, 1.0 - inside]);
    }
}

/// A line to a face's inner corner cuts the face there wherever its end lies round the corner,
/// within the coincidence of it. An end short of both edges that meet at the corner is between
/// the ends of neither, and no edge told it (refused `Dangles`, #4489). The face is the unit
/// square less what lies at `x > 1/2` under the line from the corner `(1/2, 1/2)` to `(1, s)`:
/// square to the other edge, blunter and sharper. A line from `(0, y)` to the corner leaves
/// `(y + 1/2) / 4` under it; two of them, their ends apart round the corner, leave a triangle of
/// `1/8` between them. One that stops 2e-5 short, twice the coincidence, hangs still.
#[test]
fn a_line_to_an_inner_corner_ends_on_it_from_every_side() {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let (cube, top) = cube();
    let segment = |a: [f64; 2], b: [f64; 2], back: bool| {
        let (a, b) = if back { (b, a) } else { (a, b) };
        let line = Line::through(Point3::new(a[0], a[1], 1.0), Point3::new(b[0], b[1], 1.0));
        let over = Extent1d::new(0.0, 1.0).unwrap();
        Cut::over(Curve::Line(line.unwrap()), over)
    };
    let corner = [0.5, 0.5];
    let round = [-1.0, 0.0, 1.0].map(|x| [-1.0, 0.0, 1.0].map(|y| [x, y]));
    for s in [0.5, 0.8, 0.1] {
        let out = [
            segment([0.5, 0.0], corner, false),
            segment(corner, [1.0, s], false),
        ];
        let parted = run(&cube, top, &out).unwrap();
        let left = 1.0 - 0.25 * (0.5 + s);
        let body = &parted.done.body;
        let is_left = |f: &FaceId| (area(body, *f) - left).abs() <= 1e-9;
        let mut faces = parted.regions.iter().map(|g| g.face);
        let face = faces.find(is_left).unwrap();
        let mut holds = |cuts: &[Cut], want: &mut [f64], what: &str| {
            let r = run(body, face, cuts).unwrap_or_else(|e| panic!("{s}, {what}: {e:?}"));
            want.sort_by(f64::total_cmp);
            let got = areas(&r);
            assert_eq!(got.len(), want.len(), "{s}, {what}: {got:?}");
            for (g, w) in got.iter().zip(want) {
                assert!((*g - *w).abs() <= 1e-6, "{s}, {what}: {got:?}");
            }
            assert!((volume(&r.done.body) - 1.0).abs() <= 1e-6, "{s}, {what}");
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            scx_check::contract(&r.done.body, &mut cx, scx_check::Contacts::Refused)
                .unwrap_or_else(|e| panic!("{s}, {what}: contract {e:?}"));
        };
        for back in [false, true] {
            for d in [1e-14, 1e-9, 1e-6] {
                for [x, y] in round.into_iter().flatten() {
                    let at = [0.5 + x * d, 0.5 + y * d];
                    let across = [0.5 - x * d, 0.5 - y * d];
                    let what = format!("{x} {y} times {d}, back {back}");
                    // level: where the other edge is level too, the line runs beside it
                    let level = segment([0.0, at[1]], at, back);
                    holds(&[level], &mut [0.25, left - 0.25], &what);
                    let high = segment([0.0, 0.8], at, back);
                    holds(
                        std::slice::from_ref(&high),
                        &mut [0.325, left - 0.325],
                        &what,
                    );
                    let low = segment([0.0, 0.3], across, !back);
                    holds(&[high, low], &mut [0.125, 0.2, left - 0.325], &what);
                }
            }
            for y in [0.5, 0.8] {
                let short = 2e-5 / fmath::hypot(y - 0.5, 0.5);
                let at = [0.5 - 0.5 * short, 0.5 + (y - 0.5) * short];
                let got = run(body, face, &[segment([0.0, y], at, back)]).map(|r| areas(&r));
                assert!(
                    matches!(
                        got,
                        Err(BooleanError::Refused(BooleanRefusal::Cut(
                            CutRefusal::Dangles(0)
                        )))
                    ),
                    "{s}, {y} {back}: {got:?}"
                );
            }
        }
    }
}

/// A line over its own length.
fn stretch(a: Point3, b: Point3) -> Cut {
    Cut::over(
        Curve::Line(Line::through(a, b).unwrap()),
        Extent1d::new(0.0, 1.0).unwrap(),
    )
}

/// The same on a cylinder's wall and on its spline copy, in both modes: the wall of radius 1 and
/// height 1 less the window from angle 2 to 4 up to half its height. A line from above ends short
/// of both edges that meet at the window's corner at angle 2, and leaves 2 on its one side.
#[test]
fn a_line_to_an_inner_corner_of_a_wall_ends_on_it() {
    use scx_num::cert::Proofs;
    let (can, _) = can();
    let is_wall = |f: &scx_brep::Face<'_>| matches!(f.surface(), scx_surface::Surface::Cylinder(_));
    let wall = can.faces().find(is_wall).unwrap().id();
    let on = |a: f64, z: f64| Point3::new(fmath::cos(a), fmath::sin(a), z);
    let rim = Circle::new(frame([0.0, 0.0, 0.5]), Length::from_mm(1.0), Sense::Forward);
    let over = Extent1d::new(2.0, 4.0).unwrap();
    let window = [
        stretch(on(2.0, 0.0), on(2.0, 0.5)),
        Cut::over(Curve::Circle(rim.unwrap()), over),
        stretch(on(4.0, 0.5), on(4.0, 0.0)),
    ];
    let parted = run(&can, wall, &window).unwrap();
    let left = TAU - 1.0;
    let body = &parted.done.body;
    let is_left = |f: &FaceId| (area(body, *f) - left).abs() <= 1e-6;
    let mut faces = parted.regions.iter().map(|g| g.face);
    let face = faces.find(is_left).unwrap();
    let twin = scx_bodyq::nurbs_twin(body, &[]).unwrap().body;
    let doc = Document::default();
    for (name, body) in [("wall", body), ("spline wall", &twin)] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let settings = Settings::new().with_proofs(proofs);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            for d in [0.0, 1e-9, 7e-6] {
                let what = format!("{name}, {proofs:?}, {d}");
                let cut = stretch(on(2.0 - d, 1.0), on(2.0 - d, 0.5 + d));
                let r = imprint_curves(body, face, &[cut], &mut cx)
                    .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                let got = areas(&r);
                assert_eq!(got.len(), 2, "{what}: {got:?}");
                assert!((got[0] - 2.0).abs() <= 1e-5, "{what}: {got:?}");
                assert!((got[1] - (left - 2.0)).abs() <= 1e-5, "{what}: {got:?}");
                scx_check::contract(&r.done.body, &mut cx, scx_check::Contacts::Refused)
                    .unwrap_or_else(|e| panic!("{what}: contract {e:?}"));
            }
            let short = stretch(on(2.0 - 1.5e-5, 1.0), on(2.0 - 1.5e-5, 0.5 + 1.5e-5));
            let got = imprint_curves(body, face, &[short], &mut cx).map(|r| areas(&r));
            assert!(
                matches!(
                    got,
                    Err(BooleanError::Refused(BooleanRefusal::Cut(
                        CutRefusal::Dangles(0)
                    )))
                ),
                "{name}, {proofs:?}: {got:?}"
            );
        }
    }
}

/// An end within the coincidence of two corners goes to the nearer, whichever was made first. Two
/// square islands have corners `1.2e-5` apart along the diagonal. Two lines come from the side and
/// end between them, short of all four edges there, so that no edge tells the end.
#[test]
fn an_end_between_two_corners_goes_to_the_nearer() {
    let (cube, top) = cube();
    let at = |x: f64, y: f64| Point3::new(x, y, 1.0);
    let ring = |lo: f64, hi: f64| {
        let c = [at(lo, lo), at(hi, lo), at(hi, hi), at(lo, hi)];
        [0, 1, 2, 3].map(|i| stretch(c[i], c[(i + 1) % 4]))
    };
    let g = 1.2e-5 * 0.5_f64.sqrt();
    let corners = [at(0.5, 0.5), at(0.5 + g, 0.5 + g)];
    let islands = [ring(0.3, 0.5), ring(0.5 + g, 0.7)];
    for order in [[0, 1], [1, 0]] {
        let cuts = order.map(|i| islands[i].clone()).concat();
        let parted = run(&cube, top, &cuts).unwrap();
        let body = &parted.done.body;
        let mut faces = parted.regions.iter().map(|r| r.face);
        let face = faces
            .find(|f| body.face(*f).unwrap().loops().len() == 3)
            .unwrap();
        for (t, near) in [(0.4, 0), (0.6, 1)] {
            let end = at(0.5 + (t - 0.15) * g, 0.5 + (t + 0.15) * g);
            let starts = [at(0.0, 1.0), at(0.0, 0.9)];
            let what = format!("order {order:?}, {t}");
            let r = run(body, face, &starts.map(|s| stretch(s, end)))
                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
            assert_eq!(r.regions.len(), 2, "{what}");
            let body = &r.done.body;
            for s in starts {
                let ends = body.edges().filter_map(|e| {
                    let [a, b] = e.ends().map(|v| body.vertex(v).unwrap().point());
                    let slant = (a.x - b.x).abs() > 0.4 && (a.y - b.y).abs() > 0.3;
                    match (a.distance(s) <= 1e-9, b.distance(s) <= 1e-9) {
                        (true, _) if slant => Some(b),
                        (_, true) if slant => Some(a),
                        _ => None,
                    }
                });
                let ends: Vec<Point3> = ends.collect();
                assert_eq!(ends, [corners[near]], "{what}");
            }
            let doc = Document::default();
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            scx_check::contract(body, &mut cx, scx_check::Contacts::Refused)
                .unwrap_or_else(|e| panic!("{what}: contract {e:?}"));
        }
    }
}

/// The look for a corner is paid for: with less than the whole imprint takes the answer is the
/// spent budget, never that the line hangs, and a stop comes out as one. A face with more corners
/// costs more to look at where none is near.
#[test]
fn the_look_for_a_corner_is_paid_for() {
    let doc = Document::default();
    let (cube, top) = cube();
    let at = |x: f64, y: f64| Point3::new(x, y, 1.0);
    let out = [
        stretch(at(0.5, 0.0), at(0.5, 0.5)),
        stretch(at(0.5, 0.5), at(1.0, 0.5)),
    ];
    let parted = run(&cube, top, &out).unwrap();
    let body = &parted.done.body;
    let mut faces = parted.regions.iter().map(|g| g.face);
    let face = faces.find(|f| area(body, *f) > 0.5).unwrap();
    let cut = [stretch(at(0.0, 0.8), at(0.5 - 1e-6, 0.5 + 1e-6))];
    let under = |limit: u64, stopped: bool| {
        let settings = Settings::new().with_budget(limit);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        if stopped {
            stop.set();
        }
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        imprint_curves(body, face, &cut, &mut cx).map(|r| r.regions.len())
    };
    let (mut less, mut enough) = (0, 1 << 24);
    assert_eq!(under(enough, false), Ok(2));
    assert_eq!(under(enough, true), Err(BooleanError::Cancelled));
    while enough - less > 1 {
        let mid = less.midpoint(enough);
        if under(mid, false).is_ok() {
            enough = mid;
        } else {
            less = mid;
        }
    }
    let step = usize::try_from(enough / 2000 + 1).unwrap();
    let near = enough.saturating_sub(300)..enough;
    for limit in (0..enough).step_by(step).chain(near) {
        let got = under(limit, false);
        assert!(
            matches!(got, Err(BooleanError::Exhausted { .. })),
            "{limit} of {enough}: {got:?}"
        );
    }
    // a line that hangs in the middle, on faces of 12 and of 24 corners, whose sides are all clear of it
    let work = |n: u32| {
        let round = |i: u32| {
            let a = TAU * f64::from(i % n) / f64::from(n);
            at(0.5 + 0.4 * fmath::cos(a), 0.5 + 0.4 * fmath::sin(a))
        };
        let sides: Vec<Cut> = (0..n).map(|i| stretch(round(i), round(i + 1))).collect();
        let parted = run(&cube, top, &sides).unwrap();
        let body = &parted.done.body;
        let mut faces = parted.regions.iter();
        let face = faces.find(|g| g.inside.distance(at(0.5, 0.5)) < 0.25);
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let hang = stretch(at(0.5, 0.45), at(0.5, 0.55));
        let got = imprint_curves(body, face.unwrap().face, &[hang], &mut cx);
        assert!(got.is_err());
        cx.scratch.unreported()
    };
    // both ends are held against each corner
    assert!(work(24) >= work(12) + 24);
}

/// On a face with many corners every point of a cut is held against all of them, on the plane and on
/// its spline copy, and each of the 40 budgets below the one it needs comes out as spent. The face is
/// the unit square round a hole of `n` sides, cut along its diagonal through the hole's middle.
#[test]
fn a_face_with_many_corners_is_cut_within_its_budget_only() {
    let doc = Document::default();
    let (cube, top) = cube();
    let at = |x: f64, y: f64| Point3::new(x, y, 1.0);
    for n in [8_u32, 96] {
        let round = |i: u32| {
            let a = TAU * f64::from(i % n) / f64::from(n);
            at(0.5 + 0.08 * fmath::cos(a), 0.5 + 0.08 * fmath::sin(a))
        };
        let sides: Vec<Cut> = (0..n).map(|i| stretch(round(i), round(i + 1))).collect();
        let parted = run(&cube, top, &sides).unwrap();
        let body = &parted.done.body;
        let mut faces = parted.regions.iter().map(|g| g.face);
        let face = faces
            .find(|f| body.face(*f).unwrap().loops().len() == 2)
            .unwrap();
        let half = 0.5 * area(body, face);
        let twin = scx_bodyq::nurbs_twin(body, &[]).unwrap().body;
        let cut = [stretch(at(0.0, 0.0), at(1.0, 1.0))];
        for (name, body) in [("plane", body), ("spline surface", &twin)] {
            let under = |limit: u64| {
                let settings = Settings::new().with_budget(limit);
                let (mut scratch, stop) = (Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                imprint_curves(body, face, &cut, &mut cx).map(|r| areas(&r))
            };
            let (mut less, mut enough) = (0, 1 << 24);
            let got = under(enough).unwrap();
            assert_eq!(got.len(), 2, "{name}, {n}: {got:?}");
            assert!(
                got.iter().all(|a| (a - half).abs() <= 1e-9),
                "{name}, {n}: {got:?}"
            );
            while enough - less > 1 {
                let mid = less.midpoint(enough);
                if under(mid).is_ok() {
                    enough = mid;
                } else {
                    less = mid;
                }
            }
            for limit in enough.saturating_sub(40)..enough {
                let got = under(limit);
                assert!(
                    matches!(got, Err(BooleanError::Exhausted { .. })),
                    "{name}, {n}, {limit} of {enough}: {got:?}"
                );
            }
        }
    }
}
