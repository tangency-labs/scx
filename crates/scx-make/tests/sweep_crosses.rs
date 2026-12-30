// Written for solidcorex. Apache-2.0.
//! A plain sweep whose path comes back through what it swept (issue 638): the legs are united, or
//! refused by the two pieces and the place where their walls cross ([`Refusal::PiecesMeet`]), and
//! two pieces that only pass each other build as before.
//!
//! The section is 2 across (a disc of radius 1, a square of side 2), its centroid on the path,
//! so each expected number is its area times the length of the centre line (Pappus; a mitre
//! takes from one leg what it gives the other), less what the legs share, once: where two cross
//! square, `16 / 3` for the round bar (two unit cylinders) and 2 by 2 by 2 for the square one. A
//! place is judged by the two bars alone: a point where the skins of two bars cross lies on both
//! skins.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_2, PI, SQRT_2};
use std::collections::BTreeSet;

use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId, Located, Locus};
use scx_make::{
    Made, MakeError, Path, PathFrame, Piece, Refusal, Rotation, Shape, SweepFaces, Unsupported,
    Wall, sweep,
};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

const PLAIN: PathFrame = PathFrame::Shaped(Shape::PLAIN);

/// The crossing path of the issue: its last leg runs through its first, square, at (10, 0, 0).
const CROSSES: [[f64; 3]; 5] = [
    [0.0, 0.0, 0.0],
    [20.0, 0.0, 0.0],
    [20.0, 10.0, 0.0],
    [10.0, 10.0, 0.0],
    [10.0, -10.0, 0.0],
];

fn doc() -> Document {
    Document::default()
}

fn under<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, settings) = (doc(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The two sections, 2 across, by name and area.
fn sections() -> [(&'static str, Region, f64); 2] {
    let corner = [[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]].map(Point2::from);
    let side = |i: usize| Segment::line(corner[i], corner[(i + 1) % 4]);
    let region = |outer| Region::new(outer, Vec::new(), doc().resolution()).unwrap();
    [
        (
            "disc",
            region(vec![Segment::circle(
                Point2::new(0.0, 0.0),
                1.0,
                Sense::Forward,
            )]),
            PI,
        ),
        ("square", region((0..4).map(side).collect()), 4.0),
    ]
}

/// A placement of the drawings below, given in the plane `z = 0`.
#[derive(Clone, Copy)]
struct Placed {
    name: &'static str,
    at: Point3,
    axes: [Vec3; 3],
}

impl Placed {
    fn point(&self, [x, y, z]: [f64; 3]) -> Point3 {
        self.at + self.axes[0] * x + self.axes[1] * y + self.axes[2] * z
    }

    /// `p` read back in the drawing.
    fn back(&self, p: Point3) -> [f64; 3] {
        self.axes.map(|a| (p - self.at).dot(a))
    }
}

/// As drawn, and turned 0.7 rad about the direction (1, 2, 2) / 3 and carried off.
fn placements() -> [Placed; 2] {
    let axis = Vec3::new(1.0, 2.0, 2.0) * (1.0 / 3.0);
    let (sin, cos) = fmath::sin_cos(0.7);
    let turned = |v: Vec3| v * cos + axis.cross(v) * sin + axis * (axis.dot(v) * (1.0 - cos));
    [
        Placed {
            name: "as drawn",
            at: Point3::ORIGIN,
            axes: [Vec3::X, Vec3::Y, Vec3::Z],
        },
        Placed {
            name: "turned",
            at: Point3::new(130.0, -70.0, 25.0),
            axes: [Vec3::X, Vec3::Y, Vec3::Z].map(turned),
        },
    ]
}

/// The lines through `at`, placed.
fn legs(at: &[[f64; 3]], placed: &Placed) -> Vec<Piece> {
    at.windows(2)
        .map(|w| Piece::Line {
            from: placed.point(w[0]),
            to: placed.point(w[1]),
        })
        .collect()
}

/// An arc in the drawing's plane about `centre` from `start`, by `angle` about `+z` where `left`
/// and about `-z` elsewhere.
fn bend(centre: [f64; 3], start: [f64; 3], angle: f64, left: bool, placed: &Placed) -> Piece {
    let axis = if left {
        placed.axes[2]
    } else {
        -placed.axes[2]
    };
    Piece::Arc {
        centre: placed.point(centre),
        axis: axis.normalized().unwrap(),
        start: placed.point(start),
        angle,
    }
}

/// What two bars of the section share where they cross square.
fn shared(section: &str) -> f64 {
    match section {
        "disc" => 16.0 / 3.0,
        _ => 8.0,
    }
}

/// The section square to the path at its start, its first axis square to the drawing's plane.
fn made(
    section: &Region,
    pieces: &[Piece],
    placed: &Placed,
    proofs: Proofs,
) -> Result<Made<SweepFaces>, MakeError> {
    let at = match pieces[0] {
        Piece::Line { from, .. } => from,
        Piece::Arc { start, .. } => start,
        Piece::Helix { .. } => panic!("a line or an arc"),
    };
    let along = pieces[0].tangents().unwrap().0.as_vec();
    let plane = Frame::new(at, along, placed.axes[2]).unwrap();
    let path = Path::new(pieces, doc().resolution()).unwrap();
    under(proofs, |cx| sweep(section, &plane, &path, &PLAIN, cx))
}

fn swept(section: &Region, pieces: &[Piece], placed: &Placed) -> Result<Brep, MakeError> {
    made(section, pieces, placed, Proofs::Sample).map(|m| m.body)
}

/// The two pieces and the place, read back in the drawing.
fn meeting(got: Result<Brep, MakeError>, placed: &Placed, what: &str) -> (usize, usize, [f64; 3]) {
    match got {
        Err(MakeError::Refused(Refusal::PiecesMeet { first, second, at })) => {
            (first, second, placed.back(at))
        }
        Err(e) => panic!("{what}: {e:?}"),
        Ok(b) => panic!("{what}: built, {}", measured(&b)),
    }
}

fn measured(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// Each face of the body is a wall, a cap or a corner's, and each face named is one of the body.
fn assert_named(made: &Made<SweepFaces>, what: &str) {
    let faces = &made.faces;
    let walls = faces.walls.iter().flatten().flatten().flat_map(Wall::faces);
    let corners = faces.corners.iter().flat_map(|c| {
        let leads = c.leads.iter().flatten().flatten();
        leads.chain(&c.mitre).copied()
    });
    let caps = faces.start.iter().chain(&faces.end).copied();
    let named: BTreeSet<FaceId> = walls.chain(corners).chain(caps).collect();
    let held: BTreeSet<FaceId> = made.body.faces().map(scx_brep::Face::id).collect();
    assert_eq!(named, held, "{what}: the faces named, and the body's");
}

/// The volumes the sweep builds under the two proof modes, the full check finding nothing and
/// leaving nothing undecided under either, and every face named.
fn volumes(section: &Region, pieces: &[Piece], placed: &Placed, what: &str) -> [f64; 2] {
    [Proofs::Sample, Proofs::Prove].map(|proofs| {
        let made = made(section, pieces, placed, proofs)
            .unwrap_or_else(|e| panic!("{what}, {proofs:?}: {e:?}"));
        let found = under(proofs, |cx| {
            scx_check::check(&made.body, cx, scx_check::Scope::Full).unwrap()
        });
        assert!(
            found.is_clean(),
            "{what}, {proofs:?}: found {:?}, undecided {:?}",
            found.list,
            found.undecided
        );
        assert_named(&made, &format!("{what}, {proofs:?}"));
        measured(&made.body)
    })
}

/// The sweep builds clean ([`volumes`]), its volume `want` to one part in 1e8.
fn assert_builds(section: &Region, pieces: &[Piece], placed: &Placed, want: f64, what: &str) {
    for v in volumes(section, pieces, placed, what) {
        assert!((v - want).abs() <= 1e-8 * want, "{what}: {v} for {want}");
    }
}

/// How far a point `across` the drawing's plane and `up` from it lies from the centre line of a
/// bar, as the section measures it: 1 on the bar's skin.
fn reach(section: &str, across: f64, up: f64) -> f64 {
    match section {
        "disc" => fmath::hypot(across, up),
        _ => across.abs().max(up.abs()),
    }
}

fn assert_on_skin(section: &str, across: f64, up: f64, what: &str) {
    let r = reach(section, across, up);
    assert!((r - 1.0).abs() <= 1e-5, "{what}: {r} from the centre line");
}

/// The issue's path: legs 0 and 3 cross, and what they share is in the body once.
#[test]
fn legs_that_cross_are_united() {
    for (name, section, area) in &sections() {
        for placed in &placements() {
            assert_builds(
                section,
                &legs(&CROSSES, placed),
                placed,
                area * 60.0 - shared(name),
                &format!("{name}, {}", placed.name),
            );
        }
    }
}

/// Legs 0 and 3 part each other's walls: the round bar's one wall on each is in two faces, and so
/// are the square bar's two walls that face along the drawing's plane; its walls above and below
/// stay one, as does every wall of the two legs between. The two caps are one face each.
#[test]
fn a_wall_another_leg_runs_through_names_every_face_left_of_it() {
    for (name, section, _) in &sections() {
        for placed in &placements() {
            let what = format!("{name}, {}", placed.name);
            let made = made(section, &legs(&CROSSES, placed), placed, Proofs::Sample).unwrap();
            assert_named(&made, &what);
            assert_eq!((made.faces.start.len(), made.faces.end.len()), (1, 1));
            for (piece, walls) in made.faces.walls.iter().enumerate() {
                // the section's x is the drawing's normal: sides 0 and 2 (its bottom and top)
                // face along the drawing's plane, sides 1 and 3 above and below it
                let want: &[usize] = match (*name, piece) {
                    ("disc", 0 | 3) => &[2],
                    ("disc", _) => &[1],
                    (_, 0 | 3) => &[2, 1, 2, 1],
                    _ => &[1; 4],
                };
                let got: Vec<usize> = walls[0].iter().map(|w| w.faces().len()).collect();
                assert_eq!(got, want, "{what}, leg {piece}: {walls:?}");
            }
        }
    }
}

/// Ten rows 50 long, 3 apart, and a last leg back through them all.
#[test]
fn a_leg_through_many_is_united_with_each() {
    let mut at = vec![[0.0; 3]];
    for i in 0..10 {
        let (x, y) = (if i % 2 == 0 { 50.0 } else { 0.0 }, 3.0 * f64::from(i));
        at.extend([[x, y, 0.0], [x, y + 3.0, 0.0]]);
    }
    at.extend([[25.0, 30.0, 0.0], [25.0, -5.0, 0.0]]);
    let placed = &placements()[0];
    for (name, section, area) in &sections() {
        let length = 10.0 * 53.0 + 25.0 + 35.0;
        let pieces = legs(&at, placed);
        let want = area * length - 10.0 * shared(name);
        assert_builds(section, &pieces, placed, want, name);
        // the rows part the last leg's wall in eleven
        let walls = made(section, &pieces, placed, Proofs::Sample)
            .unwrap()
            .faces
            .walls;
        assert_eq!(walls[21][0][0].faces().len(), 11, "{name}");
    }
}

/// A rectangle whose end stops short of its start, the section to its inner side: 0.5 wide, its
/// near edge 0.3 off the path. A gap within the zone closes the path, four mitres and no caps. A
/// wider one leaves it open: three mitres, a cap at each end, and the last leg runs through the
/// first where both hold the block from 0.3 to 0.8 along each side, 1 high. That block is in the
/// body once: the sum of the legs, which holds it twice, is not the volume of any body.
#[test]
fn a_rectangle_that_all_but_closes_is_open_and_its_ends_are_united() {
    let corner = [[-0.5, -0.8], [0.5, -0.8], [0.5, -0.3], [-0.5, -0.3]].map(Point2::from);
    let side = |i: usize| Segment::line(corner[i], corner[(i + 1) % 4]);
    let section = Region::new((0..4).map(side).collect(), vec![], doc().resolution()).unwrap();
    let zone = doc().resolution().zone().mm();
    for placed in &placements() {
        for (gap, open) in [
            (0.5 * zone, false),
            (1.5 * zone, true),
            (2.0 * zone, true),
            (3.0 * zone, true),
            (10.0 * zone, true),
            (0.1, true),
            (0.299, true),
        ] {
            let what = format!("{gap} apart, {}", placed.name);
            let pieces = legs(
                &[
                    [0.0; 3],
                    [10.0, 0.0, 0.0],
                    [10.0, 10.0, 0.0],
                    [0.0, 10.0, 0.0],
                    [0.0, gap, 0.0],
                ],
                placed,
            );
            // a mitre takes twice the section's middle, 0.55, from the length
            let want = if open {
                0.5 * (40.0 - gap - 6.0 * 0.55) - 0.5 * 0.5
            } else {
                0.5 * (40.0 - 8.0 * 0.55)
            };
            assert_builds(&section, &pieces, placed, want, &what);
            let faces = made(&section, &pieces, placed, Proofs::Sample)
                .unwrap()
                .faces;
            let caps = usize::from(open);
            assert_eq!((faces.start.len(), faces.end.len()), (caps, caps), "{what}");
        }
    }
}

/// The last leg ends inside the first, on its centre line: half of what two crossing legs share
/// is in both, and the body has no face of the end cap.
#[test]
fn a_path_that_ends_inside_its_first_leg_is_united() {
    let mut at = CROSSES;
    at[4][1] = 0.0;
    for (name, section, area) in &sections() {
        for placed in &placements() {
            let what = format!("{name}, {}", placed.name);
            let pieces = legs(&at, placed);
            let want = area * 50.0 - 0.5 * shared(name);
            assert_builds(section, &pieces, placed, want, &what);
            let faces = made(section, &pieces, placed, Proofs::Sample)
                .unwrap()
                .faces;
            assert!(faces.end.is_empty() && faces.start.len() == 1, "{what}");
        }
    }
}

/// A leg that runs along beside the first, 0.1 into it: the square bar's wall there lies inside
/// the first leg, 11 long to the outer side of its corner, 0.1 deep and 2 high.
#[test]
fn a_leg_beside_the_first_and_into_it_is_united() {
    let [_, (_, square, _)] = sections();
    let at = [
        [0.0; 3],
        [20.0, 0.0, 0.0],
        [20.0, 10.0, 0.0],
        [10.0, 10.0, 0.0],
        [10.0, 1.9, 0.0],
        [0.0, 1.9, 0.0],
    ];
    for placed in &placements() {
        assert_builds(
            &square,
            &legs(&at, placed),
            placed,
            4.0 * (50.0 + 8.1) - 11.0 * 0.1 * 2.0,
            placed.name,
        );
    }
}

/// Tubes, round (radii 1 and 0.5) and square (2 and 1 across), whose last leg crosses the first
/// square: each leg's wall stands in the other's bore, and what the two walls share is in the body
/// once. Of the bars' shared part `I(a, b)`, `a` and `b` the two legs' reaches, the walls share
/// `I(1, 1) - 2 I(1, 1/2) + I(1/2, 1/2)`: square `8 - 4 + 1`; round `16/3 - 2 I(1, 1/2) + 2/3`,
/// `I(1, 1/2)` the integral of `4 sqrt(1 - z^2) sqrt(1/4 - z^2)` over the heights the thin one holds,
/// with `z = sin(u) / 2` smooth and periodic.
#[test]
fn a_tube_that_crosses_itself_is_united() {
    let ring = |r| vec![Segment::circle(Point2::new(0.0, 0.0), r, Sense::Forward)];
    let frame = |r: f64| -> Vec<Segment> {
        let at = [[-r, -r], [r, -r], [r, r], [-r, r]].map(Point2::from);
        (0..4)
            .map(|i| Segment::line(at[i], at[(i + 1) % 4]))
            .collect()
    };
    let n = 200;
    let step = PI / f64::from(n);
    let thick_and_thin: f64 = (0..n)
        .map(|i| {
            let (sin, cos) = fmath::sin_cos(step * (f64::from(i) + 0.5) - FRAC_PI_2);
            (1.0 - 0.25 * sin * sin).sqrt() * cos * cos * step
        })
        .sum();
    let round = 16.0 / 3.0 - 2.0 * thick_and_thin + 2.0 / 3.0;
    for (name, outer, hole, area, shared) in [
        ("round tube", ring(1.0), ring(0.5), 0.75 * PI, round),
        ("square tube", frame(1.0), frame(0.5), 3.0, 5.0),
    ] {
        let tube = Region::new(outer, vec![hole], doc().resolution()).unwrap();
        for placed in &placements() {
            let what = format!("{name}, {}", placed.name);
            let pieces = legs(&CROSSES, placed);
            for proofs in [Proofs::Sample, Proofs::Prove] {
                let made = made(&tube, &pieces, placed, proofs)
                    .unwrap_or_else(|e| panic!("{what}, {proofs:?}: {e:?}"));
                let found = under(proofs, |cx| {
                    scx_check::check(&made.body, cx, scx_check::Scope::Full).unwrap()
                });
                assert!(found.list.is_empty(), "{what}: {:?}", found.list);
                let (v, want) = (measured(&made.body), 60.0 * area - shared);
                assert!((v - want).abs() <= 1e-8 * want, "{what}: {v} for {want}");
            }
        }
    }
}

/// Flat walls that lie on each other, the corners between them far apart: a square bar that comes
/// back and runs along beside its first leg, wall on wall, is one block there, with no wall left
/// between the two, as where the corners are close. The same where its last leg ends on the first.
#[test]
fn flat_legs_that_touch_are_one_block() {
    let [_, (_, square, _)] = sections();
    let back = [
        [0.0; 3],
        [20.0, 0.0, 0.0],
        [20.0, 10.0, 0.0],
        [10.0, 10.0, 0.0],
    ];
    let beside = [&back[..], &[[10.0, 2.0, 0.0], [0.0, 2.0, 0.0]]].concat();
    let onto = [&back[..], &[[10.0, 1.0, 0.0]]].concat();
    for placed in &placements() {
        for (name, at, length) in [
            ("beside", beside.clone(), 58.0),
            ("onto", onto.clone(), 49.0),
        ] {
            assert_builds(
                &square,
                &legs(&at, placed),
                placed,
                4.0 * length,
                &format!("{name}, {}", placed.name),
            );
        }
    }
}

/// A sweep on a budget of `limit` units, and what it charged.
fn on_budget(
    (section, pieces, placed): (&Region, &[Piece], &Placed),
    (proofs, limit): (Proofs, u64),
    stop: &Stop,
) -> (Result<Brep, MakeError>, u64) {
    let settings = Settings::new().with_proofs(proofs).with_budget(limit);
    let (doc, mut scratch) = (doc(), Scratch::new());
    let path = Path::new(pieces, doc.resolution()).unwrap();
    let plane = Frame::new(placed.at, placed.axes[0], placed.axes[2]).unwrap();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
    let made = sweep(section, &plane, &path, &PLAIN, &mut cx).map(|made| made.body);
    (made, scratch.charged())
}

/// Whether two legs cross is never settled by a spent budget: the sweep of a path that crosses
/// itself, and of one whose legs pass 0.001 apart, turned so that their boxes do not part them,
/// ends as out of work with none or one unit, and with more is out of work or right, never a
/// body that counts the crossing twice. A stop
/// set before it starts ends it as stopped. A path that does not come back needs no work.
#[test]
fn a_short_budget_never_settles_whether_legs_cross() {
    let [(_, disc, area), _] = sections();
    let placed = &placements()[1];
    let crosses = (legs(&CROSSES, placed), 60.0 * area - 16.0 / 3.0);
    let beside = [
        [0.0; 3],
        [20.0, 0.0, 0.0],
        [20.0, 2.001, 0.0],
        [0.0, 2.001, 0.0],
    ];
    let misses = (legs(&beside, placed), 42.001 * area);
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for (name, (pieces, want)) in [("crosses", &crosses), ("misses", &misses)] {
            let run = |limit: u64, stop: &Stop| {
                on_budget((&disc, pieces, placed), (proofs, limit), stop).0
            };
            for limit in [0, 1] {
                let e = run(limit, &Stop::new()).unwrap_err();
                assert_eq!(e.kind(), ErrorKind::Exhausted, "{name}, {limit}: {e:?}");
            }
            let mut built = 0;
            for limit in (2..64).step_by(6).map(|k| 1_u64 << k) {
                if let Ok(body) = run(limit, &Stop::new()) {
                    let v = measured(&body);
                    assert!((v - want).abs() <= 1e-8 * want, "{name}, {limit}: {v}");
                    built += 1;
                }
            }
            assert!(built > 0, "{name}");
            let stop = Stop::new();
            stop.set();
            let e = run(u64::MAX, &stop).unwrap_err();
            assert_eq!(e.kind(), ErrorKind::Cancelled, "{name}: {e:?}");
        }
        let (body, _) = on_budget(
            (&disc, &legs(&CROSSES[..3], placed), placed),
            (proofs, 0),
            &Stop::new(),
        );
        let v = measured(&body.unwrap());
        assert!((v - 30.0 * area).abs() <= 1e-8 * v, "{v}");
    }
}

/// An error of the first way of building ends the sweep: no second one is tried after it. Bars
/// that touch along a line are refused before anything is united, so no Boolean's work is
/// charged; a run whose cut at its mitre runs out of work comes back as that.
#[test]
fn an_error_is_not_taken_for_a_crossing() {
    let [(_, disc, _), _] = sections();
    let placed = &placements()[0];
    let back = |d: f64| {
        legs(
            &[[0.0; 3], [20.0, 0.0, 0.0], [20.0, d, 0.0], [0.0, d, 0.0]],
            placed,
        )
    };
    let run = |pieces: &[Piece], limit: u64| {
        on_budget(
            (&disc, pieces, placed),
            (Proofs::Prove, limit),
            &Stop::new(),
        )
    };
    let (made, all) = run(&back(1.9), u64::MAX);
    assert!(made.is_ok());
    let (made, touch) = run(&back(2.0), u64::MAX);
    assert!(
        matches!(made, Err(MakeError::Refused(Refusal::PiecesMeet { .. }))),
        "{made:?}"
    );
    // the bars 0.1 into each other are built the first way; a second would ask all over again
    assert!(touch <= all, "{touch} of {all}");
    // enough for every question asked of the pieces, too little for a cut
    let (made, _) = run(&back(1.9), 64);
    assert!(
        matches!(&made, Err(MakeError::Unsupported(Unsupported::CornerJoin(e)))
            if e.kind() == ErrorKind::Exhausted),
        "{made:?}"
    );
}

/// Out, across and back: with the legs' walls 0.001 apart the sweep builds, `area * length`.
#[test]
fn legs_a_thousandth_apart_build() {
    for (name, section, area) in &sections() {
        for placed in &placements() {
            let what = format!("{name}, {}", placed.name);
            let d = 2.001;
            let returns = legs(
                &[[0.0; 3], [20.0, 0.0, 0.0], [20.0, d, 0.0], [0.0, d, 0.0]],
                placed,
            );
            assert_builds(
                section,
                &returns,
                placed,
                area * (40.0 + d),
                &format!("{what}, back"),
            );
            // beside the first leg, the legs between them as long as they like
            let beside = legs(
                &[
                    [0.0; 3],
                    [20.0, 0.0, 0.0],
                    [20.0, 10.0, 0.0],
                    [10.0, 10.0, 0.0],
                    [10.0, d, 0.0],
                    [0.0, d, 0.0],
                ],
                placed,
            );
            assert_builds(
                section,
                &beside,
                placed,
                area * (20.0 + 10.0 + 10.0 + (10.0 - d) + 10.0),
                &format!("{what}, beside"),
            );
        }
    }
}

/// Out, across and back with the legs' walls touching. The round bar's touch along a line. Their
/// union is a solid of volume `42 pi`, but the Boolean cannot make it of whole circles yet:
/// refused at a point of that line, `y = 1, z = 0`, and not as a defect. The square bar's touch
/// along a face and are one block, 21 by 4 by 2.
#[test]
fn legs_that_touch_are_refused_with_the_place_or_build() {
    let [(_, disc, _), (_, square, _)] = sections();
    for placed in &placements() {
        let returns = legs(
            &[
                [0.0; 3],
                [20.0, 0.0, 0.0],
                [20.0, 2.0, 0.0],
                [0.0, 2.0, 0.0],
            ],
            placed,
        );
        let what = format!("disc, {}", placed.name);
        let (first, second, [x, y, z]) = meeting(swept(&disc, &returns, placed), placed, &what);
        assert_eq!((first, second), (0, 2), "{what}");
        assert!((0.0..=20.0).contains(&x), "{what}: {x}");
        assert!(
            (y - 1.0).abs() <= 1e-5 && z.abs() <= 1e-5,
            "{what}: {y} {z}"
        );
        let what = format!("square, {}", placed.name);
        assert_builds(&square, &returns, placed, 21.0 * 4.0 * 2.0, &what);
    }
}

/// Out, across and back with the legs 0.1 into each other, the mitres on the leg between meeting
/// inside it: the union of the runs, as before. The square bar's is the block 21 by 3.9 by 2.
/// The round bar's two legs share the lens of two unit circles 1.9 apart, from their free ends
/// to their mitre planes, which meet over the lens's middle at `x = 19.05` and lie 0.05 back at
/// its edges: 19 to 19.05 long. The leg between, cut past its other mitre, is counted against
/// itself in a wedge 0.05 deep, 0.1 wide and as high as the lens at most.
#[test]
fn legs_that_overlap_between_close_corners_are_united() {
    let [(_, disc, _), (_, square, _)] = sections();
    let placed = &placements()[0];
    let d = 1.9;
    let returns = legs(
        &[[0.0; 3], [20.0, 0.0, 0.0], [20.0, d, 0.0], [0.0, d, 0.0]],
        placed,
    );
    assert_builds(&square, &returns, placed, 21.0 * (2.0 + d) * 2.0, "square");
    let half = 0.5 * d;
    let high = 2.0 * (1.0 - half * half).sqrt();
    let lens = 2.0 * fmath::acos(half) - half * high;
    let (whole, wedge) = (PI * (40.0 + d), 0.05 * 0.1 * high);
    for v in volumes(&disc, &returns, placed, "disc") {
        assert!(
            v > whole - 19.05 * lens - 1e-6 && v < whole - 19.0 * lens + wedge,
            "{v}, the lens {lens}"
        );
    }
}

/// Two legs that cross only seen from above build: the last leg passes over the first, their
/// walls 0.001 apart or more. Two that run into each other, by as little as 2e-5, are united:
/// what two round bars `h` apart share is `4 sqrt(1 - z^2) sqrt(1 - (z - h)^2)` over the heights
/// `z` both hold (`16 / 3` at `h = 0`).
#[test]
fn legs_that_pass_over_each_other_build() {
    // up on the second leg, so the last lies `h` over the first
    let over = |h: f64, placed: &Placed| {
        legs(
            &[
                [0.0; 3],
                [20.0, 0.0, 0.0],
                [20.0, 10.0, h],
                [10.0, 10.0, h],
                [10.0, -10.0, h],
            ],
            placed,
        )
    };
    let [(_, disc, _), (_, square, _)] = sections();
    for placed in &placements() {
        for h in [2.001, 4.0] {
            let length = 20.0 + fmath::hypot(10.0, h) + 10.0 + 20.0;
            assert_builds(
                &disc,
                &over(h, placed),
                placed,
                PI * length,
                &format!("disc {h} over, {}", placed.name),
            );
        }
        // the square turns on the slanting leg, so it is given room
        assert_builds(
            &square,
            &over(4.0, placed),
            placed,
            4.0 * (20.0 + fmath::hypot(10.0, 4.0) + 10.0 + 20.0),
            &format!("square over, {}", placed.name),
        );
        for h in [2.0 - 2e-5, 1.9, 0.5] {
            let length = 20.0 + fmath::hypot(10.0, h) + 10.0 + 20.0;
            assert_builds(
                &disc,
                &over(h, placed),
                placed,
                PI * length - lens_across(h),
                &format!("disc {h} over, {}", placed.name),
            );
        }
    }
}

/// What two unit cylinders share, their axes square to each other and `h` apart: the integral of
/// [`legs_that_pass_over_each_other_build`] over `z = h / 2 + w sin(u)`, `w = 1 - h / 2`, whose
/// integrand is smooth and periodic, so the midpoint rule converges past any power.
fn lens_across(h: f64) -> f64 {
    let w = 1.0 - 0.5 * h;
    let n = 400;
    let step = PI / f64::from(n);
    (0..n)
        .map(|i| {
            let (sin, cos) = fmath::sin_cos(step * (f64::from(i) + 0.5) - FRAC_PI_2);
            // 1 - z^2 and 1 - (z - h)^2 with their zeros at the ends taken out
            let (up, down) = (w * (1.0 + sin), w * (1.0 - sin));
            4.0 * (down * (2.0 - down) * up * (2.0 - up)).sqrt() * w * cos * step
        })
        .sum()
}

/// A smooth loop after a corner: 30 along, three quarters round a circle of radius 10, and back
/// down through the first line at `x = -10`. The arc comes no nearer than its ends.
#[test]
fn a_loop_after_a_corner_is_refused_where_it_crosses() {
    for (name, section, area) in &sections() {
        for placed in &placements() {
            let what = format!("{name}, {}", placed.name);
            let at = |down: f64| {
                let mut pieces = legs(
                    &[[-30.0, 20.0, 0.0], [-30.0, 0.0, 0.0], [0.0, 0.0, 0.0]],
                    placed,
                );
                pieces.push(bend([0.0, 10.0, 0.0], [0.0; 3], 1.5 * PI, true, placed));
                pieces.extend(legs(&[[-10.0, 10.0, 0.0], [-10.0, down, 0.0]], placed));
                pieces
            };
            let got = swept(section, &at(-20.0), placed);
            // the error says where, in its words and as a locus
            let e = got.as_ref().unwrap_err();
            let MakeError::Refused(Refusal::PiecesMeet { at: place, .. }) = e else {
                panic!("{what}: {e:?}");
            };
            assert_eq!(
                (e.name(), e.loci()),
                ("pieces_meet", vec![Locus::Point(*place)])
            );
            let said = e.to_string();
            assert!(
                said.contains("path piece 1") && said.contains("path piece 3"),
                "{said}"
            );
            let (first, second, [x, y, z]) = meeting(got, placed, &what);
            assert_eq!((first, second), (1, 3), "{what}");
            assert_on_skin(name, y, z, &what);
            assert_on_skin(name, x + 10.0, z, &what);
            // stopped 0.001 short of the first line's wall
            assert_builds(
                section,
                &at(1.001),
                placed,
                area * (20.0 + 30.0 + 15.0 * PI + 10.0 - 1.001),
                &format!("{what}, short of it"),
            );
        }
    }
}

/// The same loop with a corner next to an arc after it, whose runs are cut and united
/// (`cornered`): the run that crosses itself is refused by the pieces of the whole path.
#[test]
fn a_loop_beside_a_corner_on_an_arc_is_refused_where_it_crosses() {
    for (name, section, _) in &sections() {
        let placed = &placements()[1];
        let mut pieces = legs(&[[-30.0, 0.0, 0.0], [0.0; 3]], placed);
        pieces.push(bend([0.0, 10.0, 0.0], [0.0; 3], 1.5 * PI, true, placed));
        pieces.extend(legs(&[[-10.0, 10.0, 0.0], [-10.0, -20.0, 0.0]], placed));
        // up out of the plane, a right angle from the line before it
        pieces.push(Piece::Arc {
            centre: placed.point([-10.0, -20.0, 5.0]),
            axis: placed.axes[1].normalized().unwrap(),
            start: placed.point([-10.0, -20.0, 0.0]),
            angle: FRAC_PI_2,
        });
        let (first, second, [x, y, z]) = meeting(swept(section, &pieces, placed), placed, name);
        assert_eq!((first, second), (0, 2), "{name}");
        assert_on_skin(name, y, z, name);
        assert_on_skin(name, x + 10.0, z, name);
    }
}

/// Closed paths: a figure of eight of lines and arcs is refused at its crossing, whose two lines
/// run through the origin at a right angle, as it has no corner to cut it at. One of lines alone
/// is united where it crosses, as before, and so is one with a bend whose legs cross between
/// corners. One that does not cross builds.
#[test]
fn closed_paths_that_cross_are_refused_or_united() {
    for (name, section, area) in &sections() {
        for placed in &placements() {
            let what = format!("{name}, {}", placed.name);
            let a = 10.0;
            let mut eight = legs(&[[0.0; 3], [a, a, 0.0]], placed);
            eight.push(bend(
                [2.0 * a, 0.0, 0.0],
                [a, a, 0.0],
                1.5 * PI,
                false,
                placed,
            ));
            eight.extend(legs(&[[a, -a, 0.0], [-a, a, 0.0]], placed));
            eight.push(bend(
                [-2.0 * a, 0.0, 0.0],
                [-a, a, 0.0],
                1.5 * PI,
                true,
                placed,
            ));
            eight.extend(legs(&[[-a, -a, 0.0], [0.0; 3]], placed));
            let (first, second, [x, y, z]) = meeting(swept(section, &eight, placed), placed, &what);
            assert_eq!((first, second), (0, 2), "{what}");
            let s = core::f64::consts::FRAC_1_SQRT_2;
            assert_on_skin(name, (x + y) * s, z, &what);
            assert_on_skin(name, (x - y) * s, z, &what);

            let frame = [
                [0.0; 3],
                [20.0, 0.0, 0.0],
                [20.0, 20.0, 0.0],
                [0.0, 20.0, 0.0],
                [0.0; 3],
            ];
            assert_builds(
                section,
                &legs(&frame, placed),
                placed,
                area * 80.0,
                &format!("{what}, a frame"),
            );
        }
        for placed in &placements() {
            let what = format!("{name}, {}", placed.name);
            // lines alone that cross at (10, 0, 0), then the same closed by a half circle
            let lines = [
                [0.0; 3],
                [20.0, 0.0, 0.0],
                [20.0, 10.0, 0.0],
                [10.0, 10.0, 0.0],
                [10.0, -10.0, 0.0],
                [0.0, -10.0, 0.0],
                [0.0; 3],
            ];
            assert_builds(
                section,
                &legs(&lines, placed),
                placed,
                area * 80.0 - shared(name),
                &format!("{what}, closed lines"),
            );
            let mut bent = legs(&lines[..5], placed);
            bent.push(bend([5.0, -10.0, 0.0], lines[4], PI, false, placed));
            bent.extend(legs(&lines[5..], placed));
            assert_builds(
                section,
                &bent,
                placed,
                area * (70.0 + 5.0 * PI) - shared(name),
                &format!("{what}, closed by a bend"),
            );
        }
    }
}

/// A round spring drawn as 72 legs of ten degrees, two turns of radius 20: 2.05 up a turn its
/// walls keep clear, 1.9 up a turn the second turn runs into the first all along and is united
/// with it. A leg's length is its chord's `40 sin 5 deg` and its rise; what the turns share is the
/// lens of two unit circles over one turn, to a thousandth of it: at the spring's two ends the
/// square caps and the mitres of the turn beside them part by a wedge.
#[test]
fn a_spring_of_short_legs_builds_when_its_turns_meet() {
    let [(_, disc, _), _] = sections();
    let placed = &placements()[0];
    let spring = |rise: f64| -> Vec<Piece> {
        let at: Vec<[f64; 3]> = (0..=72)
            .map(|i| {
                let (sin, cos) = fmath::sin_cos(PI / 18.0 * f64::from(i));
                [20.0 * cos, 20.0 * sin, rise / 36.0 * f64::from(i)]
            })
            .collect();
        legs(&at, placed)
    };
    let chord = 40.0 * fmath::sin(PI / 36.0);
    let leg = |rise: f64| fmath::hypot(chord, rise / 36.0);
    assert_builds(
        &disc,
        &spring(2.05),
        placed,
        PI * 72.0 * leg(2.05),
        "2.05 a turn",
    );
    let half = 0.5 * 1.9 * chord / leg(1.9);
    let lens = 2.0 * fmath::acos(half) - 2.0 * half * (1.0 - half * half).sqrt();
    let share = 36.0 * leg(1.9) * lens;
    let want = PI * 72.0 * leg(1.9) - share;
    for v in volumes(&disc, &spring(1.9), placed, "1.9 a turn") {
        assert!((v - want).abs() <= 1e-3 * share, "{v} for {want}");
    }
}

/// A bend as tight as its section allows, drawn as legs of ten degrees at radius 1.1, and a
/// U-turn whose inner walls lie 0.001 apart after a corner: neither is taken for a crossing.
#[test]
fn tight_bends_build() {
    for (name, section, area) in &sections() {
        let placed = &placements()[0];
        let mut at = vec![[0.0, -10.0, 0.0]];
        at.extend((0..=18).map(|i| {
            let (sin, cos) = fmath::sin_cos(PI / 18.0 * f64::from(i));
            [1.1 - 1.1 * cos, 1.1 * sin, 0.0]
        }));
        at.push([2.2, -10.0, 0.0]);
        assert_builds(
            section,
            &legs(&at, placed),
            placed,
            area * (20.0 + 18.0 * 2.2 * fmath::sin(PI / 36.0)),
            &format!("{name}, short legs"),
        );
        let r = 1.0005;
        let mut turn = legs(&[[0.0, 20.0, 0.0], [0.0; 3], [20.0, 0.0, 0.0]], placed);
        turn.push(bend([20.0, r, 0.0], [20.0, 0.0, 0.0], PI, true, placed));
        turn.extend(legs(&[[20.0, 2.0 * r, 0.0], [5.0, 2.0 * r, 0.0]], placed));
        assert_builds(
            section,
            &turn,
            placed,
            area * (20.0 + 20.0 + PI * r + 15.0),
            &format!("{name}, a U-turn"),
        );
    }
}

/// A leg that comes back flush on the cap the path starts with, no corner between the two: its
/// wall and the cap lie on one another, and the pieces are refused as for a leg a thousandth into
/// the cap; a thousandth clear of it the sweep builds. The path goes on past a corner far off, into
/// a line or an arc, and is asked the other way round too, its last leg ending flush on an
/// earlier one's wall. (Once built, a body with the cap and the wall face to face in it.)
#[test]
fn a_leg_flush_on_the_paths_own_end_is_refused() {
    let [_, (_, square, area)] = sections();
    for placed in &placements() {
        // the leg back stands `x` along the first, its near wall 1 on
        let back = |x: f64, on: Piece| {
            let far = 10.0 + x;
            let [out, home] = [
                [[0.0; 3], [far, 0.0, 0.0]],
                [[x, 10.0, 0.0], [x, -20.0, 0.0]],
            ]
            .map(|ends| legs(&ends, placed)[0]);
            let turn = bend([far, 10.0, 0.0], [far, 0.0, 0.0], 1.5 * PI, true, placed);
            vec![out, turn, home, on]
        };
        let into_a_line = |x: f64| legs(&[[x, -20.0, 0.0], [x - 10.0, -20.0, 0.0]], placed)[0];
        let into_an_arc = |x: f64| Piece::Arc {
            centre: placed.point([x, -20.0, 5.0]),
            axis: placed.axes[1].normalized().unwrap(),
            start: placed.point([x, -20.0, 0.0]),
            angle: 1.0,
        };
        // the volume past the corner. The mitre gives the arc a wedge of volume 1 on its outer side
        // and takes `r asin(u / r)` of it on the inner one, `u` to 1 and the radius `r` 4 to 6
        for (on, past) in [
            (&into_a_line as &dyn Fn(f64) -> Piece, area * 10.0),
            (&into_an_arc, area * 5.0 + 1.0 - 1.003_519),
        ] {
            for (x, meets) in [(-1.0, true), (-0.999, true), (-1.001, false)] {
                let there = back(x, on(x));
                let home: Vec<Piece> = there.iter().rev().map(reversed).collect();
                for (path, pieces) in [(&there, (0, 2)), (&home, (1, 3))] {
                    let what = format!("{}, {past}, {x}, {pieces:?}", placed.name);
                    let got = swept(&square, path, placed);
                    if meets {
                        let (first, second, at) = meeting(got, placed, &what);
                        assert_eq!((first, second), pieces, "{what}");
                        // on the cap, in the plane the path ends in
                        let [along, y, z] = at;
                        assert!(along.abs() < 1.1e-3, "{what}: {at:?}");
                        assert!(
                            y.abs() < 1.0 + 1e-6 && z.abs() < 1.0 + 1e-6,
                            "{what}: {at:?}"
                        );
                    } else {
                        let v = measured(&got.unwrap_or_else(|e| panic!("{what}: {e:?}")));
                        let want = area * (10.0 + x + 15.0 * PI + 30.0) + past;
                        assert!((v - want).abs() <= 1e-7 * v, "{what}: {v} {want}");
                    }
                }
            }
        }
    }
}

/// How near a leg may come to the face its path starts with, a corner farther on: nearer than the
/// resolution, or into the face, it is refused by the two pieces; past it the two are apart, and the
/// body is clean. (Once built at every gap to `1e-5`, the full check finding the faces in one
/// another.)
#[test]
fn a_leg_nearer_the_paths_own_end_than_the_resolution_is_refused() {
    let [_, (_, square, area)] = sections();
    for placed in &placements() {
        for (gap, meets) in [
            (-1.1e-5, true),
            (-5e-6, true),
            (0.0, true),
            (5e-6, true),
            (1.1e-5, false),
            (1e-4, false),
        ] {
            let there = past_the_end(-1.0 - gap, placed);
            let home: Vec<Piece> = there.iter().rev().map(reversed).collect();
            for (path, pieces) in [(&there, (0, 2)), (&home, (1, 3))] {
                let what = format!("{}, {gap}, {pieces:?}", placed.name);
                if meets {
                    let got = swept(&square, path, placed);
                    let (first, second, _) = meeting(got, placed, &what);
                    assert_eq!((first, second), pieces, "{what}");
                } else {
                    let want = area * (9.0 - gap + 15.0 * PI + 30.0 + 10.0);
                    assert_builds(&square, path, placed, want, &what);
                }
            }
        }
    }
}

/// A round bar's leg that touches the face its path starts with along a line builds: the two share
/// no area.
#[test]
fn a_round_leg_that_touches_the_paths_own_end_builds() {
    let [(_, disc, area), _] = sections();
    for placed in &placements() {
        let there = past_the_end(-1.0, placed);
        let home: Vec<Piece> = there.iter().rev().map(reversed).collect();
        for (path, way) in [(&there, "there"), (&home, "home")] {
            let what = format!("{}, {way}", placed.name);
            let want = area * (9.0 + 15.0 * PI + 30.0 + 10.0);
            assert_builds(&disc, path, placed, want, &what);
        }
    }
}

/// Out along `x`, three quarters round and back across the start, `x` along it, then a corner and
/// a line away.
fn past_the_end(x: f64, placed: &Placed) -> Vec<Piece> {
    let far = 10.0 + x;
    let out = legs(&[[0.0; 3], [far, 0.0, 0.0]], placed)[0];
    let turn = bend([far, 10.0, 0.0], [far, 0.0, 0.0], 1.5 * PI, true, placed);
    let home = [[x, 10.0, 0.0], [x, -20.0, 0.0], [x - 10.0, -20.0, 0.0]];
    [vec![out, turn], legs(&home, placed)].concat()
}

/// A channel, its web to the inner side of a corner that stands nearer the start than the web
/// reaches: the corner's plane takes the web from the first leg, and the face the path starts with
/// is left in two, the ends of the flanges. Both are named, from either end of the path.
#[test]
fn an_end_face_a_corner_leaves_in_two_is_named_by_both() {
    let corners = [
        [-2.0, -2.0],
        [2.0, -2.0],
        [2.0, -1.0],
        [-1.0, -1.0],
        [-1.0, 1.0],
        [2.0, 1.0],
        [2.0, 2.0],
        [-2.0, 2.0],
    ]
    .map(Point2::from);
    let side = |i: usize| Segment::line(corners[i], corners[(i + 1) % 8]);
    let channel = Region::new((0..8).map(side).collect(), vec![], doc().resolution()).unwrap();
    // of the area 10 the centroid lies 0.3 to the web's side, so the leg after the corner holds
    // `10 (10 - 0.3)`; the leg before it the flanges, 1 thick, `1 + u` long at `u` from -1 to 2
    let want = 97.0 + 2.0 * 4.5;
    for placed in &placements() {
        // up `z`, then to `-x`: the section's `x` is the drawing's, and its `z` past the corner
        let at = [[0.0; 3], [0.0, 0.0, 1.0], [-10.0, 0.0, 1.0]];
        let there = legs(&at, placed);
        let home: Vec<Piece> = there.iter().rev().map(reversed).collect();
        let [x, _, z] = placed.axes;
        let ways = [
            (there, Frame::new(placed.point(at[0]), z, x).unwrap()),
            (home, Frame::new(placed.point(at[2]), x, z).unwrap()),
        ];
        for (k, (pieces, plane)) in ways.iter().enumerate() {
            let what = format!("{}, {k}", placed.name);
            let path = Path::new(pieces, doc().resolution()).unwrap();
            let made = under(Proofs::Sample, |cx| {
                sweep(&channel, plane, &path, &PLAIN, cx).unwrap()
            });
            let v = measured(&made.body);
            assert!((v - want).abs() <= 1e-8 * want, "{what}: {v} for {want}");
            assert_named(&made, &what);
            let ends = [made.faces.start.len(), made.faces.end.len()];
            assert_eq!(ends, if k == 0 { [2, 1] } else { [1, 2] }, "{what}");
        }
    }
}

/// A closed path folded out of its plane, so far that two of its corners' turns point away from each
/// other and less, swept from each corner. A bar that reaches past where the mitres of a line meet is
/// refused from each. (The deep one was once built clean from two of the four at 4.891 mm³, where the
/// four lines cut by their mitres hold 3.894, the shallow one from all at 4.207 for 3.534.) One the mitres leave whole builds from each, each line as long as at the
/// bar's centroid.
#[test]
fn a_folded_ring_is_one_answer_from_every_corner() {
    for (placed, high) in placements().iter().flat_map(|p| [(p, 1.5), (p, 0.3)]) {
        let corners = [
            [-3.0, 0.0, high],
            [0.0, -1.0, 0.0],
            [3.0, 0.0, high],
            [0.0, 1.0, 0.0],
        ];
        let at = |k: usize| placed.point(corners[k % 4]);
        let way = |k: usize| (at(k + 1) - at(k)).normalized().unwrap().as_vec();
        // the plane that halves the corner `k`, by its normal
        let mitre = |k: usize| way(k + 3) + way(k);
        for (lo, hi, builds) in [(-1.0, 0.2, false), (-0.2, 1.0, true)] {
            let c = [[lo, -0.2], [hi, -0.2], [hi, 0.2], [lo, 0.2]].map(Point2::from);
            let side = |i: usize| Segment::line(c[i], c[(i + 1) % 4]);
            let bar = Region::new((0..4).map(side).collect(), vec![], doc().resolution()).unwrap();
            let middle = 0.5 * (lo + hi);
            // the section's `x` along each line, carried round the corners
            let mut across = vec![way(0).cross(placed.axes[2]).normalized().unwrap().as_vec()];
            for k in 1..4 {
                let turn = way(k - 1).cross(way(k));
                let angle = fmath::atan2(turn.length(), way(k - 1).dot(way(k)));
                let about = Rotation::about(turn.normalized().unwrap(), angle);
                across.push(about.apply(across[k - 1]));
            }
            let length = |k: usize| {
                let from = at(k) + across[k] * middle;
                let to = |j: usize| (at(j) - from).dot(mitre(j)) / way(k).dot(mitre(j));
                to(k + 1) - to(k)
            };
            let want: f64 = (0..4).map(|k| 0.4 * (hi - lo) * length(k)).sum();
            for (start, &x) in across.iter().enumerate() {
                let what = format!("{}, {high} high, {lo}..{hi}, from {start}", placed.name);
                let lines: Vec<Piece> = (start..start + 4)
                    .map(|k| Piece::Line {
                        from: at(k),
                        to: at(k + 1),
                    })
                    .collect();
                let path = Path::new(&lines, doc().resolution()).unwrap();
                let plane = Frame::new(at(start), way(start), x).unwrap();
                let made = under(Proofs::Sample, |cx| sweep(&bar, &plane, &path, &PLAIN, cx));
                match made {
                    Ok(made) if builds => {
                        let v = measured(&made.body);
                        assert!((v - want).abs() <= 1e-8 * want, "{what}: {v} for {want}");
                    }
                    Err(MakeError::Refused(Refusal::MitresMeet { .. })) if !builds => {}
                    Ok(made) => panic!("{what}: built, {}", measured(&made.body)),
                    Err(e) => panic!("{what}: {e:?}"),
                }
            }
        }
    }
}

/// A ring's corners by how high it is folded, a bar's sides, and the volume swept flat.
type Folding<'a> = (&'a dyn Fn(f64) -> Vec<[f64; 3]>, [f64; 4], f64);

/// A ring of lines all but in one plane, swept from each corner and both ways round by bars that reach
/// past where the mitres of a line meet: one answer from all eight. Folded by less than the resolution
/// it holds what the flat one does; folded by more it is refused. (Asked of the plane of its first
/// corner alone, the first ring built from some of its corners and was refused from others at the
/// heights between; the second, whose bar is as wide on both sides, was so at 5e-6.)
///
/// The flat first ring is a kite, its sides tangent to one circle of radius `r`: pushed out by `d`
/// they enclose `(1 + d / r)^2` of it, and the bar's inner side leaves no hole. The second is the
/// rectangle of 6 by 4.6 with a corner cut off at 45 degrees.
#[test]
fn a_ring_all_but_flat_is_one_answer_from_every_corner_and_both_ways_round() {
    let kite = |h: f64| {
        vec![
            [-0.3, 0.0, h],
            [0.0, -0.075, 0.0],
            [0.3, 0.0, h],
            [0.0, 0.1, 0.0],
        ]
    };
    let cut_off = |h: f64| {
        vec![
            [0.0, 0.0, 0.0],
            [6.0, 0.0, h],
            [6.0, 4.0, 0.0],
            [5.4, 4.6, 0.0],
            [0.0, 4.6, h],
        ]
    };
    let area = 0.5 * 0.6 * 0.175;
    let half_round = fmath::hypot(0.3, 0.075) + fmath::hypot(0.3, 0.1);
    let grown = area * fmath::powi(1.0 + 0.02 * half_round / area, 2);
    // pushed out by `d` a corner that turns by `e` adds `d^2 tan(e / 2)`; pushed in, the short side
    // is gone, `0.6 sqrt 2` long and shorter by `2 d tan(pi / 8)`, once `d` is past 1.0243
    let round = 6.0 + 4.0 + 0.6 * SQRT_2 + 5.4 + 4.6;
    let out = 6.0 * 4.6 - 0.18 + 1.2 * round + 1.44 * (3.0 + 2.0 * fmath::tan(PI / 8.0));
    let within = (6.0 - 2.4) * (4.6 - 2.4);
    let rings: [Folding<'_>; 2] = [
        (&kite, [-0.1, 0.02, -0.2, 0.2], 0.4 * grown),
        (&cut_off, [-1.2, 1.2, -0.3, 0.3], 0.6 * (out - within)),
    ];
    for (ring, [x0, x1, y0, y1], want) in rings {
        for h in [0.0, 2e-6, 4.8e-6, 5.3e-6, 5.6e-6, 6e-6, 3e-5, 1e-3] {
            for back in [false, true] {
                let mut at: Vec<Point3> = ring(h).into_iter().map(Point3::from).collect();
                // (a bar mirrored about `y` is the same walked back)
                if back {
                    at.reverse();
                }
                let n = at.len();
                let way = |k: usize| (at[(k + 1) % n] - at[k % n]).normalized().unwrap();
                let side = if back { -Vec3::Z } else { Vec3::Z };
                let mut across = way(0).as_vec().cross(side).normalized().unwrap().as_vec();
                for start in 0..n {
                    let what = format!("{n} corners, {h} high, back {back}, from {start}");
                    let c = [[x0, y0], [x1, y0], [x1, y1], [x0, y1]].map(Point2::from);
                    let lines = (0..4)
                        .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
                        .collect();
                    let bar = Region::new(lines, vec![], doc().resolution()).unwrap();
                    let round: Vec<Piece> = (start..start + n)
                        .map(|k| Piece::Line {
                            from: at[k % n],
                            to: at[(k + 1) % n],
                        })
                        .collect();
                    let path = Path::new(&round, doc().resolution()).unwrap();
                    let plane = Frame::new(at[start], way(start).as_vec(), across).unwrap();
                    let made = under(Proofs::Sample, |cx| sweep(&bar, &plane, &path, &PLAIN, cx));
                    match made {
                        Ok(made) if h < 1e-5 => {
                            let v = measured(&made.body);
                            assert!((v - want).abs() <= 2e-5 * want, "{what}: {v} for {want}");
                        }
                        Err(MakeError::Refused(
                            Refusal::MitresMeet { .. } | Refusal::ClosedTurned { .. },
                        )) if h > 1e-5 => {}
                        Ok(made) => panic!("{what}: built, {}", measured(&made.body)),
                        Err(e) => panic!("{what}: {e:?}"),
                    }
                    let (from, to) = (way(start).as_vec(), way(start + 1).as_vec());
                    let turn = from.cross(to);
                    let angle = fmath::atan2(turn.length(), from.dot(to));
                    across = Rotation::about(turn.normalized().unwrap(), angle).apply(across);
                }
            }
        }
    }
}

/// The piece walked the other way.
fn reversed(piece: &Piece) -> Piece {
    match *piece {
        Piece::Line { from, to } => Piece::Line { from: to, to: from },
        Piece::Arc {
            centre,
            axis,
            start,
            angle,
        } => Piece::Arc {
            centre,
            axis: -axis,
            start: centre + Rotation::about(axis, angle).apply(start - centre),
            angle,
        },
        Piece::Helix { .. } => panic!("a line or an arc"),
    }
}
