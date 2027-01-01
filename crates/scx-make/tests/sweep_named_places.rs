// Written for solidcorex. Apache-2.0.
//! A sweep that sweeps part of its path by itself (the stretch between two bends, a half of a
//! path that comes back over itself) refuses that part by the numbers of the path it was given.
//! A stretch is judged by itself swept alone, in the place it has on the whole path: its refusal
//! is the whole path's, but for the pieces before it.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_brep::Document;
use scx_brep::op::{PlainCx, WarningKind};
use scx_make::{
    Defect, FrameError, LawFault, MakeError, Orientation, Path, PathFrame, Piece, Refusal, Shape,
    Stop, Unsupported, frames, sweep, sweep_open,
};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Polycurve, Region, Segment};

/// A step along a path that sets out from the origin along `+z`.
#[derive(Clone, Copy)]
enum Step {
    Line(f64),
    /// An arc of a radius and an angle, to the side of the carried `x` axis turned by the last.
    Arc(f64, f64, f64),
}
use Step::{Arc, Line};

fn pieces(steps: &[Step]) -> Vec<Piece> {
    let turned = |v: Vec3, axis: Vec3, angle: f64| {
        let (s, c) = fmath::sin_cos(angle);
        v * c + axis.cross(v) * s + axis * (axis.dot(v) * (1.0 - c))
    };
    let (mut at, mut along, mut side) = (Point3::ORIGIN, Vec3::Z, Vec3::X);
    let mut out = Vec::new();
    for step in steps {
        match *step {
            Line(length) => {
                let to = at + along * length;
                out.push(Piece::Line { from: at, to });
                at = to;
            }
            Arc(radius, angle, roll) => {
                let (s, c) = fmath::sin_cos(roll);
                let towards = side * c + along.cross(side) * s;
                let centre = at + towards * radius;
                let axis = along.cross(towards).normalized().unwrap();
                out.push(Piece::Arc {
                    centre,
                    axis,
                    start: at,
                    angle,
                });
                let axis = axis.as_vec();
                at = centre + turned(at - centre, axis, angle);
                along = turned(along, axis, angle);
                side = turned(side, axis, angle);
            }
        }
    }
    out
}

/// The refusal of the bar `[x0, x1] x [y0, y1]` swept along the pieces of `steps` from piece
/// `from` on, placed there as the whole path carries it.
fn refusal([x0, x1, y0, y1]: [f64; 4], steps: &[Step], from: usize) -> MakeError {
    let doc = Document::default();
    let corners = [[x0, y0], [x1, y0], [x1, y1], [x0, y1]].map(|[x, y]| Point2::new(x, y));
    let sides = (0..4).map(|k| Segment::line(corners[k], corners[(k + 1) % 4]));
    let bar = Region::new(sides.collect(), vec![], doc.resolution()).unwrap();
    let all = pieces(steps);
    let whole = Path::new(&all, doc.resolution()).unwrap();
    let start = whole.joints().nth(from).unwrap().1;
    let at = frames(&whole, &[Stop::At(start)]).unwrap()[0];
    let plane = Frame::new(at.at, at.turn.apply(Vec3::Z), at.turn.apply(Vec3::X)).unwrap();
    let path = Path::new(&all[from..], doc.resolution()).unwrap();
    let plain = PathFrame::Shaped(Shape::PLAIN);
    sweep(&bar, &plane, &path, &plain, &mut PlainCx::new().cx(&doc))
        .map(|_| ())
        .unwrap_err()
}

fn wall_lost(e: &MakeError) -> usize {
    match e {
        MakeError::Unsupported(Unsupported::EndsWallLost { piece }) => *piece,
        other => panic!("{other:?}"),
    }
}

/// A path that crosses itself in an eight loses a wall of its second loop, piece 2 of it. After
/// a line and a bend the bar reaches the axis of, it is a stretch swept by itself, and the wall
/// is that of piece 4.
#[test]
fn a_stretch_after_a_bend_names_the_whole_paths_piece() {
    let turn = 300.0_f64.to_radians();
    for (half, radius) in [(1.0, 1.5), (2.0, 2.5), (4.0, 5.0)] {
        let bar = [-half, half, -1.0, 1.0];
        for bend in [0.8 * half, half] {
            let eight = [
                Line(20.0),
                Arc(bend, 1.2, 0.0),
                Line(30.0),
                Arc(radius, turn, 0.0),
                Arc(radius, turn, PI),
            ];
            let what = format!("half {half}, bend {bend}");
            assert_eq!(wall_lost(&refusal(bar, &eight, 2)), 2, "{what}");
            assert_eq!(wall_lost(&refusal(bar, &eight, 0)), 4, "{what}");
        }
    }
}

/// A smooth path that comes back over itself is swept in two halves. Where the second is the
/// eight, its own halves lose the wall, and the whole path names that piece 5.
#[test]
fn a_half_of_a_path_names_the_whole_paths_piece() {
    let turn = 300.0_f64.to_radians();
    for (half, radius) in [(1.0, 1.5), (2.0, 2.5), (4.0, 5.0)] {
        let bar = [-half, half, -1.0, 1.0];
        let path = [
            Line(20.0),
            Arc(20.0, 0.6, 0.0),
            Arc(20.0, 0.6, PI),
            Line(30.0),
            Arc(radius, turn, 0.0),
            Arc(radius, turn, PI),
        ];
        assert_eq!(wall_lost(&refusal(bar, &path, 3)), 2, "half {half}");
        assert_eq!(wall_lost(&refusal(bar, &path, 0)), 5, "half {half}");
    }
}

/// A sheet leaning on its path is carried round a corner into a bend tighter than the sheet is
/// wide, so its far side runs back through its plane: refused where the bend starts. The bend is
/// swept as a run of its own, with a lead before it, and the refusal still names the corner by the
/// length of the whole path.
#[test]
fn a_law_refused_past_a_corner_names_the_whole_paths_fraction() {
    let doc = Document::default();
    let p = |x: f64, y: f64| Point3::new(x, y, 0.0);
    let (s, c) = fmath::sin_cos(0.3);
    let plane = Vec3::new(c, s, 0.0);
    let plane = Frame::new(Point3::ORIGIN, plane, Vec3::new(-s, c, 0.0)).unwrap();
    let chain = [Segment::line(Point2::new(-4.0, 0.0), Point2::new(4.0, 0.0))];
    let chain = Polycurve::new(chain.to_vec(), doc.resolution()).unwrap();
    for (length, after) in [(20.0, 0.0), (5.0, 0.0), (20.0, 10.0)] {
        let centre = p(length - 1.0, 0.0);
        let mut steps = vec![
            Piece::Line {
                from: Point3::ORIGIN,
                to: p(length, 0.0),
            },
            Piece::Arc {
                centre,
                axis: Vec3::Z.normalized().unwrap(),
                start: p(length, 0.0),
                angle: FRAC_PI_2,
            },
        ];
        if after > 0.0 {
            steps.push(Piece::Line {
                from: centre + Vec3::Y,
                to: centre + Vec3::Y - Vec3::X * after,
            });
        }
        let path = Path::new(&steps, doc.resolution()).unwrap();
        let plain = PathFrame::Shaped(Shape::PLAIN);
        let made = sweep_open(&chain, &plane, &path, &plain, &mut PlainCx::new().cx(&doc));
        let want = length / (length + FRAC_PI_2 + after);
        match made.map(|_| ()).unwrap_err() {
            MakeError::Refused(Refusal::Law(LawFault::Crossing { stop: Stop::At(f) })) => {
                assert!(
                    (f - want).abs() < 1e-12,
                    "{length}, {after}: {f}, not {want}"
                );
            }
            other => panic!("{length}, {after}: {other:?}"),
        }
    }
}

/// A square carried parallel along runs between corners. A bend a little past a quarter turn dips
/// under the square's plane just before the corner it ends at, and is refused there, by the length
/// of the whole path: with a line after it, and as the second run, after a line and a corner.
#[test]
fn a_parallel_run_names_the_whole_paths_fraction() {
    let doc = Document::default();
    let corners = [[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]];
    let corners = corners.map(|[x, y]| Point2::new(x, y));
    let sides = (0..4).map(|k| Segment::line(corners[k], corners[(k + 1) % 4]));
    let square = Region::new(sides.collect(), vec![], doc.resolution()).unwrap();
    let plane = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let parallel = PathFrame::Shaped(Shape {
        orientation: Orientation::Parallel {
            least_crossing: 0.0,
        },
        ..Shape::PLAIN
    });
    let angle = FRAC_PI_2 + 0.001;
    for before in [0.0, 12.0] {
        // a slanted line first, so that the bend starts at a corner
        let slant = Vec3::new(0.6, 0.0, 0.8) * before;
        let start = Point3::ORIGIN + slant;
        let bend = Piece::Arc {
            centre: start + Vec3::X * 10.0,
            axis: Vec3::Y.normalized().unwrap(),
            start,
            angle,
        };
        let (sin, cos) = fmath::sin_cos(angle);
        let end = start + Vec3::new(10.0 * (1.0 - cos), 0.0, 10.0 * sin);
        let up = Piece::Line {
            from: end,
            to: end + Vec3::Z * 10.0,
        };
        let line = Piece::Line {
            from: Point3::ORIGIN,
            to: start,
        };
        let steps = [line, bend, up];
        let path = Path::new(&steps[usize::from(before == 0.0)..], doc.resolution()).unwrap();
        let made = sweep(
            &square,
            &plane,
            &path,
            &parallel,
            &mut PlainCx::new().cx(&doc),
        );
        let at = before + 10.0 * angle;
        let want = at / (at + 10.0);
        match made.map(|_| ()).unwrap_err() {
            MakeError::Refused(Refusal::Law(LawFault::Crossing { stop: Stop::At(f) })) => {
                assert!((f - want).abs() < 1e-9, "{before}: {f}, not {want}");
            }
            other => panic!("{before}: {other:?}"),
        }
    }
}

/// The rounded rectangle or L of `corners`, `(x, z, radius)` each, closed, from the first one on:
/// a line and, where its end is rounded, the arc there.
fn rounded(corners: &[[f64; 3]]) -> Vec<Piece> {
    let n = corners.len();
    let at = |k: usize| {
        let [x, z, _] = corners[k % n];
        Point3::new(x, 0.0, z)
    };
    // every turn is a quarter: the round leaves its radius before the corner and after it
    let short = |k: usize| corners[k % n][2];
    let mut out = Vec::new();
    for k in 0..n {
        let way = (at(k + 1) - at(k)).normalized().unwrap().as_vec();
        let on = (at(k + 2) - at(k + 1)).normalized().unwrap().as_vec();
        let (from, to) = (at(k) + way * short(k), at(k + 1) - way * short(k + 1));
        out.push(Piece::Line { from, to });
        if short(k + 1) > 0.0 {
            out.push(Piece::Arc {
                centre: to + on * short(k + 1),
                axis: way.cross(on).normalized().unwrap(),
                start: to,
                angle: FRAC_PI_2,
            });
        }
    }
    out
}

/// The path `round` started at its piece `k`, or `part` of the way along it, a line.
fn started(round: &[Piece], k: usize, part: f64) -> Option<Vec<Piece>> {
    let mut pieces = round.to_vec();
    pieces.rotate_left(k);
    if part > 0.0 {
        let Piece::Line { from, to } = pieces[0] else {
            return None;
        };
        let middle = from + (to - from) * part;
        pieces[0] = Piece::Line { from: middle, to };
        pieces.push(Piece::Line { from, to: middle });
    }
    Some(pieces)
}

/// `outer` swept along `pieces`, its `x` to the side `up` turned a quarter about the way there.
fn swept(outer: &[[f64; 2]], pieces: &[Piece], up: Vec3) -> Result<Vec<WarningKind>, MakeError> {
    let doc = Document::default();
    let at = |k: usize| Point2::new(outer[k % outer.len()][0], outer[k % outer.len()][1]);
    let sides = (0..outer.len()).map(|k| Segment::line(at(k), at(k + 1)));
    let region = Region::new(sides.collect(), vec![], doc.resolution()).unwrap();
    let path = Path::new(pieces, doc.resolution()).unwrap();
    let start = frames(&path, &[Stop::At(0.0)]).unwrap()[0];
    let way = start.tangent.as_vec();
    let plane = Frame::new(start.at, way, up.cross(way)).unwrap();
    let plain = PathFrame::Shaped(Shape::PLAIN);
    let made = sweep(&region, &plane, &path, &plain, &mut PlainCx::new().cx(&doc))?;
    Ok(made.faces.warnings.iter().map(|w| w.kind).collect())
}

/// A closed path started inside a line is swept from its first corner. A corner refused there
/// (`CornerCurved`) is named by the given path's number: round an L, the sharp one after its round
/// of 2, wherever the path starts.
#[test]
fn a_corner_refused_round_a_closed_path_is_one_place_from_every_start() {
    let ell = rounded(&[
        [0.0, 0.0, 0.0],
        [0.0, 12.0, 2.0],
        [5.0, 12.0, 0.0],
        [5.0, 5.0, 1.0],
        [12.0, 5.0, 0.0],
        [12.0, 0.0, 0.0],
    ]);
    let bar = [[1.35, 0.0], [4.5, 0.0], [4.5, 1.0], [1.35, 1.0]];
    for k in 0..ell.len() {
        for part in [0.0, 0.31, 0.5] {
            let Some(pieces) = started(&ell, k, part) else {
                continue;
            };
            let at = match swept(&bar, &pieces, Vec3::Y).unwrap_err() {
                MakeError::Unsupported(Unsupported::CornerCurved { corner }) => {
                    corner_at(&pieces, corner)
                }
                other => panic!("from {part} of piece {k}: {other:?}"),
            };
            let off = at.distance(Point3::new(5.0, 0.0, 12.0));
            assert!(off < 1e-9, "from {part} of piece {k}: {at:?}");
        }
    }
}

/// Where the corner numbered `corner` of the closed path `pieces` lies: the sharp joints counted
/// along the path from its first piece, the closing one last.
fn corner_at(pieces: &[Piece], corner: usize) -> Point3 {
    let start = |p: &Piece| match *p {
        Piece::Line { from, .. } => from,
        Piece::Arc { start, .. } | Piece::Helix { start, .. } => start,
    };
    let n = pieces.len();
    let sharp = |i: usize| {
        let (into, out) = (&pieces[i - 1], &pieces[i % n]);
        let (a, b) = (into.tangents().unwrap().1, out.tangents().unwrap().0);
        (a.as_vec() - b.as_vec()).length() > 1e-6
    };
    let i = (1..=n).filter(|&i| sharp(i)).nth(corner).unwrap();
    start(&pieces[i % n])
}

/// An arc standing on the plane of three lines that close it, mirrored in the middle: the corners
/// at the arc's two ends are cut on their planes and warned of (`CornerCutFlat`), by the given
/// path's numbers wherever it starts.
#[test]
fn a_corner_warned_of_round_a_closed_path_is_one_place_from_every_start() {
    let (sin, cos) = fmath::sin_cos(0.4);
    let (radius, half) = (20.0, 20.0 * sin);
    let p = |x: f64, y: f64| Point3::new(x, y, 0.0);
    let line = |from: Point3, to: Point3| Piece::Line { from, to };
    let roof = [
        Piece::Arc {
            centre: Point3::new(0.0, 0.0, -radius * cos),
            axis: Vec3::Y.normalized().unwrap(),
            start: p(-half, 0.0),
            angle: 0.8,
        },
        line(p(half, 0.0), p(half, 25.0)),
        line(p(half, 25.0), p(-half, 25.0)),
        line(p(-half, 25.0), p(-half, 0.0)),
    ];
    let bar = [[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]];
    for k in 0..4 {
        for part in [0.0, 0.31, 0.5] {
            let Some(pieces) = started(&roof, k, part) else {
                continue;
            };
            let up = if k == 0 { Vec3::Y } else { Vec3::Z };
            let mut ends: Vec<f64> = swept(&bar, &pieces, up)
                .unwrap()
                .iter()
                .map(|kind| match *kind {
                    WarningKind::CornerCutFlat { corner } => {
                        let at = corner_at(&pieces, corner);
                        assert!(at.y.abs() < 1e-9, "from {part} of piece {k}: {at:?}");
                        at.x
                    }
                    other => panic!("from {part} of piece {k}: {other:?}"),
                })
                .collect();
            ends.sort_by(f64::total_cmp);
            let right =
                matches!(ends[..], [a, b] if (a + half).abs() < 1e-9 && (b - half).abs() < 1e-9);
            assert!(right, "from {part} of piece {k}: {ends:?}");
        }
    }
}

/// The centred square of side `side` swept along `pieces`, a path made at a resolution of
/// `path_res` mm in a document of the default one, from a plane square to its start whose `x` is
/// `x`. Where a joint of the path is open by more than the document's resolution, a part of the
/// path is refused while it is made, before there is a path to sweep.
fn loose(
    side: f64,
    pieces: &[Piece],
    path_res: f64,
    x: Vec3,
    frame: &PathFrame,
) -> Result<(), MakeError> {
    let doc = Document::default();
    let h = side / 2.0;
    let corners = [[-h, -h], [h, -h], [h, h], [-h, h]].map(|[x, y]| Point2::new(x, y));
    let sides = (0..4).map(|k| Segment::line(corners[k], corners[(k + 1) % 4]));
    let square = Region::new(sides.collect(), vec![], doc.resolution()).unwrap();
    let path = Path::new(pieces, Resolution::new(Length::from_mm(path_res)).unwrap()).unwrap();
    let start = frames(&path, &[Stop::At(0.0)]).unwrap()[0];
    let plane = Frame::new(start.at, start.tangent.as_vec(), x).unwrap();
    sweep(&square, &plane, &path, frame, &mut PlainCx::new().cx(&doc)).map(|_| ())
}

/// A joint open by `gap` is the one before piece `piece`.
fn assert_gap(e: &FrameError, piece: usize, gap: f64) {
    match e {
        FrameError::Gap { index, gap: g } => {
            assert_eq!(*index, piece, "{e:?}");
            assert!((g - gap).abs() < 1e-9, "{e:?}, not {gap}");
        }
        other => panic!("{other:?}"),
    }
}

/// The line before the eight ends short of it, so the joint before piece 4 is open. A half of the
/// path (the first path) and the stretch after a tight bend (the second) are refused for it as they
/// are made; closed to within the document's resolution, the eight's lost wall is piece 5's.
#[test]
fn a_part_that_cannot_be_made_names_the_whole_paths_piece() {
    let turn = 300.0_f64.to_radians();
    let eight = [Arc(1.5, turn, 0.0), Arc(1.5, turn, PI)];
    let halves = [
        Line(20.0),
        Arc(20.0, 0.6, 0.0),
        Arc(20.0, 0.6, PI),
        Line(30.0),
    ];
    let bend = [Line(20.0), Arc(0.8, 1.2, 0.0), Line(15.0), Line(15.0)];
    let plain = PathFrame::Shaped(Shape::PLAIN);
    for before in [halves, bend] {
        for gap in [0.0, 5e-6, 5e-5] {
            let mut path = pieces(&[&before[..], &eight].concat());
            let Piece::Line { from, to } = path[3] else {
                panic!("a line")
            };
            let way = (to - from).normalized().unwrap().as_vec();
            path[3] = Piece::Line {
                from,
                to: to - way * gap,
            };
            let e = loose(2.0, &path, 1e-4, Vec3::X, &plain).unwrap_err();
            match &e {
                MakeError::Refused(Refusal::Path(f)) if gap > 1e-5 => assert_gap(f, 4, gap),
                e if gap < 1e-5 => assert_eq!(wall_lost(e), 5, "{gap}"),
                other => panic!("{gap}: {other:?}"),
            }
        }
    }
}

/// A closed path started inside an arc whose two halves have centres 9e-6 apart. Taken from its
/// first corner the arc is one, about the last half's centre, and ends 1.8e-5 from piece 1, though
/// no joint of the path given is open by more than 9e-6. The refusal names piece 1 and says that the
/// gap is in the path as restated.
#[test]
fn a_gap_a_closed_path_has_only_as_restated_names_the_piece_after_it() {
    let s = 50.0_f64.sqrt();
    let p = |x: f64, y: f64| Point3::new(x, y, 0.0);
    let arc = |centre: Point3, start: Point3| Piece::Arc {
        centre,
        axis: Vec3::Z.normalized().unwrap(),
        start,
        angle: PI / 4.0,
    };
    let line = |from: Point3, to: Point3| Piece::Line { from, to };
    let plain = PathFrame::Shaped(Shape::PLAIN);
    for d in [0.0, 4e-6, 9e-6] {
        let path = [
            arc(p(d, 0.0), p(s + d, s)),
            line(p(2.0 * d, 10.0), p(-10.0, 10.0)),
            line(p(-10.0, 10.0), p(10.0, 0.0)),
            arc(p(0.0, 0.0), p(10.0, 0.0)),
        ];
        // (closed to within the resolution as restated, it is swept)
        let Err(e) = loose(0.2, &path, 1e-5, Vec3::Z, &plain) else {
            assert!(d < 5e-6, "{d}");
            continue;
        };
        match &e {
            MakeError::Defect(Defect::Station(f)) if d > 5e-6 => {
                assert_gap(f, 1, 2.0 * d);
                let told = e.to_string();
                assert!(told.contains("as the sweep restates it"), "{told}");
            }
            other => panic!("{d}: {other:?}"),
        }
    }
}

/// Carried parallel, the path is swept in a run from corner to corner. The second run's own joint
/// is open: that before piece 2.
#[test]
fn a_parallel_run_that_cannot_be_made_names_the_whole_paths_piece() {
    let parallel = PathFrame::Shaped(Shape {
        orientation: Orientation::Parallel {
            least_crossing: 0.0,
        },
        ..Shape::PLAIN
    });
    let p = |x: f64, z: f64| Point3::new(x, 0.0, z);
    let line = |from: Point3, to: Point3| Piece::Line { from, to };
    for gap in [0.0, 5e-6, 5e-5] {
        let path = [
            line(Point3::ORIGIN, p(0.0, 5.0)),
            line(p(0.0, 5.0), p(3.0, 9.0)),
            line(p(3.0 + 0.6 * gap, 9.0 + 0.8 * gap), p(6.0, 13.0)),
        ];
        match loose(0.2, &path, 1e-4, Vec3::X, &parallel) {
            Ok(()) if gap < 1e-5 => {}
            Err(MakeError::Defect(Defect::Station(f))) if gap > 1e-5 => assert_gap(&f, 2, gap),
            other => panic!("{gap}: {other:?}"),
        }
    }
}

/// A run between cut corners, an arc after the corner and a line after the arc: the joint between
/// them, before piece 2, is the run's own.
#[test]
fn a_run_between_corners_that_cannot_be_made_names_the_whole_paths_piece() {
    let p = |x: f64, y: f64, z: f64| Point3::new(x, y, z);
    let plain = PathFrame::Shaped(Shape::PLAIN);
    for gap in [0.0, 5e-6, 5e-5] {
        let path = [
            Piece::Line {
                from: Point3::ORIGIN,
                to: p(0.0, 0.0, 20.0),
            },
            Piece::Arc {
                centre: p(0.0, 5.0, 20.0),
                axis: Vec3::Z.normalized().unwrap(),
                start: p(0.0, 0.0, 20.0),
                angle: FRAC_PI_2,
            },
            Piece::Line {
                from: p(5.0, 5.0 + gap, 20.0),
                to: p(5.0, 25.0, 20.0),
            },
        ];
        match loose(0.2, &path, 1e-4, Vec3::X, &plain) {
            Ok(()) if gap < 1e-5 => {}
            Err(MakeError::Refused(Refusal::Path(f))) if gap > 1e-5 => assert_gap(&f, 2, gap),
            other => panic!("{gap}: {other:?}"),
        }
    }
}
