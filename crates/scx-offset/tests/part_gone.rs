// Written for solidcorex. Apache-2.0.
//! Row PF13033 (issue #3743): a flat end moved in past the shallow groove beside it takes off the crest
//! of the wall that stands past the groove. The body is right, cut off flat, and the wall is still one of
//! its faces, so no warning told of the crest. `PartOfFaceGone` does, with the crest's top and how far the
//! end had gone when it went. Moved out past the top of a ridge beside it, the end fills the hollow
//! behind, and that is said the same way.
//!
//! **By hand.** The wall's profile is a Bezier curve. Its turns are found from its slope by halving, its
//! meeting with the end's new plane by halving too, and what the move takes off or adds is the integral of
//! the section's area over the height along it (Simpson's rule), less that of the far side. No kernel gives
//! any part of it.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)] // test

use core::f64::consts::PI;

use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings, Warning, WarningKind};
use scx_brep::{Brep, Document, Entity, FaceId};
use scx_local::{Goes, LocalError, Motion, say_part_gone};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, direct, offset_faces};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

/// The control points' distances from the axis go evenly from the flat's rim to the far end.
const BORE: [f64; 2] = [18.0, 11.0];
const BOSS: [f64; 2] = [9.0, 16.0];

/// Heights of the control points. The groove is 0.0048 deep and the crest past it 1.018 high, the issue's.
const ISSUE: &[f64] = &[0.0, 0.2, -6.0, 10.0];
/// 0.12 deep, 0.45 high.
const DEEPER: &[f64] = &[0.0, 1.0, -5.0, 9.0];
/// 0.46 deep, and the crest is lower than the flat: it stands 0.29 under it.
const SUNK: &[f64] = &[0.0, 2.0, -4.0, 9.0];
/// Grooves 0.070 and 0.266 deep with a crest past each, 0.32 and 1.06 high.
const TWO: &[f64] = &[0.0, 1.0, -8.0, 20.0, -24.0, 8.0, 12.0];
/// The first groove is 0.068 deep and the second does not come up to it, so both crests go at once.
const TWIN: &[f64] = &[0.0, 1.0, -8.0, 14.0, -16.0, 4.0, 12.0];
/// It only rises.
const PLAIN: &[f64] = &[0.0, 1.0, 2.0, 9.0];

/// How the profile makes a solid. The heights are turned over for one that the end is moved out of.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Made {
    /// The wall of a bore through a ring of radius 30.
    Bore,
    /// The outer wall of a solid turned about its axis.
    Boss,
    /// As the boss, drawn 5 along.
    Drawn,
}

struct Part {
    made: Made,
    heights: &'static [f64],
    /// Whether the heights are turned over, so that the end goes out to follow them.
    out: bool,
    body: Brep,
    up: Vec3,
    aside: Vec3,
}

fn cx_run<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The axis, and the direction of the seam about it.
fn upright(seam: f64) -> [Vec3; 2] {
    let (sin, cos) = (fmath::sin(seam), fmath::cos(seam));
    [Vec3::new(0.0, 0.0, 1.0), Vec3::new(cos, sin, 0.0)]
}

/// The axis along (2, 3, 6) / 7.
fn leaning() -> [Vec3; 2] {
    let over = |x, y, z| Vec3::new(x, y, z) * (1.0 / 7.0);
    [over(2.0, 3.0, 6.0), over(6.0, 2.0, -3.0)]
}

impl Part {
    fn new(made: Made, heights: &'static [f64], out: bool, [up, aside]: [Vec3; 2]) -> Self {
        let sign = if out { -1.0 } else { 1.0 };
        let ends = if made == Made::Bore { BORE } else { BOSS };
        #[allow(clippy::cast_precision_loss)]
        let at = |i: usize| {
            let share = i as f64 / (heights.len() - 1) as f64;
            Point2::new(ends[0] + share * (ends[1] - ends[0]), sign * heights[i])
        };
        let points: Vec<Point2> = (0..heights.len()).map(at).collect();
        let wall = match points[..] {
            [start, c1, c2, end] => Segment::Cubic { start, c1, c2, end },
            _ => Segment::bezier(&points).unwrap(),
        };
        let (rim, tip) = (points[0], points[points.len() - 1]);
        // the far side of the flat, and of the tip
        let far = if made == Made::Bore { 30.0 } else { 0.0 };
        let mut corners = vec![tip];
        if out {
            let other = if made == Made::Bore { 0.0 } else { 20.0 };
            corners.push(Point2::new(other, tip.y));
            corners.push(Point2::new(other, 20.0));
            corners.push(Point2::new(far, 20.0));
        } else {
            corners.push(Point2::new(far, tip.y));
        }
        corners.push(Point2::new(far, 0.0));
        corners.push(rim);
        let mut sides = vec![wall];
        sides.extend(corners.windows(2).map(|w| Segment::line(w[0], w[1])));
        let region = Region::new(sides, vec![], Document::default().resolution()).unwrap();
        let frame = Frame::new(Point3::ORIGIN, aside.cross(up), aside).unwrap();
        let body = cx_run(Proofs::Sample, |cx| {
            if made == Made::Drawn {
                let span = scx_make::Span::new(Length::ZERO, Length::from_mm(5.0));
                scx_make::extrude(&region, &frame, span, cx).unwrap().body
            } else {
                let whole = scx_make::Turn::Full;
                scx_make::revolve(&region, &frame, whole, cx).unwrap().body
            }
        });
        Self {
            made,
            heights,
            out,
            body,
            up,
            aside,
        }
    }

    fn high(&self, p: Point3) -> f64 {
        (p - Point3::ORIGIN).dot(self.up)
    }

    /// The flat end at height 0.
    fn flat(&self) -> FaceId {
        let level = |f: &scx_brep::Face<'_>| {
            f.uses()
                .all(|u| self.high(u.start().point()).abs() < 1e-9 && self.edge_is_level(u.edge()))
        };
        self.body.faces().find(level).unwrap().id()
    }

    fn edge_is_level(&self, e: scx_brep::Edge<'_>) -> bool {
        let scx_brep::EdgeShape::Curve { curve, interval } = e.shape() else {
            return false;
        };
        self.high(curve.point(interval.mid())).abs() < 1e-9
    }

    fn wall(&self) -> FaceId {
        // the one face whose edges reach from the flat to the tip on a bent curve
        let bent = |f: &scx_brep::Face<'_>| {
            !matches!(f.surface(), Surface::Plane(_) | Surface::Cylinder(_))
        };
        self.body.faces().find(bent).unwrap().id()
    }

    /// The profile's distance from the axis and height (before it is turned over) at `t`.
    fn at(&self, t: f64) -> [f64; 2] {
        let mut row = self.heights.to_vec();
        while row.len() > 1 {
            row = row
                .windows(2)
                .map(|w| (1.0 - t) * w[0] + t * w[1])
                .collect();
        }
        let ends = if self.made == Made::Bore { BORE } else { BOSS };
        [ends[0] + t * (ends[1] - ends[0]), row[0]]
    }

    fn rise(&self, t: f64) -> f64 {
        let step = 1e-6;
        (self.at(t + step)[1] - self.at(t - step)[1]) / (2.0 * step)
    }

    /// Where `f` changes its sign, by halving, over `n` even steps of the profile.
    fn roots(f: impl Fn(f64) -> f64) -> Vec<f64> {
        let n = 2000;
        let mut found = Vec::new();
        for i in 1..n {
            let (mut a, mut b) = (f64::from(i) / f64::from(n), f64::from(i + 1) / f64::from(n));
            if f(a) * f(b) > 0.0 {
                continue;
            }
            for _ in 0..50 {
                let m = 0.5 * (a + b);
                if f(a) * f(m) <= 0.0 { b = m } else { a = m }
            }
            found.push(0.5 * (a + b));
        }
        found
    }

    /// The places where the profile turns back: a groove's bottom, a crest's top, and so on.
    fn turns(&self) -> Vec<[f64; 2]> {
        let roots = Self::roots(|t| self.rise(t));
        roots.into_iter().map(|t| self.at(t)).collect()
    }

    /// What the end moved by `by` along the heights takes off or adds: it meets the wall at the last place
    /// of that height where `past`, at the first otherwise.
    fn changed(&self, by: f64, past: bool) -> f64 {
        let meets = Self::roots(|t| self.at(t)[1] - by);
        let to = *if past { meets.last() } else { meets.first() }.unwrap();
        let area = |r: f64| match self.made {
            Made::Drawn => 5.0 * r,
            _ => PI * r * r,
        };
        let n = 4000;
        let part = |i: u32| {
            let t = to * f64::from(i) / f64::from(n);
            let weight = match i {
                0 => 1.0,
                _ if i == n => 1.0,
                _ if i % 2 == 1 => 4.0,
                _ => 2.0,
            };
            weight * area(self.at(t)[0]) * self.rise(t)
        };
        let along = (0..=n).map(part).sum::<f64>() * to / (3.0 * f64::from(n));
        let far = if self.made == Made::Bore { 30.0 } else { 0.0 };
        let off = (along - area(far) * by).abs();
        if self.out { off } else { -off }
    }
}

fn vol(body: &Brep) -> f64 {
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let accuracy = RelAccuracy::new(1e-10).unwrap();
    let v = volume(body, accuracy, &mut Scratch::new(), &mut budget, &stop);
    v.unwrap().value
}

/// The ways to move the face `f` by `by` along its normal out of the material.
#[derive(Clone, Copy, Debug)]
enum Call {
    Offset,
    Direct,
    /// By a vector that leads aside as well.
    Slid,
    Plain,
}

const CALLS: [Call; 4] = [Call::Offset, Call::Direct, Call::Slid, Call::Plain];

impl Call {
    fn run(self, part: &Part, by: f64, proofs: Proofs) -> Result<(Brep, Vec<Warning>), String> {
        let (b, f) = (&part.body, part.flat());
        // the flat looks down
        let motion = Motion::Offset(Length::from_mm(by));
        cx_run(proofs, |cx| match self {
            Self::Offset => offset_faces(b, &[(f, Length::from_mm(by))], Join::Extend, cx)
                .map(|d| (d.body, d.report.warnings))
                .map_err(|e| e.to_string()),
            Self::Direct => direct::move_faces(b, &[f], motion, cx)
                .map(|d| (d.body, d.report.warnings))
                .map_err(|e| e.to_string()),
            Self::Slid => {
                let v = part.up * -by + part.aside * 0.3;
                direct::move_faces(b, &[f], Motion::Translate(v), cx)
                    .map(|d| (d.body, d.report.warnings))
                    .map_err(|e| e.to_string())
            }
            Self::Plain => scx_local::move_faces(b, &[f], motion, cx)
                .map(|d| (d.body, d.report.warnings))
                .map_err(|e| e.to_string()),
        })
    }
}

/// The parts of faces said to be gone: the face, the place, how far the move had gone, and the moved face.
type Told = (FaceId, Point3, Option<f64>, FaceId);

fn told(warnings: &[Warning]) -> Vec<Told> {
    let mut all = Vec::new();
    for w in warnings {
        if let WarningKind::PartOfFaceGone { at, after, by } = w.kind {
            let Entity::Face(face) = w.entity else {
                panic!("{w:?}")
            };
            let [x, y, z] = at.map(scx_brep::op::Mm::mm);
            all.push((
                face,
                Point3::new(x, y, z),
                after.map(scx_brep::op::Mm::mm),
                by,
            ));
        }
    }
    all.sort_by(|a, b| a.2.partial_cmp(&b.2).unwrap());
    all
}

/// Moves the flat by `by` along the heights in each way and both modes. `gone` are the parts that go: how deep
/// the groove is and where the crest's top is, as distance from the axis and height.
fn check(part: &Part, by: f64, gone: &[(f64, [f64; 2])], calls: &[Call], wall: Option<FaceId>) {
    let want = part.changed(by, !gone.is_empty());
    let before = vol(&part.body);
    let sign = if part.out { -1.0 } else { 1.0 };
    for &call in calls {
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let what = format!(
                "{:?} {:?} out {} by {by} {call:?} {proofs:?}",
                part.made, part.heights, part.out
            );
            let (body, warnings) = call
                .run(part, -sign * by, proofs)
                .unwrap_or_else(|e| panic!("{what}: {e}"));
            let got = vol(&body) - before;
            assert!((got - want).abs() < 1e-3, "{what}: {got} for {want}");
            let full = cx_run(proofs, |cx| {
                scx_check::check(&body, cx, scx_check::Scope::Full)
            });
            let full = full.unwrap();
            assert!(full.list.is_empty(), "{what}: {:?}", full.list);
            let told = told(&warnings);
            assert_eq!(told.len(), gone.len(), "{what}: {warnings:?}");
            for ((face, at, after, moved), (depth, [r, h])) in told.iter().zip(gone) {
                assert_eq!(*moved, part.flat(), "{what}");
                assert_eq!(*face, wall.unwrap_or_else(|| part.wall()), "{what}");
                let after = after.unwrap();
                assert!((after - depth).abs() < 2e-7, "{what}: {after} for {depth}");
                let high = part.high(*at);
                assert!((high - sign * h).abs() < 2e-7, "{what}: {high} for {h}");
                let p = *at - Point3::ORIGIN;
                let out = if part.made == Made::Drawn {
                    p.dot(part.aside)
                } else {
                    (p - part.up * high).length()
                };
                // within 2e-7 of the top in height, so within its root across
                assert!((out - r).abs() < 2e-3, "{what}: {out} for {r}");
            }
        }
    }
}

/// The issue's part, moved by less than the groove is deep and by more, up to 2 mm.
#[test]
fn the_crest_of_the_issue_s_bore_is_named() {
    let part = Part::new(Made::Bore, ISSUE, false, upright(0.0));
    let [groove, crest] = part.turns()[..] else {
        panic!()
    };
    assert!((groove[1] - 0.0048).abs() < 5e-5 && (crest[1] + 1.018).abs() < 5e-4);
    for by in [0.001, 0.004, 0.0047] {
        check(&part, by, &[], &CALLS, None);
    }
    for by in [0.005, 0.01, 0.1, 1.0, 2.0] {
        check(&part, by, &[(groove[1], crest)], &CALLS, None);
    }
    // away from the crest nothing goes
    for call in CALLS {
        let moved = call.run(&part, 0.1, Proofs::Sample);
        assert!(moved.is_err() || told(&moved.unwrap().1).is_empty());
    }
}

#[test]
fn a_crest_is_named_on_a_boss_a_drawn_part_and_whichever_way_the_end_goes() {
    for made in [Made::Bore, Made::Boss, Made::Drawn] {
        for heights in [ISSUE, DEEPER, SUNK] {
            for out in [false, true] {
                let part = Part::new(made, heights, out, upright(0.0));
                let [groove, crest] = part.turns()[..] else {
                    panic!()
                };
                let depth = groove[1];
                let calls = [Call::Offset, Call::Direct];
                // the offset refuses this one alone: a tangent hit it can't decide
                let refused = made == Made::Boss && heights == ISSUE && out;
                check(
                    &part,
                    0.8 * depth,
                    &[],
                    &calls[usize::from(refused)..],
                    None,
                );
                check(&part, depth + 0.02, &[(depth, crest)], &calls, None);
                check(&part, depth + 0.7, &[(depth, crest)], &calls, None);
            }
        }
    }
}

#[test]
fn two_crests_are_two_parts_where_the_second_groove_is_the_deeper() {
    let part = Part::new(Made::Bore, TWO, false, upright(0.0));
    let turns = part.turns();
    assert_eq!(turns.len(), 4);
    let (one, two) = ((turns[0][1], turns[1]), (turns[2][1], turns[3]));
    check(&part, 0.05, &[], &CALLS, None);
    check(&part, 0.5, &[one, two], &CALLS, None);
    let part = Part::new(Made::Bore, TWIN, false, upright(0.0));
    let turns = part.turns();
    assert_eq!(turns.len(), 4);
    check(&part, 0.5, &[(turns[0][1], turns[3])], &CALLS, None);
}

#[test]
fn a_wall_that_only_rises_loses_no_part() {
    for made in [Made::Bore, Made::Boss, Made::Drawn] {
        for out in [false, true] {
            let part = Part::new(made, PLAIN, out, upright(0.0));
            for by in [0.01, 1.0] {
                check(&part, by, &[], &[Call::Offset, Call::Direct], None);
            }
        }
    }
}

#[test]
fn the_crest_is_named_with_the_axis_and_the_seam_elsewhere() {
    for axes in [upright(0.6131), upright(1.9), leaning()] {
        for made in [Made::Bore, Made::Drawn] {
            let part = Part::new(made, ISSUE, false, axes);
            let [groove, crest] = part.turns()[..] else {
                panic!()
            };
            check(&part, 0.004, &[], &CALLS, None);
            check(&part, 0.1, &[(groove[1], crest)], &CALLS, None);
        }
    }
}

/// Every face on the spline copy of its surface.
#[test]
fn the_crest_is_named_on_spline_copies() {
    for made in [Made::Bore, Made::Drawn] {
        let mut part = Part::new(made, ISSUE, false, upright(0.0));
        let [groove, crest] = part.turns()[..] else {
            panic!()
        };
        let wall = part.wall();
        part.body = scx_bodyq::nurbs_twin(&part.body, &[]).unwrap().body;
        let calls = [Call::Offset, Call::Direct];
        check(&part, 0.004, &[], &calls, Some(wall));
        // the direct move refuses the drawn part past the groove: a gap at the new corner
        let builds = if made == Made::Drawn { 1 } else { 2 };
        check(
            &part,
            0.1,
            &[(groove[1], crest)],
            &calls[..builds],
            Some(wall),
        );
    }
}

/// A part drawn from y = 0 to -5 with a crest on either side of its flat end: x and height of the walls'
/// control points, the second of them at the heights `right` and `left`.
fn two_sided(right: f64, left: f64) -> Part {
    let side = |sign: f64, a: f64| {
        let at = [
            (9.0, 0.0),
            (9.0 + 7.0 / 3.0, a),
            (16.0 - 7.0 / 3.0, -6.0),
            (16.0, 10.0),
        ];
        at.map(|(x, z)| Point2::new(sign * x, z))
    };
    let (r, l) = (side(1.0, right), side(-1.0, left));
    let sides = vec![
        Segment::Cubic {
            start: r[0],
            c1: r[1],
            c2: r[2],
            end: r[3],
        },
        Segment::line(r[3], l[3]),
        Segment::Cubic {
            start: l[3],
            c1: l[2],
            c2: l[1],
            end: l[0],
        },
        Segment::line(l[0], r[0]),
    ];
    let region = Region::new(sides, vec![], Document::default().resolution()).unwrap();
    let [up, aside] = upright(0.0);
    let frame = Frame::new(Point3::ORIGIN, aside.cross(up), aside).unwrap();
    let span = scx_make::Span::new(Length::ZERO, Length::from_mm(5.0));
    let body = cx_run(Proofs::Sample, |cx| {
        scx_make::extrude(&region, &frame, span, cx).unwrap().body
    });
    Part {
        made: Made::Drawn,
        heights: ISSUE,
        out: false,
        body,
        up,
        aside,
    }
}

/// The end caps touch both walls and join nothing: each wall's crest is told on that wall, with its own
/// place and distance. Groove and crest are the roots of the slope of `3 a t (1 - t)^2 - 18 t^2 (1 - t) +
/// 10 t^3` for a = 0.2 and 1.
#[test]
fn a_crest_on_either_side_of_the_end_is_told_on_its_own_wall() {
    // how deep the groove, and the crest's x and height
    let crest = |a: f64| {
        if a == 0.2 {
            (0.004_802_748_4, 12.019_381_18, -1.018_211_72)
        } else {
            (0.103_164_552_2, 12.103_610_92, -0.685_890_88)
        }
    };
    for (right, left) in [(0.2, 1.0), (1.0, 0.2), (0.2, 0.2)] {
        let plain = two_sided(right, left);
        // the wall on the side of `sign`
        let wall = |sign: f64| {
            let on = |f: &scx_brep::Face<'_>| {
                !matches!(f.surface(), Surface::Plane(_))
                    && f.uses().all(|u| sign * u.start().point().x > 1.0)
            };
            plain.body.faces().find(on).unwrap().id()
        };
        let walls = [
            (wall(1.0), 1.0, crest(right)),
            (wall(-1.0), -1.0, crest(left)),
        ];
        let mut copy = two_sided(right, left);
        copy.body = scx_bodyq::nurbs_twin(&plain.body, &[]).unwrap().body;
        let flat = plain.flat();
        for (form, part, calls) in [("planes", &plain, &CALLS[..]), ("nets", &copy, &CALLS[..1])] {
            for by in [0.02, 0.5] {
                // the offset refuses the copies at 0.02: a change of topology
                if form == "nets" && by < 0.1 {
                    continue;
                }
                for &call in calls {
                    for proofs in [Proofs::Sample, Proofs::Prove] {
                        let what = format!("{form} {right} {left} by {by} {call:?} {proofs:?}");
                        let made = call.run(part, -by, proofs);
                        let (body, warnings) = made.unwrap_or_else(|e| panic!("{what}: {e}"));
                        let full = cx_run(proofs, |cx| {
                            scx_check::check(&body, cx, scx_check::Scope::Full)
                        });
                        assert!(full.unwrap().list.is_empty(), "{what}");
                        let told = told(&warnings);
                        let gone = walls.iter().filter(|w| w.2.0 < by);
                        assert_eq!(told.len(), gone.clone().count(), "{what}: {told:?}");
                        for &(face, sign, (depth, x, high)) in gone {
                            let one = told.iter().find(|t| t.0 == face);
                            let &(_, at, after, moved) = one.unwrap();
                            assert_eq!(moved, flat, "{what}");
                            assert!((after.unwrap() - depth).abs() < 2e-7, "{what}: {after:?}");
                            assert!((at.z - high).abs() < 2e-7, "{what}: {at:?}");
                            assert!((sign * at.x - x).abs() < 2e-3, "{what}: {at:?}");
                        }
                    }
                }
            }
        }
    }
}

/// How a face is written anew, the same surface.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Written {
    /// A line, or the wall's profile, moved straight.
    Extrusion,
    /// The plane 1 behind it, offset by 1.
    Offset,
    /// A line turned about a point 200 beside the part, its trims fitted anew.
    Turned,
    /// A flat net, its trims fitted anew.
    Net,
}

/// `body` with `faces` written as `how`.
fn written(body: &Brep, faces: &[FaceId], how: Written) -> Brep {
    use scx_num::extent1d::Extent1d;
    use scx_num::extent2d::Extent2d;
    if how == Written::Net {
        return scx_bodyq::nurbs_twin_of(body, faces).unwrap().body;
    }
    let long = Extent1d::new(-100.0, 100.0).unwrap();
    let mut draft = body.clone().into_draft();
    for &id in faces {
        let face = body.face(id).unwrap();
        let old = face.surface();
        let at = |u: f64, v: f64| old.point(Point2::new(u, v));
        let made = match (old, how) {
            (Surface::Plane(_), Written::Extrusion) => {
                let (o, x, y) = (at(0.0, 0.0), at(1.0, 0.0), at(0.0, 1.0));
                let line = scx_curve::Curve::Line(scx_curve::Line::new(o, x - o).unwrap());
                let sweep = scx_surface::Extrusion::new(&line, long, y - o, long).unwrap();
                scx_surface::Procedural::new(sweep).unwrap()
            }
            (Surface::Plane(p), Written::Turned) => {
                let (o, z) = (p.frame().origin(), p.frame().z().as_vec());
                let x = at(1.0, 0.0) - o;
                // no edge of the part runs through it
                let middle = o + x * 200.0 + z.cross(x) * 37.0;
                let line = scx_curve::Curve::Line(scx_curve::Line::new(middle, x).unwrap());
                let run = Extent1d::new(100.0, 300.0).unwrap();
                let about = |axis: Vec3| {
                    let turn = scx_surface::Revolution::new(&line, run, middle, axis).unwrap();
                    scx_surface::Procedural::new(turn).unwrap()
                };
                // the one that looks the way the plane does
                let [one, other] = [about(z), about(-z)];
                let uv = Point2::new(1.0, 200.0);
                let above = [scx_nurbs::Approach::Above; 2];
                let looks = Surface::from(one.clone()).normal(uv, above).unwrap();
                if looks.as_vec().dot(z) > 0.0 {
                    one
                } else {
                    other
                }
            }
            (Surface::Plane(p), _) => {
                let (o, x, z) = (
                    p.frame().origin(),
                    at(1.0, 0.0) - p.frame().origin(),
                    p.frame().z().as_vec(),
                );
                let behind = scx_surface::Plane::new(Frame::new(o - z, z, x).unwrap());
                let over = Extent2d::from_intervals(long, long);
                let offset = scx_surface::Offset::regular_on(
                    behind.into(),
                    Length::from_mm(1.0),
                    over,
                    (over, &scx_surface::WholeBox),
                    (1e-6, Proofs::Sample),
                    &mut Budget::new(200_000_000),
                    &Stop::new(),
                );
                scx_surface::Procedural::new(offset.unwrap()).unwrap()
            }
            _ => {
                // the profile is the wall's edge in the plane of v = 0
                let spans = face.uv_box().unwrap();
                let profile = face.uses().find_map(|u| match u.edge().shape() {
                    scx_brep::EdgeShape::Curve { curve, interval } => {
                        let on = |t: f64| (curve.point(t) - at(t, 0.0)).length() < 1e-9;
                        let whole = [interval.min(), interval.mid(), interval.max()];
                        whole.into_iter().all(on).then_some((curve, *interval))
                    }
                    scx_brep::EdgeShape::Collapsed => None,
                });
                let (profile, run) = profile.unwrap();
                let up = at(run.min(), 1.0) - at(run.min(), 0.0);
                let sweep = scx_surface::Extrusion::new(profile, run, up, spans.y_interval());
                scx_surface::Procedural::new(sweep.unwrap()).unwrap()
            }
        };
        let made = Surface::Procedural(std::sync::Arc::new(made));
        let uv = face.uv_box().unwrap();
        let same = |p| (made.point(p) - old.point(p)).length() < 1e-9;
        let all = [uv.min(), uv.min().lerp(uv.max(), 0.5), uv.max()];
        assert!(
            how == Written::Turned || all.into_iter().all(same),
            "{how:?}"
        );
        let record = draft.face_mut(id).unwrap();
        (record.surface, record.made_over) = (made, None);
        if how == Written::Turned {
            let (doc, mut budget) = (Document::default(), Budget::unlimited());
            let fitted =
                draft.write_pcurves_fitting(id, &doc, Proofs::Prove, &mut budget, &Stop::new());
            fitted.unwrap();
        }
    }
    let whole = draft.finish(&Document::default());
    whole.map_err(|u| u.cause).unwrap().0
}

/// `body` with the spline edges of `faces` bowed along `along`, by 3/4 of `d` in the middle: the surfaces and
/// trims stay, and the curves stray from the faces.
fn bowed(body: &Brep, faces: &[FaceId], along: Vec3, d: f64) -> Brep {
    let mut draft = body.clone().into_draft();
    let mut edges = 0;
    for u in faces.iter().flat_map(|&f| body.face(f).unwrap().uses()) {
        let scx_brep::EdgeShape::Curve { curve, .. } =
            &mut draft.edge_mut(u.edge().id()).unwrap().shape
        else {
            continue;
        };
        let scx_curve::Curve::Nurbs(old) = &*curve else {
            continue;
        };
        let mut points = old.points().to_vec();
        assert_eq!((old.degree(), points.len()), (3, 4));
        for p in &mut points[1..3] {
            *p = (Point3::from_array(*p) + along * d).to_array();
        }
        let knots = scx_nurbs::KnotVector::new(3, old.knots().to_vec()).unwrap();
        let new = scx_nurbs::NurbsCurve::new(knots, points, None).unwrap();
        *curve = scx_curve::Curve::Nurbs(std::sync::Arc::new(new));
        edges += 1;
    }
    assert!(edges >= faces.len(), "{edges}");
    let whole = draft.finish(&Document::default());
    whole.map_err(|u| u.cause).unwrap().0
}

/// The flat ends of a drawn part, and its curved walls.
fn caps_and_walls(part: &Part) -> [Vec<FaceId>; 2] {
    let along = part.up.cross(part.aside);
    let faces = |keep: &dyn Fn(&Surface) -> bool| {
        let on = part.body.faces().filter(|f| keep(f.surface()));
        on.map(scx_brep::Face::id).collect::<Vec<_>>()
    };
    [
        faces(&|s| matches!(s, Surface::Plane(p) if p.frame().z().as_vec().dot(along).abs() > 0.5)),
        faces(&|s| !matches!(s, Surface::Plane(_))),
    ]
}

/// What is told does not hang on how the faces are written: a flat cap joins nothing as an extrusion of a
/// line, as a turned line, as an offset or as a net, and a wall still joins its own two edges as an extrusion.
/// Nor on how far within the resolution an edge's curve strays from its cap: by 0, 4.5e-6 and 6.75e-6 here.
#[test]
fn the_same_is_told_however_the_caps_and_walls_are_written() {
    use Written::{Extrusion, Net, Offset, Turned};
    let mut wrong = Vec::new();
    let parts = [
        ("two 0.2 1", two_sided(0.2, 1.0), 2),
        ("two 1 0.2", two_sided(1.0, 0.2), 2),
        ("two 0.2 0.2", two_sided(0.2, 0.2), 2),
        ("one", Part::new(Made::Drawn, ISSUE, false, upright(0.0)), 1),
    ];
    for (name, part, count) in &parts {
        let [caps, walls] = caps_and_walls(part);
        assert_eq!((caps.len(), walls.len()), (2, *count), "{name}");
        let all = [&caps[..], &walls].concat();
        let forms = [
            (&caps[..1], Extrusion),
            (&caps[1..], Extrusion),
            (&caps, Extrusion),
            (&walls, Extrusion),
            (&all, Extrusion),
            (&caps[..1], Turned),
            (&caps, Turned),
            (&caps[..1], Net),
            (&caps, Net),
        ];
        let (flat, along) = (part.flat(), part.up.cross(part.aside));
        let plain = CALLS.map(|call| told(&call.run(part, -0.5, Proofs::Sample).unwrap().1));
        let alike = |told: &[Told], plain: &[Told]| {
            let mut named: Vec<FaceId> = told.iter().map(|t| t.0).collect();
            named.sort_unstable();
            let same = told.iter().all(|t| {
                plain.iter().any(|p| {
                    let after = t.2.unwrap() - p.2.unwrap();
                    let high = (t.1 - p.1).dot(part.up);
                    // the wall's two edges go together: the last digit says which of them is read
                    let aside = (t.1 - p.1).dot(along);
                    let ends = [0.0, 5.0].iter().any(|y| (aside.abs() - y).abs() < 1e-5);
                    (t.0, t.3) == (p.0, p.3)
                        && after.abs() < 4e-7
                        && high.abs() < 4e-7
                        && ends
                        && (t.1 - p.1 - along * aside).length() < 4e-3
                })
            });
            named == walls && same
        };
        // every one of the calls refuses a body with an offset surface, so the reading is asked itself
        for faces in [&caps[..1], &caps] {
            let copy = written(&part.body, faces, Offset);
            let read = cx_run(Proofs::Sample, |cx| {
                let motion = Motion::Offset(Length::from_mm(-0.5));
                let mut made = scx_local::move_faces(&part.body, &[flat], motion, cx).unwrap();
                made.report.warnings.clear();
                say_part_gone(made, &copy, &[(flat, Goes::Out(-0.5))], cx)
            });
            let told = told(&read.unwrap().report.warnings);
            if !alike(&told, &plain[0]) {
                wrong.push(format!("{name} {faces:?} Offset: {told:?}"));
            }
        }
        let bows = [6e-6, 9e-6, -9e-6]
            .into_iter()
            .flat_map(|d| [(&caps[..1], Extrusion, d), (&caps, Extrusion, d)]);
        for (faces, how, bow) in forms.map(|(f, h)| (f, h, 0.0)).into_iter().chain(bows) {
            let mut body = written(&part.body, faces, how);
            if bow != 0.0 {
                body = bowed(&body, faces, along, bow);
            }
            let copy = Part { body, ..*part };
            for (call, plain) in CALLS.into_iter().zip(&plain) {
                for proofs in [Proofs::Sample, Proofs::Prove] {
                    let what = format!("{name} {faces:?} {how:?} {bow} {call:?} {proofs:?}");
                    let told = match call.run(&copy, -0.5, proofs) {
                        Ok((_, warnings)) => told(&warnings),
                        Err(e) => {
                            wrong.push(format!("{what}: {e}"));
                            continue;
                        }
                    };
                    if !alike(&told, plain) {
                        wrong.push(format!("{what}: {told:?}, plain {plain:?}"));
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// The wall goes out as the end goes in past the groove: the crest goes, and how far the end had gone then
/// is not stated.
#[test]
fn with_the_wall_moved_as_well_no_distance_is_given() {
    let part = Part::new(Made::Bore, DEEPER, false, upright(0.0));
    let asks = [(part.wall(), 0.02), (part.flat(), -1.0)].map(|(f, d)| (f, Length::from_mm(d)));
    for asks in [asks, [asks[1], asks[0]]] {
        let made = cx_run(Proofs::Sample, |cx| {
            offset_faces(&part.body, &asks, Join::Extend, cx)
        });
        let told = told(&made.unwrap().report.warnings);
        let [(face, _, None, by)] = told[..] else {
            panic!("{told:?}")
        };
        assert_eq!((face, by), (part.wall(), part.flat()));
    }
}

/// The reading takes what it needs and no more, and a spent grant and a stop come out as themselves.
#[test]
fn the_reading_is_paid_for_and_stops() {
    let part = Part::new(Made::Drawn, ISSUE, false, upright(0.0));
    let (b, flat) = (&part.body, part.flat());
    let asks = [(flat, Goes::Out(-0.1))];
    let doc = Document::default();
    let read = |grant: u64, stop: &Stop| {
        let plain = Settings::new();
        let (mut scratch, go) = (Scratch::new(), Stop::new());
        let mut made = scx_local::move_faces(
            b,
            &[flat],
            Motion::Offset(Length::from_mm(-0.1)),
            &mut Cx::new(&doc, &plain, &mut scratch, &go, &NoTrace),
        )
        .unwrap();
        made.report.warnings.clear();
        made.report.work = 0;
        let settings = Settings::new().with_budget(grant);
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
        say_part_gone(made, b, &asks, &mut cx).map(|d| (d.report.work, told(&d.report.warnings)))
    };
    let (work, whole) = read(u64::MAX, &Stop::new()).unwrap();
    assert_eq!(whole.len(), 1);
    assert_eq!(read(work, &Stop::new()).unwrap(), (work, whole));
    for grant in [0, 1, work / 2, work - 1] {
        let spent = read(grant, &Stop::new()).unwrap_err();
        assert!(spent.spent(), "{grant} of {work}: {spent}");
    }
    let stop = Stop::new();
    stop.set();
    assert!(matches!(read(u64::MAX, &stop), Err(LocalError::Stopped)));
}
