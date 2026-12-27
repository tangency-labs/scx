// Written for solidcorex. Apache-2.0.
//! [`trim`] (BO16) judged against closed forms: the kept regions' areas, a pick on a cut
//! refused, and a tool that only touches refused. No answer is read from the pin. Ported as
//! truths: the pin's `tests/trim.rs:371` (a slot cut out of a half cylinder; here the window
//! a wedge-shaped tool sheet cuts, whose straight sides are the same rulings, since the
//! slot's dropped round ends belong to `BO16b`), `:627` (a cut that ends on another cut's line; here
//! the tool is a T of three faces), and `trim_sheet`'s own `:147` (a bent cutter, 35 to 65)
//! and `:250` (refusals). [`split_sheet`] the same way: its `:256` (every region of a
//! sheet), `:322` (a closed body's open halves) and `:348` (refusals; the same sheet twice
//! is one value here, not two operands).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;
use std::collections::BTreeMap;

use scx_boolean::{BooleanError, BooleanRefusal, NoItems, TrimRefusal, split_sheet, trim};
use scx_brep::op::{Cx, Done, NoTrace, Scratch, Settings};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, Entity, FaceRecord, Operand, Origin,
    RegionId, ShellId, ShellRecord, VertexId, VertexRecord,
};
use scx_curve::{Circle, Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath::{atan, cos, sin};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Cylinder, Plane, Surface};
use scx_testkit::bodies::made::{block, cylinder, sphere, torus};

fn frame(o: [f64; 3], z: [f64; 3]) -> Frame {
    let x = if z[2].abs() > 0.5 {
        [1.0, 0.0, 0.0]
    } else {
        [0.0, 0.0, 1.0]
    };
    let z = Vec3::new(z[0], z[1], z[2]);
    let x = Vec3::new(x[0], x[1], x[2]);
    let x = x - z * (x.dot(z) / z.dot(z));
    Frame::new(Point3::new(o[0], o[1], o[2]), z, x).unwrap()
}

fn plane(o: [f64; 3], n: [f64; 3]) -> Surface {
    Surface::Plane(Plane::new(frame(o, n)))
}

fn pt(p: [f64; 3]) -> Point3 {
    Point3::new(p[0], p[1], p[2])
}

fn run<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn trimmed(target: &Brep, tool: &Brep, keep: &[[f64; 3]]) -> Result<Done<NoItems>, BooleanError> {
    let keep: Vec<Point3> = keep.iter().copied().map(pt).collect();
    run(|cx| trim(target, tool, &keep, cx))
}

fn refusal(r: Result<Done<NoItems>, BooleanError>) -> TrimRefusal {
    match r {
        Err(BooleanError::Refused(BooleanRefusal::Trim(t))) => t,
        other => panic!("not a trim refusal: {other:?}"),
    }
}

fn face_area(f: scx_brep::Face<'_>) -> f64 {
    scx_mass::face_area(
        f,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn area(b: &Brep) -> f64 {
    b.faces().map(face_area).sum()
}

fn close(got: f64, want: f64, what: &str) {
    assert!(
        (got - want).abs() <= 1e-9 * want.abs().max(1.0),
        "{what}: got {got}, want {want}"
    );
}

/// The area kept and the faces, for each set of picks.
fn kept(target: &Brep, tool: &Brep, keep: &[[f64; 3]]) -> (f64, usize) {
    let done = trimmed(target, tool, keep).unwrap();
    (area(&done.body), done.body.faces().len())
}

/// A sheet written by hand: faces with both sides in one shell of the outside, edges shared
/// where two faces name the same ends.
struct SheetDraft {
    draft: Draft,
    outside: ShellId,
    vertices: BTreeMap<[u64; 3], VertexId>,
    lines: BTreeMap<([u64; 3], [u64; 3]), EdgeId>,
    doc: Document,
}

impl SheetDraft {
    fn new() -> Self {
        let mut draft = Draft::new();
        let outside = draft
            .add_shell(ShellRecord::new(RegionId::OUTSIDE))
            .unwrap();
        Self {
            draft,
            outside,
            vertices: BTreeMap::new(),
            lines: BTreeMap::new(),
            doc: Document::default(),
        }
    }

    fn key(p: [f64; 3]) -> [u64; 3] {
        // Rounded so that ends computed two ways meet.
        p.map(|x| ((x * 1e9).round() / 1e9 + 0.0).to_bits())
    }

    fn vertex(&mut self, p: [f64; 3]) -> VertexId {
        let k = Self::key(p);
        if let Some(&v) = self.vertices.get(&k) {
            return v;
        }
        let v = self.draft.add_vertex(VertexRecord::new(pt(p))).unwrap();
        self.vertices.insert(k, v);
        v
    }

    /// The straight edge from `p` to `q`, made the first time, in the sense of a use from `p`.
    fn line(&mut self, p: [f64; 3], q: [f64; 3]) -> (EdgeId, Sense) {
        let (kp, kq) = (Self::key(p), Self::key(q));
        if let Some(&e) = self.lines.get(&(kq, kp)) {
            return (e, Sense::Reversed);
        }
        if let Some(&e) = self.lines.get(&(kp, kq)) {
            return (e, Sense::Forward);
        }
        let (a, b) = (self.vertex(p), self.vertex(q));
        let shape = EdgeShape::Curve {
            curve: Curve::Line(Line::new(pt(p), pt(q) - pt(p)).unwrap()),
            interval: Extent1d::new(0.0, 1.0).unwrap(),
        };
        let e = self.draft.add_edge(EdgeGeom::new(shape, [a, b])).unwrap();
        self.lines.insert((kp, kq), e);
        (e, Sense::Forward)
    }

    /// The arc of radius `r` about the z axis at height `z` from angle `t0` to `t1`
    /// (counter-clockwise seen from +z); a whole turn when `t1 - t0` is `2 pi`.
    fn arc(&mut self, r: f64, z: f64, t0: f64, t1: f64) -> EdgeId {
        let at = |t: f64| [r * cos(t), r * sin(t), z];
        let a = self.vertex(at(t0));
        let b = if (t1 - t0 - 2.0 * PI).abs() < 1e-12 {
            a
        } else {
            self.vertex(at(t1))
        };
        let c = Circle::new(
            frame([0.0, 0.0, z], [0.0, 0.0, 1.0]),
            Length::from_mm(r),
            Sense::Forward,
        )
        .unwrap();
        let shape = EdgeShape::Curve {
            curve: Curve::Circle(c),
            interval: Extent1d::new(t0, t1).unwrap(),
        };
        self.draft.add_edge(EdgeGeom::new(shape, [a, b])).unwrap()
    }

    fn face(&mut self, surface: Surface, uses: Vec<(EdgeId, Sense)>) {
        let loops = self
            .draft
            .exact_loops(&surface, &[uses], &self.doc)
            .unwrap();
        self.draft
            .add_face(FaceRecord::new(
                surface,
                [self.outside, self.outside],
                loops,
            ))
            .unwrap();
    }

    /// A planar polygon face, `n` its normal.
    fn polygon(&mut self, corners: &[[f64; 3]], n: [f64; 3]) {
        let uses = (0..corners.len())
            .map(|i| self.line(corners[i], corners[(i + 1) % corners.len()]))
            .collect();
        self.face(plane(corners[0], n), uses);
    }

    fn finish(self) -> Brep {
        self.draft.finish(&self.doc).unwrap().0
    }

    /// The faces from here on in a shell of their own.
    fn new_shell(&mut self) {
        self.outside = self
            .draft
            .add_shell(ShellRecord::new(RegionId::OUTSIDE))
            .unwrap();
    }
}

fn polygons(polys: &[(&[[f64; 3]], [f64; 3])]) -> Brep {
    let mut s = SheetDraft::new();
    for &(c, n) in polys {
        s.polygon(c, n);
    }
    s.finish()
}

/// The square [lo, hi]^2 at height z.
fn square(lo: f64, hi: f64, z: f64) -> Brep {
    polygons(&[(
        &[[lo, lo, z], [hi, lo, z], [hi, hi, z], [lo, hi, z]],
        [0.0, 0.0, 1.0],
    )])
}

/// The rectangle in the plane y = `y` over x in [x0, x1], z in [z0, z1].
fn wall_y(y: f64, x: [f64; 2], z: [f64; 2]) -> Brep {
    polygons(&[(
        &[
            [x[0], y, z[0]],
            [x[1], y, z[0]],
            [x[1], y, z[1]],
            [x[0], y, z[1]],
        ],
        [0.0, -1.0, 0.0],
    )])
}

/// The cylinder sheet of radius `r` about the z axis from z0 to z1: one face, its loop round
/// the seam at angle 0.
fn tube(r: f64, z0: f64, z1: f64) -> Brep {
    let mut s = SheetDraft::new();
    let low = s.arc(r, z0, 0.0, 2.0 * PI);
    let high = s.arc(r, z1, 0.0, 2.0 * PI);
    let (seam, up) = s.line([r, 0.0, z0], [r, 0.0, z1]);
    let cyl = Cylinder::new(
        frame([0.0, 0.0, z0], [0.0, 0.0, 1.0]),
        Length::from_mm(r),
        Sense::Forward,
    )
    .unwrap();
    s.face(
        Surface::Cylinder(cyl),
        vec![
            (low, Sense::Forward),
            (seam, up),
            (high, Sense::Reversed),
            (seam, up.reversed()),
        ],
    );
    s.finish()
}

/// The half cylinder of radius 10 about z over y >= 0, from z = 0 to 40: area 400 pi.
fn half_cylinder() -> Brep {
    let r = 10.0;
    let mut s = SheetDraft::new();
    let low = s.arc(r, 0.0, 0.0, PI);
    let (left, l) = s.line([-r, 0.0, 0.0], [-r, 0.0, 40.0]);
    let high = s.arc(r, 40.0, 0.0, PI);
    let (right, rs) = s.line([r, 0.0, 40.0], [r, 0.0, 0.0]);
    let cyl = Cylinder::new(
        frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]),
        Length::from_mm(r),
        Sense::Forward,
    )
    .unwrap();
    s.face(
        Surface::Cylinder(cyl),
        vec![
            (low, Sense::Forward),
            (left, l),
            (high, Sense::Reversed),
            (right, rs),
        ],
    );
    s.finish()
}

/// The wedge between the half-planes through the z axis at angles `t0 < t1`, from radius 5
/// to 15 and height 12 to 28, as a sheet of its four sides (open at the radial ends): two
/// rectangles on the half-planes and two annular sectors on z = 12 and z = 28.
fn wedge(t0: f64, t1: f64) -> Brep {
    let p = |t: f64, rho: f64, z: f64| [rho * cos(t), rho * sin(t), z];
    let mut s = SheetDraft::new();
    for t in [t0, t1] {
        let n = [sin(t), -cos(t), 0.0];
        s.polygon(
            &[
                p(t, 5.0, 12.0),
                p(t, 15.0, 12.0),
                p(t, 15.0, 28.0),
                p(t, 5.0, 28.0),
            ],
            n,
        );
    }
    for z in [12.0, 28.0] {
        let out = s.line(p(t0, 5.0, z), p(t0, 15.0, z));
        let far = s.arc(15.0, z, t0, t1);
        let back = s.line(p(t1, 15.0, z), p(t1, 5.0, z));
        let near = s.arc(5.0, z, t0, t1);
        s.face(
            plane([0.0, 0.0, z], [0.0, 0.0, 1.0]),
            vec![out, (far, Sense::Forward), back, (near, Sense::Reversed)],
        );
    }
    s.finish()
}

/// `tests/trim.rs:371`'s truth with a wedge for the slot: the half-planes at pi/2 -+ atan(a/d)
/// (a = 3, d = 20) are the rulings the slot's straight sides drop onto, and the planes z = 12
/// and 28 close the window, so the piece inside is r * 2 atan(a / d) * 16 and the rest is
/// 400 pi less it. Both picked keep the whole wall in two faces.
#[test]
fn a_wedge_cuts_its_closed_form_window_out_of_a_half_cylinder() {
    let (r, a, d) = (10.0_f64, 3.0_f64, 20.0_f64);
    let alpha = atan(a / d);
    let target = half_cylinder();
    let tool = wedge(PI / 2.0 - alpha, PI / 2.0 + alpha);
    let inside = 32.0 * r * alpha;
    let all = 400.0 * PI;
    let (middle, beside) = ([0.0, r, 20.0], [r, 0.0, 20.0]);
    let (got, n) = kept(&target, &tool, &[middle]);
    close(got, inside, "inside");
    assert_eq!(n, 1);
    let (got, n) = kept(&target, &tool, &[beside]);
    close(got, all - inside, "outside");
    assert_eq!(n, 1);
    let (got, n) = kept(&target, &tool, &[middle, beside]);
    close(got, all, "both");
    assert_eq!(n, 2);
    assert_eq!(target.faces().len(), 1, "the target stays as it was");
}

/// `tests/trim.rs:627`'s truth: on the square [0, 20]^2 the line y = 10 and the line x = 10
/// from y = 10 up past the edge (a tool of three faces meeting along x = y = 10) leave the
/// lower half, 200, and two upper quarters, 100 each.
#[test]
fn a_cut_that_ends_on_another_cut_leaves_a_half_and_two_quarters() {
    let target = square(0.0, 20.0, 0.0);
    let n = [0.0, -1.0, 0.0];
    let tool = polygons(&[
        (
            &[
                [-5.0, 10.0, -5.0],
                [10.0, 10.0, -5.0],
                [10.0, 10.0, 5.0],
                [-5.0, 10.0, 5.0],
            ],
            n,
        ),
        (
            &[
                [10.0, 10.0, -5.0],
                [25.0, 10.0, -5.0],
                [25.0, 10.0, 5.0],
                [10.0, 10.0, 5.0],
            ],
            n,
        ),
        (
            &[
                [10.0, 10.0, -5.0],
                [10.0, 25.0, -5.0],
                [10.0, 25.0, 5.0],
                [10.0, 10.0, 5.0],
            ],
            [1.0, 0.0, 0.0],
        ),
    ]);
    for (p, want) in [
        ([5.0, 5.0, 0.0], 200.0),
        ([5.0, 15.0, 0.0], 100.0),
        ([15.0, 15.0, 0.0], 100.0),
    ] {
        let (got, faces) = kept(&target, &tool, &[p]);
        close(got, want, &format!("{p:?}"));
        assert_eq!(faces, 1, "{p:?}");
    }
    let (got, faces) = kept(&target, &tool, &[[5.0, 15.0, 0.0], [15.0, 15.0, 0.0]]);
    close(got, 200.0, "the two quarters");
    assert_eq!(faces, 2);
}

/// `trim_sheet`'s `:147`: the cutter follows y = 3 to x = 5, then y = 3 + 0.4 (x - 5); it
/// cuts the square [0, 10]^2 into 35 below and 65 above, not along either face extended.
#[test]
fn a_bent_cutter_keeps_35_below_and_65_above() {
    let target = square(0.0, 10.0, 0.0);
    let tool = polygons(&[
        (
            &[
                [-5.0, 3.0, -5.0],
                [5.0, 3.0, -5.0],
                [5.0, 3.0, 5.0],
                [-5.0, 3.0, 5.0],
            ],
            [0.0, -1.0, 0.0],
        ),
        (
            &[
                [5.0, 3.0, -5.0],
                [15.0, 7.0, -5.0],
                [15.0, 7.0, 5.0],
                [5.0, 3.0, 5.0],
            ],
            [4.0, -10.0, 0.0],
        ),
    ]);
    for (picks, want) in [
        (vec![[2.0, 1.0, 0.0]], 35.0),
        (vec![[2.0, 9.0, 0.0]], 65.0),
        (vec![[2.0, 1.0, 0.0], [2.0, 9.0, 0.0]], 100.0),
    ] {
        close(kept(&target, &tool, &picks).0, want, &format!("{picks:?}"));
    }
}

/// A plane sheet trimmed by a cylinder sheet: the tube of radius 4 through the square
/// [-10, 10]^2 leaves the disk, 16 pi, or the square round it, 400 - 16 pi.
#[test]
fn a_tube_cuts_a_disk_out_of_a_square() {
    let target = square(-10.0, 10.0, 0.0);
    let tool = tube(4.0, -5.0, 5.0);
    let disk = 16.0 * PI;
    let (got, n) = kept(&target, &tool, &[[0.0, 0.0, 0.0]]);
    close(got, disk, "disk");
    assert_eq!(n, 1);
    let (got, n) = kept(&target, &tool, &[[8.0, 8.0, 0.0]]);
    close(got, 400.0 - disk, "round it");
    assert_eq!(n, 1);
    let (got, n) = kept(&target, &tool, &[[1.0, 1.0, 3.0], [-9.0, 9.0, -1.0]]);
    close(got, 400.0, "both");
    assert_eq!(n, 2);
}

/// A point on the cut, or level with it (as near one region as the other), picks nothing
/// for sure; a point off the sheet but nearer one side picks that side.
#[test]
fn a_pick_on_or_level_with_the_cut_is_ambiguous() {
    let target = square(0.0, 10.0, 0.0);
    let tool = wall_y(3.0, [-5.0, 15.0], [-5.0, 5.0]);
    for (picks, at) in [
        (vec![[2.0, 3.0, 0.0]], 0),
        (vec![[2.0, 3.0, 5.0]], 0),
        (vec![[2.0, 1.0, 0.0], [7.0, 3.0, -2.0]], 1),
        (vec![[2.0, 3.0 + 1e-9, 0.0]], 0),
    ] {
        assert_eq!(
            refusal(trimmed(&target, &tool, &picks)),
            TrimRefusal::AmbiguousPick(at),
            "{picks:?}"
        );
    }
    // Off the sheet, but nearer the lower part: 30.
    close(kept(&target, &tool, &[[2.0, 2.0, 7.0]]).0, 30.0, "lower");
    // Two points of one region keep it once.
    let (got, n) = kept(&target, &tool, &[[2.0, 8.0, 0.0], [9.0, 9.0, 1.0]]);
    close(got, 70.0, "upper");
    assert_eq!(n, 1);
}

/// A pick measures the faces near it, not the whole sheet: a strip of unit squares cut along
/// its middle, one pick on every square of the upper half. Each pick after the first costs the
/// same work on 32 squares as on 8, and the halves kept are the closed form's.
#[test]
fn a_picks_work_does_not_grow_with_the_sheet() {
    let each = |n: u32| {
        let squares: Vec<[[f64; 3]; 4]> = (0..n)
            .map(|i| {
                let (a, b) = (f64::from(i), f64::from(i + 1));
                [[a, 0.0, 0.0], [b, 0.0, 0.0], [b, 1.0, 0.0], [a, 1.0, 0.0]]
            })
            .collect();
        let sheet: Vec<(&[[f64; 3]], [f64; 3])> =
            squares.iter().map(|c| (&c[..], [0.0, 0.0, 1.0])).collect();
        let target = polygons(&sheet);
        let tool = wall_y(0.5, [-1.0, f64::from(n) + 1.0], [-1.0, 1.0]);
        // from the third square to the last but two, so that every pick has the same faces round it
        let picks: Vec<[f64; 3]> = (2..n - 2).map(|i| [f64::from(i) + 0.4, 0.8, 0.1]).collect();
        let one = trimmed(&target, &tool, &picks[..1]).unwrap();
        let all = trimmed(&target, &tool, &picks).unwrap();
        for done in [&one, &all] {
            assert_eq!(done.body.faces().len(), n as usize);
            close(area(&done.body), 0.5 * f64::from(n), "the upper half");
            let low = done.body.vertices().map(|v| v.point().y);
            let low = low.fold(f64::INFINITY, f64::min);
            close(low, 0.5, "where the half kept starts");
        }
        let more = all.report.work - one.report.work;
        let picked = u64::from(n - 5);
        assert_eq!(more % picked, 0, "{n} squares: {more} units");
        more / picked
    };
    assert_eq!(each(8), each(32));
}

/// A pick far off in y, below sheets cut at x = 0. Two whose pieces are as near at the shared
/// end of the cut, (0, a), whatever the distance: ambiguous. The first's right piece bends
/// away from the cut slowly enough that nothing else comes as near; the second is a square. In
/// a third the lower side slopes, so the left piece is nearer by 1: it is kept.
#[test]
fn a_tie_seen_from_far_off_is_ambiguous() {
    let a = 0.000_08;
    let bent = [
        [-100.0, a, 0.0],
        [0.0, a, 0.0],
        [1.0, 0.1, 0.0],
        [20_000.0, 0.0, 0.0],
        [20_000.0, 1.0, 0.0],
        [-100.0, 1.0, 0.0],
    ];
    let level = [
        [-1.0, a, 0.0],
        [1.0, a, 0.0],
        [1.0, 1.0, 0.0],
        [-1.0, 1.0, 0.0],
    ];
    let slope = [
        [-1.0, -1.0, 0.0],
        [1.0, 1.0, 0.0],
        [1.0, 3.0, 0.0],
        [-1.0, 3.0, 0.0],
    ];
    let up = [0.0, 0.0, 1.0];
    let wall = [
        [0.0, -1.0, -1.0],
        [0.0, 4.0, -1.0],
        [0.0, 4.0, 1.0],
        [0.0, -1.0, 1.0],
    ];
    let tool = polygons(&[(&wall, [1.0, 0.0, 0.0])]);
    for power in [1_u64, 10, 25, 27, 35, 39, 40, 41] {
        let pick = [[0.0, -f64::from_bits((1023 + power) << 52), 0.0]];
        for sheet in [&bent[..], &level[..]] {
            let got = trimmed(&polygons(&[(sheet, up)]), &tool, &pick);
            assert_eq!(refusal(got), TrimRefusal::AmbiguousPick(0), "2^{power}");
        }
        let left = trimmed(&polygons(&[(&slope, up)]), &tool, &pick).unwrap();
        // from x = -1 to 0 between y = x and 3
        close(area(&left.body), 3.5, "the nearer piece");
    }
}

/// A sheet standing on the target, its edge lying across it, cuts it there, as the pin's
/// imprint lists that edge among its common edges (PF5167; pin 0c0da31e54 `trim_sheet` keeps
/// 30 and 100 - pi here). A wall at y = 3 standing across the square [0, 10]^2: the pick at
/// (2, 1) keeps the 10 x 3 strip below it. A tube of radius 2 about the z axis standing on
/// the square's corner: its rim cuts a quarter disc of area pi off, and the pick keeps the
/// rest.
#[test]
fn a_wall_or_a_rim_standing_on_a_sheet_cuts_it() {
    let target = square(0.0, 10.0, 0.0);
    let standing = wall_y(3.0, [-5.0, 15.0], [0.0, 5.0]);
    let rim = tube(2.0, 0.0, 4.0);
    for (name, tool, want) in [("standing", &standing, 30.0), ("rim", &rim, 100.0 - PI)] {
        let (got, faces) = kept(&target, tool, &[[2.0, 1.0, 0.0]]);
        close(got, want, name);
        assert_eq!(faces, 1, "{name}");
    }
}

/// Sheets that only touch or miss do not cut: a square tilted to touch it along a stretch
/// ending inside it, one touching it at a point, a sheet far off, and a wall that ends
/// inside the square (a slit).
#[test]
fn sheets_that_only_touch_or_miss_do_not_cut() {
    let target = square(0.0, 10.0, 0.0);
    let corner = polygons(&[(
        &[
            [5.0, 5.0, 0.0],
            [8.0, 5.0, 3.0],
            [8.0, 8.0, 3.0],
            [5.0, 8.0, 0.0 + 0.0],
        ],
        [-1.0, 0.0, 1.0],
    )]);
    let point = polygons(&[(
        &[
            [5.0, 5.0, 0.0],
            [8.0, 5.0, 2.0],
            [8.0, 8.0, 4.0],
            [5.0, 8.0, 2.0],
        ],
        [-2.0, -2.0, 3.0],
    )]);
    let far = square(0.0, 10.0, 20.0);
    let slit = wall_y(3.0, [-5.0, 5.0], [-5.0, 5.0]);
    for (name, tool) in [
        ("corner edge", &corner),
        ("point", &point),
        ("far", &far),
        ("slit", &slit),
    ] {
        assert_eq!(
            refusal(trimmed(&target, tool, &[[2.0, 1.0, 0.0]])),
            TrimRefusal::DoesNotCut,
            "{name}"
        );
    }
}

/// The asks refused: no point, a point not finite, a solid for either operand.
#[test]
fn bad_asks_are_refused() {
    let target = square(0.0, 10.0, 0.0);
    let tool = wall_y(3.0, [-5.0, 15.0], [-5.0, 5.0]);
    assert_eq!(refusal(trimmed(&target, &tool, &[])), TrimRefusal::NoPicks);
    assert_eq!(
        refusal(trimmed(
            &target,
            &tool,
            &[[1.0, 1.0, 0.0], [f64::NAN, 0.0, 0.0]]
        )),
        TrimRefusal::NotFinite(1)
    );
    let doc = Document::default();
    let size = [1.0, 1.0, 1.0].map(Length::from_mm);
    let solid = block(&frame([0.0; 3], [0.0, 0.0, 1.0]), size, &doc)
        .unwrap()
        .body;
    assert_eq!(
        refusal(trimmed(&target, &solid, &[[2.0, 1.0, 0.0]])),
        TrimRefusal::NotSheet(Operand::from_raw(1))
    );
    assert_eq!(
        refusal(trimmed(&solid, &tool, &[[2.0, 1.0, 0.0]])),
        TrimRefusal::NotSheet(Operand::from_raw(0))
    );
}

/// The cut lines name the tool's face (operand 1), the kept face is a piece of the target's,
/// and the same ask gives the same body and work.
#[test]
fn lineage_names_the_tool_and_answers_repeat() {
    let target = square(0.0, 10.0, 0.0);
    let tool = wall_y(3.0, [-5.0, 15.0], [-5.0, 5.0]);
    let tool_face = tool.faces().next().unwrap().id();
    let target_face = target.faces().next().unwrap().id();
    let a = trimmed(&target, &tool, &[[2.0, 1.0, 0.0]]).unwrap();
    let b = trimmed(&target, &tool, &[[2.0, 1.0, 0.0]]).unwrap();
    assert_eq!(a.report.work, b.report.work);
    assert!(a.report.work > 0);
    let named = a.body.edges().any(|e| {
        a.changes.edges.origins(e.id()).is_some_and(|os| {
            os.iter()
                .any(|o| *o == Origin::Operand(Operand::from_raw(1), Entity::Face(tool_face)))
        })
    });
    assert!(named, "a cut line names the tool's face");
    let face = a.body.faces().next().unwrap().id();
    let from_target = a.changes.faces.origins(face).is_some_and(|os| {
        os.iter()
            .any(|o| matches!(*o, Origin::Face(f) if f == target_face))
            || os
                .iter()
                .any(|o| *o == Origin::Operand(Operand::from_raw(0), Entity::Face(target_face)))
    }) || a.body.face(target_face).is_some();
    assert!(from_target, "the kept face comes from the target's");
    assert_eq!(a.body.faces().len(), b.body.faces().len());
    close(area(&a.body), 30.0, "kept");
}

fn split(target: &Brep, tool: &Brep) -> Result<Vec<Done<NoItems>>, BooleanError> {
    run(|cx| split_sheet(target, tool, cx))
}

/// The pieces' areas, smallest first, and their face counts in the same order.
fn pieces(target: &Brep, tool: &Brep) -> Vec<(f64, usize)> {
    let mut got: Vec<(f64, usize)> = split(target, tool)
        .unwrap()
        .iter()
        .map(|d| (area(&d.body), d.body.faces().len()))
        .collect();
    got.sort_by(|a, b| a.0.total_cmp(&b.0));
    got
}

/// A panel 30 by 20 cut on the bias, along `x + y = span`: as the cut passes the corners (0, 20)
/// and (30, 0) the piece at the origin goes from a triangle over a quadrilateral to a pentagon,
/// and the other piece back. A trim keeps the same piece as the split. The piece at the origin
/// has the area `(span^2 - (span - 20)^2 - (span - 30)^2) / 2`, each square only where its root
/// is above 0; a cut through a corner ends there and leaves no short edge.
#[test]
fn a_bias_cut_passes_two_corners_of_a_panel() {
    let panel = polygons(&[(
        &[
            [0.0; 3],
            [30.0, 0.0, 0.0],
            [30.0, 20.0, 0.0],
            [0.0, 20.0, 0.0],
        ],
        [0.0, 0.0, 1.0],
    )]);
    let sides = |b: &Brep| (b.faces().len(), b.edges().count(), b.vertices().count());
    for (span, near, far) in [
        (10.0, 3, 5),
        (19.999, 3, 5),
        (20.0, 3, 4),
        (20.001, 4, 4),
        (25.0, 4, 4),
        (29.999, 4, 4),
        (30.0, 4, 3),
        (30.001, 5, 3),
        (40.0, 5, 3),
    ] {
        let past = |c: f64| f64::max(span - c, 0.0);
        let want = (span * span - past(20.0) * past(20.0) - past(30.0) * past(30.0)) / 2.0;
        let (a, b) = ([-5.0, span + 5.0], [span + 5.0, -5.0]);
        let knife = polygons(&[(
            &[
                [a[0], a[1], -2.0],
                [b[0], b[1], -2.0],
                [b[0], b[1], 2.0],
                [a[0], a[1], 2.0],
            ],
            [-(0.5_f64.sqrt()), -(0.5_f64.sqrt()), 0.0],
        )]);
        let kept = trimmed(&panel, &knife, &[[1.0, 1.0, 0.0]]).unwrap().body;
        let cut = split(&panel, &knife).unwrap();
        assert_eq!(cut.len(), 2, "{span}");
        let at_origin = |b: &Brep| b.vertices().any(|v| v.point() == pt([0.0; 3]));
        let mut origins = 0;
        for piece in cut.iter().map(|d| &d.body).chain([&kept]) {
            let own = at_origin(piece);
            origins += usize::from(own);
            let (n, want) = if own {
                (near, want)
            } else {
                (far, 600.0 - want)
            };
            assert_eq!(sides(piece), (1, n, n), "{span}, at the origin: {own}");
            // a cut line is placed to the resolution, 1e-5 mm, over at most 30
            assert!(
                (area(piece) - want).abs() <= 3e-4,
                "{span}: {}",
                area(piece)
            );
        }
        // the trim's and one of the split's
        assert!(at_origin(&kept) && origins == 2, "{span}");
    }
}

fn box10() -> Brep {
    let doc = Document::default();
    let size = [10.0, 10.0, 10.0].map(Length::from_mm);
    block(&frame([0.0; 3], [0.0, 0.0, 1.0]), size, &doc)
        .unwrap()
        .body
}

/// A split keeps every region, each its own body: the bent cutter cuts the square [0, 10]^2
/// into 35 below and 65 above, one face each; two separate walls cut by z = 4 make four
/// rectangles, 40 and 60 of each.
#[test]
fn a_sheet_splits_into_every_region() {
    let target = square(0.0, 10.0, 0.0);
    let bent = polygons(&[
        (
            &[
                [-5.0, 3.0, -5.0],
                [5.0, 3.0, -5.0],
                [5.0, 3.0, 5.0],
                [-5.0, 3.0, 5.0],
            ],
            [0.0, -1.0, 0.0],
        ),
        (
            &[
                [5.0, 3.0, -5.0],
                [15.0, 7.0, -5.0],
                [15.0, 7.0, 5.0],
                [5.0, 3.0, 5.0],
            ],
            [4.0, -10.0, 0.0],
        ),
    ]);
    let got = pieces(&target, &bent);
    assert_eq!(got.len(), 2, "{got:?}");
    for ((a, n), want) in got.iter().zip([35.0, 65.0]) {
        close(*a, want, "bent");
        assert_eq!(*n, 1);
    }
    let mut apart = SheetDraft::new();
    apart.polygon(
        &[
            [0.0, 0.0, 0.0],
            [10.0, 0.0, 0.0],
            [10.0, 0.0, 10.0],
            [0.0, 0.0, 10.0],
        ],
        [0.0, -1.0, 0.0],
    );
    apart.new_shell();
    apart.polygon(
        &[
            [0.0, 5.0, 0.0],
            [10.0, 5.0, 0.0],
            [10.0, 5.0, 10.0],
            [0.0, 5.0, 10.0],
        ],
        [0.0, -1.0, 0.0],
    );
    let walls = apart.finish();
    let level = polygons(&[(
        &[
            [-5.0, -5.0, 4.0],
            [15.0, -5.0, 4.0],
            [15.0, 10.0, 4.0],
            [-5.0, 10.0, 4.0],
        ],
        [0.0, 0.0, 1.0],
    )]);
    let got = pieces(&walls, &level);
    assert_eq!(got.len(), 4, "{got:?}");
    for ((a, n), want) in got.iter().zip([40.0, 40.0, 60.0, 60.0]) {
        close(*a, want, "walls");
        assert_eq!(*n, 1);
    }
}

/// A closed body splits into open regions: the box [0, 10]^3 cut by z = 4 gives the bottom
/// and the walls' lower 40 each, 260, and the top and the walls' upper 60 each, 340, each
/// five faces and a sheet. The pieces come in the order of their lowest face, carry the
/// tool's face on their cut lines, and together are the box.
#[test]
fn a_closed_body_splits_into_open_sheets() {
    let closed = box10();
    let level = polygons(&[(
        &[
            [-5.0, -5.0, 4.0],
            [15.0, -5.0, 4.0],
            [15.0, 15.0, 4.0],
            [-5.0, 15.0, 4.0],
        ],
        [0.0, 0.0, 1.0],
    )]);
    let got = pieces(&closed, &level);
    assert_eq!(got.len(), 2, "{got:?}");
    for ((a, n), want) in got.iter().zip([260.0, 340.0]) {
        close(*a, want, "halves");
        assert_eq!(*n, 5);
    }
    let tool_face = level.faces().next().unwrap().id();
    let done = split(&closed, &level).unwrap();
    for d in &done {
        assert!(!d.body.regions().any(scx_brep::Region::is_solid), "a sheet");
        let cut = d.body.edges().filter(|e| {
            d.changes.edges.origins(e.id()).is_some_and(|os| {
                os.contains(Origin::Operand(
                    Operand::from_raw(1),
                    Entity::Face(tool_face),
                ))
            })
        });
        assert_eq!(cut.count(), 4, "the rim is the cut");
    }
}

/// A split refuses what a trim does: a tool that misses a sheet or a box, a solid tool, and
/// the sheet itself.
#[test]
fn a_split_refuses_non_cuts_and_solid_tools() {
    let target = square(0.0, 10.0, 0.0);
    let far = square(0.0, 10.0, 20.0);
    for (name, a) in [("sheet", &target), ("box", &box10())] {
        match split(a, &far) {
            Err(BooleanError::Refused(BooleanRefusal::Trim(TrimRefusal::DoesNotCut))) => {}
            other => panic!("{name}: {other:?}"),
        }
    }
    match split(&target, &box10()) {
        Err(BooleanError::Refused(BooleanRefusal::Trim(TrimRefusal::NotSheet(o)))) => {
            assert_eq!(o, Operand::from_raw(1));
        }
        other => panic!("{other:?}"),
    }
    // The same sheet twice lies along itself: no cut line separates two regions.
    match split(&target, &target) {
        Err(BooleanError::Refused(BooleanRefusal::Trim(TrimRefusal::DoesNotCut))) => {}
        other => panic!("itself: {other:?}"),
    }
}

/// An L of two walls standing on z = 0 (PF5160, SolidCraft's surface fillet and chamfer of an L
/// on a floor): the wall y = 0 over x in [0, 20] and the wall x = 20 over y in [0, 20], z in
/// [z0, 15], sharing the edge x = 20, y = 0.
fn l_walls(z0: f64) -> Brep {
    polygons(&[
        (
            &[
                [0.0, 0.0, z0],
                [20.0, 0.0, z0],
                [20.0, 0.0, 15.0],
                [0.0, 0.0, 15.0],
            ],
            [0.0, -1.0, 0.0],
        ),
        (
            &[
                [20.0, 0.0, z0],
                [20.0, 20.0, z0],
                [20.0, 20.0, 15.0],
                [20.0, 0.0, 15.0],
            ],
            [1.0, 0.0, 0.0],
        ),
    ])
}

/// PF5160: a mutual trim of a sheet of two faces cuts every face the other's surface crosses.
/// The L of [`l_walls`] run down to z = -5 is split by the floor's plane z = 0 on both walls:
/// four faces, each wall 20 x 5 below and 20 x 15 above, 800 in all.
#[test]
fn the_floor_plane_splits_both_walls_of_an_l() {
    let l = l_walls(-5.0);
    let faces: Vec<scx_brep::FaceId> = l.faces().map(scx_brep::Face::id).collect();
    let floor = plane([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
    let done =
        run(|cx| scx_boolean::split_faces(&l, &faces, &[scx_boolean::Tool::Surface(&floor)], cx))
            .unwrap();
    assert_eq!(done.body.faces().len(), 4);
    let mut areas: Vec<f64> = done.body.faces().map(face_area).collect();
    areas.sort_by(f64::total_cmp);
    for (got, want) in areas.iter().zip([100.0, 100.0, 300.0, 300.0]) {
        close(*got, want, "a piece of a wall");
    }
    close(area(&done.body), 800.0, "the L");
}

/// PF5160: the other way, the floor [0, 30] x [-10, 20] at z = 0 trimmed by the L standing on
/// it (z in [0, 15]) as a whole sheet of two surfaces: the L runs from the floor's edge x = 0 to
/// its edge y = 20, so it parts the inside corner [0, 20]^2 (400) from the rest (30 x 30 - 400 =
/// 500). On a floor larger than the L ([-5, 30]^2) its legs end inside the floor and part
/// nothing: refused, not guessed (SolidCraft's L ending inside a larger floor).
#[test]
fn an_l_standing_on_a_floor_parts_its_inside_corner() {
    let l = l_walls(0.0);
    let floor = polygons(&[(
        &[
            [0.0, -10.0, 0.0],
            [30.0, -10.0, 0.0],
            [30.0, 20.0, 0.0],
            [0.0, 20.0, 0.0],
        ],
        [0.0, 0.0, 1.0],
    )]);
    for (p, want) in [([10.0, 10.0, 0.0], 400.0), ([25.0, -5.0, 0.0], 500.0)] {
        let (got, faces) = kept(&floor, &l, &[p]);
        close(got, want, &format!("{p:?}"));
        assert_eq!(faces, 1, "{p:?}");
    }
    let larger = square(-5.0, 30.0, 0.0);
    assert!(matches!(
        refusal(trimmed(&larger, &l, &[[10.0, 10.0, 0.0]])),
        TrimRefusal::DoesNotCut
    ));
}

/// The cylinder sheet of radius `r` about z over y >= 0, from z = 0 to `len`, made in `doc`.
fn bow(r: f64, len: f64, doc: Document) -> Brep {
    let mut s = SheetDraft::new();
    s.doc = doc;
    let low = s.arc(r, 0.0, 0.0, PI);
    let (left, l) = s.line([-r, 0.0, 0.0], [-r, 0.0, len]);
    let high = s.arc(r, len, 0.0, PI);
    let (right, rs) = s.line([r, 0.0, len], [r, 0.0, 0.0]);
    let cyl = Cylinder::new(
        frame([0.0; 3], [0.0, 0.0, 1.0]),
        Length::from_mm(r),
        Sense::Forward,
    )
    .unwrap();
    s.face(
        Surface::Cylinder(cyl),
        vec![
            (low, Sense::Forward),
            (left, l),
            (high, Sense::Reversed),
            (right, rs),
        ],
    );
    s.finish()
}

/// The wall y = `y` over x in +-`half`, z in 0..`len`, made in `doc`; parted into two faces
/// along x = `parted` where given.
fn wall(y: f64, half: f64, len: f64, parted: Option<f64>, doc: Document) -> Brep {
    let mut s = SheetDraft::new();
    s.doc = doc;
    let xs: Vec<f64> = core::iter::once(-half)
        .chain(parted)
        .chain([half])
        .collect();
    for w in xs.windows(2) {
        s.polygon(
            &[
                [w[0], y, 0.0],
                [w[1], y, 0.0],
                [w[1], y, len],
                [w[0], y, len],
            ],
            [0.0, -1.0, 0.0],
        );
    }
    s.finish()
}

/// One face on the exact NURBS image of the surface of the face of `b`, over its uv box.
fn as_nurbs(b: &Brep) -> Brep {
    let f = b.faces().next().unwrap();
    let over = f.uv_box().unwrap();
    let n = match f.surface() {
        Surface::Cylinder(c) => c.to_nurbs(&over).unwrap(),
        Surface::Plane(p) => p.to_nurbs(&over).unwrap(),
        _ => panic!("not a test surface"),
    };
    on_net(&n)
}

fn on_net(n: &scx_nurbs_surface::NurbsSurface<3>) -> Brep {
    let on = Surface::Nurbs(std::sync::Arc::new(n.clone()));
    let loops = scx_brep::iso_face::box_loops(&n.domain()).unwrap();
    scx_brep::iso_face::iso_sheet(
        &on,
        n,
        loops,
        true,
        &mut Budget::unlimited(),
        Document::default(),
    )
    .unwrap()
    .0
}

fn run_in<T>(doc: Document, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The split's piece areas, smallest first, or its trim refusal; the trim's kept area by the
/// pick checked against them, or refused alike.
fn parted(name: &str, target: &Brep, tool: &Brep, pick: [f64; 3], doc: Document) -> Vec<f64> {
    let whole = area(target);
    let cut = run_in(doc, |cx| split_sheet(target, tool, cx));
    let kept = run_in(doc, |cx| trim(target, tool, &[pt(pick)], cx));
    let cut = match cut {
        Ok(c) => c,
        Err(BooleanError::Refused(BooleanRefusal::Trim(TrimRefusal::OnlyTouches))) => {
            assert_eq!(refusal(kept), TrimRefusal::OnlyTouches, "{name}: trim");
            return Vec::new();
        }
        Err(e) => panic!("{name}: {e:?}"),
    };
    let mut got: Vec<f64> = cut.iter().map(|d| area(&d.body)).collect();
    got.sort_by(f64::total_cmp);
    assert!(got[0] > 0.0, "{name}: {got:?}");
    let sum: f64 = got.iter().sum();
    assert!(
        (sum - whole).abs() <= 1e-8 * whole,
        "{name}: {sum} of {whole}"
    );
    let kept = area(&kept.unwrap().body);
    assert!(
        got.iter().any(|a| (a - kept).abs() <= 1e-8 * whole),
        "{name}: kept {kept} of {got:?}"
    );
    got
}

fn near(name: &str, got: &[f64], want: &[f64]) {
    assert_eq!(got.len(), want.len(), "{name}: {got:?}, want {want:?}");
    for (g, w) in got.iter().zip(want) {
        // The root of the dip's own rounding, on a cut that crosses at a small angle.
        let tol = 1e-6 * want.iter().sum::<f64>();
        assert!((g - w).abs() <= tol, "{name}: {got:?}, want {want:?}");
    }
}

/// PF6582: a tool that rests on the target along a line, or dips past it and back by no more
/// than the coincidence, does not cut it, whichever is the target and at any size; a deeper
/// dip cuts at both its lines. A cylinder sheet of radius `r` over y >= 0 against the wall
/// y = r - d: past the wall by `d` over the angle +-acos(1 - d / r). The pin cuts at the
/// touch and at a 2e-6 dip (docs/12 `trim-cuts-at-a-touch`).
#[test]
fn a_touch_or_a_dip_within_the_coincidence_does_not_cut() {
    let doc = Document::default();
    for s in [0.1, 1.0, 100.0] {
        let (r, len, half) = (10.0 * s, 8.0 * s, 12.0 * s);
        let tube = bow(r, len, doc);
        for (d, cuts) in [
            (0.0, false),
            (2e-6, false),
            (9e-6, false),
            (1e-5, false),
            (1.1e-5, true),
            (3e-5, true),
            (1e-4, true),
        ] {
            let flat = wall(r - d, half, len, None, doc);
            let a = scx_num::fmath::acos(1.0 - d / r);
            let name = format!("size {s}, dip {d:e}");
            let on_tube = [r * cos(0.3), r * sin(0.3), 0.5 * len];
            let got = parted(&format!("{name}, tube"), &tube, &flat, on_tube, doc);
            let side = (0.5 * PI - a) * r * len;
            let want = [2.0 * a * r * len, side, side];
            near(&name, &got, if cuts { &want } else { &[] });
            let got = parted(
                &format!("{name}, wall"),
                &flat,
                &tube,
                [0.8 * r, r - d, 0.5 * len],
                doc,
            );
            let side = (half - r * sin(a)) * len;
            let want = [2.0 * r * sin(a) * len, side, side];
            near(&name, &got, if cuts { &want } else { &[] });
        }
    }
}

/// The dip is read against the document's resolution, not a length of its own: at 1e-4 a dip
/// of 3e-5 is a touch, at 1e-6 one of 2e-6 cuts.
#[test]
fn a_dip_is_read_at_the_documents_resolution() {
    for (res, d, n) in [(1e-4, 3e-5, 0), (1e-4, 1.2e-4, 3), (1e-6, 2e-6, 3)] {
        let doc = Document::with_resolution(
            scx_num::units::Resolution::new(Length::from_mm(res)).unwrap(),
        );
        let tube = bow(10.0, 8.0, doc);
        let flat = wall(10.0 - d, 12.0, 8.0, None, doc);
        let name = format!("resolution {res:e}, dip {d:e}");
        assert_eq!(
            parted(&name, &tube, &flat, [9.0, 19.0_f64.sqrt(), 4.0], doc).len(),
            n,
            "{name}"
        );
        assert_eq!(
            parted(&name, &flat, &tube, [8.0, 10.0 - d, 4.0], doc).len(),
            n,
            "{name}"
        );
    }
}

/// Neither a tool parted into two faces nor its NURBS image answers another way: the wall
/// parted along the touch line, beside it inside the dip, and well off it.
#[test]
fn a_tool_in_two_faces_or_as_nurbs_touches_the_same() {
    let doc = Document::default();
    let tube = bow(10.0, 8.0, doc);
    let pick = [9.0, 19.0_f64.sqrt(), 4.0];
    for (d, n) in [(0.0, 0), (2e-6, 0), (3e-5, 3)] {
        for at in [0.0, 0.003, 5.0] {
            let flat = wall(10.0 - d, 12.0, 8.0, Some(at), doc);
            let name = format!("dip {d:e}, parted at {at}");
            assert_eq!(parted(&name, &tube, &flat, pick, doc).len(), n, "{name}");
        }
        let flat = wall(10.0 - d, 12.0, 8.0, None, doc);
        let name = format!("dip {d:e}, NURBS tube");
        let got = parted(&name, &as_nurbs(&tube), &flat, pick, doc);
        assert_eq!(got.len(), n, "{name}");
    }
    let (nt, nw) = (as_nurbs(&tube), as_nurbs(&wall(10.0, 12.0, 8.0, None, doc)));
    for (name, target, tool, pick) in [
        ("tube by NURBS wall", &tube, &nw, pick),
        ("NURBS wall by tube", &nw, &tube, [8.0, 10.0, 4.0]),
        (
            "wall by NURBS tube",
            &wall(10.0, 12.0, 8.0, None, doc),
            &nt,
            [8.0, 10.0, 4.0],
        ),
    ] {
        assert!(parted(name, target, tool, pick, doc).is_empty(), "{name}");
    }
}

/// A NURBS tool that dips past the wall deeper than the coincidence cuts it at both lines, as
/// the cylinder it is the image of does; one within it is never a cut, though how deep it goes
/// may be left unproved and said so.
#[test]
fn a_nurbs_tools_dip_cuts_past_the_coincidence_only() {
    let doc = Document::default();
    let tool = as_nurbs(&bow(10.0, 8.0, doc));
    for d in [1.1e-5, 1.5e-5, 3e-5, 1e-4] {
        let flat = wall(10.0 - d, 12.0, 8.0, None, doc);
        let name = format!("dip {d:e}");
        let got = parted(&name, &flat, &tool, [8.0, 10.0 - d, 4.0], doc);
        assert_eq!(got.len(), 3, "{name}: {got:?}");
    }
    for d in [2e-6, 9e-6] {
        let flat = wall(10.0 - d, 12.0, 8.0, None, doc);
        let got = run_in(doc, |cx| split_sheet(&flat, &tool, cx));
        assert!(
            matches!(
                got,
                Err(
                    BooleanError::Refused(BooleanRefusal::Trim(TrimRefusal::OnlyTouches))
                        | BooleanError::Unsupported(
                            scx_boolean::BooleanUnsupported::TouchDepth { .. }
                        )
                )
            ),
            "dip {d:e}: {got:?}"
        );
    }
}

/// A sheet folded along the z axis at y = 10: legs to `a` and `b` (x, y).
fn folded(a: [f64; 2], b: [f64; 2]) -> Brep {
    let mut s = SheetDraft::new();
    for (p, q) in [(a, [0.0, 10.0]), ([0.0, 10.0], b)] {
        s.polygon(
            &[
                [p[0], p[1], 0.0],
                [q[0], q[1], 0.0],
                [q[0], q[1], 8.0],
                [p[0], p[1], 8.0],
            ],
            [q[1] - p[1], p[0] - q[0], 0.0],
        );
    }
    s.finish()
}

/// A tool's fold resting on the target, both its faces on one side, is a touch; with its
/// faces on opposite sides the tool passes through at the fold and cuts there.
#[test]
fn a_fold_rests_on_one_side_or_passes_through() {
    let doc = Document::default();
    let flat = wall(10.0, 6.0, 8.0, None, doc);
    let pick = [3.0, 10.0, 4.0];
    let rests = folded([-5.0, 13.0], [5.0, 13.0]);
    assert!(parted("rests", &flat, &rests, pick, doc).is_empty());
    let through = folded([-5.0, 13.0], [5.0, 4.0]);
    near(
        "through",
        &parted("through", &flat, &through, pick, doc),
        &[48.0, 48.0],
    );
}

/// The sheet y = k x^2 (x - a) over x in lo..hi, z in 0..`len`, exactly: a cubic net.
fn cubic(k: f64, a: f64, [lo, hi]: [f64; 2], len: f64) -> Brep {
    use scx_nurbs_surface::{Net, NurbsSurface};
    // The polar form of k (x^3 - a x^2).
    let pole = |u: f64, v: f64, w: f64| {
        let y = k * (u * v * w - a * (u * v + v * w + w * u) / 3.0);
        [(u + v + w) / 3.0, y]
    };
    let row = [
        pole(lo, lo, lo),
        pole(lo, lo, hi),
        pole(lo, hi, hi),
        pole(hi, hi, hi),
    ];
    let points = row
        .iter()
        .flat_map(|p| [[p[0], p[1], 0.0], [p[0], p[1], len]])
        .collect();
    on_net(
        &NurbsSurface::new(
            scx_nurbs::KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
            scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(4, 2, points).unwrap(),
            None,
        )
        .unwrap(),
    )
}

/// Each contact is read by itself. y = k x^2 (x - a) touches y = 0 at x = 0 and crosses it at
/// x = a, going 4 k a^3 / 27 below between: only the crossing cuts, and a pick on the touch
/// keeps the piece it is in. Where a = 0 the sheet crosses at its inflection, the normals
/// parallel there, and is cut in two.
#[test]
fn a_touch_beside_a_crossing_leaves_the_crossing() {
    let doc = Document::default();
    let flat = wall(0.0, 4.0, 10.0, None, doc);
    for (name, k, a) in [
        ("touch at 0, crossing at 1", 0.1, 1.0),
        ("crossing at 0.06, 3.2e-5 deep between", 1.0, 0.06),
        ("inflection", 0.1, 0.0),
    ] {
        let sheet = cubic(k, a, [-2.0, 2.0], 10.0);
        let got = parted(name, &sheet, &flat, [2.0, k * 4.0 * (2.0 - a), 5.0], doc);
        assert_eq!(got.len(), 2, "{name}: {got:?}");
        // The other way the crossing parts the wall [-4, 4] x 10 at x = a.
        near(
            name,
            &parted(name, &flat, &sheet, [3.0, 0.0, 5.0], doc),
            &[10.0 * (4.0 - a), 10.0 * (4.0 + a)],
        );
        if a > 0.0 {
            let on_touch = run(|cx| trim(&sheet, &flat, &[pt([0.0, 0.0, 5.0])], cx)).unwrap();
            assert_eq!(on_touch.body.faces().len(), 1, "{name}");
        }
    }
}

/// Split Face is an imprint: it still draws the line where the tool only touches.
#[test]
fn split_faces_still_imprints_a_touch() {
    let doc = Document::default();
    let tube = bow(10.0, 8.0, doc);
    let flat = wall(10.0, 12.0, 8.0, None, doc);
    let face = tube.faces().next().unwrap().id();
    let tool = scx_boolean::Tool::Sheet {
        sheet: &flat,
        facing: flat.faces().next().unwrap().id(),
    };
    let done = run(|cx| scx_boolean::split_faces(&tube, &[face], &[tool], cx)).unwrap();
    assert_eq!(done.body.faces().len(), 2);
}

/// Two walls of one tool, across the flat z = 0 at x = 0 and x = 3.5 coincidences, each in a
/// shell of its own; `turned` per wall, `swapped` makes the second first.
fn two_walls(turned: [bool; 2], swapped: bool, gap: f64) -> Brep {
    let mut s = SheetDraft::new();
    let mut walls = [(0.0, turned[0]), (gap, turned[1])];
    if swapped {
        walls.reverse();
    }
    for (i, (x, turned)) in walls.into_iter().enumerate() {
        if i > 0 {
            s.new_shell();
        }
        let mut corners = [
            [x, -1.0, -5.0],
            [x, 11.0, -5.0],
            [x, 11.0, 5.0],
            [x, -1.0, 5.0],
        ];
        if turned {
            corners.reverse();
        }
        s.polygon(&corners, [if turned { -1.0 } else { 1.0 }, 0.0, 0.0]);
    }
    s.finish()
}

/// Each wall of a tool cuts by itself, however near the next: two parallel ones across a flat
/// target, 3.5 coincidences apart, part it in three, in either order and turned either way.
/// (The strip between is on opposite sides of the two walls, and near both.)
#[test]
fn two_near_walls_of_one_tool_both_cut() {
    let doc = Document::default();
    let target = polygons(&[(
        &[
            [-10.0, 0.0, 0.0],
            [10.0, 0.0, 0.0],
            [10.0, 10.0, 0.0],
            [-10.0, 10.0, 0.0],
        ],
        [0.0, 0.0, 1.0],
    )]);
    let gap = 3.5e-5;
    for turned in [[false, false], [true, false], [false, true], [true, true]] {
        for swapped in [false, true] {
            let tool = two_walls(turned, swapped, gap);
            let name = format!("turned {turned:?}, swapped {swapped}");
            let got = parted(&name, &target, &tool, [-5.0, 5.0, 0.0], doc);
            near(&name, &got, &[10.0 * gap, 10.0 * (10.0 - gap), 100.0]);
        }
    }
}

/// A shallow crossing that ends at the target's boundary is a crossing: the plane z = 0.0005 x
/// passes through the flat at x = 0, though the end strip x in [-0.01, 0] is nowhere farther
/// than half the coincidence from it, since nothing comes back. Either is the target.
#[test]
fn a_shallow_crossing_beside_the_rim_cuts() {
    let doc = Document::default();
    let at = |k: f64, x0: f64, y: [f64; 2]| {
        polygons(&[(
            &[
                [x0, y[0], k * x0],
                [10.0, y[0], k * 10.0],
                [10.0, y[1], k * 10.0],
                [x0, y[1], k * x0],
            ],
            [-k, 0.0, 1.0],
        )])
    };
    let k = 0.0005;
    let (flat, slope) = (at(0.0, -0.01, [0.0, 10.0]), at(k, -1.0, [-1.0, 11.0]));
    let got = parted("flat", &flat, &slope, [5.0, 5.0, 0.0], doc);
    near("flat", &got, &[0.1, 100.0]);
    let (flat, slope) = (at(0.0, -1.0, [-1.0, 11.0]), at(k, -0.01, [0.0, 10.0]));
    let got = parted("slope", &slope, &flat, [5.0, 5.0, 5.0 * k], doc);
    let l = scx_num::fmath::hypot(k, 1.0);
    near("slope", &got, &[0.1 * l, 100.0 * l]);
}

/// The rectangle over x in [x0, x1] and y in [y0, y1], at the heights `z` of its two ends in x.
fn ramp(x: [f64; 2], y: [f64; 2], z: [f64; 2]) -> Vec<[f64; 3]> {
    vec![
        [x[0], y[0], z[0]],
        [x[1], y[0], z[1]],
        [x[1], y[1], z[1]],
        [x[0], y[1], z[0]],
    ]
}

/// The tool z = 0.0005 x, past the target's x = -0.01 and its y in [0, 10].
fn shallow_slope() -> Brep {
    let k = 0.0005;
    let c = ramp([-1.0, 10.0], [-1.0, 11.0], [-k, 10.0 * k]);
    polygons(&[(&c, [-k, 0.0, 1.0])])
}

/// What lies beside the target's free rim says nothing of a cut near it: the flat z = 0 over
/// x in [-0.01, 10] is cut at x = 0 by the slope z = 0.0005 x, whatever other leaf of the
/// target stands past the rim, 0.0001 away and 0.001 above or below it. The slope passes that
/// leaf by. The leaf is a shell of its own, made first or last, or joined to the flat a long
/// way round: past y = 10 and over a wall at y = 12, which the slope does not reach.
#[test]
fn a_leaf_past_a_free_rim_does_not_change_a_cut() {
    let doc = Document::default();
    let slope = shallow_slope();
    let up = [0.0, 0.0, 1.0];
    let flat = [
        [-0.01, 0.0, 0.0],
        [10.0, 0.0, 0.0],
        [10.0, 10.0, 0.0],
        [5.0, 10.0, 0.0],
        [-0.01, 10.0, 0.0],
    ];
    let past = [-0.06, -0.0101];
    for h in [-0.001, 0.001] {
        let leaf = ramp(past, [0.0, 10.0], [h, h]);
        for first in [false, true] {
            let mut s = SheetDraft::new();
            if first {
                s.polygon(&leaf, up);
                s.new_shell();
            }
            s.polygon(&flat, up);
            if !first {
                s.new_shell();
                s.polygon(&leaf, up);
            }
            let name = format!("a leaf at {h}, first {first}");
            let got = parted(&name, &s.finish(), &slope, [5.0, 5.0, 0.0], doc);
            near(&name, &got, &[0.1, 0.499, 100.0]);
        }
        let flange = ramp([5.0, 10.0], [10.0, 12.0], [0.0, 0.0]);
        let wall = [
            [5.0, 12.0, 0.0],
            [10.0, 12.0, 0.0],
            [10.0, 12.0, h],
            [past[1], 12.0, h],
            [past[0], 12.0, h],
        ];
        let mut under = ramp(past, [0.0, 12.0], [h, h]);
        under.reverse();
        let target = polygons(&[
            (&flat, up),
            (&flange, up),
            (&wall, [0.0, -h.signum(), 0.0]),
            (&under, [0.0, 0.0, -1.0]),
        ]);
        let name = format!("a leaf joined on at {h}");
        let got = parted(&name, &target, &slope, [5.0, 5.0, 0.0], doc);
        let wall = 0.5 * h.abs() * (5.0 + 10.06);
        near(&name, &got, &[0.1, 110.0 + wall + 12.0 * 0.0499]);
    }
}

/// Over a join the target does go on, and what lies there tells: the same flat run on past
/// x = -0.01 by a ramp. Rising, on or folded back over the flat, it stays above the slope,
/// which passes through at x = 0. Falling, it comes back through the slope 5e-6 past it: a
/// dip within the coincidence, no cut.
#[test]
fn a_shallow_strip_is_read_on_over_its_join() {
    let doc = Document::default();
    let slope = shallow_slope();
    let flat = ramp([-0.01, 10.0], [0.0, 10.0], [0.0, 0.0]);
    for (end, h) in [(-0.06, 0.001), (5.0, 0.01), (-0.06, -0.001), (5.0, -0.01)] {
        // From the join out, turned so that it runs on from the flat.
        let mut on = ramp([-0.01, end], [0.0, 10.0], [0.0, h]);
        on.reverse();
        let run = end + 0.01;
        let l = scx_num::fmath::hypot(run, h);
        let n = [h / l, 0.0, -run / l];
        let target = polygons(&[(&flat, [0.0, 0.0, 1.0]), (&on, n)]);
        let name = format!("run on to x = {end}, z = {h}");
        let got = parted(&name, &target, &slope, [8.0, 5.0, 0.0], doc);
        if h > 0.0 {
            let mut want = [0.1 + 10.0 * l, 100.0];
            want.sort_by(f64::total_cmp);
            near(&name, &got, &want);
        } else {
            assert!(got.is_empty(), "{name}: {got:?}");
        }
    }
}

/// The part of a surface of revolution about z between the angles `turn` and the heights of
/// `side`'s ends, `side(theta)` its edge in the half plane at `theta`, from the low end up.
fn turned_sheet(
    surface: Surface,
    turn: [f64; 2],
    [low, high]: [[f64; 2]; 2],
    side: impl Fn(&mut SheetDraft, f64) -> (EdgeId, Sense),
) -> Brep {
    let mut s = SheetDraft::new();
    let bottom = s.arc(low[0], low[1], turn[0], turn[1]);
    let (left, up) = side(&mut s, turn[1]);
    let top = s.arc(high[0], high[1], turn[0], turn[1]);
    let (right, down) = side(&mut s, turn[0]);
    s.face(
        surface,
        vec![
            (bottom, Sense::Forward),
            (left, up),
            (top, Sense::Reversed),
            (right, down.reversed()),
        ],
    );
    s.finish()
}

/// The arc of radius `r` about (rho, z) = `c` in the half plane at `theta`, from the angle
/// `a[0]` up from the radial to `a[1]`.
fn meridian(s: &mut SheetDraft, theta: f64, c: [f64; 2], r: f64, a: [f64; 2]) -> EdgeId {
    let out = Vec3::new(cos(theta), sin(theta), 0.0);
    let at = |a: f64| {
        let rho = c[0] + r * cos(a);
        [rho * out.x, rho * out.y, c[1] + r * sin(a)]
    };
    let ends = [s.vertex(at(a[0])), s.vertex(at(a[1]))];
    let o = pt([c[0] * out.x, c[0] * out.y, c[1]]);
    let f = Frame::new(o, out.cross(Vec3::Z), out).unwrap();
    let curve = Curve::Circle(Circle::new(f, Length::from_mm(r), Sense::Forward).unwrap());
    let shape = EdgeShape::Curve {
        curve,
        interval: Extent1d::new(a[0], a[1]).unwrap(),
    };
    s.draft.add_edge(EdgeGeom::new(shape, ends)).unwrap()
}

/// The zone of the sphere of radius `r` about (0, 0, `z`) between the latitudes `a`.
fn zone(r: f64, z: f64, a: [f64; 2], turn: [f64; 2]) -> Brep {
    let at = |a: f64| [r * cos(a), z + r * sin(a)];
    let ball = scx_surface::Sphere::new(
        frame([0.0, 0.0, z], [0.0, 0.0, 1.0]),
        Length::from_mm(r),
        Sense::Forward,
    )
    .unwrap();
    turned_sheet(Surface::Sphere(ball), turn, [at(a[0]), at(a[1])], |s, t| {
        (meridian(s, t, [0.0, z], r, a), Sense::Forward)
    })
}

/// Round tools and targets of each kind: two coaxial surfaces that touch along a circle, or
/// go `d` past each other about it, do as the cylinder and the wall do. A sphere in a
/// cylinder, a torus's inner side round one, and a cone round a sphere.
#[test]
fn round_kinds_touch_and_dip_alike() {
    let doc = Document::default();
    let (half, wide) = ([0.0, PI], [-0.2, PI + 0.2]);
    let straight = |turn: [f64; 2]| {
        let c = Cylinder::new(
            frame([0.0; 3], [0.0, 0.0, 1.0]),
            Length::from_mm(10.0),
            Sense::Forward,
        )
        .unwrap();
        let at = |t: f64, z: f64| [10.0 * cos(t), 10.0 * sin(t), z];
        turned_sheet(
            Surface::Cylinder(c),
            turn,
            [[10.0, -3.0], [10.0, 3.0]],
            move |s, t| s.line(at(t, -3.0), at(t, 3.0)),
        )
    };
    let ring = |r: f64, turn: [f64; 2]| {
        let g = scx_surface::Torus::new(
            frame([0.0; 3], [0.0, 0.0, 1.0]),
            Length::from_mm(14.0),
            Length::from_mm(r),
            Sense::Reversed,
        )
        .unwrap();
        let a = [PI - 0.6, PI + 0.6];
        let at = |a: f64| [14.0 + r * cos(a), r * sin(a)];
        turned_sheet(Surface::Torus(g), turn, [at(a[1]), at(a[0])], |s, t| {
            (meridian(s, t, [14.0, 0.0], r, a), Sense::Reversed)
        })
    };
    // At 45 degrees, touching the sphere of radius 10 at the latitude -45 degrees.
    let cone = |turn: [f64; 2]| {
        let tip = 10.0 * core::f64::consts::SQRT_2;
        let k = scx_surface::Cone::new(
            frame([0.0, 0.0, -tip], [0.0, 0.0, 1.0]),
            Length::from_mm(0.0),
            0.25 * PI,
            Sense::Forward,
        )
        .unwrap();
        let at = |t: f64, r: f64| [r * cos(t), r * sin(t), r - tip];
        turned_sheet(
            Surface::Cone(k),
            turn,
            [[5.0, 5.0 - tip], [9.0, 9.0 - tip]],
            move |s, t| s.line(at(t, 5.0), at(t, 9.0)),
        )
    };
    for (d, n) in [(0.0, 0), (3e-6, 0), (9e-6, 0), (1.1e-5, 3), (3e-5, 3)] {
        let ball = |turn| zone(10.0 + d, 0.0, [-0.2, 0.2], turn);
        let low = |turn| zone(10.0 + d, 0.0, [-0.25 * PI - 0.15, -0.25 * PI + 0.15], turn);
        let name = |what: &str| format!("{what}, dip {d:e}");
        let mid = |r: f64, z: f64| [0.0, r, z];
        for (what, target, tool, pick) in [
            (
                "cylinder by sphere",
                straight(half),
                ball(wide),
                mid(10.0, 2.9),
            ),
            (
                "sphere by cylinder",
                ball(half),
                straight(wide),
                mid(9.85, 1.9),
            ),
            (
                "cylinder by torus",
                straight(half),
                ring(4.0 + d, wide),
                mid(10.0, 2.9),
            ),
            (
                "torus by cylinder",
                ring(4.0 + d, half),
                straight(wide),
                mid(10.6, 2.1),
            ),
            ("cone by sphere", cone(half), low(wide), mid(8.9, -5.2)),
            ("sphere by cone", low(half), cone(wide), mid(7.9, -6.1)),
        ] {
            let got = parted(&name(what), &target, &tool, pick, doc);
            assert_eq!(got.len(), n, "{}: {got:?}", name(what));
        }
    }
}

/// The whole cylinder sheet of radius `r` about the line x = 0, y = `y`, over z in `zs`, its
/// seam at the angle `seam`.
fn pipe(r: f64, y: f64, zs: [f64; 2], seam: f64) -> Brep {
    let mut s = SheetDraft::new();
    let x = Vec3::new(cos(seam), sin(seam), 0.0);
    let at = |z: f64| [r * x.x, y + r * x.y, z];
    let mut rim = |z: f64| {
        let v = s.vertex(at(z));
        let f = Frame::new(pt([0.0, y, z]), Vec3::Z, x).unwrap();
        let shape = EdgeShape::Curve {
            curve: Curve::Circle(Circle::new(f, Length::from_mm(r), Sense::Forward).unwrap()),
            interval: Extent1d::new(0.0, 2.0 * PI).unwrap(),
        };
        s.draft.add_edge(EdgeGeom::new(shape, [v, v])).unwrap()
    };
    let (low, high) = (rim(zs[0]), rim(zs[1]));
    let (side, up) = s.line(at(zs[0]), at(zs[1]));
    let f = Frame::new(pt([0.0, y, zs[0]]), Vec3::Z, x).unwrap();
    s.face(
        Surface::Cylinder(Cylinder::new(f, Length::from_mm(r), Sense::Forward).unwrap()),
        vec![
            (low, Sense::Forward),
            (side, up),
            (high, Sense::Reversed),
            (side, up.reversed()),
        ],
    );
    s.finish()
}

/// Two cylinders tangent along a ruling, one inside the other, or `d` past it: the tool's seam
/// on the touch line, beside it or across the tube is one answer.
#[test]
fn a_tool_cylinders_seam_does_not_change_the_answer() {
    let doc = Document::default();
    let tube = bow(10.0, 8.0, doc);
    for (d, n) in [(0.0, 0), (2e-6, 0), (3e-5, 3)] {
        for seam in [-0.5, 0.0, 0.5, 0.503, 0.5 + 1e-6] {
            // Not built yet: a touch with the seam beside its line, both within the
            // coincidence of the tube (`LooseSpan`, before any cut is read here).
            if n == 0 && seam == 0.5 + 1e-6 {
                continue;
            }
            let seam = seam * PI;
            let tool = pipe(4.0, 6.0 + d, [-1.0, 9.0], seam);
            let name = format!("dip {d:e}, seam at {seam}");
            let got = parted(&name, &tube, &tool, [9.0, 19.0_f64.sqrt(), 4.0], doc);
            assert_eq!(got.len(), n, "{name}: {got:?}");
        }
    }
}

/// With geometry promotion disabled the cylinder's NURBS image is cut as a net, and answers
/// the same.
#[test]
fn a_touch_is_no_cut_with_promotion_disabled() {
    let doc = Document::default();
    let tube = as_nurbs(&bow(10.0, 8.0, doc));
    for (d, n) in [(0.0, 0), (2e-6, 0), (3e-5, 3)] {
        let flat = wall(10.0 - d, 12.0, 8.0, None, doc);
        let settings = Settings::new().with_geometry_promotion_disabled(true);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        match split_sheet(&tube, &flat, &mut cx) {
            Ok(got) => assert_eq!(got.len(), n, "dip {d:e}"),
            Err(BooleanError::Refused(BooleanRefusal::Trim(TrimRefusal::OnlyTouches))) => {
                assert_eq!(n, 0, "dip {d:e}");
            }
            Err(e) => panic!("dip {d:e}: {e:?}"),
        }
    }
}

/// Where a face records how far off it is, a dip within that is a touch too, on either body;
/// a deeper one cuts.
#[test]
fn a_dip_within_a_faces_recorded_accuracy_does_not_cut() {
    let doc = Document::default();
    let loose = |b: &Brep| {
        let mut d = b.edit();
        let f = b.faces().next().unwrap().id();
        for u in d
            .face_mut(f)
            .unwrap()
            .loops
            .iter_mut()
            .flat_map(|l| &mut l.uses)
        {
            u.bound = Some(std::sync::Arc::new(scx_num::cert::Recorded {
                acc: scx_num::units::Accuracy::new(Length::from_mm(1e-4)).unwrap(),
                basis: scx_num::cert::Basis::Measured,
            }));
        }
        d.finish(&doc).unwrap().0
    };
    let tube = bow(10.0, 8.0, doc);
    for (d, n) in [(3e-5, 0), (9e-5, 0), (3e-4, 3)] {
        let flat = wall(10.0 - d, 12.0, 8.0, None, doc);
        let pick = [9.0, 19.0_f64.sqrt(), 4.0];
        for (name, target, tool) in [
            ("target", loose(&tube), flat.clone()),
            ("tool", tube.clone(), loose(&flat)),
        ] {
            let got = parted(&format!("{name}, dip {d:e}"), &target, &tool, pick, doc);
            assert_eq!(got.len(), n, "{name}, dip {d:e}: {got:?}");
        }
    }
}

/// [`a_touch_beside_a_crossing_leaves_the_crossing`] over a metre: the touch at 0 and the
/// crossing at 6, 3.2e-5 and 3.2e-6 deep between. Either way the sheet changes side once.
#[test]
fn a_touch_beside_a_crossing_over_a_metre() {
    let doc = Document::default();
    let flat = wall(0.0, 1200.0, 10.0, None, doc);
    for k in [1e-6, 1e-7] {
        let sheet = cubic(k, 6.0, [-1000.0, 1000.0], 10.0);
        let name = format!("k {k:e}");
        let pick = [500.0, k * 2.5e5 * 494.0, 5.0];
        assert_eq!(parted(&name, &sheet, &flat, pick, doc).len(), 2, "{name}");
        near(
            &name,
            &parted(&name, &flat, &sheet, [500.0, 0.0, 5.0], doc),
            &[11940.0, 12060.0],
        );
    }
}

/// Nothing of a touch is left on the crossing beside it: a floor at z = 4 cuts the tube, and a
/// wall standing down from it touches the tube along a ruling that ends on that cut. The tube
/// comes out as the floor alone leaves it, and names the floor only.
#[test]
fn a_touch_leaves_nothing_on_the_crossing_it_ends_at() {
    let doc = Document::default();
    let tube = bow(10.0, 8.0, doc);
    let floor = |with_wall: bool| {
        let mut s = SheetDraft::new();
        // Alone in one face: its join at y = 10 would touch the tube too.
        let parts: &[(f64, f64)] = if with_wall {
            &[(-1.0, 10.0), (10.0, 12.0)]
        } else {
            &[(-1.0, 12.0)]
        };
        for &(a, b) in parts {
            s.polygon(
                &[
                    [-12.0, a, 4.0],
                    [12.0, a, 4.0],
                    [12.0, b, 4.0],
                    [-12.0, b, 4.0],
                ],
                [0.0, 0.0, 1.0],
            );
        }
        if with_wall {
            s.polygon(
                &[
                    [-12.0, 10.0, -1.0],
                    [12.0, 10.0, -1.0],
                    [12.0, 10.0, 4.0],
                    [-12.0, 10.0, 4.0],
                ],
                [0.0, -1.0, 0.0],
            );
        }
        s.finish()
    };
    let (alone, both) = (floor(false), floor(true));
    let wall = both
        .faces()
        .find(|f| matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().z == 0.0))
        .unwrap()
        .id();
    let (a, b) = (split(&tube, &alone).unwrap(), split(&tube, &both).unwrap());
    assert_eq!((a.len(), b.len()), (2, 2));
    for (a, b) in a.iter().zip(&b) {
        close(area(&b.body), area(&a.body), "area");
        let count = |d: &Done<NoItems>| {
            [
                d.body.faces().len(),
                d.body.edges().len(),
                d.body.vertices().len(),
            ]
        };
        assert_eq!(count(b), count(a));
        for e in b.body.edges() {
            let from = b.changes.edges.origins(e.id());
            assert!(
                !from
                    .into_iter()
                    .flat_map(|os| os.iter())
                    .any(|o| matches!(o, Origin::Operand(_, Entity::Face(f)) if *f == wall)),
                "{from:?}"
            );
        }
    }
}

/// The half cylinder y >= 0 of radius `r` over `z`, as its exact net.
fn tube_net(r: f64, z: [f64; 2]) -> Brep {
    let f = frame([0.0; 3], [0.0, 0.0, 1.0]);
    let c = Cylinder::new(f, Length::from_mm(r), Sense::Forward).unwrap();
    // a cylinder's u is a length along its arc
    on_net(
        &c.to_nurbs(&Extent2d::from_bounds(0.0, z[0], PI * r, z[1]).unwrap())
            .unwrap(),
    )
}

/// The flat y = `y` over x in +-`half` and `z`, as a net of one bilinear patch.
fn flat_net(y: f64, half: f64, z: [f64; 2]) -> Brep {
    use scx_nurbs_surface::{Net, NurbsSurface};
    let knots = |[a, b]: [f64; 2]| scx_nurbs::KnotVector::new(1, vec![a, a, b, b]).unwrap();
    let points = [-half, half]
        .into_iter()
        .flat_map(|x| z.map(|z| [x, y, z]))
        .collect();
    let net = Net::new(2, 2, points).unwrap();
    on_net(&NurbsSurface::new(knots([-half, half]), knots(z), net, None).unwrap())
}

/// Two nets, promotion disabled (row PF6666): a tube resting on a flat along a line, or dipping
/// past it within the coincidence, cuts neither; from 1.1e-5 each is in three pieces. The flat's
/// middle piece is `2 sqrt(2 r d - d^2)` wide, the tube's `2 r acos(1 - d / r)`.
#[test]
fn two_nets_touch_and_dip_as_the_kinds_they_are_the_images_of() {
    let doc = Document::default();
    let (r, len) = (10.0, 8.0);
    let settings = Settings::new().with_geometry_promotion_disabled(true);
    let mut wrong = Vec::new();
    for d in [0.0, 2e-6, 9e-6, 1.1e-5, 3e-5, 1e-3] {
        // the tool runs past the target's ends, or ends with it
        for over in [0.0, 1.0] {
            for flat_cut in [true, false] {
                let name = format!("dip {d:e}, the tool {over} longer, flat cut {flat_cut}");
                let span = |own: bool| {
                    if own { [0.0, len] } else { [-over, len + over] }
                };
                let flat = flat_net(r - d, 12.0, span(flat_cut));
                let tube = tube_net(r, span(!flat_cut));
                let (target, tool) = if flat_cut {
                    (&flat, &tube)
                } else {
                    (&tube, &flat)
                };
                let (mut scratch, stop) = (Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let got = split_sheet(target, tool, &mut cx);
                if d <= 1e-5 {
                    if !matches!(
                        got,
                        Err(BooleanError::Refused(BooleanRefusal::Trim(
                            TrimRefusal::OnlyTouches
                        )))
                    ) {
                        wrong.push(format!("{name}: {:?}", got.map(|g| g.len())));
                    }
                    continue;
                }
                let got: Vec<f64> = match got {
                    Ok(g) => g.iter().map(|p| area(&p.body)).collect(),
                    Err(e) => {
                        wrong.push(format!("{name}: {e:?}"));
                        continue;
                    }
                };
                let middle = got.iter().copied().fold(f64::INFINITY, f64::min);
                let want = 2.0
                    * len
                    * if flat_cut {
                        (2.0 * r * d - d * d).sqrt()
                    } else {
                        r * scx_num::fmath::acos(1.0 - d / r)
                    };
                // the cut's place along the dip is the root of its 1e-8 rounding
                if got.len() != 3 || (middle - want).abs() > 1e-2 * want {
                    wrong.push(format!("{name}: {got:?}, the middle {want}"));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// The flat over x in +-11 and `z`, at y = `y[0]` where z starts and `y[1]` where it ends, one
/// sheet of a net over +-12. With `back`, the net turns at x = 12 and comes back over the same x
/// that much higher, outside the face.
fn flat_that_turns_back(y: [f64; 2], back: Option<f64>, z: [f64; 2]) -> Brep {
    use scx_nurbs_surface::{Net, NurbsSurface};
    let mut knots = vec![-12.0, -12.0, 12.0];
    let mut rows = vec![[-12.0, 0.0], [12.0, 0.0]];
    match back {
        None => knots.push(12.0),
        Some(b) => {
            knots.extend([13.0, 37.0, 37.0]);
            rows.extend([[12.0, b], [-12.0, b]]);
        }
    }
    let points = rows
        .iter()
        .flat_map(|&[x, up]| [0, 1].map(|k| [x, y[k] + up, z[k]]))
        .collect();
    let net = NurbsSurface::new(
        scx_nurbs::KnotVector::new(1, knots).unwrap(),
        scx_nurbs::KnotVector::new(1, vec![z[0], z[0], z[1], z[1]]).unwrap(),
        Net::new(rows.len(), 2, points).unwrap(),
        None,
    )
    .unwrap();
    let face = Extent2d::from_bounds(-11.0, z[0], 11.0, z[1]).unwrap();
    scx_brep::iso_face::iso_sheet(
        &Surface::Nurbs(std::sync::Arc::new(net.clone())),
        &net,
        scx_brep::iso_face::box_loops(&face).unwrap(),
        true,
        &mut Budget::unlimited(),
        Document::default(),
    )
    .unwrap()
    .0
}

/// How deep a tube dips past a flat is read from the flat's face, not from a part of its net past
/// the trim that comes back 1.8e-5 beyond it (row PF6666). The dip deepens along the line, from a
/// sixth, so near the middle, where the cut is read first, it is within the coincidence (1e-5):
/// 0.9 of that at its deepest only touches and 1.5 of it cuts in three, with that part as
/// without it, and either one cut by the other.
#[test]
fn a_dip_is_read_from_the_face_not_from_its_nets_hidden_return() {
    let doc = Document::default();
    let settings = Settings::new().with_geometry_promotion_disabled(true);
    let (r, len) = (10.0, 8.0);
    let mut wrong = Vec::new();
    for d in [0.9e-5, 1.5e-5] {
        for back in [None, Some(1.8e-5)] {
            for flat_cut in [true, false] {
                let name = format!("dip {d:e}, back {back:?}, flat cut {flat_cut}");
                let flat = flat_that_turns_back([r - d / 6.0, r - d], back, [0.0, len]);
                let tube = tube_net(r, [0.0, len]);
                let (target, tool) = if flat_cut {
                    (&flat, &tube)
                } else {
                    (&tube, &flat)
                };
                let (mut scratch, stop) = (Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let got = split_sheet(target, tool, &mut cx);
                // 2 sqrt(2 r d) wide, d linear along the length: of the tube's too, to 1e-6 of it
                let whole = |d: f64| 2.0 * (2.0 * r * d).sqrt() * d * 2.0 / 3.0;
                let want = len * (whole(d) - whole(d / 6.0)) / (d - d / 6.0);
                match got {
                    Err(BooleanError::Refused(BooleanRefusal::Trim(TrimRefusal::OnlyTouches)))
                        if d <= 1e-5 => {}
                    Ok(g) if d > 1e-5 && g.len() == 3 => {
                        let least = g
                            .iter()
                            .map(|p| area(&p.body))
                            .fold(f64::INFINITY, f64::min);
                        // the cut's place along the dip is the root of its 1e-8 rounding
                        if (least - want).abs() > 1e-2 * want {
                            wrong.push(format!("{name}: the middle {least}, want {want}"));
                        }
                    }
                    got => wrong.push(format!("{name}: {:?}", got.map(|g| g.len()))),
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// Where the depth is not proved the refusal says that, and never that the tool only touches (row
/// PF6666): the flat ends `end` past the line a half tube rests on, so the tube beside the line has
/// no foot on it past there.
#[test]
fn a_depth_past_the_tools_own_end_is_refused_as_unproved() {
    use scx_nurbs_surface::{Net, NurbsSurface};
    let doc = Document::default();
    let knots = |[a, b]: [f64; 2]| scx_nurbs::KnotVector::new(1, vec![a, a, b, b]).unwrap();
    for end in [1e-3, 5e-3] {
        let settings = Settings::new().with_geometry_promotion_disabled(true);
        let points = [-12.0, end]
            .into_iter()
            .flat_map(|x| [0.0, 8.0].map(|z| [x, 10.0, z]))
            .collect();
        let net = Net::new(2, 2, points).unwrap();
        let flat = NurbsSurface::new(knots([-12.0, end]), knots([0.0, 8.0]), net, None).unwrap();
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        match split_sheet(&tube_net(10.0, [0.0, 8.0]), &on_net(&flat), &mut cx) {
            Err(BooleanError::Unsupported(scx_boolean::BooleanUnsupported::TouchDepth {
                at,
                ..
            })) => assert!((at.y - 10.0).abs() < 1e-6 && at.x.abs() < 1e-6, "{at:?}"),
            other => panic!("end {end}: {:?}", other.map(|v| v.len())),
        }
    }
}

/// A dip within the coincidence leaves the crossing beside it alone, both of them nets: the
/// cubic y = k x^2 (x - a) crosses the flat y = c once below x = 0 and dips 1.7e-7 past it at
/// x = 2a/3. Two pieces, parted at the crossing (row PF6666: refused `TouchDepth` before, and
/// cut in three before that).
#[test]
fn a_dip_within_the_coincidence_leaves_the_crossing_beside_it() {
    let doc = Document::default();
    let (k, a) = (0.017_841_347_110_312_124, 2.640_843_651_239_226);
    let c = -0.048_680_009_357_449_09;
    let low = -4.0 * k * a * a * a / 27.0;
    assert!(c > low && c - low < 2e-7, "{c} over {low}");
    let mut s = SheetDraft::new();
    s.polygon(
        &[
            [-5.0, c, -1.0],
            [a + 4.0, c, -1.0],
            [a + 4.0, c, 9.0],
            [-5.0, c, 9.0],
        ],
        [0.0, -1.0, 0.0],
    );
    let flat = as_nurbs(&s.finish());
    let bent = cubic(k, a, [-3.0, a + 2.0], 8.0);
    let settings = Settings::new().with_geometry_promotion_disabled(true);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let got = split_sheet(&bent, &flat, &mut cx).unwrap();
    let mut got: Vec<f64> = got.iter().map(|p| area(&p.body)).collect();
    got.sort_by(f64::total_cmp);
    // the crossing by bisection, and the length of the curve up to it by Simpson's rule
    let y = |x: f64| k * x * x * (x - a) - c;
    let (mut lo, mut hi) = (-3.0, 0.0);
    for _ in 0..80 {
        let m = 0.5 * (lo + hi);
        if y(m) < 0.0 { lo = m } else { hi = m }
    }
    let speed = |x: f64| scx_num::fmath::hypot(k * x * (3.0 * x - 2.0 * a), 1.0);
    let n = 2000;
    let h = (lo + 3.0) / f64::from(n);
    let sum: f64 = (0..=n)
        .map(|i| {
            let w = match i {
                0 => 1.0,
                i if i == n => 1.0,
                i if i % 2 == 1 => 4.0,
                _ => 2.0,
            };
            w * speed(-3.0 + h * f64::from(i))
        })
        .sum();
    assert_eq!(got.len(), 2, "{got:?}");
    let want = 8.0 * sum * h / 3.0;
    assert!((got[0] - want).abs() <= 1e-6, "{got:?}, want {want}");
}

/// A target run up to a tool stops where it touches it: the tube comes out as its half up to
/// the wall that only rests on it, which a trim leaves whole.
#[test]
fn a_target_run_up_to_a_tool_stops_at_a_touch() {
    let doc = Document::default();
    let tube = bow(10.0, 8.0, doc);
    let flat = wall(10.0, 12.0, 8.0, None, doc);
    let tool = scx_boolean::Tool::Sheet {
        sheet: &flat,
        facing: flat.faces().next().unwrap().id(),
    };
    let pick = [pt([9.0, 19.0_f64.sqrt(), 4.0])];
    let got = run(|cx| scx_boolean::trim_to(&tube, tool, &pick, cx)).unwrap();
    close(area(&got.body), 40.0 * PI, "the half");
    let whole = run(|cx| scx_boolean::trim_by(&tube, tool, &pick, cx));
    assert_eq!(refusal(whole), TrimRefusal::OnlyTouches);
}

/// `solid` with every region void: a surface that closes on itself, as a full-turn surface
/// revolve makes one.
fn emptied(solid: &Brep) -> Brep {
    let mut d = solid.edit();
    let ids: Vec<RegionId> = solid.regions().map(scx_brep::Region::id).collect();
    for r in ids {
        d.region_mut(r).unwrap().solid = false;
    }
    d.finish(&Document::default()).unwrap().0
}

/// The closed can of radius `r` about the z axis from `z0`, `h` high, with nothing inside.
fn can(r: f64, z0: f64, h: f64) -> Brep {
    let f = frame([0.0, 0.0, z0], [0.0, 0.0, 1.0]);
    let (r, h) = (Length::from_mm(r), Length::from_mm(h));
    emptied(&cylinder(&f, r, h, &Document::default()).unwrap().body)
}

/// The closed ball of radius 10 about the origin, with nothing inside.
fn ball10() -> Brep {
    let f = frame([0.0; 3], [0.0, 0.0, 1.0]);
    emptied(
        &sphere(&f, Length::from_mm(10.0), &Document::default())
            .unwrap()
            .body,
    )
}

/// A sheet of two faces across the z axis: z = 5 for x < 0, rising as 5 + 0.2 x for x > 0.
fn bent_knife() -> Brep {
    polygons(&[
        (
            &[
                [-15.0, -15.0, 5.0],
                [0.0, -15.0, 5.0],
                [0.0, 15.0, 5.0],
                [-15.0, 15.0, 5.0],
            ],
            [0.0, 0.0, 1.0],
        ),
        (
            &[
                [0.0, -15.0, 5.0],
                [15.0, -15.0, 8.0],
                [15.0, 15.0, 8.0],
                [0.0, 15.0, 5.0],
            ],
            [-0.2, 0.0, 1.0],
        ),
    ])
}

/// SolidCraft's `whole_sheet_trim_cuts_a_surface_that_closes_on_itself` (#35984, #37086): a can of
/// radius 10 and height 20 is 100 pi top and bottom and 20 pi a millimetre round. Cut flat at
/// z = 8 it leaves 260 pi below and 340 pi above; the bent sheet's cut leaves 100 pi + 40 of the
/// wall below it. The ball of radius 10 cut at z = 5 leaves a cap of 100 pi, and the ring of
/// radii 20 and 5 cut at z = 0 half of its 4 pi² 20 5.
#[test]
fn a_sheet_trims_a_surface_that_closes_on_itself() {
    let tank = can(10.0, 0.0, 20.0);
    let ring = emptied(
        &torus(
            &frame([0.0; 3], [0.0, 0.0, 1.0]),
            Length::from_mm(20.0),
            Length::from_mm(5.0),
            &Document::default(),
        )
        .unwrap()
        .body,
    );
    let (low, high) = ([5.0, 0.0, 0.0], [5.0, 0.0, 20.0]);
    let (flat, bent, wide) = (
        square(-15.0, 15.0, 8.0),
        bent_knife(),
        square(-40.0, 40.0, 0.0),
    );
    let mut failed = Vec::new();
    for (name, x, cutter, keep, want, faces) in [
        ("can, below", &tank, &flat, low, 260.0 * PI, 2),
        ("can, above", &tank, &flat, high, 340.0 * PI, 2),
        (
            "can, below the bent sheet",
            &tank,
            &bent,
            low,
            200.0 * PI + 40.0,
            2,
        ),
        (
            "can, above the bent sheet",
            &tank,
            &bent,
            high,
            400.0 * PI - 40.0,
            2,
        ),
        (
            "ball",
            &ball10(),
            &square(-15.0, 15.0, 5.0),
            [0.0, 0.0, 10.0],
            100.0 * PI,
            1,
        ),
        ("ring", &ring, &wide, [20.0, 0.0, 5.0], 200.0 * PI * PI, 1),
    ] {
        match trimmed(x, cutter, &[keep]) {
            Ok(d)
                if (area(&d.body) - want).abs() < 1e-9 * want && d.body.faces().len() == faces => {}
            Ok(d) => failed.push(format!(
                "{name}: {} for {want}, {} faces",
                area(&d.body),
                d.body.faces().len()
            )),
            Err(e) => failed.push(format!("{name}: {e}")),
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
    let (both, faces) = kept(&tank, &flat, &[low, high]);
    close(both, 600.0 * PI, "both sides");
    assert_eq!(faces, 4);
    assert_eq!(
        refusal(trimmed(&tank, &square(-15.0, 15.0, 25.0), &[low])),
        TrimRefusal::DoesNotCut
    );
}

/// SolidCraft's `mutual_trim_cuts_a_surface_that_closes_on_itself` (#35984, #37086): the closed
/// surface as the tool, and two closed ones. The can keeps the disc 100 pi of the flat square
/// inside it or the 900 - 100 pi round it; the bent sheet inside it is half the disc flat and half
/// tilted, 50 pi (1 + sqrt 1.04); the ball at z = 5 keeps the disc of 75 pi. A can of radius 5 from
/// z = 10 to 30 goes through the first one's top: 125 pi of it outside, 575 pi of the first.
#[test]
fn a_surface_that_closes_on_itself_trims_a_sheet_and_another() {
    let (tank, thin) = (can(10.0, 0.0, 20.0), can(5.0, 10.0, 20.0));
    let flat = square(-15.0, 15.0, 8.0);
    let mut failed = Vec::new();
    for (name, x, cutter, keep, want) in [
        ("inside", &flat, &tank, [1.0, 1.0, 8.0], 100.0 * PI),
        (
            "outside",
            &flat,
            &tank,
            [14.0, 14.0, 8.0],
            900.0 - 100.0 * PI,
        ),
        (
            "bent",
            &bent_knife(),
            &tank,
            [-1.0, 1.0, 5.0],
            50.0 * PI * (1.0 + 1.04_f64.sqrt()),
        ),
        (
            "ball",
            &square(-15.0, 15.0, 5.0),
            &ball10(),
            [1.0, 1.0, 5.0],
            75.0 * PI,
        ),
        ("thin can", &thin, &tank, [1.0, 0.0, 30.0], 125.0 * PI),
        ("wide can", &tank, &thin, [5.0, 0.0, 0.0], 575.0 * PI),
    ] {
        match trimmed(x, cutter, &[keep]) {
            Ok(d) if (area(&d.body) - want).abs() < 1e-9 * want => {}
            Ok(d) => failed.push(format!("{name}: {} for {want}", area(&d.body))),
            Err(e) => failed.push(format!("{name}: {e}")),
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

/// The pin's `an_open_and_a_closed_sheet_in_one_body_trim_and_are_trimmed` (#37086): two boxes that
/// hold nothing, one body of 1200; a square across the first at z = 4 takes its lower 260 away.
/// That body, open on one side and closed on the other, is trimmed again on either piece, and cuts
/// a wide sheet with both. With material in the closed box it is refused.
#[test]
fn an_open_and_a_closed_sheet_in_one_body_trim_and_are_trimmed() {
    let far = {
        let size = [10.0; 3].map(Length::from_mm);
        block(
            &frame([20.0, 0.0, 0.0], [0.0, 0.0, 1.0]),
            size,
            &Document::default(),
        )
        .unwrap()
        .body
    };
    let both = {
        let (a, b) = (emptied(&box10()), emptied(&far));
        run(|cx| scx_stitch::gather(&[&a, &b], cx)).unwrap().body
    };
    let across = |x0: f64, x1: f64, z: f64| {
        polygons(&[(
            &[[x0, -5.0, z], [x1, -5.0, z], [x1, 15.0, z], [x0, 15.0, z]],
            [0.0, 0.0, 1.0],
        )])
    };
    let (top, other) = ([5.0, 5.0, 10.0], [25.0, 5.0, 10.0]);
    let mixed = trimmed(&both, &across(-5.0, 15.0, 4.0), &[top, other])
        .unwrap()
        .body;
    close(area(&mixed), 940.0, "one opened");
    assert_eq!(mixed.faces().len(), 11);
    for (cutter, want) in [
        (across(-5.0, 15.0, 6.0), 100.0 + 160.0 + 600.0),
        (across(15.0, 35.0, 6.0), 340.0 + 100.0 + 160.0),
        (across(-5.0, 35.0, 6.0), 2.0 * (100.0 + 160.0)),
    ] {
        let again = trimmed(&mixed, &cutter, &[top, other]).unwrap().body;
        close(area(&again), want, "trimmed again");
    }
    let wide = across(-5.0, 35.0, 6.0);
    let (inside, _) = kept(&wide, &mixed, &[[5.0, 5.0, 6.0], [25.0, 5.0, 6.0]]);
    close(inside, 200.0, "cut by both");
    // With material in the closed box the body is no sheet.
    let filled = {
        let mut d = mixed.edit();
        let empty = mixed.regions().find(|r| r.id() != RegionId::OUTSIDE);
        d.region_mut(empty.unwrap().id()).unwrap().solid = true;
        d.finish(&Document::default()).unwrap().0
    };
    assert_eq!(
        refusal(trimmed(&filled, &across(-5.0, 15.0, 6.0), &[top, other])),
        TrimRefusal::NotSheet(Operand::from_raw(0))
    );
}

/// A tube of radius 3 and height 8 cut by the plane through its axis, which meets its wall along
/// the seam and the line across from it, or a quarter turn from both: a half of 24 pi either way.
#[test]
fn a_tube_is_halved_wherever_its_seam_lies() {
    let t = tube(3.0, 0.0, 8.0);
    for (name, n, keep) in [
        ("through the seam", [0.0, 1.0, 0.0], [0.0, 3.0, 4.0]),
        ("across it", [1.0, 0.0, 0.0], [3.0, 0.0, 4.0]),
    ] {
        let by = plane([0.0; 3], n);
        let keep = [pt(keep)];
        let d =
            run(|cx| scx_boolean::trim_by(&t, scx_boolean::Tool::Surface(&by), &keep, cx)).unwrap();
        close(area(&d.body), 24.0 * PI, name);
    }
}

/// Two strips of a roof meet at a ridge in the plane z = 0. Folded down on both sides the roof
/// only touches the plane, a surface or a sheet; with one strip going on up, the plane parts the
/// two at the edge they share, and no edge is made.
#[test]
fn a_join_in_the_tools_plane_is_a_cut_where_the_sheet_goes_through() {
    let strips = |z1: f64| {
        let left = [
            [-4.0, 0.0, -3.0],
            [0.0, 0.0, 0.0],
            [0.0, 10.0, 0.0],
            [-4.0, 10.0, -3.0],
        ];
        let right = [
            [0.0, 0.0, 0.0],
            [4.0, 0.0, z1],
            [4.0, 10.0, z1],
            [0.0, 10.0, 0.0],
        ];
        polygons(&[(&left, [-0.75, 0.0, 1.0]), (&right, [-z1 / 4.0, 0.0, 1.0])])
    };
    let keep = [[4.0, 5.0, 3.0]];
    let picks = keep.map(pt);
    let floor = plane([0.0; 3], [0.0, 0.0, 1.0]);
    let wide = square(-20.0, 20.0, 0.0);
    let bent = strips(8.0);
    let want = 10.0 * 80.0_f64.sqrt();
    let d = trimmed(&bent, &wide, &keep).unwrap();
    close(area(&d.body), want, "past the ridge");
    assert_eq!((d.body.faces().len(), d.body.edges().len()), (1, 4));
    let d = run(|cx| scx_boolean::trim_by(&bent, scx_boolean::Tool::Surface(&floor), &picks, cx))
        .unwrap();
    close(area(&d.body), want, "past the ridge, plane");
    assert_eq!(pieces(&bent, &wide).len(), 2);
    let roof = strips(-3.0);
    assert_eq!(
        refusal(trimmed(&roof, &wide, &keep)),
        TrimRefusal::OnlyTouches
    );
    let touch =
        run(|cx| scx_boolean::trim_by(&roof, scx_boolean::Tool::Surface(&floor), &picks, cx));
    assert_eq!(refusal(touch), TrimRefusal::OnlyTouches);
    // Stopped at the plane, the roof ends at its ridge all the same.
    let one = [pt([4.0, 5.0, -3.0])];
    for (name, body, picks, want) in [("roof", &roof, one, 50.0), ("bent", &bent, picks, want)] {
        let d =
            run(|cx| scx_boolean::trim_to(body, scx_boolean::Tool::Surface(&floor), &picks, cx));
        close(area(&d.unwrap().body), want, name);
    }
}

/// Two strips that meet on the y axis, the left one down to z = 0.75 x, the right up to
/// z = 0.5 x, and a tool of two squares through that axis: z = 0 for y < 5, which the sheet goes
/// through, and z = m x for y > 5. At m = 0.6 both strips are under the second, so the tool only
/// touches there: the strips stay joined past y = 5 and nothing is parted, as nothing is with
/// the first square alone, which is a slit. At m = -0.2 the sheet goes through both. Stopped at
/// the tool, it ends at a touch as at a crossing, but not where no tool is.
#[test]
fn a_join_is_a_cut_only_where_the_sheet_goes_through_all_along_it() {
    let left = [
        [-4.0, 0.0, -3.0],
        [0.0, 0.0, 0.0],
        [0.0, 10.0, 0.0],
        [-4.0, 10.0, -3.0],
    ];
    let right = [
        [0.0, 0.0, 0.0],
        [4.0, 0.0, 2.0],
        [4.0, 10.0, 2.0],
        [0.0, 10.0, 0.0],
    ];
    let sheet = polygons(&[(&left, [-0.75, 0.0, 1.0]), (&right, [-0.5, 0.0, 1.0])]);
    // The two share the corner (0, 5, 0).
    let near = [
        [-20.0, -20.0, 0.0],
        [20.0, -20.0, 0.0],
        [20.0, 5.0, 0.0],
        [0.0, 5.0, 0.0],
        [-20.0, 5.0, 0.0],
    ];
    let tool = |m: f64| {
        let far = [
            [0.0, 5.0, 0.0],
            [20.0, 5.0, 20.0 * m],
            [20.0, 30.0, 20.0 * m],
            [-20.0, 30.0, -20.0 * m],
            [-20.0, 5.0, -20.0 * m],
        ];
        polygons(&[(&near, [0.0, 0.0, 1.0]), (&far, [-m, 0.0, 1.0])])
    };
    let slit = polygons(&[(&near, [0.0, 0.0, 1.0])]);
    let keep = [[4.0, 2.0, 2.0]];
    let picks = keep.map(pt);
    let want = 10.0 * 20.0_f64.sqrt();
    let to = |t: &Brep| {
        let facing = t.faces().next().unwrap().id();
        let by = scx_boolean::Tool::Sheet { sheet: t, facing };
        run(|cx| scx_boolean::trim_to(&sheet, by, &picks, cx))
    };
    let unsplit = |t: &Brep| match split(&sheet, t) {
        Err(BooleanError::Refused(BooleanRefusal::Trim(why))) => why,
        other => panic!("{other:?}"),
    };
    for (m, parts) in [(0.6, false), (-0.2, true)] {
        let t = tool(m);
        let got = trimmed(&sheet, &t, &keep);
        if parts {
            close(area(&got.unwrap().body), want, "through both");
            let halves = pieces(&sheet, &t);
            assert_eq!(halves.len(), 2);
            close(halves[0].0, want, "the right half");
            close(halves[1].0, 50.0, "the left half");
        } else {
            assert_eq!(refusal(got), TrimRefusal::DoesNotCut, "m = {m}");
            assert_eq!(unsplit(&t), TrimRefusal::DoesNotCut, "split, m = {m}");
        }
        close(area(&to(&t).unwrap().body), want, "stopped");
    }
    for got in [trimmed(&sheet, &slit, &keep), to(&slit)] {
        assert_eq!(refusal(got), TrimRefusal::DoesNotCut, "a slit");
    }
    assert_eq!(unsplit(&slit), TrimRefusal::DoesNotCut, "split by a slit");
}

/// The sheet `x = s`, `y = c s (s - g(z))` over `0 <= s <= wide` and z 0 to 20: `g` is `near`
/// but over the heights 10.02 to 10.29, where it rises to `high` and comes back by a quartic.
fn rise_net([near, high]: [f64; 2], wide: f64) -> Brep {
    use scx_nurbs_surface::{Net, NurbsSurface};
    let (c, z) = (0.0656, [0.0, 10.02, 10.29, 20.0]);
    let heights = (0..3).flat_map(|k| {
        let first = u32::from(k > 0);
        (first..=4).map(move |i| z[k] + (z[k + 1] - z[k]) * 0.25 * f64::from(i))
    });
    // 16 t^2 (1 - t)^2 has the one Bezier value 16 / 6 at the middle of five
    let rows: Vec<(f64, f64)> = heights
        .enumerate()
        .map(|(i, z)| {
            (
                z,
                if i == 6 {
                    near + 16.0 / 6.0 * (high - near)
                } else {
                    near
                },
            )
        })
        .collect();
    let row = |i: usize, z: f64, g: f64| match i {
        0 => [0.0, 0.0, z],
        1 => [0.5 * wide, -0.5 * c * g * wide, z],
        _ => [wide, c * wide * (wide - g), z],
    };
    let points = (0..3)
        .flat_map(|i| rows.iter().map(move |&(z, g)| row(i, z, g)))
        .collect();
    let up = [vec![z[0]; 5], vec![z[1]; 4], vec![z[2]; 4], vec![z[3]; 5]].concat();
    on_net(
        &NurbsSurface::new(
            scx_nurbs::KnotVector::new(2, [[0.0; 3], [wide; 3]].concat()).unwrap(),
            scx_nurbs::KnotVector::new(4, up).unwrap(),
            Net::new(3, 13, points).unwrap(),
            None,
        )
        .unwrap(),
    )
}

/// A line of the cut that leaves a touch along the two sheets' shared side and comes back to it
/// (row PF8220) cuts a piece off each: from the flat the area under `g`, `8 / 15` of its
/// height times its length.
#[test]
fn a_cut_that_leaves_the_shared_side_and_comes_back_takes_its_piece() {
    let doc = Document::default();
    let mut wrong = Vec::new();
    for wide in [10.0, 1.0] {
        for high in [0.05, 0.11] {
            let rise = rise_net([0.0, high], wide);
            let flat = {
                use scx_nurbs_surface::{Net, NurbsSurface};
                let knots = |b: f64| scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, b, b]).unwrap();
                let points = [0.0, wide]
                    .into_iter()
                    .flat_map(|x| [0.0, 20.0].map(|z| [x, 0.0, z]))
                    .collect();
                let net = Net::new(2, 2, points).unwrap();
                on_net(&NurbsSurface::new(knots(wide), knots(20.0), net, None).unwrap())
            };
            let want = 8.0 / 15.0 * high * 0.27;
            for (what, target, tool) in [("flat", &flat, &rise), ("rise", &rise, &flat)] {
                for proofs in [scx_num::cert::Proofs::Prove, scx_num::cert::Proofs::Sample] {
                    let settings = Settings::new().with_proofs(proofs);
                    let name = format!("{what} cut, {wide} wide, {high} high, {proofs:?}");
                    let (mut scratch, stop) = (Scratch::new(), Stop::new());
                    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                    match split_sheet(target, tool, &mut cx) {
                        Ok(g) => {
                            let mut got: Vec<f64> = g.iter().map(|p| area(&p.body)).collect();
                            got.sort_by(f64::total_cmp);
                            // each way across is off by the coincidence at the most
                            if got.len() != 2 || (got[0] - want).abs() > 2e-5 * 0.27 {
                                wrong.push(format!("{name}: {got:?}, the piece {want}"));
                            }
                            // what one piece gains the other loses
                            let all: f64 = got.iter().sum();
                            if (all - area(target)).abs() > 1e-9 * all {
                                wrong.push(format!("{name}: {all} in all"));
                            }
                            for p in &g {
                                let owed = scx_num::Owed::LineBesideTouch;
                                if !p.body.noted().iter().any(|b| b.owes() == Some(owed)) {
                                    wrong.push(format!("{name}: {:?}", p.body.noted()));
                                }
                                let found =
                                    scx_check::check(&p.body, &mut cx, scx_check::Scope::Full);
                                if !found
                                    .as_ref()
                                    .is_ok_and(|f| f.list.is_empty() && f.undecided.is_empty())
                                {
                                    wrong.push(format!("{name}: {found:?}"));
                                }
                            }
                        }
                        Err(e) => wrong.push(format!("{name}: {e:?}")),
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}
