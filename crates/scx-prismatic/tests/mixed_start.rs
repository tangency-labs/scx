// Written for solidcorex. Apache-2.0.
//! What `prism_to_next` keeps where the prism starts partly inside a body and partly in air
//! ([`MixedStart`], row PF12444). Every volume is worked out here from the sizes. Most cases run a
//! column, 10 by 10 from `z = 0` to 50, up through bodies that its start face crosses.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_bodyq::nurbs_twin;
use scx_boolean::{BooleanOp, boolean_all};
use scx_brep::op::{Cx, Mm, NoTrace, Proofs, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, Entity};
use scx_check::{Scope, check};
use scx_make::{Span, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment, Sense};
use scx_prismatic::{
    Caused, FeatureError, MixedStart, Next, PrismEnds, StraightWall, UpTo, UpToCause, WallDraft,
    extrude_to_next, prism_to_next, straight_wall,
};
use scx_testkit::bodies::made::{block, cylinder};

type Out = Result<Next, FeatureError<UpToCause>>;

const MODES: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];
const UP: [f64; 3] = [0.0, 0.0, 1.0];
/// The column's far end.
const FAR: f64 = 50.0;

fn run<T>(proofs: Proofs, f: impl Fn(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// Where a case stands, and how large one unit of it is.
#[derive(Clone, Copy)]
struct Place {
    frame: Frame,
    scale: f64,
}

fn home() -> Place {
    let z = Vec3::new(0.0, 0.0, 1.0);
    let frame = Frame::new(Point3::ORIGIN, z, Vec3::new(1.0, 0.0, 0.0)).unwrap();
    Place { frame, scale: 1.0 }
}

/// Turned about a slanted axis, its origin at `o`.
fn turned(o: [f64; 3]) -> Place {
    let frame = Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(0.3, -0.5, 0.8),
        Vec3::new(1.0, 0.7, 0.1),
    )
    .unwrap();
    Place { frame, scale: 1.0 }
}

impl Place {
    fn sized(self, scale: f64) -> Self {
        Self { scale, ..self }
    }

    fn way(&self, v: [f64; 3]) -> Vec3 {
        let f = &self.frame;
        f.x().as_vec() * v[0] + f.y().as_vec() * v[1] + f.z().as_vec() * v[2]
    }

    fn at(&self, p: [f64; 3]) -> Point3 {
        self.frame.origin() + self.way(p) * self.scale
    }

    /// `p` read in the case's own axes and unit.
    fn read(&self, p: Point3) -> [f64; 3] {
        let v = p - self.frame.origin();
        let f = &self.frame;
        [f.x(), f.y(), f.z()].map(|a| v.dot(a.as_vec()) / self.scale)
    }

    fn mm(&self, x: f64) -> Length {
        Length::from_mm(x * self.scale)
    }

    fn cuboid(&self, lo: [f64; 3], hi: [f64; 3]) -> Brep {
        let f = Frame::new(self.at(lo), self.way(UP), self.way([1.0, 0.0, 0.0])).unwrap();
        let size = [0, 1, 2].map(|i| self.mm(hi[i] - lo[i]));
        block(&f, size, &Document::default()).unwrap().body
    }

    /// A round bar of radius `r` about `(x, y)`, over `z`.
    fn bar(&self, [x, y]: [f64; 2], r: f64, z: [f64; 2]) -> Brep {
        let f = Frame::new(
            self.at([x, y, z[0]]),
            self.way(UP),
            self.way([1.0, 0.0, 0.0]),
        )
        .unwrap();
        cylinder(&f, self.mm(r), self.mm(z[1] - z[0]), &Document::default())
            .unwrap()
            .body
    }

    /// The outline `c` in the plane `x, z`, over `y = -2` to 12.
    fn drawn(&self, c: &[[f64; 2]]) -> Brep {
        let p = |i: usize| {
            let [x, z] = c[i % c.len()];
            Point2::new(x * self.scale, z * self.scale)
        };
        let outline: Vec<Segment> = (0..c.len())
            .map(|i| Segment::line(p(i), p(i + 1)))
            .collect();
        let plane = Frame::new(
            self.at([0.0, 12.0, 0.0]),
            self.way([0.0, -1.0, 0.0]),
            self.way([1.0, 0.0, 0.0]),
        )
        .unwrap();
        let span = Span::new(Length::ZERO, self.mm(14.0));
        run(Proofs::Prove, |cx| {
            let r = Region::new(outline.clone(), Vec::new(), cx.doc.resolution()).unwrap();
            extrude(&r, &plane, span, cx).unwrap().body
        })
    }
}

fn joined(op: BooleanOp, bodies: &[Brep]) -> Brep {
    let rest: Vec<&Brep> = bodies[1..].iter().collect();
    run(Proofs::Prove, |cx| {
        boolean_all(&bodies[0], &rest, op, cx).unwrap()
    })
    .body
}

fn twin(b: &Brep) -> Brep {
    nurbs_twin(b, &[]).unwrap().body
}

fn size(b: &Brep) -> f64 {
    let accuracy = RelAccuracy::new(1e-11).unwrap();
    let mut budget = Budget::unlimited();
    volume(b, accuracy, &mut Scratch::new(), &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// What a request gives: the volume kept, in the case's own unit, with the bodies it ends on; or
/// the name of its refusal.
#[derive(Clone, Copy, Debug)]
enum Want {
    Kept(f64, &'static [usize]),
    No(&'static str),
}

use Want::{Kept, No};

struct Case {
    name: &'static str,
    bodies: Vec<Brep>,
    inside: Want,
    air: Want,
    /// How many separate pieces the start face has inside, and in air.
    pieces: [usize; 2],
}

fn cases(p: &Place) -> Vec<Case> {
    let mut out = Vec::new();
    let mut case = |name, bodies, pieces, inside, air| {
        out.push(Case {
            name,
            bodies,
            inside,
            air,
            pieces,
        });
    };
    let block = |x: [f64; 2], z: [f64; 2]| p.cuboid([x[0], -2.0, z[0]], [x[1], 12.0, z[1]]);
    let lid = || p.cuboid([-6.0, -6.0, 20.0], [16.0, 16.0, 22.0]);
    let plate = |z: [f64; 2]| p.cuboid([-5.0, -5.0, z[0]], [15.0, 15.0, z[1]]);
    let less = |a: Brep, b: Brep| joined(BooleanOp::Subtract, &[a, b]);
    let both = |a: Brep, b: Brep| joined(BooleanOp::Union, &[a, b]);

    let edge = || block([-4.0, 6.0], [-5.0, 15.0]);
    case(
        "edge",
        vec![edge()],
        [1, 1],
        Kept(900.0, &[0]),
        No("partly_clear"),
    );
    // The air beside the block joins the air over it under the lid.
    case(
        "edge, lid",
        vec![edge(), lid()],
        [1, 1],
        Kept(900.0, &[0]),
        No("runs_on_past"),
    );
    // The block's own bottom face in the start plane.
    let flush = block([-4.0, 6.0], [0.0, 15.0]);
    case(
        "flush",
        vec![flush],
        [1, 1],
        Kept(900.0, &[0]),
        No("partly_clear"),
    );
    let corner = p.cuboid([4.0, 3.0, -5.0], [14.0, 14.0, 15.0]);
    case(
        "corner",
        vec![corner],
        [1, 1],
        Kept(630.0, &[0]),
        No("partly_clear"),
    );
    let drilled = |x: f64| less(plate([-5.0, 15.0]), p.bar([x, 5.0], 3.0, [-6.0, 16.0]));
    let rim = (100.0 - 4.5 * PI) * 15.0;
    case(
        "rim",
        vec![drilled(0.0)],
        [1, 1],
        Kept(rim, &[0]),
        No("partly_clear"),
    );
    let hole = (100.0 - 9.0 * PI) * 15.0;
    case(
        "hole",
        vec![drilled(5.0)],
        [1, 1],
        Kept(hole, &[0]),
        No("partly_clear"),
    );
    let boss = p.bar([0.0, 5.0], 3.0, [-5.0, 15.0]);
    case(
        "boss",
        vec![boss],
        [1, 1],
        Kept(67.5 * PI, &[0]),
        No("partly_clear"),
    );
    // Two bodies apart, 3 wide each, one 15 high and one 12.
    let left = block([-4.0, 3.0], [-5.0, 15.0]);
    let right = block([7.0, 14.0], [-5.0, 12.0]);
    case(
        "two apart",
        vec![left, right],
        [2, 1],
        Kept(810.0, &[0, 1]),
        No("partly_clear"),
    );
    // The same side by side: 5 wide and 3 wide.
    let left = block([-4.0, 5.0], [-5.0, 15.0]);
    let right = block([5.0, 8.0], [-5.0, 12.0]);
    case(
        "two touching",
        vec![left, right],
        [1, 1],
        Kept(1110.0, &[0, 1]),
        No("partly_clear"),
    );
    // A slot 4 wide across the start: two places inside, one in air.
    let slot = less(plate([-5.0, 15.0]), block([3.0, 7.0], [-6.0, 16.0]));
    let slot = less(slot, p.cuboid([3.0, -6.0, -6.0], [7.0, 16.0, 16.0]));
    case(
        "slot",
        vec![slot],
        [2, 1],
        Kept(900.0, &[0]),
        No("partly_clear"),
    );
    // Two quarters that meet in a line up the middle.
    let quarters = vec![
        p.cuboid([-4.0, -4.0, -5.0], [5.0, 5.0, 15.0]),
        p.cuboid([5.0, 5.0, -5.0], [14.0, 14.0, 15.0]),
    ];
    case(
        "quarters",
        quarters,
        [2, 2],
        Kept(750.0, &[0, 1]),
        No("partly_clear"),
    );
    // A block on past the far end, under a lid: only the air meets it, along the block's side.
    let tall = block([-4.0, 6.0], [-5.0, 60.0]);
    case(
        "tall",
        vec![tall, lid()],
        [1, 1],
        No("partly_clear"),
        Kept(800.0, &[0, 1]),
    );
    // From a hollow in a block, 4 of the 10 in its wall: up to its roof at 20, the block's top at 30.
    let pocket = |top: f64| p.cuboid([4.0, -2.0, -3.0], [14.0, 12.0, top]);
    let hollow = less(plate([-5.0, 30.0]), pocket(20.0));
    case(
        "hollow",
        vec![hollow],
        [1, 1],
        No("runs_on_past"),
        Kept(1200.0, &[0]),
    );
    let open = less(plate([-5.0, 30.0]), pocket(31.0));
    case(
        "open hollow",
        vec![open],
        [1, 1],
        Kept(1200.0, &[0]),
        No("partly_clear"),
    );
    // A block 5 wide that widens over the rest from z = 10 on.
    let step = both(
        block([-4.0, 5.0], [-5.0, 20.0]),
        block([-4.0, 14.0], [10.0, 20.0]),
    );
    case(
        "step",
        vec![step],
        [1, 1],
        No("runs_on_past"),
        Kept(500.0, &[0]),
    );
    // Its side leans in over the start by 1 in 5: 10 (6 * 15 - 15^2 / 10).
    let lean = p.drawn(&[[-4.0, -5.0], [7.0, -5.0], [3.0, 15.0], [-4.0, 15.0]]);
    case(
        "leans back",
        vec![lean],
        [1, 1],
        Kept(675.0, &[0]),
        No("partly_clear"),
    );
    // Its side leans out over the air: the air ends on it, 4 wide at the start and none at 8.
    let out_over = p.drawn(&[[-4.0, -4.0], [4.0, -4.0], [16.0, 20.0], [-4.0, 20.0]]);
    case(
        "leans over",
        vec![out_over],
        [1, 1],
        No("runs_on_past"),
        Kept(160.0, &[0]),
    );
    out
}

const COLUMN: [f64; 3] = [10.0, 10.0, FAR];

fn column(p: &Place, mixed: MixedStart, bodies: &[Brep], proofs: Proofs, nurbs: bool) -> Out {
    let made = p.cuboid([0.0; 3], COLUMN);
    let along = p.way(UP);
    let ends = run(proofs, |cx| PrismEnds::square(&made, along, cx))?;
    let turn = |b: &Brep| if nurbs { twin(b) } else { b.clone() };
    let (prism, bodies): (_, Vec<Brep>) = (turn(&made), bodies.iter().map(turn).collect());
    let bodies: Vec<&Brep> = bodies.iter().collect();
    let out = run(proofs, |cx| {
        prism_to_next(&prism, &ends, along, &bodies, mixed, cx)
    });
    for w in out.iter().flat_map(|n| &n.kept.report.warnings) {
        if matches!(w.kind, WarningKind::StartPartLeftOut { .. }) {
            assert_eq!(w.entity, Entity::Face(ends.start[0]));
        }
    }
    out
}

/// The start pieces named as left out: whether each lies inside, and its point.
fn left_out(n: &Next) -> Vec<(bool, Point3)> {
    n.kept
        .report
        .warnings
        .iter()
        .filter_map(|w| match (w.entity, w.kind) {
            (Entity::Face(_), WarningKind::StartPartLeftOut { inside, at }) => {
                let [x, y, z] = at.map(Mm::mm);
                Some((inside, Point3::new(x, y, z)))
            }
            _ => None,
        })
        .collect()
}

fn name_of(out: &Out) -> String {
    match out {
        Ok(n) => format!("kept {} {:?}", size(n.kept.body.body()), n.hit),
        Err(FeatureError::Op { cause, .. }) => cause.name().to_owned(),
        Err(e) => e.to_string(),
    }
}

/// What is wrong with `out` against `want`, if anything is.
fn wrong(p: &Place, out: &Out, want: Want, inside: bool, pieces: usize) -> Option<String> {
    let (n, v, hit) = match (out, want) {
        (Ok(n), Kept(v, hit)) => (n, v * fmath::powi(p.scale, 3), hit),
        (Err(FeatureError::Op { cause, .. }), No(name)) if cause.name() == name => return None,
        _ => return Some(name_of(out)),
    };
    let b = n.kept.body.body();
    let got = size(b);
    if (got - v).abs() > 1e-8 * v || n.hit != hit || n.inside != inside {
        return Some(format!("{} against {v}, inside {}", name_of(out), n.inside));
    }
    let found = run(Proofs::Prove, |cx| check(b, cx, Scope::Full)).unwrap();
    if !(found.list.is_empty() && found.undecided.is_empty()) {
        return Some(format!("not clean: {found:?}"));
    }
    let left = left_out(n);
    let on_start = |q: Point3| {
        let [x, y, z] = p.read(q);
        let across = -1e-6..=10.0 + 1e-6;
        z.abs() < 1e-6 && across.contains(&x) && across.contains(&y)
    };
    if left.len() != pieces || !left.iter().all(|&(i, q)| i != inside && on_start(q)) {
        return Some(format!("left out: {left:?}"));
    }
    None
}

fn table(places: &[(&str, Place)], modes: &[Proofs], nurbs: &[bool]) {
    let mut bad = Vec::new();
    for (place, p) in places {
        for c in cases(p) {
            for &proofs in modes {
                for &nurbs in nurbs {
                    let mut hold = |asked, want, inside, pieces| {
                        let out = column(p, asked, &c.bodies, proofs, nurbs);
                        if let Some(why) = wrong(p, &out, want, inside, pieces) {
                            let name = c.name;
                            bad.push(format!(
                                "{place} {name} {proofs:?} nurbs {nurbs} {asked:?}: {why}"
                            ));
                        }
                    };
                    hold(MixedStart::Refuse, No("mixed"), false, 0);
                    hold(MixedStart::KeepInside, c.inside, true, c.pieces[1]);
                    hold(MixedStart::KeepInAir, c.air, false, c.pieces[0]);
                }
            }
        }
    }
    assert!(bad.is_empty(), "{} wrong:\n{}", bad.len(), bad.join("\n"));
}

/// Each part kept alone has the volume of its lines from the start to where each first leaves or
/// meets a body; the part left out is named, a point on the boundary of each of its pieces.
#[test]
fn each_part_is_kept_by_request() {
    table(&[("home", home())], &MODES, &[false]);
}

/// The same turned and moved off the origin, and on NURBS twins.
#[test]
fn each_part_is_kept_away_from_home_and_on_nurbs() {
    table(&[("away", turned([31.7, -12.3, 8.9]))], &MODES, &[false]);
    table(&[("home", home())], &[Proofs::Prove], &[true]);
}

/// The same a hundredth and a thousand times the size, and 2 m off the origin.
#[test]
fn each_part_is_kept_at_any_size() {
    let places = [
        ("small", home().sized(0.01)),
        ("large", home().sized(1000.0)),
        ("far", turned([1500.0, -1200.0, 700.0])),
    ];
    table(&places, &[Proofs::Sample], &[false]);
}

/// A prism that starts wholly inside, or wholly in air, is kept as asked without a warning and
/// refused by name when the other part is asked for.
#[test]
fn a_start_on_one_side_alone() {
    let p = home();
    let lid = p.cuboid([-6.0, -6.0, 20.0], [16.0, 16.0, 22.0]);
    let around = p.cuboid([-6.0, -6.0, -5.0], [16.0, 16.0, 15.0]);
    // Standing on a body, the start face in its top.
    let base = p.cuboid([-6.0, -6.0, -5.0], [16.0, 16.0, 0.0]);
    // Standing on it with the start partly past its side: all of it is in air.
    let half_base = p.cuboid([-6.0, -6.0, -5.0], [6.0, 16.0, 0.0]);
    let (inside, air) = (MixedStart::KeepInside, MixedStart::KeepInAir);
    for proofs in MODES {
        for (name, bodies, has, not, v, hit) in [
            ("inside", vec![around.clone()], inside, air, 1500.0, 0),
            ("air", vec![lid.clone()], air, inside, 2000.0, 0),
            (
                "on a base",
                vec![base.clone(), lid.clone()],
                air,
                inside,
                2000.0,
                1,
            ),
            (
                "on half a base",
                vec![half_base.clone(), lid.clone()],
                air,
                inside,
                2000.0,
                1,
            ),
        ] {
            for asked in [MixedStart::Refuse, has] {
                let n = column(&p, asked, &bodies, proofs, false).unwrap();
                assert!((size(n.kept.body.body()) - v).abs() < 1e-8 * v, "{name}");
                assert_eq!(
                    (n.hit.clone(), n.inside),
                    (vec![hit], has == inside),
                    "{name}"
                );
                assert!(left_out(&n).is_empty(), "{name}");
            }
            let Err(FeatureError::Op { cause, .. }) = column(&p, not, &bodies, proofs, false)
            else {
                panic!("{name}: not refused");
            };
            let want = if not == inside {
                UpToCause::NoneInside
            } else {
                UpToCause::NoneInAir
            };
            assert_eq!(cause, want, "{name}");
            assert_eq!(cause.kind(), ErrorKind::Refused);
        }
    }
}

/// A body whose bottom face lies off the start face by some length, either way. Up to the resolution
/// the start lies in that face, and the part over it is inside; past it, a body that starts higher
/// leaves the whole start in air.
#[test]
fn a_start_next_to_the_bodys_face() {
    let p = home();
    for off in [1e-7, 1e-6, 5e-6, 9e-6, 1.1e-5, 2e-5, 1e-3] {
        for up in [off, -off] {
            let b = [p.cuboid([-4.0, -2.0, up], [6.0, 12.0, 15.0])];
            let in_air = up > 1e-5;
            let kept = if in_air {
                No("none_inside")
            } else {
                Kept(900.0, &[0])
            };
            let neither = if in_air { "partly_clear" } else { "mixed" };
            for proofs in MODES {
                let go = |asked| column(&p, asked, &b, proofs, false);
                let out = go(MixedStart::KeepInside);
                assert_eq!(wrong(&p, &out, kept, true, 1), None, "{up:e} {proofs:?}");
                assert_eq!(
                    name_of(&go(MixedStart::Refuse)),
                    neither,
                    "{up:e} {proofs:?}"
                );
                assert_eq!(name_of(&go(MixedStart::KeepInAir)), "partly_clear");
            }
        }
    }
}

/// A block over a strip of the start, or over all but a strip. A strip thinner than the resolution is
/// no part of its own; a wider one is a part, however thin.
#[test]
fn a_strip_on_one_side() {
    let p = home();
    let mut bad = Vec::new();
    for thin in [1e-7, 5e-6, 2e-5, 1e-4, 1e-2] {
        for proofs in MODES {
            let part = thin > 1e-5;
            // The strip inside, `x` from 0 to `thin`, up to 15.
            let b = [p.cuboid([-4.0, -2.0, -5.0], [thin, 12.0, 15.0])];
            let want = if part {
                Kept(150.0 * thin, &[0])
            } else {
                No("none_inside")
            };
            let out = column(&p, MixedStart::KeepInside, &b, proofs, false);
            let why = wrong(&p, &out, want, true, 1);
            bad.extend(why.map(|w| format!("inside {thin:e} {proofs:?}: {w}")));
            // The strip in air, beside a block through the lid at 20.
            let b = [
                p.cuboid([thin, -2.0, -5.0], [14.0, 12.0, 60.0]),
                p.cuboid([-6.0, -6.0, 20.0], [16.0, 16.0, 22.0]),
            ];
            let want = if part {
                Kept(200.0 * thin, &[0, 1])
            } else {
                No("none_in_air")
            };
            let out = column(&p, MixedStart::KeepInAir, &b, proofs, false);
            let why = wrong(&p, &out, want, false, 1);
            bad.extend(why.map(|w| format!("air {thin:e} {proofs:?}: {w}")));
        }
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}

/// `extrude_to_next` takes the same choice: a disc of radius 4 half over a block's edge, cut 15 deep
/// from the block's face.
#[test]
fn a_profile_over_an_edge() {
    let p = home();
    let b = p.cuboid([0.0, -10.0, -15.0], [20.0, 10.0, 0.0]);
    let circle = Segment::circle(Point2::new(0.0, 0.0), 4.0, Sense::Forward);
    let disc = Region::new(vec![circle], Vec::new(), Document::default().resolution()).unwrap();
    let down = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 0.0, -1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let go = |mixed| {
        let up_to = UpTo {
            profile: &disc,
            plane: down,
            reach: 100.0,
            mixed,
        };
        run(Proofs::Prove, |cx| extrude_to_next(&up_to, &[&b], cx))
    };
    let n = go(MixedStart::KeepInside).unwrap();
    let want = 8.0 * PI * 15.0;
    assert!((size(n.kept.body.body()) - want).abs() < 1e-8 * want);
    let [(false, at)] = left_out(&n)[..] else {
        panic!("{:?}", left_out(&n));
    };
    assert!(at.x < 1e-9 && fmath::hypot(at.x, at.y) < 4.0 + 1e-9 && at.z.abs() < 1e-9);
    assert_eq!(name_of(&go(MixedStart::Refuse)), "mixed");
    assert_eq!(name_of(&go(MixedStart::KeepInAir)), "partly_clear");
}

/// A wall 20 long and 2 thick that leans in its own plane, so that its start is oblique to its way,
/// drafted or not, over a block that holds the part of it past `p = 3` across the way and ends 25
/// along it. With `s` along the way the start is `s = p tan(lean)`, the wall `2 + 2 s tan(draft)`
/// thick, and what is kept its integral over `p` from 3 to `10 cos(lean)`, `s` up to 25.
#[test]
fn a_leaning_drafted_wall_partly_inside() {
    let place = home();
    let mut bad = Vec::new();
    for lean in [0.0_f64, 30.0, -30.0] {
        for draft in [0.0_f64, 2.0, -2.0] {
            let (sin, cos) = fmath::sin_cos(lean.to_radians());
            let (way, across) = ([sin, 0.0, cos], [cos, 0.0, -sin]);
            let spec = StraightWall {
                line: [place.at([-10.0, 0.0, 0.0]), place.at([10.0, 0.0, 0.0])],
                along: place.way(way),
                travel: 40.0,
                thickness: 2.0,
                draft: (draft != 0.0).then(|| WallDraft {
                    angle: draft.to_radians(),
                    pull: None,
                }),
            };
            let corner: [f64; 3] = core::array::from_fn(|i| {
                3.0 * across[i] - 20.0 * way[i] - if i == 1 { 30.0 } else { 0.0 }
            });
            // Its z along the way, its x across it.
            let f = Frame::new(place.at(corner), place.way(way), place.way(across)).unwrap();
            let size_of = [40.0, 60.0, 45.0].map(Length::from_mm);
            let b = block(&f, size_of, &Document::default()).unwrap().body;
            let t = fmath::tan(draft.to_radians());
            let slope = fmath::tan(lean.to_radians());
            // Under the integral a cubic in `p`: Simpson's rule is exact.
            let strip = |p: f64| {
                let s = p * slope;
                2.0 * (25.0 - s) + t * (25.0 * 25.0 - s * s)
            };
            let (a, z) = (3.0, 10.0 * cos);
            let want = (z - a) / 6.0 * (strip(a) + 4.0 * strip(0.5 * (a + z)) + strip(z));
            for proofs in MODES {
                let out = run(proofs, |cx| {
                    let wall = straight_wall(&spec, cx).unwrap();
                    let ends = wall.faces.prism_ends();
                    let keep = MixedStart::KeepInside;
                    prism_to_next(&wall.body, &ends, spec.along, &[&b], keep, cx)
                });
                let got = out.as_ref().map(|n| size(n.kept.body.body()));
                let named = out.as_ref().map(|n| left_out(n).len());
                if !matches!((&got, &named), (Ok(v), Ok(1)) if (v - want).abs() < 1e-8 * want) {
                    bad.push(format!(
                        "{lean} {draft} {proofs:?}: {} for {want}",
                        name_of(&out)
                    ));
                }
            }
        }
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}
