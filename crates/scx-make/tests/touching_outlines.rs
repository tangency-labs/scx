// Written for solidcorex. Apache-2.0.
//! Extrusions of outlines that touch part way along (PF10442): a plate with a slot and a hole that
//! meets its side, two holes side by side, a hole at the outline, a corner on a side, three holes at
//! one point, an outline that comes back to itself. The profile is `Region::drawn`'s, which puts a
//! vertex at each touch; the solid has one edge there with four walls about it, as one whose
//! outlines were drawn with that vertex (`pinched_prism_truth`), and one wall for each side of the
//! touch. Truths: the volume in closed form, where the edge stands, the full check, and the Boolean
//! that cuts the holes one after another, which opens the edge and records what it took.
//!
//! solidcore (pin 6589c047a1) builds the same volumes with the walls left whole and no edge at the
//! touch, which its own full check does not pass.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::{Span, extrude, extrude_drawn, extrude_drawn_arcs_joined};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_planar::{Drawn, PlanarError, Region, Segment};
use scx_surface::Surface;

const H: f64 = 6.0;

/// Where a case is drawn: its size, the point (0, 0) goes to, and how far it is turned.
#[derive(Clone, Copy, Debug)]
struct Place {
    scale: f64,
    to: [f64; 2],
    turn: f64,
}

const HOME: Place = Place {
    scale: 1.0,
    to: [0.0, 0.0],
    turn: 0.0,
};

impl Place {
    fn at(self, x: f64, y: f64) -> Point2 {
        let (s, c) = (fmath::sin(self.turn), fmath::cos(self.turn));
        Point2::new(
            self.to[0] + self.scale * (c * x - s * y),
            self.to[1] + self.scale * (s * x + c * y),
        )
    }

    fn poly(self, pts: &[[f64; 2]]) -> Vec<Segment> {
        let at = |i: usize| self.at(pts[i % pts.len()][0], pts[i % pts.len()][1]);
        (0..pts.len())
            .map(|i| Segment::line(at(i), at(i + 1)))
            .collect()
    }

    /// The circle about `c`, its seam at angle `seam`.
    fn circle(self, c: [f64; 2], r: f64, seam: f64) -> Vec<Segment> {
        let on = self.at(c[0] + r * fmath::cos(seam), c[1] + r * fmath::sin(seam));
        let whole =
            Segment::circle_seamed_at(self.at(c[0], c[1]), self.scale * r, on, Sense::Forward);
        vec![whole.unwrap()]
    }

    /// The slot along y = 20 from x = 24 to 46, 8 wide with round ends.
    fn slot(self) -> Vec<Segment> {
        let arc = |x: f64, y0: f64, y1: f64| {
            let (c, a, b) = (self.at(x, 20.0), self.at(x, y0), self.at(x, y1));
            Segment::arc(c, a, b, Sense::Forward)
        };
        vec![
            Segment::line(self.at(24.0, 16.0), self.at(46.0, 16.0)),
            arc(46.0, 16.0, 24.0),
            Segment::line(self.at(46.0, 24.0), self.at(24.0, 24.0)),
            arc(24.0, 24.0, 16.0),
        ]
    }

    fn plate(self) -> Vec<Segment> {
        self.poly(&[[0.0, 0.0], [80.0, 0.0], [80.0, 50.0], [0.0, 50.0]])
    }
}

/// An outline and its holes, the area they bound, where they touch, and the walls the solid has.
struct Case {
    name: &'static str,
    loops: Vec<Vec<Segment>>,
    area: f64,
    touch: [f64; 2],
    walls: usize,
}

/// The cases drawn at `at`, the circles' seams at `seam`.
fn cases(at: Place, seam: f64) -> Vec<Case> {
    let slot = 22.0 * 8.0 + 16.0 * PI;
    let case = |name, holes: Vec<Vec<Segment>>, cut: f64, touch, walls| Case {
        name,
        loops: core::iter::once(at.plate()).chain(holes).collect(),
        area: 4000.0 - cut,
        touch,
        walls,
    };
    let (s, c) = (fmath::sin(0.7), fmath::cos(0.7));
    let tip = |x: f64, y: f64, to: [[f64; 2]; 2]| at.poly(&[[x, y], to[0], to[1]]);
    vec![
        case(
            "a circle on a slot's side",
            vec![at.slot(), at.circle([33.0, 29.0], 5.0, seam)],
            slot + 25.0 * PI,
            [33.0, 24.0],
            10,
        ),
        case(
            "two circles",
            vec![
                at.circle([20.0, 20.0], 6.0, seam),
                at.circle([20.0 + 11.0 * c, 20.0 + 11.0 * s], 5.0, -seam),
            ],
            61.0 * PI,
            [20.0 + 6.0 * c, 20.0 + 6.0 * s],
            6,
        ),
        case(
            "a circle at the outline",
            vec![at.circle([7.0, 21.0], 7.0, seam)],
            49.0 * PI,
            [0.0, 21.0],
            6,
        ),
        case(
            "a corner on a slot's side",
            vec![at.slot(), tip(33.0, 24.0, [[38.0, 38.0], [28.0, 38.0]])],
            slot + 70.0,
            [33.0, 24.0],
            12,
        ),
        case(
            "a corner on a circle",
            vec![
                at.circle([30.0, 20.0], 6.0, seam),
                tip(30.0, 26.0, [[34.0, 38.0], [26.0, 38.0]]),
            ],
            36.0 * PI + 48.0,
            [30.0, 26.0],
            8,
        ),
        case(
            "three holes at one point",
            vec![
                at.circle([24.0, 20.0], 6.0, seam),
                tip(30.0, 20.0, [[40.0, 22.0], [40.0, 30.0]]),
                tip(30.0, 20.0, [[40.0, 10.0], [40.0, 18.0]]),
            ],
            36.0 * PI + 80.0,
            [30.0, 20.0],
            11,
        ),
        Case {
            name: "an outline that shuts a hole off",
            loops: vec![at.poly(&[
                [0.0, 0.0],
                [80.0, 0.0],
                [80.0, 50.0],
                [50.0, 50.0],
                [50.0, 10.0],
                [20.0, 10.0],
                [20.0, 30.0],
                [50.0, 38.0],
                [20.0, 50.0],
                [0.0, 50.0],
            ])],
            area: 3100.0,
            touch: [50.0, 38.0],
            walls: 11,
        },
    ]
}

fn with_cx<R>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn volume(b: &Brep) -> f64 {
    let spec = MassSpec::new(RelAccuracy::new(1e-11).unwrap());
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    let got = mass(b, &spec, &mut scratch, &mut budget, &Stop::new());
    got.unwrap().volume
}

/// `drawn` extruded, the arcs of one circle `joined` or as given: a solid the full check passes, each
/// wall a plane or a cylinder.
fn made(drawn: &Drawn, span: Span, joined: bool, what: &str, cx: &mut Cx<'_>) -> Brep {
    let made = if joined {
        extrude_drawn_arcs_joined(drawn, &Frame::WORLD, span, cx)
    } else {
        extrude_drawn(drawn, &Frame::WORLD, span, cx)
    };
    let body = made.unwrap_or_else(|e| panic!("{what}: {e}")).body;
    let check = scx_check::check(&body, cx, Scope::Full).unwrap();
    assert!(
        check.list.is_empty() && check.undecided.is_empty() && check.class == Class::Solid,
        "{what}: {check:?}"
    );
    let flat_or_round = |s: &Surface| matches!(s, Surface::Plane(_) | Surface::Cylinder(_));
    let walls = body.faces().all(|f| flat_or_round(f.surface()));
    assert!(walls, "{what}: a wall of another kind");
    body
}

/// The case extruded: one solid the full check passes, of the volume in closed form, with its walls,
/// its two caps, and one edge of more than two fins, at the touch.
fn holds(case: &Case, at: Place, proofs: Proofs) {
    let what = format!("{} {at:?} {proofs:?}", case.name);
    let (outer, holes) = (case.loops[0].clone(), case.loops[1..].to_vec());
    let res = Document::default().resolution();
    let drawn = Region::drawn(outer, holes, res).unwrap_or_else(|e| panic!("{what}: {e}"));
    let h = H * at.scale;
    let span = Span::new(Length::ZERO, Length::from_mm(h));
    for joined in [false, true] {
        let body = with_cx(proofs, |cx| made(&drawn, span, joined, &what, cx));
        let truth = case.area * at.scale * at.scale * h;
        let v = volume(&body);
        assert!((v / truth - 1.0).abs() < 1e-9, "{what}: {v}, not {truth}");
        assert_eq!(body.faces().len(), case.walls + 2, "{what}");
        let mut many = body.edges().filter(|e| e.fins().len() > 2);
        let (edge, none) = (many.next().unwrap(), many.next());
        assert!(none.is_none(), "{what}");
        let on = at.at(case.touch[0], case.touch[1]);
        for v in edge.ends() {
            let p = body.vertex(v).unwrap().point();
            let off = Point2::new(p.x, p.y).distance(on);
            assert!(off < 1e-9 * at.scale.max(1.0), "{what}: {off} off");
        }
    }
}

#[test]
fn outlines_that_touch_extrude_to_one_solid() {
    for seam in [0.0, 0.6131, PI / 2.0, PI] {
        for case in cases(HOME, seam) {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                holds(&case, HOME, proofs);
            }
        }
    }
}

/// Small, large, far out and turned. A touch whose numbers cannot be written as near as their gap is
/// read is refused.
#[test]
fn outlines_that_touch_extrude_wherever_they_are_drawn() {
    let places = [
        Place {
            scale: 0.01,
            ..HOME
        },
        Place {
            scale: 1000.0,
            ..HOME
        },
        Place {
            to: [1e5, -1e5],
            ..HOME
        },
        Place {
            turn: 0.6131,
            ..HOME
        },
        Place {
            scale: 2.5,
            to: [130.0, 17.0],
            turn: 2.1,
        },
    ];
    let res = Document::default().resolution();
    let mut refused = Vec::new();
    for at in places {
        for case in cases(at, 0.6131) {
            let (outer, holes) = (case.loops[0].clone(), case.loops[1..].to_vec());
            if let Err(e) = Region::drawn(outer, holes, res) {
                assert!(matches!(e, PlanarError::Touching { .. }), "{e:?}");
                refused.push((at.to, case.name));
                continue;
            }
            holds(&case, at, Proofs::Prove);
        }
    }
    // the second centre is no whole number: written that far out, it leaves a gap of its own
    assert_eq!(refused, [([1e5, -1e5], "two circles")]);
}

/// The holes cut one after another out of the plate: the same volume within what the Boolean records
/// that it took off. Where one side of the touch is flat it opens the edge into one for each side; two
/// circles it leaves on the one edge.
#[test]
fn the_holes_cut_one_by_one_leave_the_same_solid() {
    let doc = Document::default();
    let prism = |l: &Vec<Segment>, past: f64| {
        let region = Region::new(l.clone(), Vec::new(), doc.resolution()).unwrap();
        let span = Span::new(Length::from_mm(-past), Length::from_mm(H + past));
        let made = extrude(&region, &Frame::WORLD, span, &mut PlainCx::new().cx(&doc));
        made.unwrap().body
    };
    for case in cases(HOME, 0.6131).iter().take(3) {
        let mut cut = prism(&case.loops[0], 0.0);
        for hole in &case.loops[1..] {
            let tool = prism(hole, 1.0);
            let mut plain = PlainCx::new();
            let done = boolean(&cut, &tool, BooleanOp::Subtract, &mut plain.cx(&doc));
            cut = done.unwrap().body;
        }
        let taken: f64 = cut.removed().iter().map(|r| r.bound).sum();
        let (v, truth) = (volume(&cut), case.area * H);
        assert!((v - truth).abs() <= taken + 1e-9 * truth, "{}", case.name);
        let many = cut.edges().filter(|e| e.fins().len() > 2).count();
        let opened = usize::from(!cut.removed().is_empty());
        assert_eq!(many + opened, 1, "{}", case.name);
        assert_eq!(many == 1, case.name == "two circles", "{}", case.name);
    }
}

/// Two circles, the touch the start of neither: wherever each starts and whichever is given first,
/// the edge stands at the one point, the region's area by the height is the solid's volume, and both
/// are the closed form's. With a gap or an overlap under the resolution there is no region to extrude.
#[test]
fn seams_and_order_leave_the_solid_as_it_is() {
    let res = Document::default().resolution();
    let truth = 4000.0 - 104.0 * PI;
    let holes = |gap: f64, a: f64, b: f64| {
        let small = HOME.circle([36.0 + gap, 20.0], 2.0, a);
        let large = HOME.circle([24.0, 20.0], 10.0, b);
        [vec![small.clone(), large.clone()], vec![large, small]]
    };
    for (a, b) in [(0.4, 0.0), (0.4, PI), (PI, 0.0), (0.0, PI), (2.0, -1.0)] {
        for holes in holes(0.0, a, b) {
            let drawn = Region::drawn(HOME.plate(), holes, res).unwrap();
            let area = drawn.region().area();
            assert!((area - truth).abs() < 1e-11, "seams {a} {b}: {area}");
            let span = Span::new(Length::ZERO, Length::from_mm(H));
            for joined in [false, true] {
                let what = format!("seams {a} {b}");
                let body = with_cx(Proofs::Prove, |cx| made(&drawn, span, joined, &what, cx));
                let v = volume(&body);
                assert!((v - area * H).abs() < 1e-8, "{what}: {v}, area {area}");
                assert_eq!(body.faces().len(), 8, "{what}");
                let edge = body.edges().find(|e| e.fins().len() > 2).unwrap();
                for v in edge.ends() {
                    let p = body.vertex(v).unwrap().point();
                    assert_eq!((p.x, p.y), (34.0, 20.0), "{what}");
                }
            }
        }
        for gap in [1e-9, -1e-9, 5e-6, -5e-6] {
            for holes in holes(gap, a, b) {
                let got = Region::drawn(HOME.plate(), holes, res);
                // an overlap can be proved to cross
                let crosses = matches!(got, Err(PlanarError::Crossing { .. })) && gap < 0.0;
                let touches = matches!(got, Err(PlanarError::Touching { .. }));
                assert!(crosses || touches, "gap {gap}: {got:?}");
            }
        }
    }
}

/// The two circles far from the origin: the exact touch builds, area by height the volume as nearly
/// as numbers of that size give it; a gap across the shift is no touch, whichever hole is first.
#[test]
fn a_shifted_drawing_closes_no_gap() {
    let res = Document::default().resolution();
    let truth = 4000.0 - 104.0 * PI;
    let rows = [
        (0.0, 0.0, true),
        (0.0, 1e-7, false),
        (1e6, 0.0, true),
        (1e6, 1e-9, false),
        (1e8, 0.0, true),
        (1e8, 1e-7, false),
        (1e8, 1e-6, false),
    ];
    for (up, gap, builds) in rows {
        let at = Place {
            to: [0.0, up],
            ..HOME
        };
        let small = at.circle([36.0 + gap, 20.0], 2.0, 0.0);
        let large = at.circle([24.0, 20.0], 10.0, 0.0);
        for holes in [vec![small.clone(), large.clone()], vec![large, small]] {
            let what = format!("up {up} gap {gap}");
            let got = Region::drawn(at.plate(), holes, res);
            if !builds {
                let refused = matches!(got, Err(PlanarError::Touching { .. }));
                assert!(refused, "{what}: {got:?}");
                continue;
            }
            let drawn = got.unwrap();
            let area = drawn.region().area();
            assert!((area - truth).abs() < 1e-9, "{what}: {area}");
            let span = Span::new(Length::ZERO, Length::from_mm(H));
            let body = with_cx(Proofs::Prove, |cx| made(&drawn, span, false, &what, cx));
            let off = volume(&body) - area * H;
            assert!(off.abs() < 1e-8 + 1e-14 * up, "{what}: {off}");
        }
    }
}

/// Three round holes in a row or round a corner, each touching the next, of whole circles and of
/// halves with their joints at the touch, a hair and a degree beside it: two edges with four walls
/// about them, the volume by hand, and nothing the full check has to say.
#[test]
fn three_holes_in_a_row_extrude() {
    let area = 1200.0 - 48.0 * PI;
    let row = [[12.0, 15.0], [20.0, 15.0], [28.0, 15.0]];
    let corner = [[20.0, 23.0], [20.0, 15.0], [28.0, 15.0]];
    let halves = |c: [f64; 2], a: f64| {
        let on = |a: f64| HOME.at(c[0] + 4.0 * fmath::cos(a), c[1] + 4.0 * fmath::sin(a));
        let (o, a, b) = (HOME.at(c[0], c[1]), on(a), on(a + PI));
        vec![
            Segment::arc(o, a, b, Sense::Forward),
            Segment::arc(o, b, a, Sense::Forward),
        ]
    };
    for centres in [row, corner] {
        for (a, whole) in [
            (0.0, true),
            (0.6131, true),
            (0.0, false),
            (2e-3, false),
            (1.0, false),
        ] {
            let hole = |c| {
                if whole {
                    HOME.circle(c, 4.0, a)
                } else {
                    halves(c, a)
                }
            };
            let outline = HOME.poly(&[[0.0, 0.0], [40.0, 0.0], [40.0, 30.0], [0.0, 30.0]]);
            let what = format!("{centres:?} from {a}, whole {whole}");
            for proofs in [Proofs::Prove, Proofs::Sample] {
                with_cx(proofs, |cx| {
                    let holes = centres.map(hole).into();
                    let drawn = Region::drawn(outline.clone(), holes, cx.doc.resolution()).unwrap();
                    let span = Span::new(Length::from_mm(0.0), Length::from_mm(5.0));
                    let body = made(&drawn, span, true, &what, cx);
                    let off = volume(&body) - 5.0 * area;
                    assert!(off.abs() < 1e-8, "{what}: {off}");
                    let four = body.edges().filter(|e| e.fins().len() == 4).count();
                    assert_eq!(four, 2, "{what}");
                });
            }
        }
    }
}
