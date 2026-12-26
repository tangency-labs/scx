// Written for solidcorex. Apache-2.0.
//! The rim of a round-topped slot whose legs run almost along the smooth edges where the
//! front plane passes into the block's rounded upright corners: a flat strip narrower than
//! the blend is left beside each leg. The legs' rails lie on the corner rounds all along, and
//! the rails of the arcs above cross the smooth edges on their way to them.
//!
//! The block is `|x| <= 30`, `0 <= y <= 30`, `0 <= z <= 40`, its corners at `y = 0` rounded
//! [`CORNER`], so the plane `y = 0` ends at `|x| = 20`. The slot runs through it along y, its
//! ceiling at `z = 25` rounded [`ARCH`] into its walls.
//!
//! Truth, in the plane square to the rim at each of its points: a chamfer's feet stand their
//! distances from that point along the slot's wall and along the front, over the plane and, past
//! its end, on round the corner; a round's ball touches both. The body loses what lies between
//! the feet, the front and the slot, integrated over the front view.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Chamfer, InsertError, Size, blend};
use scx_bodyq::nurbs_twin_of;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, Face, FaceId};
use scx_check::{Class, Scope};
use scx_make::{Span, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment, Sense};
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::relations;

/// The radius of the block's upright rounds, and the `x` the front plane ends at.
const CORNER: f64 = 10.0;
const FLAT: f64 = 20.0;
/// The slot's rounds, its ceiling, and the height their centres are at.
const ARCH: f64 = 6.0;
const CEILING: f64 = 25.0;
const SPRING: f64 = CEILING - ARCH;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn prism(outer: Vec<Segment>, at: &Frame, [from, to]: [f64; 2]) -> Brep {
    with_cx(|cx| {
        let region = Region::new(outer, Vec::new(), cx.doc.resolution()).unwrap();
        extrude(&region, at, Span::new(mm(from), mm(to)), cx)
            .unwrap()
            .body
    })
}

/// The section at the rim's point `(x, z)`, whose normal `(nx, nz)` runs into the solid: the
/// ball's centre and the feet on the slot's wall and the front, for a round of radius `front`
/// (`round`), or the chamfer's feet at the distances `front` and `wall`, with no centre used.
fn feet(
    [x, z]: [f64; 2],
    [nx, nz]: [f64; 2],
    [front, wall]: [f64; 2],
    round: bool,
) -> [[f64; 3]; 3] {
    let (px, pz) = (x + front * nx, z + front * nz);
    let past = px > FLAT;
    if round {
        let run = px - FLAT;
        let rise = (fmath::powi(CORNER - wall, 2) - run * run).sqrt();
        let grow = CORNER / (CORNER - wall);
        let (y, foot) = if past {
            (CORNER - rise, [FLAT + run * grow, CORNER - rise * grow, pz])
        } else {
            (wall, [px, 0.0, pz])
        };
        return [[px, y, pz], [x, y, z], foot];
    }
    if !past {
        return [[0.0; 3], [x, wall, z], [px, 0.0, pz]];
    }
    // the angle round the corner where the section, an ellipse's arc there, has run the rest
    let rest = front - (FLAT - x) / nx;
    let stretch = |t: f64| CORNER * fmath::hypot(fmath::cos(t) / nx, fmath::sin(t));
    let run = |t: f64| gauss(&stretch, [0.0, t], 4);
    let mut turn = rest / CORNER;
    for _ in 0..8 {
        turn -= (run(turn) - rest) / stretch(turn);
    }
    let a = (FLAT + CORNER * fmath::sin(turn) - x) / nx;
    let y = CORNER * (1.0 - fmath::cos(turn));
    [[0.0; 3], [x, wall, z], [x + a * nx, y, z + a * nz]]
}

/// Three-point Gauss on `n` equal panels, which never reads an end.
fn gauss(g: &dyn Fn(f64) -> f64, [lo, hi]: [f64; 2], n: u32) -> f64 {
    let h = (hi - lo) / f64::from(n);
    let q = 0.15_f64.sqrt();
    (0..n)
        .flat_map(|i| {
            let m = f64::from(i) + 0.5;
            [(m - q, 5.0), (m, 8.0), (m + q, 5.0)]
        })
        .map(|(x, k)| k * h / 18.0 * g(lo + x * h))
        .sum()
}

/// The slot's walls: `x = +-(foot + z tan(lean))`.
#[derive(Clone, Copy)]
struct Walls {
    foot: f64,
    lean: f64,
}

impl Walls {
    /// The right arc's centre `(x, z)`, and its tangent point on the wall.
    fn arch(self) -> [[f64; 2]; 2] {
        let (s, c) = (fmath::sin(self.lean), fmath::cos(self.lean));
        let z = SPRING - ARCH * s;
        let x = self.foot + z * s / c;
        [[x - ARCH * c, SPRING], [x, z]]
    }

    fn block(self) -> Brep {
        let p = Point2::new;
        let block = prism(
            vec![
                Segment::line(p(-FLAT, 0.0), p(FLAT, 0.0)),
                Segment::arc(
                    p(FLAT, CORNER),
                    p(FLAT, 0.0),
                    p(30.0, CORNER),
                    Sense::Forward,
                ),
                Segment::line(p(30.0, CORNER), p(30.0, 30.0)),
                Segment::line(p(30.0, 30.0), p(-30.0, 30.0)),
                Segment::line(p(-30.0, 30.0), p(-30.0, CORNER)),
                Segment::arc(
                    p(-FLAT, CORNER),
                    p(-30.0, CORNER),
                    p(-FLAT, 0.0),
                    Sense::Forward,
                ),
            ],
            &Frame::WORLD,
            [0.0, 40.0],
        );
        // the slot's outline in (z, x), swept along y
        let ([cx, _], [tx, tz]) = (self.arch()[0], self.arch()[1]);
        let below = self.foot - 5.0 * fmath::tan(self.lean);
        let slot = prism(
            vec![
                Segment::line(p(-5.0, -below), p(tz, -tx)),
                Segment::arc(p(SPRING, -cx), p(tz, -tx), p(CEILING, -cx), Sense::Forward),
                Segment::line(p(CEILING, -cx), p(CEILING, cx)),
                Segment::arc(p(SPRING, cx), p(CEILING, cx), p(tz, tx), Sense::Forward),
                Segment::line(p(tz, tx), p(-5.0, below)),
                Segment::line(p(-5.0, below), p(-5.0, -below)),
            ],
            &Frame::new(Point3::ORIGIN, Vec3::Y, Vec3::Z).unwrap(),
            [-5.0, 35.0],
        );
        with_cx(|cx| {
            boolean(&block, &slot, BooleanOp::Subtract, cx)
                .unwrap()
                .body
        })
    }

    /// The volume a blend of `sizes` ([`feet`]) takes off the rim, its section the ball's arc
    /// between the feet, or their chord.
    fn taken(self, sizes: [f64; 2], round: bool) -> f64 {
        let ([cx, cz], [tx, tz]) = (self.arch()[0], self.arch()[1]);
        let (sin, cos) = (fmath::sin(self.lean), fmath::cos(self.lean));
        // the point at share `s` from the wall's foot to the front's
        let section = |q: [f64; 2], n: [f64; 2], s: f64| -> [f64; 3] {
            let [p, a, b] = feet(q, n, sizes, round);
            if !round {
                return [0, 1, 2].map(|i| a[i] + s * (b[i] - a[i]));
            }
            let (u, v) = (
                [0, 1, 2].map(|i| a[i] - p[i]),
                [0, 1, 2].map(|i| b[i] - p[i]),
            );
            let dot = u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
            let t = fmath::acos(dot / (sizes[0] * sizes[1]));
            let (ku, kv) = (
                fmath::sin((1.0 - s) * t) / fmath::sin(t),
                fmath::sin(s * t) / fmath::sin(t),
            );
            [0, 1, 2].map(|i| p[i] + ku * u[i] + kv * v[i])
        };
        let front = |x: f64| {
            if x <= FLAT {
                0.0
            } else {
                CORNER - (CORNER * CORNER - fmath::powi(x - FLAT, 2)).sqrt()
            }
        };
        let leg = |t: f64, s: f64| section([tx - (tz - t) * sin / cos, t], [cos, -sin], s);
        let arc = |t: f64, s: f64| {
            let (n, m) = (fmath::cos(t), fmath::sin(t));
            section([cx + ARCH * n, cz + ARCH * m], [n, m], s)
        };
        let top = |t: f64, s: f64| section([t, CEILING], [0.0, 1.0], s);
        // the depth behind the front over the front view
        let over = |at: &dyn Fn(f64, f64) -> [f64; 3], s: f64, span: [f64; 2]| -> f64 {
            const H: f64 = 1.0e-5;
            let slope = |a: [f64; 3], b: [f64; 3]| [0, 2].map(|i| (a[i] - b[i]) / (2.0 * H));
            let slice = |t: f64| {
                let [x, y, _] = at(t, s);
                let (dt, ds) = (
                    slope(at(t + H, s), at(t - H, s)),
                    slope(at(t, s + H), at(t, s - H)),
                );
                (dt[0] * ds[1] - dt[1] * ds[0]).abs() * (y - front(x))
            };
            gauss(&slice, span, 60)
        };
        // where the arc's section passes onto the corner round
        let pass = fmath::acos((FLAT - cx) / (ARCH + sizes[0]));
        let half = |s: f64| {
            // the leg's sections cut by the bottom `z = 0`
            let (mut a, mut b) = (-10.0, tz);
            for _ in 0..80 {
                let m = 0.5 * (a + b);
                if leg(m, s)[2] < 0.0 {
                    a = m;
                } else {
                    b = m;
                }
            }
            over(&leg, s, [a, tz])
                + over(&arc, s, [-self.lean, pass])
                + over(&arc, s, [pass, core::f64::consts::FRAC_PI_2])
                + over(&top, s, [0.0, cx])
        };
        2.0 * gauss(&half, [0.0, 1.0], 30)
    }
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The least distance from `p` to a point of `e`, sampled.
fn far(e: &scx_brep::Edge<'_>, p: Point3) -> f64 {
    match e.shape() {
        EdgeShape::Curve { curve, interval } => (0..=4096)
            .map(|i| interval.min() + interval.length() * f64::from(i) / 4096.0)
            .map(|t| (curve.point(t) - p).length())
            .fold(f64::INFINITY, f64::min),
        EdgeShape::Collapsed => f64::INFINITY,
    }
}

fn edge_near(b: &Brep, p: Point3) -> EdgeId {
    b.edges()
        .min_by(|a, c| far(a, p).total_cmp(&far(c, p)))
        .unwrap()
        .id()
}

/// The slot's front rim, and the front plane.
fn rim(b: &Brep, walls: Walls) -> (Vec<EdgeId>, FaceId) {
    let [[cx, cz], _] = walls.arch();
    let slant = ARCH * core::f64::consts::FRAC_1_SQRT_2;
    let half = walls.foot + 8.0 * fmath::tan(walls.lean);
    let edges = [
        (-half, 8.0),
        (-cx - slant, cz + slant),
        (0.0, CEILING),
        (cx + slant, cz + slant),
        (half, 8.0),
    ]
    .map(|(x, z)| edge_near(b, Point3::new(x, 0.0, z)))
    .to_vec();
    let front = b
        .edge(edges[2])
        .unwrap()
        .fins()
        .map(|f| f.face)
        .find(|f| match b.face(*f).unwrap().surface() {
            Surface::Plane(p) => {
                let n: Vec3 = p.frame().z().into();
                n.y.abs() > 0.5
            }
            _ => false,
        })
        .unwrap();
    (edges, front)
}

fn blended(b: &Brep, edges: &[EdgeId], size: Size, section: Section) -> Result<Brep, InsertError> {
    let ask = BlendAsk {
        edges: edges.to_vec(),
        size,
        section,
    };
    with_cx(|cx| blend(b, &[ask], cx).map(|d| d.done.body))
}

/// Blends the rim and checks the body, the volume it lost and the legs' feet a fifth and three
/// fifths of the way up, on both sides.
fn check(walls: Walls, size: impl Fn(FaceId) -> Size, sizes: [f64; 2], round: bool) {
    let b = walls.block();
    let (edges, front) = rim(&b, walls);
    let case = format!("foot {} lean {} {sizes:?}", walls.foot, walls.lean);
    let section = if round {
        Section::Circle
    } else {
        Section::Chord
    };
    let a = blended(&b, &edges, size(front), section).unwrap_or_else(|e| panic!("{case}: {e:?}"));
    let report = with_cx(|cx| scx_check::check(&a, cx, Scope::Import).unwrap());
    assert_eq!(report.class, Class::Solid, "{case}: {report:?}");
    // a face per link of the rim, and one where each arc rolls on over its smooth edge
    assert_eq!(a.faces().count(), b.faces().count() + 5 + 2, "{case}");
    let (sin, cos) = (fmath::sin(walls.lean), fmath::cos(walls.lean));
    for z in [4.0, 12.0] {
        let x = walls.foot + z * sin / cos;
        let [_, wall, on_front] = feet([x, z], [cos, -sin], sizes, round);
        for side in [-1.0, 1.0] {
            for [x, y, z] in [wall, on_front] {
                let foot = Point3::new(side * x, y, z);
                let e = edge_near(&a, foot);
                let off = far(&a.edge(e).unwrap(), foot);
                assert!(off < 6e-3, "{case}: no rail through {foot:?}: {off}");
            }
        }
    }
    let (got, want) = (vol(&b) - vol(&a), walls.taken(sizes, round));
    // a held chamfer's rails are fitted beside the arcs, within 2e-6 of their distances
    let within = if round { 1e-6 } else { 1e-6 * want };
    assert!(
        (got - want).abs() < within,
        "{case}: took off {got}, expected {want}"
    );
}

/// The strip 0.2 wide all the way up, and narrowing up the leg either way.
const WALLS: [Walls; 3] = [
    Walls {
        foot: 19.8,
        lean: 0.0,
    },
    Walls {
        foot: 19.7,
        lean: 0.01,
    },
    Walls {
        foot: 19.9,
        lean: -0.005,
    },
];

#[test]
fn a_slots_rim_beside_rounded_corners_is_chamfered_equally() {
    for walls in WALLS {
        check(
            walls,
            |_| Size::Chamfer(Chamfer::Equal(mm(0.5))),
            [0.5; 2],
            false,
        );
    }
}

/// The longer distance along the front, then along the slot's wall.
#[test]
fn a_slots_rim_beside_rounded_corners_is_chamfered_at_two_distances() {
    for walls in WALLS {
        for [front, wall] in [[2.0, 0.5], [0.5, 2.0]] {
            check(
                walls,
                |along| {
                    Size::Chamfer(Chamfer::Distances {
                        first: mm(front),
                        second: mm(wall),
                        along,
                    })
                },
                [front, wall],
                false,
            );
        }
    }
}

#[test]
fn a_slots_rim_beside_rounded_corners_is_rounded() {
    for walls in WALLS {
        check(walls, |_| Size::Radius(mm(0.5)), [0.5; 2], true);
    }
}

/// The same rim with every face on its net and the part turned: rounded wider than the plane
/// beside it is, sampled, and chamfered, proved.
#[test]
fn a_slots_rim_beside_rounded_corners_is_blended_on_nets_and_turned() {
    let walls = WALLS[0];
    let flat = walls.block();
    let faces: Vec<FaceId> = flat.faces().map(Face::id).collect();
    let net = nurbs_twin_of(&flat, &faces).unwrap().body;
    let b = relations::moved(&net, &relations::turned()).unwrap();
    // the twin and the move keep every id
    let (edges, _) = rim(&flat, walls);
    let round = (Size::Radius(mm(2.0)), Section::Circle, 2.0, Proofs::Sample);
    let chamfer = Size::Chamfer(Chamfer::Equal(mm(0.5)));
    for (size, section, d, proofs) in [round, (chamfer, Section::Chord, 0.5, Proofs::Prove)] {
        let want = walls.taken([d; 2], section == Section::Circle);
        let ask = BlendAsk {
            edges: edges.clone(),
            size,
            section,
        };
        let doc = Document::default();
        let settings = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let a = blend(&b, &[ask], &mut cx).unwrap().done.body;
        let report = with_cx(|cx| scx_check::check(&a, cx, Scope::Import).unwrap());
        assert_eq!(report.class, Class::Solid, "{d}: {report:?}");
        let got = vol(&b) - vol(&a);
        assert!(
            (got - want).abs() < 1e-6 * want,
            "{d}: took off {got}, expected {want}"
        );
    }
}
