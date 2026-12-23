// Written for solidcorex. Apache-2.0.
//! A round in the corner between two wings, one's underside level and the other's an arc, both
//! leaving the corner's lower vertex (row `PF6777`): the round ends on the arc's surface, however
//! the undersides' outline is split, and leaves no stub of the sharp corner.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_blend::{
    BlendAsk, CornerEvent, EndKind, GeomError, InsertError, Overflow, SetbackWhy, Size, blend,
};
use scx_boolean::{BooleanOp, Imprint, boolean, imprint};
use scx_brep::op::{Cx, Mm, NoTrace, Proofs, Removal, Scratch, Settings, Warning, WarningKind};
use scx_brep::{Brep, Document, EdgeId, Entity, VertexId};
use scx_check::{Class, Contacts, Scope};
use scx_num::budget::Stop;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

use crate::sc::{mm, vol};

const X: Vec3 = Vec3::new(1.0, 0.0, 0.0);
const Y: Vec3 = Vec3::new(0.0, 1.0, 0.0);
const Z: Vec3 = Vec3::new(0.0, 0.0, 1.0);
/// The undersides' radius.
const BIG: f64 = 20.0;
/// The round's radius.
const R: f64 = 3.0;

/// A wing's underside from the corner's lower vertex out, leaving it by the angle in degrees
/// below the horizontal.
#[derive(Debug, Clone, Copy)]
enum Under {
    Flat,
    /// A plane.
    Slant(f64),
    /// Level for 2, then a plane falling by the angle in degrees: a side edge shorter than the
    /// round's radius.
    Step(f64),
    /// An arc that curves up: the wing's material inside its circle.
    Belly(f64),
    /// An arc that curves down: the material outside.
    Arch(f64),
    /// Level at the vertex on an arc that curves up, for 2, then a plane rising by the angle in
    /// degrees.
    Bent(f64),
    /// The same arc, then two planes, each from how far out and rising by how many degrees.
    Broken([(f64, f64); 2]),
    /// The same arc for so long, then a step up by so much (down where negative) and level on.
    Drop(f64, f64),
}

impl Under {
    /// An arc level at the vertex for `at`, then one plane rising by `d` degrees.
    fn broken(at: f64, d: f64) -> Self {
        Self::Broken([(at, d), (10.0, d)])
    }

    /// The underside's height, `t` out from the vertex.
    fn height(self, t: f64) -> f64 {
        let part = |d: f64| {
            let a = d.to_radians();
            (BIG * fmath::sin(a), BIG * fmath::cos(a))
        };
        match self {
            Self::Flat => 0.0,
            Self::Drop(a, h) => Self::Belly(0.0).height(t.min(a)) + if t > a { h } else { 0.0 },
            Self::Slant(d) => -t * fmath::tan(d.to_radians()),
            Self::Step(d) => -(t - 2.0).max(0.0) * fmath::tan(d.to_radians()),
            Self::Bent(d) => Self::broken(2.0, d).height(t),
            Self::Broken([(a, d), (b, e)]) => {
                Self::Belly(0.0).height(t.min(a))
                    + (t.min(b) - a).max(0.0) * fmath::tan(d.to_radians())
                    + (t - b).max(0.0) * fmath::tan(e.to_radians())
            }
            Self::Belly(d) => {
                let (s, c) = part(d);
                c - (BIG * BIG - (t - s) * (t - s)).sqrt()
            }
            Self::Arch(d) => {
                let (s, c) = part(d);
                (BIG * BIG - (t + s) * (t + s)).sqrt() - c
            }
        }
    }

    /// The wing's side view from 5 to 15 out and up to 10, extruded `len` deep from `frame`.
    fn wing(self, frame: &Frame, len: f64) -> Brep {
        let p = |t: f64, z: f64| Point2::new(5.0 + t, z);
        let (v, w) = (p(0.0, 0.0), p(10.0, self.height(10.0)));
        let below = match self {
            Self::Flat | Self::Slant(_) => vec![Segment::line(v, w)],
            Self::Step(_) => vec![Segment::line(v, p(2.0, 0.0)), Segment::line(p(2.0, 0.0), w)],
            Self::Bent(d) => return Self::broken(2.0, d).wing(frame, len),
            Self::Broken([(a, _), (b, _)]) => {
                let k = p(a, self.height(a));
                let mut below = vec![Segment::arc(p(0.0, BIG), v, k, Sense::Forward)];
                if b < 10.0 {
                    let m = p(b, self.height(b));
                    below.extend([Segment::line(k, m), Segment::line(m, w)]);
                } else {
                    below.push(Segment::line(k, w));
                }
                below
            }
            Self::Drop(a, h) => {
                let k = p(a, self.height(a));
                let m = p(a, self.height(a) + h);
                vec![
                    Segment::arc(p(0.0, BIG), v, k, Sense::Forward),
                    Segment::line(k, m),
                    Segment::line(m, w),
                ]
            }
            Self::Belly(d) => {
                let a = d.to_radians();
                let o = p(BIG * fmath::sin(a), BIG * fmath::cos(a));
                vec![Segment::arc(o, v, w, Sense::Forward)]
            }
            Self::Arch(d) => {
                let a = d.to_radians();
                let o = p(-BIG * fmath::sin(a), -BIG * fmath::cos(a));
                vec![Segment::arc(o, v, w, Sense::Reversed)]
            }
        };
        let (hi, top) = (p(10.0, 10.0), p(0.0, 10.0));
        let ring = below
            .into_iter()
            .chain([
                Segment::line(w, hi),
                Segment::line(hi, top),
                Segment::line(top, v),
            ])
            .collect();
        extruded(ring, frame, len)
    }
}

fn extruded(ring: Vec<Segment>, frame: &Frame, len: f64) -> Brep {
    let doc = Document::default();
    let region = Region::new(ring, vec![], doc.resolution()).unwrap();
    made::extrude(&region, frame, Span::new(mm(0.0), mm(len)), &doc)
        .unwrap()
        .body
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn block(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let p = |x: f64, y: f64| Point2::new(x, y);
    let c = [
        p(lo[0], lo[1]),
        p(hi[0], lo[1]),
        p(hi[0], hi[1]),
        p(lo[0], hi[1]),
    ];
    let ring = (0..4)
        .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
        .collect();
    let frame = Frame::new(Point3::new(0.0, 0.0, lo[2]), Z, X).unwrap();
    extruded(ring, &frame, hi[2] - lo[2])
}

fn joined(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, op, cx).unwrap().body)
}

/// Every face cut along the upright plane `x + y = 10`, through the rounded edge: each wing's
/// underside in two at the lower vertex.
fn split(b: &Brep) -> Brep {
    let p = [[-45.0, 55.0], [55.0, -45.0], [55.0, 55.0]].map(|[x, y]| Point2::new(x, y));
    let ring = (0..3)
        .map(|i| Segment::line(p[i], p[(i + 1) % 3]))
        .collect();
    let frame = Frame::new(Point3::new(0.0, 0.0, -30.0), Z, X).unwrap();
    let tool = extruded(ring, &frame, 60.0);
    with_cx(|cx| imprint(b, &tool, Imprint::Edges, cx).unwrap().body)
}

/// The wing along `y`.
fn wing_y(under: Under) -> Brep {
    under.wing(
        &Frame::new(Point3::new(-5.0, 0.0, 0.0), X, Y).unwrap(),
        10.0,
    )
}

/// The box `(-5..5)^2 x 0..10` with a wing on its faces at `x = 5` and at `y = 5`.
fn wings(x: Under, y: Under) -> Brep {
    let core = block([-5.0, -5.0, 0.0], [5.0, 5.0, 10.0]);
    joined(
        &joined(&core, &wing_x(x), BooleanOp::Union),
        &wing_y(y),
        BooleanOp::Union,
    )
}

/// The wing along `x`.
fn wing_x(under: Under) -> Brep {
    under.wing(
        &Frame::new(Point3::new(0.0, 5.0, 0.0), -Y, X).unwrap(),
        10.0,
    )
}

/// [`on_a_deep_wall`] the other way round: the wing along `x` on a wall `x = 5` that runs on.
fn on_a_deep_wall_across(wing: &Brep) -> Brep {
    joined(
        &block([-5.0, -5.0, -8.0], [5.0, 15.0, 10.0]),
        wing,
        BooleanOp::Union,
    )
}

/// A wing on a block whose wall `y = 5` runs on 8 below the wing's underside.
fn on_a_deep_wall(wing: &Brep) -> Brep {
    joined(
        &block([-5.0, -5.0, -8.0], [15.0, 5.0, 10.0]),
        wing,
        BooleanOp::Union,
    )
}

/// A wing along `y` whose underside is three planes meeting at `(5, 5, 0)`: with `u = 5 - x`
/// and `w = y - 5`, `z = -0.9 w` beside the wall `y = 5`, `z = -0.9 u - k w` beside the wall
/// `x = 5`, and `z = -0.3 u - 0.3 w` between them.
fn fan(k: f64) -> Brep {
    let at = |u: f64, w: f64, z: f64| Point3::new(5.0 - u, 5.0 + w, z);
    // where the last two planes' shared edge reaches w = 10
    let s = 10.0 * (0.3 - k) / 0.6;
    let pts = [
        at(0.0, 0.0, 0.0),
        at(10.0, 0.0, 0.0),
        at(10.0, 5.0, -4.5),
        at(10.0, 10.0, -6.0),
        at(s, 10.0, -0.3 * s - 3.0),
        at(0.0, 10.0, -10.0 * k),
        at(0.0, 0.0, 10.0),
        at(10.0, 0.0, 10.0),
        at(10.0, 10.0, 10.0),
        at(0.0, 10.0, 10.0),
    ];
    let rings: [&[usize]; 8] = [
        &[1, 2, 0],
        &[2, 3, 4, 0],
        &[4, 5, 0],
        &[9, 8, 7, 6],
        &[6, 7, 1, 0],
        &[7, 8, 3, 2, 1],
        &[8, 9, 5, 4, 3],
        &[9, 6, 0, 5],
    ];
    with_cx(|cx| scx_make::polyhedron(&pts, &rings, cx).unwrap().body)
}

/// The wing along `y`, its underside rising by `m` per unit of `x` through `(5, 5, 0)`.
fn tilted(under: Under, m: f64) -> Brep {
    let n = Vec3::new(1.0, 0.0, m).normalized().unwrap();
    let o = Point3::new(5.0, 0.0, 0.0) - n.as_vec() * 30.0;
    let long = under.wing(&Frame::new(o, n.as_vec(), Y).unwrap(), 60.0);
    joined(
        &long,
        &block([-5.0, 5.0, -20.0], [5.0, 15.0, 10.0]),
        BooleanOp::Intersect,
    )
}

/// `b`'s wall of [`on_a_deep_wall`] ended at `z` from `x = 6` on.
fn ended(b: &Brep, z: f64) -> Brep {
    joined(
        b,
        &block([6.0, -6.0, -9.0], [16.0, 6.0, z]),
        BooleanOp::Subtract,
    )
}

/// A column under the box, its two outer walls plumb at the wings' lower vertex and flaring out by
/// a radius of 20 below it: the edge between them leaves the vertex straight down and then runs
/// out under the round.
fn flared(b: &Brep) -> Brep {
    let p = |u: f64, z: f64| Point2::new(u, z);
    let foot = p(25.0 - 300.0_f64.sqrt(), -10.0);
    let ring = || {
        vec![
            Segment::line(p(-5.0, -10.0), foot),
            Segment::arc(p(25.0, 0.0), foot, p(5.0, 0.0), Sense::Reversed),
            Segment::line(p(5.0, 0.0), p(-5.0, 0.0)),
            Segment::line(p(-5.0, 0.0), p(-5.0, -10.0)),
        ]
    };
    let along = |o: Point3, n: Vec3, x: Vec3| extruded(ring(), &Frame::new(o, n, x).unwrap(), 20.0);
    let column = joined(
        &along(Point3::new(0.0, 15.0, 0.0), -Y, X),
        &along(Point3::new(-5.0, 0.0, 0.0), X, Y),
        BooleanOp::Intersect,
    );
    joined(b, &column, BooleanOp::Union)
}

fn vertex_at(b: &Brep, at: Point3) -> VertexId {
    b.vertices()
        .find(|v| v.point().distance(at) < 1e-8)
        .unwrap_or_else(|| panic!("no vertex at {at:?}"))
        .id()
}

/// The edge from `(5, 5, 0)` to `(5, 5, 10)` rounded.
fn rounded(b: &Brep, proofs: Proofs) -> Result<Brep, InsertError> {
    reported(b, proofs).map(|(x, _)| x)
}

/// [`rounded`] and what the round says of its result.
fn reported(b: &Brep, proofs: Proofs) -> Result<(Brep, Vec<Warning>), InsertError> {
    let ends = [0.0, 10.0].map(|h| vertex_at(b, Point3::new(5.0, 5.0, h)));
    rounded_at(b, between(b, ends), proofs)
}

/// The edge between two vertices.
fn between(b: &Brep, ends: [VertexId; 2]) -> EdgeId {
    b.edges()
        .find(|e| ends.iter().all(|v| e.ends().contains(v)))
        .unwrap()
        .id()
}

/// `edge` rounded, and what the round says of its result.
fn rounded_at(b: &Brep, edge: EdgeId, proofs: Proofs) -> Result<(Brep, Vec<Warning>), InsertError> {
    let ask = BlendAsk {
        edges: vec![edge],
        size: Size::Radius(mm(R)),
        section: Section::Circle,
    };
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(b, &[ask], &mut cx).map(|x| (x.done.body, x.done.report.warnings))
}

/// The integral over the round's section beside the corner (the square on the two feet less the
/// ball's quarter disc) of `f`, a function of the distance along one wall: the section is
/// `R (1 - cos p)` wide at `R (1 - sin p)` along it. Simpson's rule in `p`, on a smooth
/// integrand.
fn over_section(f: impl Fn(f64) -> f64) -> f64 {
    let n = 200_u32;
    let h = core::f64::consts::FRAC_PI_2 / f64::from(n);
    let at = |i: u32| {
        let p = h * f64::from(i);
        let (s, c) = (fmath::sin(p), fmath::cos(p));
        f(R * (1.0 - s)) * R * (1.0 - c) * R * c
    };
    let sum = (1..n).fold(at(0) + at(n), |a, i| {
        a + if i % 2 == 1 { 4.0 } else { 2.0 } * at(i)
    });
    sum * h / 3.0
}

/// [`over_section`] of the height of an arc and planes, each piece by its own smooth integral:
/// the section's strip `t` along is `R - sqrt(R^2 - (R - t)^2)` wide.
fn over_broken(breaks: [(f64, f64); 2]) -> f64 {
    let wide = |t: f64| R - (R * R - (R - t) * (R - t)).sqrt();
    let simpson = |a: f64, b: f64| {
        let n = 2000_u32;
        // t = a + (b - a) s^2 takes the root out of the width at t = 0
        let at = |i: u32| {
            let s = f64::from(i) / f64::from(n);
            let t = a + (b - a) * s * s;
            Under::Broken(breaks).height(t) * wide(t) * 2.0 * s * (b - a)
        };
        let sum = (1..n).fold(at(0) + at(n), |x, i| {
            x + if i % 2 == 1 { 4.0 } else { 2.0 } * at(i)
        });
        sum / (3.0 * f64::from(n))
    };
    let [a, b] = breaks.map(|(t, _)| t.min(R));
    simpson(0.0, a) + simpson(a, b) + simpson(b, R)
}

/// `b` rounded is a sound solid with `fill` more material (less where negative), its rails
/// ending at `ends`, in both proof modes.
fn fills(b: &Brep, fill: f64, ends: [Point3; 2]) {
    fills_near(b, fill, ends, 1e-8);
}

/// [`fills`], its rails ending within `near` of `ends`.
fn fills_near(b: &Brep, fill: f64, ends: [Point3; 2], near: f64) {
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let x = rounded(b, proofs).unwrap_or_else(|e| panic!("{proofs:?}: {e:?} for {fill}"));
        with_cx(|cx| {
            let report = scx_check::check(&x, cx, Scope::Full).unwrap();
            assert_eq!(report.class, Class::Solid, "{report:?}");
            assert!(report.list.is_empty(), "{:?}", report.list);
            assert!(report.undecided.is_empty(), "{:?}", report.undecided);
            scx_check::contract(&x, cx, Contacts::Refused).unwrap();
        });
        let got = vol(&x) - vol(b);
        assert!(
            (got - fill).abs() < 1e-6,
            "{proofs:?}: {got} for {fill}, ends {ends:?}"
        );
        for at in ends {
            assert!(
                x.vertices().any(|v| v.point().distance(at) < near),
                "{proofs:?}: no vertex at {at:?} for {fill}"
            );
        }
    }
}

/// The whole square section, 10 high.
fn upright() -> f64 {
    10.0 * over_section(|_| 1.0)
}

/// One wing's underside an arc, the other's level: the arc's cylinder holds the level wing's
/// lower edge and closes the round, in one piece or split. A square end left 0.076 and
/// 0.151 mm^3 of the sharp corner when the outline was split.
#[test]
fn a_round_ends_on_the_curved_underside_however_it_is_split() {
    for under in [
        Under::Belly(5.0),
        Under::Arch(5.0),
        Under::Arch(0.0),
        Under::Belly(-5.0),
        Under::Belly(0.0),
        Under::Belly(15.0),
        Under::Arch(-5.0),
        Under::Arch(15.0),
    ] {
        let b = wings(under, Under::Flat);
        let fill = upright() - over_section(|t| under.height(t));
        let ends = [
            Point3::new(5.0 + R, 5.0, under.height(R)),
            Point3::new(5.0, 5.0 + R, 0.0),
        ];
        fills(&b, fill, ends);
        fills(&split(&b), fill, ends);
    }
}

/// The same surfaces with the material on their other side: a pocket whose corner post stands on
/// the arc, its convex edge rounded.
#[test]
fn a_round_down_a_post_ends_on_the_curved_floor_however_it_is_split() {
    for under in [Under::Belly(5.0), Under::Arch(5.0), Under::Belly(-5.0)] {
        let b = wings(under, Under::Flat);
        let pocket = joined(&block([-30.0; 3], [30.0; 3]), &b, BooleanOp::Subtract);
        let fill = upright() - over_section(|t| under.height(t));
        let ends = [
            Point3::new(5.0 + R, 5.0, under.height(R)),
            Point3::new(5.0, 5.0 + R, 0.0),
        ];
        fills(&pocket, -fill, ends);
        fills(&split(&pocket), -fill, ends);
    }
}

/// Controls: ends the curved underside must not close. The level edge its surface holds is
/// shorter than the round, whose rail runs past it onto the falling plane beyond.
#[test]
fn a_curved_underside_closes_only_the_end_its_held_edge_reaches() {
    for (name, b) in [
        ("short", split(&wings(Under::Step(30.0), Under::Belly(5.0)))),
        (
            "short, arch",
            split(&wings(Under::Step(30.0), Under::Arch(5.0))),
        ),
    ] {
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let made = rounded(&b, proofs);
            assert!(
                made.is_err(),
                "{name} {proofs:?}: {:.9}",
                vol(&made.unwrap()) - vol(&b)
            );
        }
    }
}

/// The wall `y = 5` runs on 8 below the vertex, so its rail never reaches the wing's edge on it:
/// both rails end on the curved underside continued, level there. Split, the outline also cuts
/// the wall below the vertex, in one plane. A square end left up to 0.389 mm^3 of the sharp corner.
#[test]
fn a_round_on_a_wall_that_runs_on_ends_on_the_curved_underside() {
    for under in [
        Under::Belly(0.0),
        Under::Belly(5.0),
        Under::Belly(-5.0),
        Under::Belly(15.0),
        Under::Arch(0.0),
        Under::Arch(5.0),
        Under::Arch(-5.0),
        Under::Arch(15.0),
    ] {
        let b = on_a_deep_wall(&wing_y(under));
        let fill = upright() - over_section(|t| under.height(t));
        let ends = [
            Point3::new(5.0 + R, 5.0, 0.0),
            Point3::new(5.0, 5.0 + R, under.height(R)),
        ];
        fills(&split(&b), fill, ends);
        // whole, a level arch curving down is refused (`Unrolled`)
        if !matches!(under, Under::Arch(0.0)) {
            fills(&b, fill, ends);
        }
    }
}

/// The same wall and a wing whose underside is three planes: the round ends on the one its
/// other rail reaches, run on beside the wing (the pin's 18.262573 and 18.036109 mm^3).
#[test]
fn a_round_on_a_wall_that_runs_on_ends_on_the_plane_beside_the_wing() {
    for (deg, pin) in [(5.0_f64, 18.262_573), (-5.0, 18.036_109)] {
        let k = fmath::tan(deg.to_radians());
        let b = on_a_deep_wall(&fan(k));
        let fill = upright() - (0.9 - k) * over_section(|t| t);
        assert!((fill - pin).abs() < 2e-6, "{fill}");
        let ends = [
            Point3::new(5.0 + R, 5.0, 0.9 * R),
            Point3::new(5.0, 5.0 + R, -k * R),
        ];
        fills(&b, fill, ends);
    }
}

/// The same with a wing whose arc also runs up or down along `x`: the wall's rail ends on the arc's
/// surface off the level, as long as the wall is still there. A square end left up to 0.82 mm^3
/// too much or too little.
#[test]
fn a_round_on_a_wall_that_runs_on_ends_on_a_tilted_underside() {
    for under in [Under::Belly(0.0), Under::Belly(5.0), Under::Arch(5.0)] {
        for m in [-0.5, 0.5] {
            let b = on_a_deep_wall(&tilted(under, m));
            let l = (1.0 + m * m).sqrt();
            let fill = upright() - over_section(|t| l * under.height(t)) - over_section(|t| m * t);
            let ends = [
                Point3::new(5.0 + R, 5.0, m * R),
                Point3::new(5.0, 5.0 + R, l * under.height(R)),
            ];
            fills(&split(&b), fill, ends);
            if m > 0.0 {
                // the wall's end below the crossing changes nothing
                fills(&split(&ended(&b, -1.0)), fill, ends);
            }
        }
    }
}

/// The wing's arc is 2 long and a plane goes on from it: the rail on the wing runs past the arc
/// and ends on the plane, and so does the round. On the arc alone it stopped 0.0003 to 0.0097
/// mm^3 short of the plane (row `PF7049`). At 6 and 7 degrees the plane rises above the arc
/// continued, and from 7 it is still above it at the rail or crosses it just short of there
/// (the arc's tangent at the crease is 5.739 degrees, its chord to the rail 7.183): each surface
/// ends its own side of the crease, whichever is lower.
#[test]
fn a_round_past_a_short_arc_ends_on_the_plane_beyond_it() {
    for d in [
        -30.0, -5.0, 0.0, 5.0, 5.73, 5.75, 6.0, 7.0, 7.17, 7.2, 10.0, 15.0,
    ] {
        on_the_plane(2.0, d);
    }
}

/// The arc ends just short of the rail, at it or just past it (row `PF7049`): the rail ends on
/// the plane, down to the shortest tip of the round past the crease that is thicker than the
/// resolution (0.0077 long here).
#[test]
fn a_round_past_an_arc_by_a_hair_ends_on_the_plane() {
    for at in [2.9, 2.992, 3.0, 3.000_01, 3.1] {
        for d in [-30.0, -5.0, 7.0, 15.0] {
            on_the_plane(at, d);
        }
    }
}

/// A shorter tip is too thin to cut. The arc's surface ends it where the plane is within the
/// resolution of that surface all over the tip, the rail's end included; elsewhere the rail
/// would end off the plane, by 0.00024 at -5 degrees and 0.0055 at -30, and the round is refused
/// (row `PF7049`). The plane is 9.0e-6 off the arc at 8.124 degrees and 1.1e-5 at 8.
#[test]
fn a_tip_too_thin_to_cut_ends_within_the_resolution_of_the_plane_or_is_refused() {
    for (at, d) in [
        (2.9925, 8.5552),
        (2.995, 8.6124),
        (2.999, 8.124),
        (2.999, 9.124),
        (2.9999, 7.0),
        (2.999_99, -30.0),
        (2.999_99, -5.0),
    ] {
        on_the_plane(at, d);
    }
    for (at, d) in [
        (2.9925, -30.0),
        (2.9925, -5.0),
        (2.9925, 15.0),
        (2.999, -30.0),
        (2.999, -5.0),
        (2.999, 7.0),
        (2.999, 8.0),
        (2.999, 15.0),
        (2.9999, -5.0),
    ] {
        let under = Under::broken(at, d);
        for b in [
            on_a_deep_wall(&wing_y(under)),
            on_a_deep_wall_across(&wing_x(under)),
        ] {
            for proofs in [Proofs::Sample, Proofs::Prove] {
                assert!(
                    matches!(
                        rounded(&b, proofs),
                        Err(InsertError::TooLarge { site: Some(_), .. }
                            | InsertError::Unrolled { .. })
                    ),
                    "{proofs:?}: arc to {at}, plane at {d}"
                );
            }
        }
    }
}

/// The two bodies of [`on_the_plane`], and where the plane ends the rail in each.
fn both_ways(under: Under) -> [(Brep, Point3); 2] {
    let end = under.height(R);
    [
        (
            on_a_deep_wall(&wing_y(under)),
            Point3::new(5.0, 5.0 + R, end),
        ),
        (
            on_a_deep_wall_across(&wing_x(under)),
            Point3::new(5.0 + R, 5.0, end),
        ),
    ]
}

/// A tip left on the arc says so (row `PF7049`): the vertex the rail ends at carries how far it
/// is from the plane, a warning names it with the plane's own end, and the body lists the part
/// left out. A round cut at the crease, or that stops short of it, left nothing out.
#[test]
fn a_tip_left_on_the_arc_is_recorded_at_its_rails_end() {
    for (at, d, left) in [
        (2.9925, 8.5552, true),
        (2.999, 8.124, true),
        (2.999_99, -30.0, true),
        (2.9, -30.0, false),
        (3.000_01, -30.0, false),
    ] {
        for (b, end) in both_ways(Under::broken(at, d)) {
            for proofs in [Proofs::Sample, Proofs::Prove] {
                let (x, said) = reported(&b, proofs).unwrap();
                let moved: Vec<_> = said
                    .iter()
                    .filter_map(|w| match (w.entity, w.kind) {
                        (Entity::Vertex(v), WarningKind::RailEndMoved { on, by }) => {
                            Some((v, on.map(Mm::mm), by.mm()))
                        }
                        _ => None,
                    })
                    .collect();
                if !left {
                    assert!(
                        moved.is_empty() && x.removed().is_empty(),
                        "{at} {d}: {said:?}"
                    );
                    continue;
                }
                let [(v, [px, py, pz], by)] = moved[..] else {
                    panic!("{at} {d} {proofs:?}: {said:?}");
                };
                assert!(Point3::new(px, py, pz).distance(end) < 1e-9, "{at} {d}");
                let v = x.vertex(v).unwrap();
                let off = v.point().distance(end);
                // no less than the truth, and close to it: the arc turns away over the tip
                assert!(
                    off <= by + 1e-12 && by <= 1e-5 && by < off + 2e-6,
                    "{at} {d}: {off} {by}"
                );
                let acc = v.accuracy().unwrap().acc.length().mm();
                // wider where the Boolean made the rail's end one with the crease's vertex
                let made_one = R - at < 1.1e-5;
                assert!(
                    if made_one {
                        acc >= by
                    } else {
                        (acc - by).abs() < 1e-15
                    },
                    "{acc} for {by}"
                );
                let [out] = x.removed() else {
                    panic!("{:?}", x.removed());
                };
                assert_eq!(out.how, Removal::Collapsed);
                // the tip is `R - at` long and at most the arc's sagitta there wide
                let (long, wide) = (R - at, (R - at) * (R - at) / (2.0 * R));
                let lean = 1.0 / fmath::cos(d.to_radians());
                assert!(out.area <= long * wide * lean && out.area > 0.0, "{out:?}");
                assert!(out.bound <= out.area * by, "{out:?}");
            }
        }
    }
}

/// An overrun of 5e-10 beside a steep plane is not nothing (row `PF7049`): the plane at 89.9999
/// degrees ends the rail 0.00029 along the edge from the arc, or stops before the rail gets
/// there. Refused, where the same overrun beside a plane at 45 degrees moves the end 6e-10.
#[test]
fn a_hair_past_a_steep_plane_is_refused() {
    let at = R - 5e-10;
    for (d, to) in [(-89.999_9, 1e-6), (89.999_9, 1e-6), (-89.999_9, 1e-10)] {
        for (b, _) in both_ways(Under::Broken([(at, d), (at + to, 0.0)])) {
            for proofs in [Proofs::Sample, Proofs::Prove] {
                let made = rounded(&b, proofs);
                assert!(made.is_err(), "{d} {to} {proofs:?}");
            }
        }
    }
    for d in [-45.0, 45.0] {
        on_the_plane(at, d);
    }
}

/// The wing on the deep wall, either way round, its arc ending `at` out in a plane rising by `d`
/// degrees, on which the rail there ends.
fn on_the_plane(at: f64, d: f64) {
    let under = Under::broken(at, d);
    let fill = upright() - over_broken([(at, d), (10.0, d)]);
    let end = under.height(R);
    // to the resolution where the plane is tangent within it, or the tip is too thin to cut;
    // else exact
    let tangent = fmath::asin(at / BIG).to_degrees();
    let near = if (d - tangent).abs() < 0.05 || (at > 2.992 && at < R) || (at - R).abs() < 1e-4 {
        1e-5
    } else {
        1e-8
    };
    fills_near(
        &on_a_deep_wall(&wing_y(under)),
        fill,
        [
            Point3::new(5.0 + R, 5.0, 0.0),
            Point3::new(5.0, 5.0 + R, end),
        ],
        near,
    );
    fills_near(
        &on_a_deep_wall_across(&wing_x(under)),
        fill,
        [
            Point3::new(5.0, 5.0 + R, 0.0),
            Point3::new(5.0 + R, 5.0, end),
        ],
        near,
    );
}

/// The underside steps up or down where the arc ends (row `PF7049`): a rail past the step, by 1 or
/// by 5e-10, ends on neither the arc nor the step, a whole step away from the arc, and is
/// refused. One that ends at the step ends on the arc, at the step's own vertex.
#[test]
fn a_rail_past_a_step_is_refused_and_one_at_it_is_built() {
    for h in [-1.0, 1.0] {
        for at in [2.0, R - 5e-10] {
            for (b, _) in both_ways(Under::Drop(at, h)) {
                for proofs in [Proofs::Sample, Proofs::Prove] {
                    let made = rounded(&b, proofs);
                    assert!(made.is_err(), "{at} {h} {proofs:?}");
                }
            }
        }
        for (b, end) in both_ways(Under::Drop(R, h)) {
            let fill = upright() - over_section(|t| Under::Belly(0.0).height(t));
            // the other rail ends level, on the other wall
            fills(
                &b,
                fill,
                [end, Point3::new(10.0 + R - end.x, 10.0 + R - end.y, 0.0)],
            );
        }
    }
}

/// Whether a rail runs past a step does not go by where the body stands (row `PF7049`): `2^22` out,
/// where a double is 9.3e-10, a step one double short of the rail's end is run past and refused;
/// one at it, or one double beyond, is built. Near the origin 1e-12 short is refused.
#[test]
fn a_rail_one_double_past_a_step_is_refused() {
    let fill = upright() - over_section(|t| Under::Belly(0.0).height(t));
    for far in [0.0, 4_194_304.0] {
        let stop: f64 = far + 5.0 + R;
        let (short, long) = if far > 0.0 {
            (stop.next_down(), stop.next_up())
        } else {
            (stop - 1e-12, stop + 1e-12)
        };
        for x in [short, stop, long] {
            for h in [-1.0, 1.0] {
                for (b, _) in both_ways(Under::Drop(x - far - 5.0, h)) {
                    let b = crate::sc::b4::moved(&b, Vec3::new(far, far, 0.0));
                    let ends =
                        [0.0, 10.0].map(|z| vertex_at(&b, Point3::new(far + 5.0, far + 5.0, z)));
                    let edge = between(&b, ends);
                    for proofs in [Proofs::Sample, Proofs::Prove] {
                        let made = rounded_at(&b, edge, proofs);
                        if x < stop {
                            assert!(made.is_err(), "{far} {x} {h} {proofs:?}");
                            continue;
                        }
                        let (made, _) =
                            made.unwrap_or_else(|e| panic!("{far} {x} {h} {proofs:?}: {e:?}"));
                        if far == 0.0 {
                            let off = vol(&made) - vol(&b) - fill;
                            assert!(off.abs() < 1e-6, "{x} {h} {proofs:?}: {off}");
                        }
                    }
                }
            }
        }
    }
}

/// A rail that ends at a step ends there however the body is turned (row `PF7049`): its foot is
/// then past the step or short of it by its own rounding, which is no overrun.
#[test]
fn a_rail_at_a_step_is_built_however_the_body_is_turned() {
    let doc = Document::default();
    let fill = upright() - over_section(|t| Under::Belly(0.0).height(t));
    let axis = Vec3::new(1.0, 2.0, 0.5) * (1.0 / 5.25_f64.sqrt());
    for k in 0..12 {
        let turn = Affine::rotation(Point3::new(1.0, 2.0, 3.0), axis, 0.1 + 0.5 * f64::from(k));
        let turn = turn.unwrap();
        for h in [-1.0, 1.0] {
            for (b, _) in both_ways(Under::Drop(R, h)) {
                let mut draft = b.edit();
                draft.transform(&turn, &doc).unwrap();
                let b = draft.finish(&doc).unwrap().0;
                let ends = [0.0, 10.0].map(|z| vertex_at(&b, turn.apply(Point3::new(5.0, 5.0, z))));
                let (x, _) = rounded_at(&b, between(&b, ends), Proofs::Sample)
                    .unwrap_or_else(|e| panic!("{k} {h}: {e:?}"));
                let off = vol(&x) - vol(&b) - fill;
                assert!(off.abs() < 1e-6, "{k} {h}: {off}");
            }
        }
    }
}

/// The plane past the arc stops short of the rail too, another going on from it: the round would
/// end on three faces in turn, and is refused (row `PF7049`).
#[test]
fn a_round_past_an_arc_and_a_short_plane_is_refused() {
    for (d, e) in [(7.0, -30.0), (-5.0, 10.0)] {
        let under = Under::Broken([(2.0, d), (2.5, e)]);
        for b in [
            on_a_deep_wall(&wing_y(under)),
            on_a_deep_wall_across(&wing_x(under)),
        ] {
            for proofs in [Proofs::Sample, Proofs::Prove] {
                match rounded(&b, proofs) {
                    Err(InsertError::TooLarge { .. }) => {}
                    other => panic!("{proofs:?}: {other:?} for {d}, {e}"),
                }
            }
        }
    }
}

/// Controls: the arc's surface ends the round only where it cuts the running wall's rail, and only
/// where the other rail leaves onto the arc. No body here is built.
#[test]
fn a_wall_that_runs_on_is_cut_only_where_the_underside_reaches_it() {
    let bent = |d: f64| split(&on_a_deep_wall(&wing_y(Under::Bent(d))));
    let left = |b: &Brep, z: f64, proofs: Proofs| match rounded(b, proofs) {
        Err(InsertError::Unrolled { overflow, .. }) => match *overflow {
            Overflow::Leaves { leave, .. } => {
                assert!((leave.point().z - z).abs() < 1e-6, "{leave:?} for {z}");
            }
            other => panic!("{other:?}"),
        },
        other => panic!("{proofs:?}: {other:?}"),
    };
    for proofs in [Proofs::Sample, Proofs::Prove] {
        // the wing's rail runs past the arc onto the plane beyond it, below the vertex or above:
        // the wall's leave, 8 below, is then no end of the round
        for d in [-30.0, -5.0, 5.0, 30.0] {
            left(&bent(d), -8.0, proofs);
        }
        for under in [Under::Belly(0.0), Under::Belly(5.0), Under::Arch(5.0)] {
            // the wall ends above the vertex, before the arc's surface
            let b = split(&ended(&on_a_deep_wall(&wing_y(under)), 2.0));
            left(&b, 2.0, proofs);
            // the wall ends 1 below the vertex, and the arc's surface crosses its rail 1.5 below
            let b = split(&ended(&on_a_deep_wall(&tilted(under, -0.5)), -1.0));
            match rounded(&b, proofs) {
                Err(InsertError::Geom {
                    cause: GeomError::RunOut { .. },
                    ..
                }) => {}
                other => panic!("{under:?} {proofs:?}: {other:?}"),
            }
        }
    }
}

/// Both undersides leave the vertex off the level or curving, and one at least is an arc: no end
/// face holds the other wing's edge and no plane holds both, so the round is refused by that name.
/// The pin builds no solid either. A square end left a stub of the sharp corner (undersides
/// falling), and carrying the round on past the vertex filled along one wing's underside and hung
/// up to 0.338 mm^3 below the other's (undersides rising).
#[test]
fn no_surface_ends_a_round_between_two_leaning_edges_one_an_arc() {
    for (x, y) in [
        (Under::Belly(5.0), Under::Belly(5.0)),
        (Under::Arch(5.0), Under::Arch(5.0)),
        (Under::Arch(5.0), Under::Slant(5.0)),
        (Under::Belly(-5.0), Under::Belly(-5.0)),
        (Under::Belly(0.0), Under::Belly(0.0)),
        (Under::Slant(-5.0), Under::Arch(-5.0)),
        (Under::Slant(-5.0), Under::Belly(5.0)),
    ] {
        let b = wings(x, y);
        for b in [split(&b), b] {
            let foot = vertex_at(&b, Point3::new(5.0, 5.0, 0.0));
            for proofs in [Proofs::Sample, Proofs::Prove] {
                match rounded(&b, proofs) {
                    Err(InsertError::ViaSetback {
                        vertex,
                        event: CornerEvent::End(EndKind::OnEndFace),
                        why: SetbackWhy::NoEndSurface,
                    }) => assert_eq!(vertex, foot),
                    other => panic!("{x:?} {y:?} {proofs:?}: {other:?}"),
                }
            }
        }
    }
}

/// Two slanting planes still end the round on the plane their side edges span.
#[test]
fn a_round_between_two_slanting_undersides_still_ends_on_their_plane() {
    for (x, y) in
        [(5.0, 15.0), (-5.0, -5.0), (-5.0, 15.0)].map(|(x, y)| (Under::Slant(x), Under::Slant(y)))
    {
        let b = wings(x, y);
        let fill = upright() - over_section(|t| x.height(t)) - over_section(|t| y.height(t));
        let ends = [
            Point3::new(5.0 + R, 5.0, x.height(R)),
            Point3::new(5.0, 5.0 + R, y.height(R)),
        ];
        fills(&split(&b), fill, ends);
    }
}

/// The same with a column under the wings whose outer edge leaves the vertex straight down and then
/// curves out under the round: its direction at the vertex does not show that, and such faces may
/// close the round. No surface is looked for there yet, so it is refused by the same name.
#[test]
fn a_middle_edge_that_curves_under_the_round_is_still_refused() {
    for (x, y) in [
        (Under::Belly(5.0), Under::Belly(5.0)),
        (Under::Belly(-5.0), Under::Belly(-5.0)),
        (Under::Arch(-5.0), Under::Belly(-5.0)),
        (Under::Arch(5.0), Under::Arch(5.0)),
    ] {
        let b = flared(&wings(x, y));
        let foot = vertex_at(&b, Point3::new(5.0, 5.0, 0.0));
        for proofs in [Proofs::Sample, Proofs::Prove] {
            match rounded(&b, proofs) {
                Err(InsertError::ViaSetback {
                    vertex,
                    event: CornerEvent::End(EndKind::OnEndFace),
                    why: SetbackWhy::NoEndSurface,
                }) => assert_eq!(vertex, foot),
                other => panic!("{x:?} {y:?} {proofs:?}: {other:?}"),
            }
        }
    }
}
