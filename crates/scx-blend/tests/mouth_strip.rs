// Written for solidcorex. Apache-2.0.
//! PF14096: a round or chamfer of a plate's upright edge that runs over the chamfer or round at the mouth
//! of a hole and stays clear of the hole. It opens nothing, so it is built as far as the hole's wall; what
//! opens a hollow is refused as before. All volumes are worked out by hand, slice by slice.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::disallowed_methods
)]

use core::f64::consts::{PI, SQRT_2};

use scx_blend::{BlendAsk, Chamfer, InsertError, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{acos, cos, sin};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

/// The plate: `A x A x H`, its picked edge at `(A, A)`; the hole stands `IN` in from both sides.
const A: f64 = 30.0;
const H: f64 = 10.0;
const IN: f64 = 3.8;
/// The hole's radius or half side, and the size of the strip at its mouth.
const HOLE: f64 = 2.0;
const STRIP: f64 = 1.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// Where a body stands, and where its hole's seam is.
#[derive(Clone, Copy)]
struct At(Frame, f64);

impl At {
    fn world() -> Self {
        Self(Frame::WORLD, 0.0)
    }

    fn turned(seam: f64) -> Self {
        let (z, x) = (Vec3::new(0.3, -0.5, 0.8), Vec3::new(1.0, 0.4, 0.1));
        Self(
            Frame::new(Point3::new(3.0, -7.0, 11.0), z, x).unwrap(),
            seam,
        )
    }

    fn point(self, [x, y, z]: [f64; 3]) -> Point3 {
        self.0.origin() + self.0.x() * x + self.0.y() * y + self.0.z() * z
    }

    fn extrude(self, on: &Frame, segs: Vec<Segment>, z: [f64; 2]) -> Brep {
        with(Proofs::Prove, |cx| {
            let region = Region::new(segs, vec![], cx.doc.resolution()).unwrap();
            scx_make::extrude(&region, on, Span::new(mm(z[0]), mm(z[1])), cx)
                .unwrap()
                .body
        })
    }

    /// The square bar from `lo` to `hi`, both ways.
    fn bar(self, lo: f64, hi: f64, z: [f64; 2]) -> Brep {
        let p = [[lo, lo], [hi, lo], [hi, hi], [lo, hi]].map(|[x, y]| Point2::new(x, y));
        let sides = [[p[0], p[1]], [p[1], p[2]], [p[2], p[3]], [p[3], p[0]]];
        let segs = sides.map(|[a, b]| Segment::line(a, b)).to_vec();
        self.extrude(&self.0, segs, z)
    }

    /// The round bar of radius `r` where the hole is.
    fn rod(self, r: f64, z: [f64; 2]) -> Brep {
        let c = A - IN;
        let x = self.0.x() * cos(self.1) + self.0.y() * sin(self.1);
        let on = Frame::new(self.point([c, c, 0.0]), self.0.z().as_vec(), x).unwrap();
        let circle = Segment::circle(Point2::new(0.0, 0.0), r, Sense::Forward);
        self.extrude(&on, vec![circle], z)
    }

    /// The edge of `b` with `p` in its middle or on its circle.
    fn edges(self, b: &Brep, ps: &[[f64; 3]]) -> Vec<EdgeId> {
        let near = |p: [f64; 3]| {
            let p = self.point(p);
            b.edges()
                .find(|e| {
                    let EdgeShape::Curve { curve, interval } = e.shape() else {
                        return false;
                    };
                    (0..=720).any(|i| {
                        let t = interval.min() + interval.length() * f64::from(i) / 720.0;
                        (curve.point(t) - p).length() < 0.02
                    })
                })
                .expect("edge")
                .id()
        };
        ps.iter().map(|p| near(*p)).collect()
    }
}

fn cut(a: &Brep, b: &Brep) -> Brep {
    with(Proofs::Prove, |cx| {
        boolean(a, b, BooleanOp::Subtract, cx).unwrap().body
    })
}

fn made(
    b: &Brep,
    edges: Vec<EdgeId>,
    by: Op,
    size: f64,
    proofs: Proofs,
) -> Result<Brep, InsertError> {
    let (size, section) = match by {
        Op::Round => (Size::Radius(mm(size)), Section::Circle),
        Op::Chamfer => (Size::Chamfer(Chamfer::Equal(mm(size))), Section::Chord),
    };
    let ask = BlendAsk {
        edges,
        size,
        section,
    };
    with(proofs, |cx| blend(b, &[ask], cx)).map(|m| m.done.body)
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Op {
    Round,
    Chamfer,
}

impl Op {
    /// How much of the disc of radius `r` at the hole's axis this blend of `size` takes off.
    fn off_disc(self, size: f64, r: f64) -> f64 {
        let slice = |a: f64, r: f64| r * r * (a - sin(a) * cos(a));
        match self {
            Self::Chamfer => {
                let to = (2.0 * IN - size) / SQRT_2;
                if to >= r {
                    return 0.0;
                }
                slice(acos(to / r), r)
            }
            Self::Round => {
                let s = (size - IN) * SQRT_2;
                if s + r <= size {
                    return 0.0;
                }
                let a = acos((s * s + r * r - size * size) / (2.0 * s * r));
                let b = acos((s * s + size * size - r * r) / (2.0 * s * size));
                PI * r * r - slice(a, r) - slice(b, size)
            }
        }
    }

    /// What it takes off the whole plate.
    fn off_plate(self, size: f64) -> f64 {
        match self {
            Self::Round => (1.0 - PI / 4.0) * size * size * H,
            Self::Chamfer => 0.5 * size * size * H,
        }
    }
}

/// `f` summed over `from` to `to`.
fn sum(from: f64, to: f64, f: impl Fn(f64) -> f64) -> f64 {
    const N: u32 = 40_000;
    let step = (to - from) / f64::from(N);
    (0..N)
        .map(|i| f(from + (f64::from(i) + 0.5) * step) * step)
        .sum()
}

fn vol(b: &Brep) -> f64 {
    let (mut scratch, mut budget) = (Scratch::new(), Budget::unlimited());
    let within = RelAccuracy::new(1e-11).unwrap();
    volume(b, within, &mut scratch, &mut budget, &Stop::new())
        .unwrap()
        .value
}

/// A plate with a round hole, its floor at `floor` (below 0: right through), its top mouth chamfered and
/// with `both` the one underneath.
fn plate(at: At, floor: f64, both: bool) -> Brep {
    let c = A - IN;
    let b = cut(&at.bar(0.0, A, [0.0, H]), &at.rod(HOLE, [floor, H + 1.0]));
    // a point of the rim away from the hole's seam
    let turn = at.1 + 1.0;
    let side = |z: f64| [c + HOLE * cos(turn), c + HOLE * sin(turn), z];
    let mut rims = vec![side(H)];
    if both {
        rims.push(side(0.0));
    }
    let rims = at.edges(&b, &rims);
    made(&b, rims, Op::Chamfer, STRIP, Proofs::Prove).unwrap()
}

/// The blend of `size` at the plate's corner is a clean solid of the volume `want`.
fn holds(at: At, b: &Brep, (op, size): (Op, f64), want: f64) {
    let e = at.edges(b, &[[A, A, H / 2.0]]);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let what = format!("{op:?} of {size}, {proofs:?}");
        let m = made(b, e.clone(), op, size, proofs).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        let found = with(Proofs::Prove, |cx| {
            scx_check::check(&m, cx, Scope::Full).unwrap()
        });
        assert_eq!(found.class, Class::Solid, "{what}");
        assert!(
            found.list.is_empty() && found.undecided.is_empty(),
            "{what}"
        );
        let got = vol(&m);
        assert!((got - want).abs() < 1e-7, "{what}: {got}, by hand {want}");
        assert_eq!(m.faces().len(), b.faces().len() + 1, "{what}");
    }
}

/// From where the blend first reaches the chamfer to just short of the hole's wall. Past that it opens the
/// hole and is refused by name.
#[test]
fn a_blend_runs_over_the_chamfer_of_a_hole_as_far_as_the_hole() {
    for (at, floor, both, net) in [
        (At::world(), -1.0, false, false),
        (At::turned(0.6131), -1.0, true, false),
        (At::turned(0.8), -1.0, false, true),
        (At::world(), 5.0, false, false),
    ] {
        let mut b = plate(at, floor, both);
        if net {
            b = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
        }
        let v0 = vol(&b);
        let ends = if both { 2.0 } else { 1.0 };
        for (op, size) in [
            (Op::Round, 5.8),
            (Op::Round, 7.0),
            (Op::Round, 8.1),
            (Op::Chamfer, 3.4),
            (Op::Chamfer, 4.7),
        ] {
            assert!(op.off_disc(size, HOLE) <= 0.0 && op.off_disc(size, HOLE + STRIP) > 0.0);
            let open = ends * sum(HOLE, HOLE + STRIP, |r| op.off_disc(size, r));
            holds(at, &b, (op, size), v0 - op.off_plate(size) + open);
        }
        for (op, size) in [(Op::Round, 8.2), (Op::Chamfer, 4.8)] {
            assert!(op.off_disc(size, HOLE) > 0.0);
            let e = at.edges(&b, &[[A, A, H / 2.0]]);
            let r = made(&b, e, op, size, Proofs::Prove);
            assert!(
                matches!(r, Err(InsertError::BreaksThrough(_))),
                "{op:?} of {size}: {r:?}"
            );
        }
    }
}

/// A square hole's mouth has four chamfers, and a chamfer over its corner runs over two of them.
#[test]
fn a_chamfer_runs_over_two_chamfers_of_a_square_hole() {
    for at in [At::world(), At::turned(0.0)] {
        let c = A - IN;
        let (lo, hi) = (c - HOLE, c + HOLE);
        let b = cut(&at.bar(0.0, A, [0.0, H]), &at.bar(lo, hi, [-1.0, H + 1.0]));
        let rims = at.edges(&b, &[[c, lo, H], [c, hi, H], [lo, c, H], [hi, c, H]]);
        let b = made(&b, rims, Op::Chamfer, STRIP, Proofs::Prove).unwrap();
        // a slice whose half side is h has the corner triangle with legs 2 (h - 2.3) off: 1.4^3 / 12
        let want = vol(&b) - Op::Chamfer.off_plate(3.0) + 1.4_f64.powi(3) / 12.0;
        holds(at, &b, (Op::Chamfer, 3.0), want);
    }
}

/// What has a floor or a wall of its own behind the mouth is a hollow still: a counterbore.
#[test]
fn a_blend_into_a_counterbore_is_refused() {
    let at = At::world();
    let b = cut(&at.bar(0.0, A, [0.0, H]), &at.rod(HOLE, [-1.0, H + 1.0]));
    let b = cut(&b, &at.rod(HOLE + STRIP, [H - 1.0, H + 1.0]));
    let e = at.edges(&b, &[[A, A, H / 2.0]]);
    for (op, size) in [(Op::Round, 7.0), (Op::Chamfer, 4.0)] {
        let r = made(&b, e.clone(), op, size, Proofs::Prove);
        assert!(
            matches!(r, Err(InsertError::BreaksThrough(_))),
            "{op:?} of {size}: {r:?}"
        );
    }
}
