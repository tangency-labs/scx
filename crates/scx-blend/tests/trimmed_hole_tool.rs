// Written for solidcorex. Apache-2.0.
//! A countersunk hole that starts in the foot round of a pin, with the material above its mouth
//! kept: the part of the body above the mouth is taken out of the tool, and then the tool out of the
//! body (issue 3283, row PF12602). The tool so holds copies of the body's own faces, each beside the
//! body's next face along the round's rim. The volumes are those of the whole tool and of the part
//! kept, which hold no such copy.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use crate::sc::b3::{block, cylinder, frame, full_clean, mm, p3, polygon, round_ask, vol, with_cx};
use scx_blend::{BlendOptions, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Region;
use scx_surface::Surface;

use BooleanOp::{Intersect, Subtract, Union};

/// What the pin, of radius 5 along x, stands on, `reach` from the origin along x. All but the plate
/// are turned about z.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Wall {
    /// A ring of radii 24 and 8.
    Ring,
    Ball,
    Rod,
    /// A cone of 0.2 rad, narrowing upward.
    Cone,
    Plate,
}

const WALLS: [Wall; 5] = [Wall::Ring, Wall::Ball, Wall::Rod, Wall::Cone, Wall::Plate];

fn under<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, stop) = (Settings::new().with_proofs(proofs), Stop::new());
    let mut scratch = Scratch::new();
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

impl Wall {
    fn reach(self) -> f64 {
        if self == Self::Ring { 32.0 } else { 12.0 }
    }

    /// The wall with its pin, the edge between them rounded by `r`.
    fn body(self, r: f64) -> Brep {
        let f = frame(Point3::ORIGIN, Vec3::Z, -Vec3::X);
        let (wall, from) = match self {
            Self::Ring => (
                with_cx(|cx| scx_make::torus(&f, mm(24.0), mm(8.0), cx))
                    .unwrap()
                    .body,
                24.0,
            ),
            Self::Ball => (
                with_cx(|cx| scx_make::sphere(&f, mm(12.0), cx))
                    .unwrap()
                    .body,
                0.0,
            ),
            Self::Rod => (
                cylinder([0.0, 0.0, -20.0], [0.0, 0.0, 1.0], 12.0, 40.0),
                0.0,
            ),
            Self::Cone => {
                let foot = frame(p3(0.0, 0.0, -20.0), Vec3::Z, -Vec3::X);
                let by = 20.0 * scx_num::fmath::tan(0.2);
                let ends = [mm(12.0 + by), mm(12.0 - by)];
                let cone = with_cx(|cx| scx_make::cone(&foot, ends, mm(40.0), cx));
                (cone.unwrap().body, 0.0)
            }
            Self::Plate => (block([-8.0, -20.0, -20.0], [12.0, 20.0, 20.0]), 0.0),
        };
        let pin = cylinder([from, 0.0, 0.0], [1.0, 0.0, 0.0], 5.0, 24.0);
        let whole = under(Proofs::Sample, |cx| boolean(&wall, &pin, Union, cx))
            .unwrap()
            .body;
        let is_pin = |s: &Surface| matches!(s, Surface::Cylinder(c) if c.radius() == mm(5.0));
        let foot = whole
            .edges()
            .filter(|e| {
                let on: Vec<_> = e.fins().map(|f| f.face).collect();
                let pins = on
                    .iter()
                    .filter(|f| is_pin(whole.face(**f).unwrap().surface()))
                    .count();
                let ends = on.iter().any(|f| {
                    matches!(whole.face(*f).unwrap().surface(), Surface::Plane(p)
                        if p.frame().z().x.abs() > 0.5 && p.frame().origin().x > 13.0)
                });
                on.len() == 2 && pins == 1 && !ends
            })
            .map(scx_brep::Edge::id)
            .collect();
        under(Proofs::Sample, |cx| {
            blend_with(&whole, &[round_ask(foot, r)], &BlendOptions::default(), cx)
        })
        .unwrap()
        .done
        .body
    }

    /// The hole's tool from `up` above its mouth, and the cylinder above the mouth. The mouth, of
    /// radius `w`, is 0.8 under the round's middle near the plane z = 0, moved `slide` along the
    /// round, and the hole goes in square to the round there but for a small lean.
    fn tool(self, r: f64, up: f64, w: f64, slide: f64) -> (Brep, Brep) {
        let (far, cy) = (self.reach() + r, 5.0 + r);
        let cx = if self == Self::Plate {
            far
        } else {
            (far * far - cy * cy).sqrt()
        };
        let to_wall = if self == Self::Plate {
            -Vec3::X
        } else {
            Vec3::new(-cx / far, -cy / far, 0.0)
        };
        let d = to_wall - Vec3::Y;
        let d = d * (1.0 / d.length());
        let along = Vec3::new(d.y, -d.x, 0.0);
        let at = p3(cx, cy, -0.24) + d * (r + 0.8) + along * slide;
        let n = d + Vec3::Z * 0.05;
        let n = n * (1.0 / n.length());
        let profile = [
            [0.0, -up],
            [w, -up],
            [w, 0.0],
            [0.5 * w, 0.5 * w],
            [0.5 * w, 8.0],
            [0.0, 8.0],
        ];
        let doc = Document::default();
        let region = Region::new(polygon(&profile), vec![], doc.resolution()).unwrap();
        // turned about the frame's y, the way in
        let f = frame(at, -n.cross(along), along);
        let turned = with_cx(|cx| scx_make::revolve(&region, &f, scx_make::Turn::Full, cx))
            .unwrap()
            .body;
        let back = frame(at, -n, along);
        let above = with_cx(|cx| scx_make::cylinder(&back, mm(w), mm(up), cx))
            .unwrap()
            .body;
        (turned, above)
    }
}

/// `a op b` under `proofs`: clean, and of volume `truth`.
fn made(a: &Brep, b: &Brep, op: BooleanOp, proofs: Proofs, truth: f64, what: &str) -> Brep {
    let what = format!("{what} {op:?} {proofs:?}");
    let made = under(proofs, |cx| boolean(a, b, op, cx))
        .unwrap_or_else(|e| panic!("{what}: {e}"))
        .body;
    let v = vol(&made);
    assert!((v - truth).abs() < 2e-4, "{what}: {v} against {truth}");
    full_clean(&made, &what);
    made
}

/// The body of a wall, and its hole's tool: whole, and with the body above the mouth taken out.
struct Hole {
    body: Brep,
    tool: Brep,
    trimmed: Brep,
    /// The volumes of the body, of the tool, of the two in common, and of that part above the mouth.
    v: [f64; 4],
}

impl Hole {
    fn of(wall: Wall, r: f64, up: f64, w: f64, slide: f64) -> Self {
        let body = wall.body(r);
        let (tool, column) = wall.tool(r, up, w, slide);
        let make = |a: &Brep, b: &Brep, op| {
            under(Proofs::Sample, |cx| boolean(a, b, op, cx))
                .unwrap()
                .body
        };
        let above = make(&body, &column, Intersect);
        let trimmed = make(&tool, &above, Subtract);
        let both = make(&body, &tool, Intersect);
        let v = [vol(&body), vol(&tool), vol(&both), vol(&above)];
        Self {
            body,
            tool,
            trimmed,
            v,
        }
    }

    /// The trimmed tool cut out of the body.
    fn cut(&self, proofs: Proofs, what: &str) {
        let [body, _, both, above] = self.v;
        let truth = body - both + above;
        made(&self.body, &self.trimmed, Subtract, proofs, truth, what);
    }
}

/// The issue's shape at its sizes: a ring with a pin, the foot rounded, and the hole from 10 above
/// its mouth. Refused, sampled, before.
#[test]
fn a_tool_trimmed_by_the_body_cuts_through_the_round_beside_a_ring() {
    for r in [1.0, 3.0] {
        let h = Hole::of(Wall::Ring, r, 10.0, 2.5, 0.0);
        h.cut(Proofs::Sample, &format!("round {r}"));
        if r > 2.0 {
            h.cut(Proofs::Prove, &format!("round {r}"));
            let [body, tool, both, above] = h.v;
            let (b, t) = (&h.body, &h.trimmed);
            for (a, c, op, truth) in [
                (b, t, Union, body + tool - both),
                (t, b, Union, body + tool - both),
                (b, t, Intersect, both - above),
                (t, b, Subtract, tool - both),
            ] {
                made(a, c, op, Proofs::Sample, truth, "round 3");
            }
        }
    }
}

/// The hole nearer to the wall or to the pin: the tool holds a piece of the round that ends before
/// the round's other rim.
#[test]
fn a_tool_with_a_piece_of_the_round_cuts_beside_each_of_its_walls() {
    for wall in WALLS {
        for slide in [-2.0, 2.0] {
            let h = Hole::of(wall, 3.0, 10.0, 0.8, slide);
            h.cut(Proofs::Sample, &format!("{wall:?}, moved {slide}"));
        }
    }
}

/// `A - (B - A)` and `(A - B) + (A and B)` are `A`, and `A + (B - A)` is `A + B`.
#[test]
fn a_rounded_body_and_what_a_tool_leaves_of_it_go_together_again() {
    let h = Hole::of(Wall::Ring, 3.0, 10.0, 2.5, 0.0);
    let (a, b) = (&h.body, &h.tool);
    let [body, tool, both, _] = h.v;
    let sampled = |a: &Brep, b: &Brep, op, truth, what| made(a, b, op, Proofs::Sample, truth, what);
    let rest = sampled(b, a, Subtract, tool - both, "B - A");
    sampled(a, &rest, Subtract, body, "A - (B - A)");
    sampled(a, &rest, Union, body + tool - both, "A + (B - A)");
    let left = sampled(a, b, Subtract, body - both, "A - B");
    let common = sampled(a, b, Intersect, both, "A and B");
    sampled(&left, &common, Union, body, "(A - B) + (A and B)");
}
