// Written for solidcorex. Apache-2.0.
//! A fusion weld's cap along a line then a quarter arc (SolidCraft's
//! `weld_motion_tests::a_fusion_seam_follows_its_sheets`, row `PF2676`): a spherical cap at each
//! joint, the cap's section extruded along the line (a cylinder) and turned along the arc (a
//! torus whose tube is the cylinder's circle), all united one after another. Built where it is
//! drawn and again turned 37 degrees about (1, 2, 3) and moved by (10, -20, 5). And a stake
//! weld's cap over a half circle (row `PF2677`): two domes and a half torus.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// The operands' geometry and the closed forms the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::{RevolveOptions, Span, Turn};
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

/// A cap's section: its half width `r` and height `h` (a weld `w` wide: `0.5 w`, `0.08 w`).
#[derive(Clone, Copy)]
struct Cap {
    r: f64,
    h: f64,
}

/// The fusion seam's cap, 3 wide.
const SEAM: Cap = Cap { r: 1.5, h: 0.24 };
/// The stake's cap, 2.4 wide.
const STAKE: Cap = Cap { r: 1.2, h: 0.192 };

/// A rigid map: turned `angle` about `axis` through the origin, then moved by `shift`.
#[derive(Clone, Copy)]
struct Place {
    axis: [f64; 3],
    angle: f64,
    shift: [f64; 3],
}

impl Place {
    const HERE: Self = Self {
        axis: [0.0, 0.0, 1.0],
        angle: 0.0,
        shift: [0.0; 3],
    };
    fn there() -> Self {
        Self {
            axis: [1.0, 2.0, 3.0],
            angle: 37f64.to_radians(),
            shift: [10.0, -20.0, 5.0],
        }
    }
    fn turn(self, v: [f64; 3]) -> Vec3 {
        let l = (self.axis[0].powi(2) + self.axis[1].powi(2) + self.axis[2].powi(2)).sqrt();
        let k = [self.axis[0] / l, self.axis[1] / l, self.axis[2] / l];
        let (s, c) = self.angle.sin_cos();
        let kv = k[0] * v[0] + k[1] * v[1] + k[2] * v[2];
        let x = [
            k[1] * v[2] - k[2] * v[1],
            k[2] * v[0] - k[0] * v[2],
            k[0] * v[1] - k[1] * v[0],
        ];
        Vec3::new(
            v[0] * c + x[0] * s + k[0] * kv * (1.0 - c),
            v[1] * c + x[1] * s + k[1] * kv * (1.0 - c),
            v[2] * c + x[2] * s + k[2] * kv * (1.0 - c),
        )
    }
    fn point(self, p: [f64; 3]) -> Point3 {
        let t = self.turn(p);
        Point3::new(
            t.x + self.shift[0],
            t.y + self.shift[1],
            t.z + self.shift[2],
        )
    }
    fn frame(self, o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
        Frame::new(self.point(o), self.turn(z), self.turn(x)).unwrap()
    }
}

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

impl Cap {
    /// The radius of the dome's circle, centred at `(0, h - rho)` in the section.
    fn rho(self) -> f64 {
        (self.r * self.r + self.h * self.h) / (2.0 * self.h)
    }

    /// The whole section about its middle `s0` across: the base line and the dome's arc.
    fn whole(self, s0: f64) -> Region {
        let doc = Document::default();
        let c = p(s0, self.h - self.rho());
        let segs = vec![
            Segment::line(p(s0 - self.r, 0.0), p(s0 + self.r, 0.0)),
            Segment::arc(c, p(s0 + self.r, 0.0), p(s0 - self.r, 0.0), Sense::Forward),
        ];
        Region::new(segs, vec![], doc.resolution()).unwrap()
    }

    /// The half section from the axis out.
    fn half(self) -> Region {
        let doc = Document::default();
        let c = p(0.0, self.h - self.rho());
        let segs = vec![
            Segment::line(p(0.0, 0.0), p(self.r, 0.0)),
            Segment::arc(c, p(self.r, 0.0), p(0.0, self.h), Sense::Forward),
            Segment::line(p(0.0, self.h), p(0.0, 0.0)),
        ];
        Region::new(segs, vec![], doc.resolution()).unwrap()
    }

    /// The dome standing on the plane z = `z` at `j`.
    fn dome(self, at: Place, j: [f64; 2], z: f64) -> Brep {
        // frame y is the axis (up), x across
        let frame = at.frame([j[0], j[1], z], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
        revolve(&self.half(), &frame, Turn::Full)
    }
}

fn revolve(region: &Region, frame: &Frame, turn: Turn) -> Brep {
    let doc = Document::default();
    scx_make::revolve_with(
        region,
        frame,
        turn,
        RevolveOptions { join_arcs: false },
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The cap's pieces in the order the weld unites them: the three joints' domes, the line's
/// cylinder from (-10, 0) to the origin and the arc's torus about (0, 5) to (5, 5), on the
/// plane z = 2.5.
fn pieces(at: Place) -> Vec<Brep> {
    let z = 2.5;
    let doc = Document::default();
    let mut out = Vec::new();
    for j in [[-10.0, 0.0], [0.0, 0.0], [5.0, 5.0]] {
        out.push(SEAM.dome(at, j, z));
    }
    let frame = at.frame([-10.0, 0.0, z], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(10.0));
    out.push(
        scx_make::extrude(&SEAM.whole(0.0), &frame, span, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body,
    );
    // about the upright through (0, 5): x radial towards the origin, y up, z = x cross y
    let frame = at.frame([0.0, 5.0, z], [-1.0, 0.0, 0.0], [0.0, -1.0, 0.0]);
    // the weld's normal points down into the sheets, so its left turn about it is the three
    // quarters from the origin round by -x and +y to (5, 5)
    let turn = Turn::Partial {
        from: -3.0 * core::f64::consts::FRAC_PI_2,
        to: 0.0,
    };
    out.push(revolve(&SEAM.whole(5.0), &frame, turn));
    out
}

fn united(bodies: &[Brep]) -> Brep {
    let doc = Document::default();
    let (first, rest) = bodies.split_first().unwrap();
    let mut cur = first.clone();
    for (k, b) in rest.iter().enumerate() {
        cur = boolean(&cur, b, BooleanOp::Union, &mut PlainCx::new().cx(&doc))
            .unwrap_or_else(|e| panic!("step {k}: {e}"))
            .body;
    }
    cur
}

fn volume(b: &Brep) -> f64 {
    let accuracy = RelAccuracy::new(1e-12).unwrap();
    let (scratch, budget) = (&mut Scratch::new(), &mut Budget::unlimited());
    scx_mass::volume(b, accuracy, scratch, budget, &Stop::new())
        .unwrap()
        .value
}

/// The union's volume: every piece stands on the plane z = 2.5 as a height field of its
/// distance `d` from its line, circle or joint (`sqrt(rho^2 - d^2) - (rho - H)` for `d <= R`),
/// so the union is the height of the least distance, integrated over the plane by adaptive
/// Simpson to `1e-11` (an independent C program; the last two refinements agree to `3e-12`).
const VOLUME: f64 = 15.893_821_792_82;

/// Row PF2676: here and turned, the union builds, a Full-clean solid of the same faces, at the
/// volume of its height field. Turned, the cylinder's and the torus's numbers stand a rounding
/// off the touching pair's (radii `1.4e-14` apart): before, no closed form took them and the
/// general method refused the whole region after about 100 s.
#[test]
fn a_fusion_cap_along_a_line_and_three_quarters_round_unites() {
    for at in [Place::HERE, Place::there()] {
        let body = united(&pieces(at));
        let faces = body.faces().count();
        assert_eq!(faces, 6, "base, two end caps, cylinder, torus, middle cap");
        solid_at(&body, VOLUME);
    }
}

/// The stake's cap over a half circle of radius 10 about the origin, from (10, 0) round by -y
/// to (-10, 0), on the plane z = 1: a dome at each end (two lumps), then the half torus.
fn stake_pieces(at: Place) -> Vec<Brep> {
    let z = 1.0;
    let mut out = vec![
        STAKE.dome(at, [10.0, 0.0], z),
        STAKE.dome(at, [-10.0, 0.0], z),
    ];
    // about the upright through the origin: x radial to (10, 0), y up
    let frame = at.frame([0.0, 0.0, z], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let turn = Turn::Partial {
        from: -core::f64::consts::PI,
        to: 0.0,
    };
    out.push(revolve(&STAKE.whole(10.0), &frame, turn));
    out
}

/// The stake cap's volume by Pappus: the section's area swept half round at its centroid's
/// radius 10 (the section is even about it), and one whole dome (the two halves outside the
/// torus): `10 pi (rho^2 acos((rho - h) / rho) - (rho - h) r) + pi h^2 (3 rho - h) / 3`.
fn stake_volume() -> f64 {
    let Cap { r, h } = STAKE;
    let rho = STAKE.rho();
    let area = rho * rho * ((rho - h) / rho).acos() - (rho - h) * r;
    let pi = core::f64::consts::PI;
    10.0 * pi * area + pi * h * h * (3.0 * rho - h) / 3.0
}

/// A Full-clean solid at `want`, to the rounding of the volume's evaluation.
fn solid_at(body: &Brep, want: f64) {
    let doc = Document::default();
    let report = scx_check::check(body, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    let v = volume(body);
    assert!((v - want).abs() <= 1e-12 * want, "{v} against {want}");
}

/// The stake cap built here, and turned: a solid at its closed-form volume (a guard for the
/// read-back case below, which these never failed).
#[test]
fn a_stake_cap_over_a_half_circle_unites() {
    for at in [Place::HERE, Place::there()] {
        let body = united(&stake_pieces(at));
        assert_eq!(body.faces().count(), 4, "base, torus, two dome halves");
        solid_at(&body, stake_volume());
    }
}

fn read(text: &str) -> Brep {
    scx_record::read_text(text, &Document::default(), scx_record::Limits::default()).unwrap()
}

/// Row PF2677 (SolidCraft's `weld_stake::tests::an_arc_over_a_ring_web_is_snapped_to_the_web_s_radius`):
/// the stake cap's two domes and half torus as SolidCraft made them, their frames a rounding off
/// the axes. The first dome's base circle meets the torus's base end at a vertex an ulp past
/// `pi` on the circle; read a period on, from `2 pi`, the copy fell a rounding past `3 pi`, the
/// end of the span, so the circle's half on the torus's base was left without that end, never
/// imprinted, and the result's draft did not close (`BooleanDefect::Build`).
#[test]
fn a_stake_cap_as_solidcraft_made_it_unites() {
    let domes = read(include_str!("data/stake_domes.scx.txt"));
    let torus = read(include_str!("data/stake_half_torus.scx.txt"));
    let body = united(&[domes, torus]);
    assert_eq!(body.faces().count(), 4, "base, torus, two dome halves");
    solid_at(&body, stake_volume());
}
