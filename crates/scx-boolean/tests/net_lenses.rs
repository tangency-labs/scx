// Written for solidcorex. Apache-2.0.
//! Two rods stored as nets that cross and share a small closed lens keep it under
//! `Proofs::Sample` (row PF9670). The deepest place of the lens lies on a knot line of both
//! walls, so its edge crosses inner knot lines alone: no side of a wall and no ray from the
//! deepest place meets it, and no local solve from the middles of pieces twenty millimetres
//! wide lands on it. The rods' common part was empty and their difference the whole rod, with
//! nothing recorded.
//!
//! Truth: near the contact the walls part from each other by the depth `d` less the quadratic
//! form `n_a n_a^T / 2 r_a + n_b n_b^T / 2 r_b`, of determinant `sin^2(t) / 4 r_a r_b`, so the
//! lens holds `pi d^2 sqrt(r_a r_b) / sin t`, to a share of order `d / r_b`.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// The closed form the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_mass::{MassSpec, RelAccuracy};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::cylinder;

const RADII: [f64; 2] = [12.5, 5.0];

/// A rod of radius `r` about the line through `(x, 0, 0)` along `along`, 20 mm either way, its
/// seam a quarter turn or less from the contact, as a net.
fn net_rod(x: f64, along: Vec3, r: f64) -> Brep {
    let o = Point3::new(x, 0.0, 0.0) - along * 20.0;
    let frame = Frame::new(o, along, along.cross(Vec3::X)).unwrap();
    let doc = Document::default();
    let rod = cylinder(&frame, Length::from_mm(r), Length::from_mm(40.0), &doc).unwrap();
    scx_bodyq::nurbs_twin(&rod.body, &[]).unwrap().body
}

fn sampled(a: &Brep, b: &Brep, op: BooleanOp, tag: &str) -> Brep {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(Proofs::Sample);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = boolean(a, b, op, &mut cx).unwrap_or_else(|e| panic!("{tag} {op:?}: {e:?}"));
    done.body
}

fn shape(b: &Brep) -> (usize, usize) {
    let solids = b.regions().filter(|r| r.is_solid()).count();
    (solids, b.faces().count())
}

#[test]
fn crossing_net_rods_keep_their_lens_when_sampled() {
    let [ra, rb] = RADII;
    for degrees in [30.0_f64, 90.0] {
        for depth in [2e-5, 1e-3] {
            let tag = format!("{degrees} degrees, {depth} deep");
            let (s, c) = degrees.to_radians().sin_cos();
            let a = net_rod(0.0, Vec3::Z, ra);
            let b = net_rod(ra + rb - depth, Vec3::new(0.0, s, c), rb);
            let lens = PI * depth * depth * (ra * rb).sqrt() / s;
            for [x, y] in [[&a, &b], [&b, &a]] {
                let common = sampled(x, y, BooleanOp::Intersect, &tag);
                assert_eq!(shape(&common).0, 1, "{tag}");
                let spec = MassSpec::new(RelAccuracy::new(1e-9).unwrap())
                    .with_about(Point3::new(ra, 0.0, 0.0));
                let mut budget = Budget::unlimited();
                let m = scx_mass::mass(
                    &common,
                    &spec,
                    &mut Scratch::new(),
                    &mut budget,
                    &Stop::new(),
                );
                let volume = m.unwrap().volume;
                assert!(
                    (volume - lens).abs() <= 1e-2 * lens,
                    "{tag}: volume {volume} against {lens}"
                );
                // A dent in the first rod's wall, and the two rods one solid through the lens.
                let (whole, both) = (shape(x), shape(x).1 + shape(y).1);
                let cut = shape(&sampled(x, y, BooleanOp::Subtract, &tag));
                assert_eq!(cut.0, 1, "{tag}");
                assert!(cut.1 > whole.1, "{tag}: {} faces, no dent", cut.1);
                let union = shape(&sampled(x, y, BooleanOp::Union, &tag));
                assert_eq!(union.0, 1, "{tag}");
                assert!(union.1 >= both, "{tag}: {} faces", union.1);
            }
        }
    }
}
