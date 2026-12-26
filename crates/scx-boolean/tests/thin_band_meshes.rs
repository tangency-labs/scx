// Written for solidcorex. Apache-2.0.
//! The display mesh of a thin band between a round rim and a slanted cut, its wall stored as a
//! net (PF8206): a cylinder or cone about z from z = 0, cut by a plane that passes the rim a few
//! microns up. The wall was left out (`Refinement`) at fine chords: each point put into the
//! triangulation made the next cell of the lattice fail, a column a round, past the rounds.
//! Volume and areas in closed form.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{cos, hypot, sin, tan};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_tess::{DisplayMesh, TessSpec, display_mesh};
use scx_testkit::bodies::made::{block, cone, cylinder};
use scx_testkit::mesh as oracle;

/// A wall of radius `R + k z`, `R = 10`, over the disc at z = 0, cut by the plane through
/// `(0, 0, z0)` tilted `tilt` towards `towards`; its rims are 0.003 apart at the closest point.
struct Band {
    k: f64,
    tilt: f64,
    towards: f64,
}

const R: f64 = 10.0;

impl Band {
    fn z0(&self) -> f64 {
        0.003 + tan(self.tilt) * R
    }

    /// Volume, the whole area and the wall's.
    ///
    /// The cut's shadow along z is `r = p + e x`, `p = R + k z0`, `e = k tan(tilt)`: an ellipse of
    /// area `pi p^2 / (1 - e^2)^(3/2)`. The solid is the cone over the cut from the apex less the
    /// cone over the disc, and the wall's area its shadow's by the slope. At `k = 0` the wall
    /// unrolls to a sine of mean height `z0`.
    fn truth(&self) -> (f64, f64, f64) {
        let (m, z0, k) = (tan(self.tilt), self.z0(), self.k);
        let base = PI * R * R;
        let slope = (1.0 + m * m).sqrt();
        if k == 0.0 {
            let wall = 2.0 * PI * R * z0;
            return (base * z0, base + base * slope + wall, wall);
        }
        let (p, e) = (R + k * z0, k * m);
        let q = 1.0 - e * e;
        let shadow = PI * p * p / (q * q.sqrt());
        let wall = (shadow - base).abs() * (1.0 + k * k).sqrt() / k.abs();
        let volume = (shadow * p - base * R) / (3.0 * k);
        (volume, base + shadow * slope + wall, wall)
    }

    fn body(&self) -> Brep {
        let doc = Document::default();
        let mm = Length::from_mm;
        let m = tan(self.tilt);
        let top = (self.z0() + m * R) / (1.0 - self.k * m);
        let h = 1.5 * top + 0.5;
        let up = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let solid = if self.k == 0.0 {
            cylinder(&up, mm(R), mm(h), &doc).unwrap().body
        } else {
            let ends = [mm(R), mm(R + self.k * h)];
            cone(&up, ends, mm(h), &doc).unwrap().body
        };
        let (c, s) = (cos(self.tilt), sin(self.tilt));
        let d = Vec3::new(cos(self.towards), sin(self.towards), 0.0);
        let n = Vec3::new(-s * d.x, -s * d.y, c);
        let x = Vec3::new(c * d.x, c * d.y, s);
        let l = 4.0 * (R + self.k.abs() * h);
        let corner = Point3::new(0.0, 0.0, self.z0()) - x * l - n.cross(x) * l;
        let above = Frame::new(corner, n, x).unwrap();
        let tool = block(&above, [mm(2.0 * l), mm(2.0 * l), mm(l)], &doc)
            .unwrap()
            .body;
        boolean(
            &solid,
            &tool,
            BooleanOp::Subtract,
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body
    }
}

/// `b` with its one curved face as its exact net in the same `uv`, and that face's index.
fn twin(b: &Brep) -> (Brep, usize) {
    let mut d = b.edit();
    let mut walls = b
        .faces()
        .filter(|f| !matches!(f.surface(), Surface::Plane(_)));
    let wall = walls.next().unwrap();
    assert!(walls.next().is_none());
    let net = wall.surface().to_nurbs(&wall.uv_box().unwrap()).unwrap();
    d.face_mut(wall.id()).unwrap().surface = Surface::Nurbs(Arc::new(net));
    let at = wall.id().index();
    (d.finish(&Document::default()).unwrap().0, at)
}

/// The display mesh of `b`, every face in it, closed, with no fold.
fn shown(b: &Brep, chord: f64) -> (DisplayMesh, oracle::Mesh) {
    let spec = TessSpec::new(Length::from_mm(chord), b.resolution()).unwrap();
    let (d, stats) = display_mesh(b, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap();
    assert!(stats.unmeshed.is_empty(), "{chord}: {:?}", stats.unmeshed);
    assert!(stats.lenient.is_empty(), "{chord}: {:?}", stats.lenient);
    let on = oracle::Surfaces {
        face: d.face_of().iter().map(|f| f.index()).collect(),
        normals: d
            .normals()
            .iter()
            .map(|n| n.map(|n| [n.x, n.y, n.z]))
            .collect(),
    };
    let o = oracle::Mesh {
        vertices: d.positions().iter().map(|q| [q.x, q.y, q.z]).collect(),
        triangles: d.triangles().to_vec(),
    };
    assert_eq!(
        oracle::body_violations(&o, &on, oracle::Limits::default()),
        vec![],
        "{chord}"
    );
    (d, o)
}

#[test]
fn a_thin_bands_wall_stored_as_a_net_is_shown() {
    for (k, tilt, towards, parts) in [
        (0.0, 0.12, 0.75, [0.001, 0.0005]),
        (0.0, 0.25, 2.4, [0.0005, 0.0002]),
        (-0.5, 0.25, 2.4, [0.0005, 0.0002]),
        (3.0, 0.25, 2.4, [0.0005, 0.0002]),
    ] {
        let band = Band { k, tilt, towards };
        let (volume, area, wall) = band.truth();
        let own = band.body();
        let (net, at) = twin(&own);
        for b in [&own, &net] {
            for part in parts {
                let chord = part * R;
                let (d, o) = shown(b, chord);
                let gap = oracle::volume_gap(&o, volume, oracle::chord_bound(chord, area));
                assert!(gap.holds(), "k {k} chord {chord}: {gap:?}");
                // The wall's own area: a triangle within the chord of the wall loses at most a
                // strip a chord wide along the two rims, each under 2 pi times the widest radius.
                let mut got = 0.0;
                let mut widest = 0.0_f64;
                for (t, f) in d.triangles().iter().zip(d.face_of()) {
                    if f.index() == at {
                        let [a, b, c] = t.map(|i| d.positions()[i as usize]);
                        got += 0.5 * (b - a).cross(c - a).length();
                        for p in [a, b, c] {
                            widest = widest.max(hypot(p.x, p.y));
                        }
                    }
                }
                let off = (got - wall).abs();
                assert!(
                    off <= 4.0 * PI * widest * chord,
                    "k {k} chord {chord}: wall {got}, {wall}"
                );
            }
        }
    }
}

/// Two stored bodies whose net faces the same refinement has to keep whole: a coiled wire, whose
/// face closes on itself (a side inside it can join the two copies of its seam), and a railed
/// loft's shell, a row of whose lattice stands a rounding off the knot line beside it (three of
/// its points make a needle facing away, turned by a flip).
#[test]
fn a_coil_and_a_railed_loft_stay_whole() {
    for (text, part) in [
        (
            include_str!("../../scx-mass/tests/data/pf1779/coil-wire-control.txt"),
            0.002,
        ),
        (
            include_str!("../../scx-mass/tests/data/pf2951/pin-railed-loft-shell.txt"),
            0.0005,
        ),
    ] {
        let b = scx_record::read_text(text, &Document::default(), scx_record::Limits::default())
            .unwrap();
        let bx = b.bounding_box().unwrap();
        shown(&b, part * (bx.max() - bx.min()).length());
    }
}
