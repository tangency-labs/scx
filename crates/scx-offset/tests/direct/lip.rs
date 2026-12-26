// Written for solidcorex. Apache-2.0.
//! One plane beside a leant ring groove tilted and put back, the groove's seam a circle that the
//! plane cuts at both lips: 22 x 23.25 x 18.5 stock with its top at z = 9.25, less a torus (7, 2)
//! about an axis through (1, 0, 9), upright or leant by [`LEAN`] towards -x.

use super::*;
use scx_brep::op::{NoTrace, Settings};
use scx_num::cert::Proofs;
use scx_num::fmath::{atan2, cos, sin, sin_cos, tan};
use std::f64::consts::PI;

const LEAN: f64 = 0.06;
const TOP: f64 = 9.25;

/// Points and weights of Gauss's rule with `N` points on [-1, 1].
fn gauss<const N: u32>() -> Vec<(f64, f64)> {
    let n = f64::from(N);
    (0..N)
        .map(|i| {
            let mut x = cos(PI * (f64::from(i) + 0.75) / (n + 0.5));
            let mut slope = 1.;
            for _ in 0..20 {
                let (mut before, mut p) = (1., x);
                for k in 2..=N {
                    let k = f64::from(k);
                    (before, p) = (p, ((2. * k - 1.) * x * p - (k - 1.) * before) / k);
                }
                slope = n * (x * p - before) / (x * x - 1.);
                x -= p / slope;
            }
            (x, 2. / ((1. - x * x) * slope * slope))
        })
        .collect()
}

/// The volume under the ring's plane outside the tube's centre cylinder and under the island's
/// inside it, less the tube leant by `lean`, by quadrature. A plane is z = [`TOP`] + h + a x, given as (h, a).
fn volume(lean: f64, ring: (f64, f64), island: (f64, f64)) -> f64 {
    let (s, c) = sin_cos(lean);
    // over the torus's own plane, r cos(turn) out along its x: a height along its axis and a slope
    let over = |(h, a): (f64, f64)| {
        let k = c + a * s;
        ((TOP + h + a - 9.) / k, (a * c - s) / k)
    };
    let (ring_on, island_on) = (over(ring), over(island));
    let mut v = 22. * 23.25 * (18.5 + ring.0) + 49. * PI * (island_on.0 - ring_on.0);
    let rule = gauss::<24>();
    let turns = 360;
    for i in 0..turns {
        let turn = 2. * PI * f64::from(i) / f64::from(turns);
        for (out, (h, slope)) in [(1., ring_on), (-1., island_on)] {
            // the tube's half disc r = 7 + out * t, below w = m + g * t up to t = sin(leave) * 2,
            // where that line leaves the disc, and the whole of it or nothing past there
            let (m, g) = (h + 7. * slope * cos(turn), out * slope * cos(turn));
            let q = 1. + g * g;
            let t = ((m * m * g * g - q * (m * m - 4.)).sqrt() - m * g) / q;
            let leave = atan2(t, (4. - t * t).sqrt());
            let full = m + 2. * g > 0.;
            for (from, to, past) in [(0., leave, false), (leave, PI / 2., true)] {
                for &(x, w) in &rule {
                    let at = 0.5 * (from + to) + 0.5 * (to - from) * x;
                    let (t, half) = (2. * sin(at), 2. * cos(at));
                    let tall = match (past, full) {
                        (false, _) => m + g * t + half,
                        (true, true) => 2. * half,
                        (true, false) => 0.,
                    };
                    v -= w * (to - from) * (7. + out * t) * tall * half * PI / f64::from(turns);
                }
            }
        }
    }
    v
}

/// The stock with the groove leant by `lean`, its seam turned by `spin` about the groove's axis, with the plane round the
/// groove and the one inside it.
fn grooved(lean: f64, spin: f64, cx: &mut Cx<'_>) -> (Brep, [FaceId; 2]) {
    let size = [mm(22.), mm(23.25), mm(18.5)];
    let block = scx_make::block(&frame(-11., -11.625, -TOP), size, cx)
        .unwrap()
        .body;
    let (s, c) = sin_cos(lean);
    let on = Frame::new(
        Point3::new(1., 0., 9.),
        Vec3::new(-s, 0., c),
        Vec3::new(c, 0., s),
    );
    let on = on.unwrap().turned(spin).unwrap();
    let tool = scx_make::torus(&on, mm(7.), mm(2.), cx).unwrap().body;
    let b = scx_boolean::boolean(&block, &tool, scx_boolean::BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    let top = |loops: usize| {
        let mut on_top = b.faces().filter(|f| {
            matches!(f.surface(), Surface::Plane(p) if p.frame().z().as_vec().z > 0.99)
                && f.loops().count() == loops
        });
        on_top.next().unwrap().id()
    };
    let faces = [top(2), top(1)];
    (b, faces)
}

/// Tilts the ring's plane, then the island's, about the line at x = `pivot` for each (pivot, angle)
/// of `by`, and puts each back: both volumes by [`volume`], no edge lost.
fn tilts_and_comes_back(proofs: Proofs, (lean, spin): (f64, f64), by: &[(f64, f64)]) {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let flat = (0., 0.);
    let (b, faces) = grooved(lean, spin, cx);
    let whole = volume(lean, flat, flat);
    assert!((valid(&b, cx) - whole).abs() < 1e-6);
    for (which, face) in faces.into_iter().enumerate() {
        for &(pivot, angle) in by {
            let said = format!("{proofs:?} lean {lean} {spin} face {which} {pivot} {angle}");
            let at = Point3::new(pivot, 0., TOP);
            let tilt = Affine::rotation(at, Vec3::Y, angle).unwrap();
            let old = b.face(face).unwrap().surface().clone();
            let new = old.transformed(&tilt).unwrap().0;
            let mut put = |b: &Brep, s: Surface| {
                let done = scx_local::replace_faces(b, &[(face, s)], cx);
                let done = done.unwrap_or_else(|e| panic!("{said}: {e:?}")).body;
                assert_eq!(done.edges().len(), b.edges().len(), "{said}");
                (valid(&done, cx), done)
            };
            let slope = -tan(angle);
            let turned = (-slope * pivot, slope);
            let want = if which == 0 {
                volume(lean, turned, flat)
            } else {
                volume(lean, flat, turned)
            };
            let (got, up) = put(&b, new);
            assert!((got - want).abs() < 1e-6, "{said}: {got} {want}");
            let (got, _) = put(&up, old);
            assert!((got - whole).abs() < 1e-6, "{said}: {got} {whole}");
        }
    }
}

const BOTH: [Proofs; 2] = [Proofs::Prove, Proofs::Sample];

/// The seam's circle reaches the rim of the ring's plane and the island's, where the planes climb
/// most. The line they turn about runs through the groove, so one lip rises and the other sinks.
#[test]
fn a_plane_beside_a_leant_groove_tilts_and_comes_back() {
    for proofs in BOTH {
        tilts_and_comes_back(proofs, (LEAN, 0.), &[(8., -0.01), (8., 0.01)]);
    }
    // the seam off to the side of the climb
    tilts_and_comes_back(Proofs::Prove, (LEAN, 0.7), &[(8., -0.01)]);
}

/// With the seam's end on the wrong lip this was a clean solid of 9391.93, not 9096.27.
#[test]
fn a_plane_beside_an_upright_groove_tilts_and_comes_back() {
    for proofs in BOTH {
        tilts_and_comes_back(proofs, (0., 0.), &[(8., -0.02)]);
    }
}
