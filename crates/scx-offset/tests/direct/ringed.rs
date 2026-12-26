// Written for solidcorex. Apache-2.0.
//! The island a tilted ring groove leaves in a flat, moved along its normal (PR #362).
use super::*;
use scx_brep::op::{NoTrace, Proofs, Settings};

/// Whether the groove's wall is written as a net.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Net {
    None,
    Torus,
}

/// A ring groove cut into the top of a block at `top`: the torus `ring`, `tube` about `centre`
/// (z only), its axis tilted by `tilt` toward `-x`, its seams turned by `spin` about that axis.
#[derive(Clone, Copy, Debug)]
struct Groove {
    ring: f64,
    tube: f64,
    centre: f64,
    tilt: f64,
    spin: f64,
    chamfer: bool,
    net: Net,
}

const TOP: f64 = 9.5;
const PLAIN: Groove = Groove {
    ring: 7.,
    tube: 2.,
    centre: 9.,
    tilt: 0.06,
    spin: 0.,
    chamfer: false,
    net: Net::None,
};

/// `f` in `proofs`, nets kept as nets.
fn under<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, stop, mut scratch) = (Document::default(), Stop::new(), Scratch::new());
    let settings = Settings::new()
        .with_proofs(proofs)
        .with_geometry_promotion_disabled(true);
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

impl Groove {
    fn body(self, cx: &mut Cx<'_>) -> Brep {
        let half = self.ring + self.tube + 2.;
        let deep = 2. * (self.tube + self.ring * self.tilt.abs()) + 6.;
        let mut b = scx_make::block(
            &frame(-half, -half - 0.625, TOP - deep),
            [mm(2. * half + 1.), mm(2. * half + 1.25), mm(deep)],
            cx,
        )
        .unwrap()
        .body;
        if self.chamfer {
            let edge = b
                .edges()
                .find(|e| {
                    let on = |p: Point3| (p.x + half).abs() < 1e-9 && (p.z - TOP).abs() < 1e-9;
                    on(e.start().point()) && on(e.end().point())
                })
                .unwrap()
                .id();
            let ask = BlendAsk {
                edges: vec![edge],
                size: Size::Radius(mm(0.5)),
                section: Section::Chord,
            };
            b = scx_blend::blend(&b, &[ask], cx).unwrap().done.body;
        }
        let (s, c) = scx_num::fmath::sin_cos(self.tilt);
        let (ss, cs) = scx_num::fmath::sin_cos(self.spin);
        let axes = Frame::new(
            Point3::new(1., 0., self.centre),
            Vec3::new(-s, 0., c),
            Vec3::new(c * cs, ss, s * cs),
        )
        .unwrap();
        let tool = scx_make::torus(&axes, mm(self.ring), mm(self.tube), cx)
            .unwrap()
            .body;
        let b = scx_boolean::boolean(&b, &tool, scx_boolean::BooleanOp::Subtract, cx)
            .unwrap()
            .body;
        let walls: Vec<FaceId> = b
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Torus(_)))
            .map(scx_brep::Face::id)
            .collect();
        match self.net {
            Net::None => b,
            Net::Torus => scx_bodyq::nurbs_twin_of(&b, &walls).unwrap().body,
        }
    }
}

/// The island: the one-loop face whose vertices are all inside the groove at the top.
fn island(b: &Brep, g: Groove) -> FaceId {
    b.faces()
        .find(|f| {
            f.loops().count() == 1
                && f.uses().all(|u| {
                    let p = u.start().point();
                    (p.z - TOP).abs() < 1e-6 && scx_num::fmath::hypot(p.x - 1., p.y) < g.ring
                })
        })
        .unwrap()
        .id()
}

/// The island of `g` moved by each of `strokes` and back: a clean solid each way, by the volume
/// given with it (mm3), which is the island's plan area integrated over the stroke, outside the
/// kernel, from the torus's equation, and the same at half the steps.
fn strokes(g: Groove, strokes: &[(f64, f64)]) {
    for proofs in [Proofs::Sample, Proofs::Prove] {
        under(proofs, |cx| {
            let b = g.body(cx);
            let f = island(&b, g);
            let start = valid(&b, cx);
            for &(by, want) in strokes {
                let what = format!("{proofs:?} {g:?} {by}");
                let to = |b: &Brep, f: &[FaceId], by: f64, cx: &mut Cx<'_>| {
                    scx_local::move_faces(b, f, Motion::Offset(mm(by)), cx)
                        .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                };
                let there = to(&b, &[f], by, cx);
                assert_eq!(there.body.faces().len(), b.faces().len(), "{what}");
                let got = valid(&there.body, cx) - start;
                assert!((got - want).abs() < 1e-7, "{what}: {got} for {want}");
                let kept = there.changes.faces.kept(f);
                assert_eq!(kept.len(), 1, "{what}");
                let back = to(&there.body, &kept, -by, cx);
                assert!((valid(&back.body, cx) - start).abs() < 1e-7, "{what}");
            }
        });
    }
}

#[test]
fn an_island_moves_by_the_volume_of_its_stroke() {
    let want = [
        (-0.1, -8.074_387_117_5),
        (0.25, 20.607_738_460_4),
        (-0.5, -39.867_421_051_6),
        (0.5, 42.090_833_841_5),
    ];
    strokes(PLAIN, &want);
    let chamfer = true;
    strokes(Groove { chamfer, ..PLAIN }, &want[3..]);
}

/// The torus's seam lies where the groove is, and its crossing is read, not turned away: at a
/// quarter turn main could not tell the loops apart either.
#[test]
fn an_island_moves_wherever_the_ring_s_seam_lies() {
    let spin = core::f64::consts::FRAC_PI_2;
    let want = [(-0.5, -39.867_421_051_6), (0.5, 42.090_833_841_5)];
    strokes(Groove { spin, ..PLAIN }, &want);
}

/// The more slender the ring, the shorter a trim piece must be before its box leaves the
/// tube's centre: three halvings are enough at 7 to 2 but not at 28 to 1.
#[test]
fn an_island_in_a_slender_ring_moves_both_ways() {
    let g = Groove {
        ring: 56.,
        centre: 9.3,
        tilt: 1.2 / 56.,
        ..PLAIN
    };
    strokes(g, &[(-0.2, -1_845.290_874_668), (0.2, 1_847.280_017_367)]);
}

/// The groove's wall written as a net.
#[test]
fn an_island_beside_a_net_groove_moves() {
    let net = Net::Torus;
    strokes(
        Groove { net, ..PLAIN },
        &[(-0.5, -39.867_421_051_6), (0.5, 42.090_833_841_5)],
    );
}
