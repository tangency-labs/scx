// Written for solidcorex. Apache-2.0.
//! Row PF7687: a shell of a block with a closed spline outline, its top rim rounded and its side
//! drafted after (a body of the CAD acid tests, github.com/theironchef/cad-acid-tests,
//! Apache-2.0, built here from its dimensions). The offset of the drafted wall is a net with
//! creases, so the round moves in place on it; on the wall not drafted it is made again.
//!
//! Every horizontal section of these bodies is the outline offset in its plane by some `d(z)`,
//! of area `A0 + L0 d + pi d^2`. The expected volumes are that area integrated over the height,
//! with the outline's area `A0 = 7371.152744` and length `L0 = 315.981424` by Gauss quadrature
//! of its cubics, all outside the kernel.

#![allow(
    missing_docs,
    clippy::unwrap_used,
    clippy::panic,
    clippy::print_stderr,
    clippy::indexing_slicing
)]

use std::f64::consts::PI;

use scx_blend::{BlendAsk, Size, blend};
use scx_bodyq::nurbs_twin_of;
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, Face, FaceId, Use};
use scx_make::Span;
use scx_num::budget::Stop;
use scx_num::cert::{Basis, Owed};
use scx_num::fmath::{acos, cos, hypot, sin, tan};
use scx_num::frame::Sense;
use scx_num::vector3d::{Point3, UnitVec3};
use scx_offset::{Join, OffsetError, draft_faces, shell};
use scx_planar::spline::{Closure, fit_beziers};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;
use scx_surface::{Plane, Surface};

use crate::sc_b11::{at, chain, edges_at, face_at, fillet, mm, p2, sound, vol, with_cx};

const OUTLINE: [[f64; 2]; 9] = [
    [60.0, 0.0],
    [42.0, 30.0],
    [0.0, 40.0],
    [-42.0, 30.0],
    [-60.0, 0.0],
    [-42.0, -28.0],
    [0.0, -35.0],
    [42.0, -28.0],
    [60.0, 0.0],
];

type Bezier = [[f64; 2]; 4];

fn outline() -> Vec<Bezier> {
    let pts: Vec<_> = OUTLINE.iter().map(|p| p2(p[0], p[1])).collect();
    fit_beziers(&pts, Closure::Closed)
        .unwrap()
        .into_iter()
        .map(|b| b.map(|p| [p.x, p.y]))
        .collect()
}

/// The block 25 high.
fn block() -> Brep {
    let segs: Vec<Segment> = outline()
        .into_iter()
        .map(|b| {
            let [a, b, c, d] = b.map(|p| p2(p[0], p[1]));
            Segment::cubic(a, b, c, d)
        })
        .collect();
    let joins = vec![vec![true; segs.len()]];
    with_cx(|cx| {
        let r = Region::new(segs, vec![], cx.doc.resolution()).unwrap();
        let over = Span::new(mm(0.0), mm(25.0));
        scx_make::extrude_joined(&r, &joins, &at([0.0; 3]), over, cx).unwrap()
    })
    .body
}

/// The block, its top rim rounded 3.
fn rounded() -> Brep {
    fillet(&block(), &[[60.0, 0.0, 25.0]], 3.0)
}

fn under<T>(settings: Settings, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// `b` with its side drafted `deg` about its bottom plane.
fn drafted_under(settings: Settings, b: &Brep, deg: f64) -> Brep {
    let side = face_at(b, [60.0, 0.0, 5.0]);
    let neutral = Plane::new(at([0.0; 3]));
    let lean = deg.to_radians();
    under(settings, |cx| {
        draft_faces(
            b,
            &[side],
            &neutral,
            UnitVec3::Z,
            scx_local::DraftAngle::FromPull(lean),
            cx,
        )
    })
    .unwrap()
    .body
}

fn drafted(b: &Brep, deg: f64) -> Brep {
    drafted_under(Settings::new(), b, deg)
}

fn hollowed_under(
    settings: Settings,
    b: &Brep,
    open: &[FaceId],
    t: f64,
) -> Result<Brep, OffsetError> {
    under(settings, |cx| {
        shell(b, open, mm(-t), Join::Extend, cx).map(|d| d.body)
    })
}

fn hollowed(b: &Brep, open: &[FaceId], t: f64, proofs: Proofs) -> Result<Brep, OffsetError> {
    hollowed_under(Settings::new().with_proofs(proofs), b, open, t)
}

/// What the edges of `b` owe.
fn owes(b: &Brep) -> Vec<Owed> {
    let mut out: Vec<Owed> = b
        .edges()
        .filter_map(|e| match e.accuracy()?.basis {
            Basis::Sampled { owed } => Some(owed),
            _ => None,
        })
        .collect();
    out.sort_by_key(|o| format!("{o:?}"));
    out.dedup();
    out
}

/// How far `p` lies outside the outline (negative inside), read on its cubics here.
fn outside(outline: &[Bezier], p: [f64; 2]) -> f64 {
    let at = |b: &Bezier, t: f64| {
        let s = 1.0 - t;
        let of = |k: usize| {
            let [a, b, c, d] = b.map(|q| q[k]);
            let (ab, bc, cd) = (s * a + t * b, s * b + t * c, s * c + t * d);
            let (l, r) = (s * ab + t * bc, s * bc + t * cd);
            (s * l + t * r, 3.0 * (r - l))
        };
        let ((x, dx), (y, dy)) = (of(0), of(1));
        ([x - p[0], y - p[1]], [dx, dy])
    };
    let mut best = (f64::INFINITY, 0.0);
    let mut foot = |b: &Bezier, t: f64| {
        let (q, d) = at(b, t);
        let far = hypot(q[0], q[1]);
        if far < best.0 {
            // the outline runs counter-clockwise: outside is on its right
            let right = -(q[0] * d[1] - q[1] * d[0]);
            best = (far, far.copysign(right));
        }
    };
    for b in outline {
        // the foot may be a joint of two cubics, where neither's slope need change sign
        foot(b, 0.0);
        // the slope of the squared distance changes sign once between two places
        let slope = |t: f64| {
            let (q, d) = at(b, t);
            q[0] * d[0] + q[1] * d[1]
        };
        for i in 0..64 {
            let (mut lo, mut hi) = (f64::from(i) / 64.0, f64::from(i + 1) / 64.0);
            if slope(lo) > 0.0 || slope(hi) < 0.0 {
                continue;
            }
            for _ in 0..60 {
                let m = 0.5 * (lo + hi);
                if slope(m) < 0.0 { lo = m } else { hi = m }
            }
            foot(b, lo);
        }
    }
    best.1
}

/// A point whose foot is the joint of the outline's last cubic and its first is as far from the
/// outline as from the joint, and moves with its point.
#[test]
fn the_distance_to_the_outline_is_read_at_its_joints() {
    let (p, far) = (
        [57.214_826_478_653_97, 0.072_033_797_698_783_35],
        2.786_104_881_733_271,
    );
    let outline = outline();
    assert!((outside(&outline, p) + far).abs() < 1e-9);
    assert!((outside(&outline, [p[0] + 1e-4, p[1]]) + far - 1e-4).abs() < 1e-6);
}

/// The cavity's round in the shell `s` of the block drafted `deg`, `t` thick: how far its points
/// lie from the ball of radius `3 - t` that touches the true offset wall and top, and how far
/// the points of its two rails lie from that wall and that top. All read here, the kernel
/// giving the points alone, those of the round's surface raised by `up`.
fn round_off(s: &Brep, deg: f64, t: f64, up: f64) -> [f64; 3] {
    let lean = -deg.to_radians();
    let (r, top) = (3.0 - t, 25.0 - t);
    // the wall stands `off(z)` outside the outline at the height `z`
    let off = |z: f64| -t / cos(lean) + z * tan(lean);
    let centre = [off(top - r) - r / cos(lean), top - r];
    let foot = centre[1] - r * sin(lean);
    let outline = outline();
    let flat = |p: Point3| [outside(&outline, [p.x, p.y]), p.z];
    // the face whose rim runs along the top and along the wall's foot of the ball
    let round = s
        .faces()
        .find(|f| {
            let b = f.bounding_box().unwrap();
            (b.min().z - foot).abs() < 1e-3 && (b.max().z - top).abs() < 1e-3
        })
        .unwrap();
    let mut worst = [0.0_f64; 3];
    let uv = round.uv_box().unwrap();
    for (i, j) in (0..=160).flat_map(|i| (0..=8).map(move |j| (i, j))) {
        let at = uv.evaluate(f64::from(i) / 160.0, f64::from(j) / 8.0);
        let [d, z] = flat(round.surface().point(at));
        let z = z + up;
        let gap = (hypot(d - centre[0], z - centre[1]) - r).abs();
        worst[0] = worst[0].max(gap);
    }
    for e in round.uses().map(Use::edge) {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        let line: Vec<[f64; 2]> = (0..=160)
            .map(|i| flat(curve.point(interval.evaluate(f64::from(i) / 160.0))))
            .collect();
        // a rail runs along one height; the round's own seam does not
        let along = |h: f64| line.iter().all(|[_, z]| (z - h).abs() < 1e-3);
        for &[d, z] in &line {
            if along(top) {
                worst[2] = worst[2].max((z - top).abs());
            } else if along(foot) {
                worst[1] = worst[1].max(((d - off(z)) * cos(lean)).abs());
            }
        }
    }
    worst
}

/// The block drafted `deg`, opened at the bottom and hollowed: at each wall a sound solid of the
/// volume derived, whose cavity's round moved in place.
fn moved(deg: f64, proofs: Proofs, walls: &[(f64, f64)]) {
    let d = drafted(&rounded(), deg);
    let open = [face_at(&d, [0.0; 3])];
    for &(t, want) in walls {
        let case = format!("{deg} degrees, wall {t}, {proofs:?}");
        let s = hollowed(&d, &open, t, proofs).unwrap_or_else(|e| panic!("{case}: {e:?}"));
        let got = vol(&s);
        let off = round_off(&s, deg, t, 0.0);
        eprintln!("{case}: {got:.6} for {want:.6}, round, wall rail, top rail off {off:?}");
        assert!((got - want).abs() < 1e-3, "{case}: {got} for {want}");
        assert!(owes(&s).contains(&Owed::MovedRound), "{case}");
        assert_eq!(s.faces().count(), 7, "{case}");
        // the body's zone, 1e-5
        assert!(off.iter().all(|&x| x < 1e-5), "{case}: {off:?}");
        // and a surface 1e-4 out of its place is read as that
        let [out, ..] = round_off(&s, deg, t, 1e-4);
        assert!((out - 1e-4).abs() < 1e-5, "{case}: {out}");
        sound(&case, &s);
    }
}

const OUT: [(f64, f64); 4] = [
    (0.5, 7582.784682),
    (1.5, 22263.863824),
    (2.5, 36309.427226),
    (2.9, 41752.522843),
];
const IN: [(f64, f64); 4] = [
    (0.5, 7129.182331),
    (1.5, 20920.101315),
    (2.5, 34098.232123),
    (2.9, 39200.718826),
];

#[test]
fn a_shell_moves_the_round_in_place_on_a_wall_drafted_out() {
    moved(-3.0, Proofs::Prove, &OUT);
}

#[test]
fn a_sampled_shell_moves_the_round_in_place_on_a_wall_drafted_out() {
    moved(-3.0, Proofs::Sample, &OUT);
}

#[test]
fn a_shell_moves_the_round_in_place_on_a_wall_drafted_in() {
    moved(3.0, Proofs::Prove, &IN);
}

#[test]
fn a_sampled_shell_moves_the_round_in_place_on_a_wall_drafted_in() {
    moved(3.0, Proofs::Sample, &IN);
}

/// The wall not drafted has a smooth offset: its round is made again on it in both modes.
#[test]
fn a_shell_makes_the_round_again_on_a_wall_whose_offset_is_smooth() {
    let b = rounded();
    let open = [face_at(&b, [0.0; 3])];
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let s = hollowed(&b, &open, 1.5, proofs).unwrap();
        let got = vol(&s);
        assert!((got - 21573.808509).abs() < 1.5e-3, "{proofs:?}: {got}");
        assert!(!owes(&s).contains(&Owed::MovedRound), "{proofs:?}");
        sound("undrafted", &s);
    }
}

/// Nets kept as they are, not read as the planes and cylinders they are written from.
fn nets() -> Settings {
    Settings::new().with_geometry_promotion_disabled(true)
}

/// `b` with its faces that `pick` takes on their NURBS images, then its edge at `rim` rounded 3.
fn rounded_net(b: &Brep, pick: impl Fn(&Surface) -> bool, rim: [f64; 3]) -> Brep {
    let faces: Vec<FaceId> = b
        .faces()
        .filter(|f| pick(f.surface()))
        .map(Face::id)
        .collect();
    assert!(!faces.is_empty());
    let net = nurbs_twin_of(b, &faces).unwrap().body;
    let edges = chain(&net, &edges_at(&net, &[rim]));
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(3.0)),
        section: Section::Circle,
    };
    under(nets(), |cx| blend(&net, &[ask], cx).unwrap().done.body)
}

/// The drafted block with its flat ends written as nets gives the same shell.
#[test]
fn a_shell_moves_the_round_in_place_beside_a_flat_written_as_a_net() {
    let flat = |s: &Surface| matches!(s, Surface::Plane(_));
    let d = drafted_under(
        nets(),
        &rounded_net(&block(), flat, [60.0, 0.0, 25.0]),
        -3.0,
    );
    let open = [face_at(&d, [0.0; 3])];
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let s = hollowed_under(nets().with_proofs(proofs), &d, &open, 1.5).unwrap();
        let got = vol(&s);
        assert!((got - 22263.863824).abs() < 1e-3, "{proofs:?}: {got}");
        assert!(owes(&s).contains(&Owed::MovedRound), "{proofs:?}");
        sound("the net twin", &s);
    }
}

/// Half a drum with its round wall written as a net: the net has a knot of its degree's
/// multiplicity at the middle, but it offsets as the revolution it is, with no crease, so the
/// round is made again there.
#[test]
fn a_shell_makes_the_round_again_on_a_half_drum_written_as_a_net() {
    let half = with_cx(|cx| {
        let segs = vec![
            Segment::arc(p2(0.0, 0.0), p2(20.0, 0.0), p2(-20.0, 0.0), Sense::Forward),
            Segment::line(p2(-20.0, 0.0), p2(20.0, 0.0)),
        ];
        let r = Region::new(segs, vec![], cx.doc.resolution()).unwrap();
        let over = Span::new(mm(0.0), mm(25.0));
        scx_make::extrude(&r, &at([0.0; 3]), over, cx).unwrap()
    });
    let wall = |s: &Surface| matches!(s, Surface::Cylinder(_));
    let b = rounded_net(&half.body, wall, [0.0, 20.0, 25.0]);
    let open = [face_at(&b, [0.0, 5.0, 0.0])];
    // the part past `y = h` of the drum of radius `r` and height `top`, its rim rounded `q`
    let solid = |r: f64, top: f64, q: f64, h: f64| {
        let past = |r: f64| r * r * acos(h / r) - h * (r * r - h * h).sqrt();
        let n = 2000;
        let step = 0.5 * PI / f64::from(n);
        let rim: f64 = (0..n)
            .map(|i| {
                let a = (f64::from(i) + 0.5) * step;
                past(r - q + q * cos(a)) * q * cos(a) * step
            })
            .sum();
        past(r) * (top - q) + rim
    };
    let want = solid(20.0, 25.0, 3.0, 0.0) - solid(18.5, 23.5, 1.5, 1.5);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let s = hollowed_under(nets().with_proofs(proofs), &b, &open, 1.5).unwrap();
        let got = vol(&s);
        assert!((got - want).abs() < 1e-3, "{proofs:?}: {got} for {want}");
        assert!(!owes(&s).contains(&Owed::MovedRound), "{proofs:?}");
        sound("the half drum", &s);
    }
}
