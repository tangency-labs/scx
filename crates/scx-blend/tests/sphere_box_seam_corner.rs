// Written for solidcorex. Apache-2.0.
//! Row `PF5718` (Brett's case-lab case `sphere_box_fillet`, `cross=corner`): a box standing out
//! of the top of a sphere, united with it, the whole junction loop rounded, where the sphere's
//! seam runs up through one of the box's vertical corner edges.
//!
//! The sphere has radius 10 about the origin, its poles on z and its seam the meridian through
//! +x. The box is `w` by `d`, its bottom 1 below the junction's lowest point and its top 3
//! above the sphere's, turned about z so that its corner `(w/2, d/2)` lies on +x: the seam
//! meets the junction loop exactly at that corner's vertex. There the two rounds of the
//! corner's faces turn (a Turn), mitred across the box's corner edge, and the seam is the
//! sphere's own edge between them (row PF4882's turn seam).
//!
//! On an oblong box the mitre's plane is not the seam's: the two rounds' rails on the sphere
//! meet off the seam, and the seam crosses one round's rail short of the corner. It is
//! re-ended at that crossing and carried across the rail in the sphere's loop. Before, it
//! was re-ended only at the rails' common end, and the round was refused (`blend_trim`) in
//! both modes. The pin refuses it too (`NotSolidBecause(PointersInvalid)`, docs/12).
//!
//! A seam meeting the loop inside a face (row PF6154) is turned, before the blend, to end at
//! the nearer of that side's two corners, so no round is parted where it met the side: the
//! same solid and faces as where the seam runs through that corner. Before, the seam's
//! vertex on the foot parted that side's round at a section through it (one face more), and
//! where that section's end on the box's side lay past the box's upright edge the round was
//! refused (`blend_via_setback`).
//!
//! Truth: the solid does not depend on where the sphere's seam lies, so the turned box's round
//! has the volume of the same box square to x (seam through the middle of a face), which scx
//! and the pin build alike (4268.3279692979 for 6 x 4, fillet 1; 4239.4612837793 for 4 x 4,
//! fillet 0.5). The counts are the seam-free solid's (box top and four sides, the sphere, four
//! tori: 10 faces) with the sphere's seam from its bottom pole to the loop: on an oblong box
//! the seam's crossing splits one rail (one vertex and one edge more than where the seam meets
//! the rails' common end, as on the square box), 27 edges and 18 vertices.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{
    BlendAsk, BlendOptions, CornerAt, CornerChoice, EdgeTurn, InsertError, SetBack, Size,
    TurnChoice, blend_with,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, NotHonoured, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, EdgeId, VertexId};
use scx_check::Scope;
use scx_make::{block, sphere};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

const R: f64 = 10.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (
        Settings::new().with_proofs(proofs),
        Scratch::new(),
        Stop::new(),
    );
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// [`with_cx`] with geometry promotion disabled (row `PF6194`).
fn with_cx_unpromoted<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (
        Settings::new()
            .with_proofs(proofs)
            .with_geometry_promotion_disabled(true),
        Scratch::new(),
        Stop::new(),
    );
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The sphere united with the `w` by `d` box, turned by `turn` radians about z.
fn joined(w: f64, d: f64, turn: f64, proofs: Proofs) -> Brep {
    with_cx(proofs, |cx| {
        let ball = sphere(&Frame::WORLD, mm(R), cx).unwrap().body;
        let hd = fmath::hypot(w, d) / 2.0;
        let bottom = (R * R - hd * hd).sqrt() - 1.0;
        let top = R + 3.0;
        let (s, c) = fmath::sin_cos(turn);
        // the box's own corner (-w/2, -d/2), turned
        let at = Point3::new(
            -0.5 * w * c + 0.5 * d * s,
            -0.5 * w * s - 0.5 * d * c,
            bottom,
        );
        let f = Frame::new(at, Vec3::Z, Vec3::new(c, s, 0.0)).unwrap();
        let b = block(&f, [mm(w), mm(d), mm(top - bottom)], cx)
            .unwrap()
            .body;
        boolean(&ball, &b, BooleanOp::Union, cx).unwrap().body
    })
}

/// The junction loop: the edges between the sphere and a plane.
fn junction(body: &Brep) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| {
            let mut kinds = e
                .fins()
                .map(|f| matches!(body.face(f.face).unwrap().surface(), Surface::Sphere(_)));
            let (a, b) = (kinds.next(), kinds.next());
            matches!(
                (a, b),
                (Some(true), Some(false)) | (Some(false), Some(true))
            )
        })
        .map(scx_brep::Edge::id)
        .collect()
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

/// The junction rounded with `fillet` under `proofs`: built, Full-clean, and its counts.
fn rounded(w: f64, d: f64, turn: f64, fillet: f64, proofs: Proofs) -> (Brep, [usize; 3]) {
    rounded_in(w, d, turn, fillet, proofs, false)
}

/// [`rounded`], the junction's edges asked in the body's order or, with `reversed`, the
/// other way round.
fn rounded_in(
    w: f64,
    d: f64,
    turn: f64,
    fillet: f64,
    proofs: Proofs,
    reversed: bool,
) -> (Brep, [usize; 3]) {
    let body = joined(w, d, turn, proofs);
    let mut edges = junction(&body);
    if reversed {
        edges.reverse();
    }
    let asks = [BlendAsk {
        edges,
        size: Size::Radius(mm(fillet)),
        section: Section::Circle,
    }];
    let out = with_cx(proofs, |cx| {
        blend_with(&body, &asks, &BlendOptions::default(), cx)
            .unwrap_or_else(|e| panic!("{w} x {d} turned {turn}, {proofs:?}: {e}"))
            .done
            .body
    });
    let found = with_cx(proofs, |cx| {
        scx_check::check(&out, cx, Scope::Full).unwrap()
    });
    assert!(
        found.list.is_empty() && found.undecided.is_empty(),
        "{w} x {d} turned {turn}, {proofs:?}: {found:?}"
    );
    let counts = [out.faces().len(), out.edges().len(), out.vertices().len()];
    (out, counts)
}

/// The turn that puts the box's corner `(w/2, d/2)` on +x, the sphere's seam.
fn corner_turn(w: f64, d: f64) -> f64 {
    -fmath::atan2(d, w)
}

/// The turned box's rounded junction and the truth, the volume of the same box square to x
/// (the solid does not depend on where the seam lies; scx and the pin build that one alike),
/// agree within what two builds may differ by: the resolution (1e-5) over the rounds' faces,
/// each side, those faces' area under the loop's length 2 (w + d) <= 20 times a quarter turn
/// of the fillet (pi/2 x 1): 2 x 1e-5 x 32.
fn same_solid(v: f64, truth: f64) {
    let within = 2.0 * 1e-5 * 32.0;
    assert!((v - truth).abs() <= within, "{v} vs {truth}");
}

#[test]
fn a_sphere_seam_through_an_oblong_box_corner_rounds_in_both_modes() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let (out, counts) = rounded(6.0, 4.0, corner_turn(6.0, 4.0), 1.0, proofs);
        // the seam-free solid's 10 faces; the seam splits one rail
        assert_eq!(counts, [10, 27, 18], "{proofs:?}");
        same_solid(vol(&out), 4_268.327_969_297_9);
    }
}

#[test]
fn a_sphere_seam_through_a_square_box_corner_meets_the_mitre() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let (out, counts) = rounded(4.0, 4.0, corner_turn(4.0, 4.0), 0.5, proofs);
        // on a square box the mitre's plane is the seam's: no rail is split
        assert_eq!(counts, [10, 22, 13], "{proofs:?}");
        same_solid(vol(&out), 4_239.461_283_779_3);
    }
}

/// The case lab's default point (6 x 4 box square to x, round 1) on its NURBS twin, rounded
/// with geometry promotion disabled (row `PF6194`, as the lab runs its twins): no face is read
/// as the plane or sphere it is, so the round takes the NURBS route (no torus in the result).
/// The twin is the same point set, so the round is the analytic body's: Full-clean at the
/// mitred truth in both modes, within what two builds may differ by ([`same_solid`]). Row
/// `PF5974`: Sample on the twin was 1.43e-5 under the truth (3.4e-9 of it, about 1e-8 mm
/// over the 1320 mm2 surface), Prove 1e-11; the face count (15 against 10) is row `PF6007`.
#[test]
fn the_default_round_on_the_nurbs_twin_is_the_analytic_round() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let analytic = joined(6.0, 4.0, 0.0, proofs);
        let edges = junction(&analytic);
        let body = scx_bodyq::nurbs_twin(&analytic, &[]).unwrap().body;
        assert!(
            body.faces()
                .all(|f| matches!(f.surface(), Surface::Nurbs(_))),
            "{proofs:?}: the twin has an analytic face"
        );
        let asks = [BlendAsk {
            edges,
            size: Size::Radius(mm(1.0)),
            section: Section::Circle,
        }];
        let out = with_cx_unpromoted(proofs, |cx| {
            blend_with(&body, &asks, &BlendOptions::default(), cx)
                .unwrap_or_else(|e| panic!("{proofs:?}: {e}"))
                .done
                .body
        });
        let found = with_cx_unpromoted(proofs, |cx| {
            scx_check::check(&out, cx, Scope::Full).unwrap()
        });
        assert!(
            found.list.is_empty() && found.undecided.is_empty(),
            "{proofs:?}: {found:?}"
        );
        assert!(
            out.faces()
                .all(|f| !matches!(f.surface(), Surface::Torus(_))),
            "{proofs:?}: a round was promoted to its torus"
        );
        same_solid(vol(&out), 4_268.327_969_297_9);
    }
}

/// The seam meets the 8-long face 0.4 from its corner, inside the round of 0.5: neither rail
/// of the plain join there reaches it (the short link's ends at the Turn's mitre), and the
/// round on the 2-wide face, past the mitre, crosses it. That rail is cut there and the seam
/// carried across it. Before, `blend_trim` in both modes; the pin refuses it (`NoRoom`) and
/// builds the box square to x at 4242.1762111694. Since PF6154 the seam is turned to that
/// corner first, and the rounds meet it there: the corner's 10 faces, 27 edges, 18 vertices.
/// Before, the joint's section parted one round (11 faces, 30 edges, 20 vertices).
#[test]
fn a_sphere_seam_beside_a_box_corner_crosses_the_next_round() {
    let (w, d) = (2.0, 8.0);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let (out, counts) = rounded(w, d, -fmath::atan2(0.9 * d, w), 0.5, proofs);
        assert_eq!(counts, [10, 27, 18], "{proofs:?}");
        same_solid(vol(&out), 4_242.176_211_169_4);
    }
}

/// The 2 x 8 box turned so the seam meets one of its 8-long faces `a` of the way from the face's
/// middle to its corner (`sign` picks which corner): the seam meets the junction loop there,
/// a plain join. The corner of the box extended to the ball's centre stands (1.5, 4.5) from the
/// face's middle, so the Turn's mitre lies on the seam at `a = 0.75`.
fn on_face(a: f64, sign: f64) -> f64 {
    sign * fmath::atan2(a * 8.0, 2.0)
}

/// At `a = 0.75` the seam runs through the rails' common end at the mitre, on neither round's
/// run (t2 review 1218zzDZ found it refused, `Trim`, in either pick order). A millionth either
/// side the seam passes the mitre within the zone (1e-5), one place with it. Since PF6154 the
/// seam is turned to the box's corner first: the corner's 10 faces, 27 edges, 18 vertices, in
/// either pick order (before, 11/29/19: the joint parted one round). The pin refuses all of
/// them (`NoRoom`).
#[test]
fn a_sphere_seam_through_a_box_corner_s_mitre_ends_at_it() {
    for sign in [1.0, -1.0] {
        for reversed in [false, true] {
            for (a, proofs) in [
                (0.75, Proofs::Prove),
                (0.75, Proofs::Sample),
                (0.749_999, Proofs::Prove),
                (0.750_001, Proofs::Prove),
            ] {
                let (out, counts) = rounded_in(2.0, 8.0, on_face(a, sign), 0.5, proofs, reversed);
                let at = format!("a {a}, sign {sign}, reversed {reversed}, {proofs:?}");
                assert_eq!(counts, [10, 27, 18], "{at}");
                same_solid(vol(&out), 4_242.176_211_169_4);
            }
        }
    }
}

/// Either side of the mitre, beyond the reach, the seam met the face where it would cross one
/// of the two rails at the Turn: the join's own short rail (`a = 0.6`, `0.7499`), or the next
/// round's past the mitre (`a = 0.7501`, `0.91`), in either pick order. Since PF6154 it is
/// turned to the box's corner first: the corner's 10/27/18 (before, 11/30/20). The next round's search for the seam accounts
/// for every place where its rail comes within reach of the seam (a crossing, or the rail's
/// offset across the seam keeping one sign there), so the Prove build owes no rail end (row
/// PF853's `RailEnd`) for it.
#[test]
fn a_sphere_seam_beside_a_box_corner_s_mitre_crosses_one_rail_in_either_order() {
    for sign in [1.0, -1.0] {
        for a in [0.6, 0.749_9, 0.750_1, 0.91] {
            for reversed in [false, true] {
                let proofs = Proofs::Prove;
                let (out, counts) = rounded_in(2.0, 8.0, on_face(a, sign), 0.5, proofs, reversed);
                let at = format!("a {a}, sign {sign}, reversed {reversed}");
                assert_eq!(counts, [10, 27, 18], "{at}");
                same_solid(vol(&out), 4_242.176_211_169_4);
                let owed = scx_brep::op::sampled_warnings(&out);
                assert!(
                    owed.iter().all(|x| !matches!(
                        x.kind,
                        WarningKind::Sampled {
                            owed: Owed::RailEnd
                        }
                    )),
                    "{at}: {owed:?}"
                );
            }
        }
    }
}

/// Whether the Prove build owes a rail end (row PF853's `RailEnd`).
fn owes_rail_end(out: &Brep) -> bool {
    scx_brep::op::sampled_warnings(out).iter().any(|x| {
        matches!(
            x.kind,
            WarningKind::Sampled {
                owed: Owed::RailEnd
            }
        )
    })
}

/// t2 review 1218zzEP: a 0.5 x 12 box, round 0.04, the seam within the zone of the Turn's
/// mitre (9.0e-6 off its rail end) but crossing the join's own short rail at a slant 2.3e-4
/// from it. It ended at the mitre's vertex (11/29/19), the join's scan passing over that rail,
/// so the Turn's unproved search of it left the mitre owing its rail end. Since PF6154 the
/// seam is turned to the box's corner before the blend: no seam lies at the mitre, the
/// corner's 10/27/18, and no rail end is owed. The same for the 2 x 8 box's round of 0.5 with
/// the seam 5e-6 short of the mitre.
#[test]
fn a_seam_passed_over_at_the_mitre_is_read_by_the_turn() {
    let (w, d, a) = (0.5, 12.0, 0.867_789_020_852_308_5);
    let (out, counts) = rounded_in(w, d, -fmath::atan2(d * a, w), 0.04, Proofs::Prove, true);
    assert_eq!(counts, [10, 27, 18]);
    // the same solid wherever the seam lies (t2's build, matched by the seam-free placement
    // to the tolerance of [`same_solid`])
    same_solid(vol(&out), 4_210.630_201_480_22);
    assert!(!owes_rail_end(&out), "no seam at the mitre");
    let (out, counts) = rounded_in(2.0, 8.0, on_face(0.749_995, 1.0), 0.5, Proofs::Prove, true);
    assert_eq!(counts, [10, 27, 18]);
    same_solid(vol(&out), 4_242.176_211_169_4);
    assert!(!owes_rail_end(&out), "no seam at the mitre");
}

/// t2 review 1218zzEY (row PF5806): a 0.5 x 14 box, round 0.1, the seam 9.0e-6 off the
/// Turn's mitre at its rail end. Since PF6154 the seam is turned to the box's corner before
/// the blend, so it no longer ends at the mitre and no rail end is owed: the corner's
/// 10/27/18. Before, it ended at the mitre's rail end, recorded so (the owed rail end), and the
/// mitre's edge between the two rounds ended at that vertex. Its band was read at the vertex's
/// record on both sides, `2 x 9e-6 + 9e-6` past the allowance (1e-5), so none was laid, and
/// the rounds were asked whole where the mitre closes onto the sphere: refused, unresolved
/// (`SsiRefused`), in either pick order. The vertex's record bounds where the seam ends, not
/// how far the rounds' trims lie from the mitre's edge (measured at 4.6e-6 and 5.4e-6, as at
/// the box's other corner, which has no record): the band is laid on those, and the pair is
/// decided. This placement no longer reaches that route (PF6154); the route keeps its
/// coverage with the seam left in place in `src/insert/seam_stays.rs`.
#[test]
fn a_mitre_ending_where_a_seam_was_carried_is_decided() {
    let (w, d, a) = (0.5, 14.0, 0.724_470_957_035_081_2);
    for reversed in [false, true] {
        let (out, counts) = rounded_in(w, d, fmath::atan2(d * a, w), 0.1, Proofs::Prove, reversed);
        assert_eq!(counts, [10, 27, 18], "reversed {reversed}");
        // the same box square to x (turn 0, the seam across a 14-long face's middle) builds
        // this volume in both modes
        same_solid(vol(&out), 4_216.095_492_983_03);
        assert!(
            !owes_rail_end(&out),
            "reversed {reversed}: no seam at the mitre"
        );
    }
}

/// Row PF5954 (case-lab sweep of `sphere_box`'s `angle`): the 6 x 4 box turned so the seam
/// meets the junction loop a degree from each of the box's two other corners, `(-w/2, -d/2)`
/// at `pi - atan2(d, w)` and `(w/2, -d/2)` at `pi + atan2(d, w)` (the case's 145.31 to
/// 147.31 and 212.69 to 214.69 degrees). The box is the same solid half a turn on, but its
/// faces come in another order. Up to PF6154, scx refused the round there in Sample
/// (`blend_via_setback`, angles 144.26 to 148.29 and 211.86 to 215.89): the section the seam's
/// vertex put across one side's round ended past the box's upright edge. The pin builds 13
/// faces at the same volume (docs/12 pin-sphere-seam-adds-a-blend-face). The seam is now turned
/// to the corner first: the corner's 10 faces, 27 edges, 18 vertices, the same solid as the box
/// square to x, in both modes.
#[test]
fn a_sphere_seam_beside_the_box_s_other_corners_rounds_in_both_modes() {
    let (w, d) = (6.0, 4.0);
    let corner = fmath::atan2(d, w);
    let one = 1.0_f64.to_radians();
    // one placement in each band (a degree short of the one corner, past the other): the
    // bands build alike across their width (row PF5954: 428 placements, every one 10 faces)
    for turn in [
        std::f64::consts::PI - corner - one,
        std::f64::consts::PI + corner + one,
    ] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let (out, counts) = rounded(w, d, turn, 1.0, proofs);
            let at = format!("turn {} degrees, {proofs:?}", turn.to_degrees());
            assert_eq!(counts, [10, 27, 18], "{at}");
            same_solid(vol(&out), 4_268.327_969_297_9);
        }
    }
}

/// Adaptive Gauss-Kronrod (7, 15) quadrature of `f` over `[a, b]` to `tol`.
fn integral(f: &dyn Fn(f64) -> f64, a: f64, b: f64, tol: f64) -> f64 {
    const XK: [f64; 7] = [
        0.991_455_371_120_812_6,
        0.949_107_912_342_758_5,
        0.864_864_423_359_769_1,
        0.741_531_185_599_394_4,
        0.586_087_235_467_691_1,
        0.405_845_151_377_397_2,
        0.207_784_955_007_898_5,
    ];
    const WK: [f64; 8] = [
        0.022_935_322_010_529_225,
        0.063_092_092_629_978_55,
        0.104_790_010_322_250_18,
        0.140_653_259_715_525_92,
        0.169_004_726_639_267_9,
        0.190_350_578_064_785_4,
        0.204_432_940_075_298_9,
        0.209_482_141_084_727_83,
    ];
    const WG: [f64; 4] = [
        0.129_484_966_168_869_7,
        0.279_705_391_489_276_7,
        0.381_830_050_505_118_9,
        0.417_959_183_673_469_4,
    ];
    let (c, h) = ((a + b) / 2.0, (b - a) / 2.0);
    let fc = f(c);
    let (mut k, mut g) = (WK[7] * fc, WG[3] * fc);
    for (j, x) in XK.iter().enumerate() {
        let v = f(c - h * x) + f(c + h * x);
        k += WK[j] * v;
        if j % 2 == 1 {
            g += WG[j / 2] * v;
        }
    }
    if ((k - g) * h).abs() <= tol || h < 1e-12 {
        return k * h;
    }
    integral(f, a, c, tol / 2.0) + integral(f, c, b, tol / 2.0)
}

/// `int sqrt(c2 - t^2) dt` over `[0, y]`.
fn arc_area(c2: f64, y: f64) -> f64 {
    let c = c2.sqrt();
    0.5 * (y * (c2 - y * y).max(0.0).sqrt() + c2 * fmath::asin((y / c).clamp(-1.0, 1.0)))
}

/// The box's top, 3 above the sphere's.
const TOP: f64 = R + 3.0;

/// The sphere united with a box of footprint `[-a, a] x [-b, b]` (any turn), by the box's
/// columns above the sphere.
fn union_truth(a: f64, b: f64) -> f64 {
    let above = integral(&|x| TOP * b - arc_area(R * R - x * x, b), 0.0, a, 1e-12);
    4.0 / 3.0 * std::f64::consts::PI * R * R * R + 4.0 * above
}

/// The round of `r` along a side `a` from the centre: the torus about the side's normal axis
/// through the sphere's centre (the ball touching the side's plane and the sphere has its
/// centre `r` off the plane and `R + r` from the origin). Its section's lower edge, as a radius
/// from that axis, over the distance `x` along the axis; and the `x` where it meets the sphere.
fn side(a: f64, r: f64) -> (impl Fn(f64) -> f64, f64) {
    let rc = ((R + r) * (R + r) - (a + r) * (a + r)).sqrt();
    let lower = move |x: f64| rc - (r * r - (x - a - r) * (x - a - r)).max(0.0).sqrt();
    (lower, (a + r) * R / (R + r))
}

/// The closed form of the sphere and box (footprint `[-a, a] x [-b, b]`) united, its foot
/// rounded `r`, the rounds mitred at the box's upright edges (as both kernels build every
/// corner the seam does not touch): each side's round fills the curved triangle between the
/// side's plane, the sphere and its ball, revolved about the side's normal axis, whose columns
/// over the plane outside the box have closed-form tops (`sqrt(lower(x)^2 - y^2)`) and bottoms
/// (the sphere); at a corner the fill lies under both sides' tops. Taken by quadrature to
/// 1e-11.
fn mitred_truth(a: f64, b: f64, r: f64) -> f64 {
    let (lx, xs) = side(a, r);
    let (ly, ys) = side(b, r);
    // along a round from its side (0) to the sphere: x = a + r - r cos(t)
    let (tx, ty) = (fmath::acos((a + r - xs) / r), fmath::acos((b + r - ys) / r));
    let at = |a: f64, t: f64| a + r - r * fmath::cos(t);
    let strip = |a: f64, b: f64, lower: &dyn Fn(f64) -> f64, t: f64| {
        let x = at(a, t);
        (arc_area(lower(x) * lower(x), b) - arc_area(R * R - x * x, b)) * r * fmath::sin(t)
    };
    let sides = 4.0 * integral(&|t| strip(a, b, &lx, t), 0.0, tx, 1e-12)
        + 4.0 * integral(&|t| strip(b, a, &ly, t), 0.0, ty, 1e-12);
    let column = |t: f64| {
        let x = at(a, t);
        let tops = |p: f64| {
            let y = at(b, p);
            (
                (lx(x) * lx(x) - y * y).sqrt(),
                (ly(y) * ly(y) - x * x).sqrt(),
                y,
            )
        };
        let inner = |p: f64| {
            let (zx, zy, y) = tops(p);
            (zx.min(zy) - (R * R - x * x - y * y).sqrt()) * r * fmath::sin(p)
        };
        // the column split where the two tops cross
        let above = |p: f64| {
            let (zx, zy, _) = tops(p);
            zx > zy
        };
        let n = 64_u32;
        let mut cuts = vec![0.0];
        for i in 0..n {
            let (mut lo, mut hi) = (
                ty * f64::from(i) / f64::from(n),
                ty * f64::from(i + 1) / f64::from(n),
            );
            if above(lo) != above(hi) {
                for _ in 0..80 {
                    let m = (lo + hi) / 2.0;
                    if above(lo) == above(m) {
                        lo = m;
                    } else {
                        hi = m;
                    }
                }
                cuts.push((lo + hi) / 2.0);
            }
        }
        cuts.push(ty);
        let s: f64 = cuts
            .windows(2)
            .map(|w| integral(&inner, w[0], w[1], 1e-13))
            .sum();
        s * r * fmath::sin(t)
    };
    union_truth(a, b) + sides + 4.0 * integral(&column, 0.0, tx, 1e-12)
}

/// Row `PF5740` (b): the box through the sphere's top square to x (the seam across the
/// middle of its +x side) unites with one vertex on the foot where the seam crosses it and no
/// other: 6 faces; the box's 4 top and 4 upright edges, the foot's 5 (its 4 sides, the +x one
/// split by the seam), the seam from there down and the south pole's collapsed edge, 15; the
/// box's 4 top and 4 foot corners, the seam's crossing and the pole, 10. Its volume is the
/// closed form. The pin also splits the +y and -x sides' foot edges at their middles (6/16/12
/// without the pole's edge), docs/12 `union-splits-foot-arcs-mid-face`.
#[test]
fn a_box_through_a_sphere_s_top_unites_with_its_foot_split_only_by_the_seam() {
    let b = joined(6.0, 4.0, 0.0, Proofs::Prove);
    let counts = [b.faces().len(), b.edges().len(), b.vertices().len()];
    assert_eq!(counts, [6, 15, 10]);
    let truth = union_truth(3.0, 2.0);
    assert!((vol(&b) - truth).abs() <= 1e-9, "{} vs {truth}", vol(&b));
}

/// Row `PF5740` (c, d): the rounds' volumes are the mitred closed form within what the build
/// may differ by: the rounds are exact tori on the exact sphere and planes, so only the mitres'
/// fitted curves move the volume, by the resolution's approximation tolerance (5e-6 mm) over
/// corner sections under 0.2 mm^2 together, 1e-6. The seam through a 4 x 4 box's corner at 0.5
/// (the pin 6.7e-4 over, docs/12 `sphere-seam-at-box-corner-round-volume`), through a 6 x 4
/// box's corner, across its +x side 90% of the way to a corner and across its middle at 1 (the
/// pin refuses the first two, docs/12 `sphere-seam-near-box-corner-round-refused`), and
/// across a 2 x 8 box's 8-long side 90% of the way to a corner at 0.5.
#[test]
fn the_foot_rounds_are_the_mitred_closed_form() {
    let near = |w: f64, d: f64| -fmath::atan2(0.9 * d, w);
    for (w, d, turn, fillet) in [
        (4.0, 4.0, corner_turn(4.0, 4.0), 0.5),
        (6.0, 4.0, corner_turn(6.0, 4.0), 1.0),
        (6.0, 4.0, near(6.0, 4.0), 1.0),
        (6.0, 4.0, 0.0, 1.0),
        (2.0, 8.0, near(2.0, 8.0), 0.5),
    ] {
        let truth = mitred_truth(w / 2.0, d / 2.0, fillet);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let (out, _) = rounded(w, d, turn, fillet, proofs);
            let v = vol(&out);
            assert!(
                (v - truth).abs() <= 1e-6,
                "{w} x {d} turned {turn}, {fillet}, {proofs:?}: {v} vs {truth}"
            );
        }
    }
}

/// The torus faces of `faces`, and their distinct rounds (centre and axis). Two faces of one
/// round, parted across it, share both; the rounds of opposite sides share an axis line but
/// not a centre.
fn rounds<'a>(faces: impl Iterator<Item = scx_brep::Face<'a>>) -> (usize, usize) {
    let mut n = 0;
    let mut seen: Vec<(Point3, Vec3)> = Vec::new();
    for f in faces {
        if let Surface::Torus(t) = f.surface() {
            n += 1;
            let (o, z) = (t.frame().origin(), t.frame().z().as_vec());
            if !seen
                .iter()
                .any(|(p, a)| (*p - o).length() <= 1e-9 && a.cross(z).length() <= 1e-12)
            {
                seen.push((o, z));
            }
        }
    }
    (n, seen.len())
}

/// Whether the sphere's seam parts no round: no end of the seam (the sphere's edge with
/// itself) is held by two faces of one round and no other round, which is a round parted
/// across where the seam met its side. At a mitre the end is held by two rounds; where the
/// seam crosses one round's rail by that round's one face.
fn seam_parts_no_round(out: &Brep) -> bool {
    let rounds_at = |v| {
        rounds(
            out.faces()
                .filter(|f| f.loops().any(|l| l.uses().any(|u| u.start().id() == v))),
        )
    };
    out.edges().all(|e| {
        let faces: Vec<_> = e.fins().map(|f| f.face).collect();
        let seam = faces.len() == 2
            && faces[0] == faces[1]
            && matches!(out.face(faces[0]).unwrap().surface(), Surface::Sphere(_));
        !seam
            || e.ends().iter().all(|&v| {
                let (faces, rounds) = rounds_at(v);
                faces < 2 || rounds > 1
            })
    })
}

/// Row PF6154: the seam-free solid (box top and four sides, the sphere, one torus round per
/// side mitred at the corners: 10 faces) wherever the sphere's seam meets the junction. Each
/// round is one face (four tori on four different axes): the seam adds no face, and no round
/// is cut across where the seam met its side. The volume is the mitred closed form.
fn seam_adds_no_round(w: f64, d: f64, turn: f64, fillet: f64, proofs: Proofs, at: &str) {
    let (out, counts) = rounded(w, d, turn, fillet, proofs);
    assert_eq!(counts[0], 10, "{at}, {proofs:?}: {counts:?}");
    assert_eq!(
        rounds(out.faces()),
        (4, 4),
        "{at}, {proofs:?}: a round parted"
    );
    assert!(
        seam_parts_no_round(&out),
        "{at}, {proofs:?}: the seam ends inside a round"
    );
    let truth = mitred_truth(w / 2.0, d / 2.0, fillet);
    let v = vol(&out);
    assert!(
        (v - truth).abs() <= 1e-6,
        "{at}, {proofs:?}: {v} vs {truth}"
    );
}

/// Row PF6154, Brett's case (12-21, case-lab `sphere_box` `angle 40`, point
/// `seam_off_corner`): the 6 x 4 box turned 40 degrees, the seam crossing its -y face 6.31
/// degrees past the corner. Before, the seam's vertex on the foot parted the round of that
/// side at a section through it: 11 faces (5 tori). The seam now ends at the foot's nearer
/// corner and the round is one face. The pin refuses it (`NoRoom`, docs/12
/// `pin-sphere-seam-adds-a-blend-face`).
#[test]
fn a_sphere_seam_off_a_box_corner_adds_no_round() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        seam_adds_no_round(6.0, 4.0, 40_f64.to_radians(), 1.0, proofs, "40 degrees");
    }
}

/// Row PF6154, the controls: the seam across the middle of the +x side (turn 0; the pin's
/// `face_mid`, 13 faces, docs/12 `pin-sphere-seam-adds-a-blend-face`), exactly through the
/// corner, a millionth of a degree either side of it (inside the zone: it met the corner
/// before too), and a degree either side, inside the band where the section the seam's
/// vertex put across the round ended past the box's upright edge (from 1.865 degrees short
/// of the corner on the +x side to 2.067 past it on the -y side, the section's end on the
/// plane `sqrt((R + r)^2 - (a + r)^2) / sqrt(R^2 - a^2)` times the seam's foot from the
/// round's axis): refused `blend_via_setback` before.
#[test]
fn a_sphere_seam_near_a_box_corner_adds_no_round() {
    // the turn that puts the corner (w/2, -d/2) on the seam (case-lab points seam_band_*)
    let corner = fmath::atan2(2.0, 3.0).to_degrees();
    for (deg, proofs) in [
        (0.0, Proofs::Prove),
        (0.0, Proofs::Sample),
        (corner - 1e-6, Proofs::Prove),
        (corner - 1e-6, Proofs::Sample),
        (corner + 1e-6, Proofs::Prove),
        (corner + 1e-6, Proofs::Sample),
        (corner - 1.0, Proofs::Prove),
        (corner - 1.0, Proofs::Sample),
        (corner + 1.0, Proofs::Prove),
        (corner + 1.0, Proofs::Sample),
    ] {
        let at = format!("{deg} degrees");
        seam_adds_no_round(6.0, 4.0, deg.to_radians(), 1.0, proofs, &at);
    }
}

/// The sphere's seam on `body`: its edge with the sphere on both sides.
fn seam_edge(body: &Brep) -> scx_brep::Edge<'_> {
    body.edges()
        .find(|e| {
            let faces: Vec<_> = e.fins().map(|f| f.face).collect();
            faces.len() == 2
                && faces[0] == faces[1]
                && matches!(body.face(faces[0]).unwrap().surface(), Surface::Sphere(_))
        })
        .unwrap()
}

/// The two pieces of the junction the sphere's seam parts on `body`, each with its far end
/// (a corner of the box's foot) and the junction's other edge there: `(piece, next, corner)`.
fn seam_pieces(body: &Brep) -> Vec<(EdgeId, EdgeId, VertexId)> {
    let loop_ = junction(body);
    let ends = |e: EdgeId| body.edge(e).unwrap().ends();
    let at = seam_edge(body)
        .ends()
        .into_iter()
        .find(|&v| loop_.iter().any(|&e| ends(e).contains(&v)))
        .unwrap();
    loop_
        .iter()
        .filter(|&&e| ends(e).contains(&at))
        .map(|&piece| {
            let corner = ends(piece).into_iter().find(|&v| v != at).unwrap();
            let next = *loop_
                .iter()
                .find(|&&e| e != piece && ends(e).contains(&corner))
                .unwrap();
            (piece, next, corner)
        })
        .collect()
}

/// The junction of [`joined`]`(6, 4, 40 degrees)` rounded 1 under `opts`, in Sample: its counts,
/// or the refusal's name, vertex and reason.
fn rounded_with(body: &Brep, opts: &BlendOptions) -> Result<[usize; 3], String> {
    let asks = [BlendAsk {
        edges: junction(body),
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    }];
    with_cx(Proofs::Sample, |cx| {
        match blend_with(body, &asks, opts, cx) {
            Ok(b) => {
                let out = b.done.body;
                Ok([out.faces().len(), out.edges().len(), out.vertices().len()])
            }
            Err(InsertError::TurnRefused { vertex, why }) => {
                Err(format!("turn refused at {vertex:?}: {why:?}"))
            }
            Err(InsertError::ViaSetback { vertex, why, .. }) => {
                Err(format!("via setback at {vertex:?}: {why:?}"))
            }
            Err(e) => Err(e.name().to_owned()),
        }
    })
}

/// A swept turn asked at `corner` on `edge`, in group 1; `None`: at both its ends.
fn swept(edge: EdgeId, corner: Option<VertexId>) -> BlendOptions {
    BlendOptions {
        edge_turns: vec![EdgeTurn {
            vertex: corner,
            ..EdgeTurn::new(edge, TurnChoice::Swept, 1)
        }],
        ..BlendOptions::default()
    }
}

/// A setback of 1.5 asked at `corner` on `edge`; `None`: at both its ends.
fn set_back(edge: EdgeId, corner: Option<VertexId>) -> BlendOptions {
    BlendOptions {
        setbacks: vec![SetBack {
            edge,
            vertex: corner,
            distance: mm(1.5),
        }],
        ..BlendOptions::default()
    }
}

/// t2 review 1221zzNY: Brett's 40-degree case, where PF6154 turns the seam to a corner of the
/// box's foot and joins the two pieces of the junction it parted, a corner rule asked on
/// either edge at a foot's corner reaches the same decision. Each joined end keeps the rule
/// of the piece it was the end of. A swept turn is refused at either seam piece's corner
/// (the rounds' common support there is the sphere, which cannot carry a square turn): asked
/// on the piece (one of them is the absorbed one) or on the junction's next edge alike. A
/// setback asked there goes to the vertex blend, which does not take that hole yet
/// (`blend_via_setback`, asked setback), from either edge. Before, a rule on the absorbed
/// piece was dropped (10 faces built), and one on the next edge refused.
#[test]
fn a_corner_rule_holds_whichever_seam_piece_it_was_asked_on() {
    let body = joined(6.0, 4.0, 40_f64.to_radians(), Proofs::Sample);
    let pieces = seam_pieces(&body);
    assert_eq!(pieces.len(), 2);
    assert_eq!(
        rounded_with(&body, &BlendOptions::default()),
        Ok([10, 27, 18])
    );
    for &(piece, next, corner) in &pieces {
        let on_piece = rounded_with(&body, &swept(piece, Some(corner)));
        assert_eq!(on_piece, rounded_with(&body, &swept(next, Some(corner))));
        assert!(
            on_piece
                .as_ref()
                .is_err_and(|e| e.starts_with(&format!("turn refused at {corner:?}"))),
            "{on_piece:?}"
        );
        let on_piece = rounded_with(&body, &set_back(piece, Some(corner)));
        assert_eq!(on_piece, rounded_with(&body, &set_back(next, Some(corner))));
        assert_eq!(
            on_piece,
            Err(format!("via setback at {corner:?}: AskedSetback")),
        );
    }
}

/// t2 review 1221zzNY: a rule asked on a whole seam piece holds at its far corner only, as
/// on the body as given (the vertex where the seam parted the junction is no corner): the
/// joined edge's other end, the other piece's corner, keeps no rule from it. The same
/// refusal at the same corner as the rule asked at that corner alone, for each piece (one
/// the joined edge's survivor, one absorbed into it).
#[test]
fn a_seam_piece_s_whole_edge_rule_does_not_spread_to_the_joined_edge_s_other_end() {
    let body = joined(6.0, 4.0, 40_f64.to_radians(), Proofs::Sample);
    for (piece, _, corner) in seam_pieces(&body) {
        assert_eq!(
            rounded_with(&body, &swept(piece, None)),
            rounded_with(&body, &swept(piece, Some(corner))),
            "swept on {piece:?}"
        );
        assert_eq!(
            rounded_with(&body, &set_back(piece, None)),
            rounded_with(&body, &set_back(piece, Some(corner))),
            "setback on {piece:?}"
        );
    }
}

/// The vertex where the sphere's seam parts the junction on `body`.
fn seam_foot(body: &Brep) -> VertexId {
    let loop_ = junction(body);
    seam_edge(body)
        .ends()
        .into_iter()
        .find(|&v| {
            loop_
                .iter()
                .any(|&e| body.edge(e).unwrap().ends().contains(&v))
        })
        .unwrap()
}

/// t2 review 1221zzNY, the picks tied to the vertex the join takes away (where the seam parted
/// the junction): the two pieces run on there, so a corner style or turn rule there has no
/// corner or turn to style. On the body as given each builds what no pick builds (11/30/20,
/// the seam's vertex parting the round, checked for `Setback`, `RollingBall` and `Swept`
/// before the join kept them): the join drops them, and the seam is turned as with none (the
/// corner's 10/27/18). A setback asked there is read on the
/// body as given, before the seam is turned: the two pieces run on there, a join of one chain
/// with no corner to set back, so it is named `SetbackAtJoin` at that vertex and the rest is
/// blended as without it (row PF3149): the turned body's 10/27/18 with that warning.
#[test]
fn a_pick_at_the_seam_s_foot_is_read_before_the_join() {
    let body = joined(6.0, 4.0, 40_f64.to_radians(), Proofs::Sample);
    let foot = seam_foot(&body);
    let (piece, _, _) = seam_pieces(&body)[0];
    let auto = BlendOptions {
        corner_at: vec![CornerAt {
            vertex: foot,
            corner: CornerChoice::Auto,
        }],
        edge_turns: vec![EdgeTurn {
            vertex: Some(foot),
            ..EdgeTurn::new(piece, TurnChoice::Auto, 1)
        }],
        ..BlendOptions::default()
    };
    assert_eq!(rounded_with(&body, &auto), Ok([10, 27, 18]));
    let asks = [BlendAsk {
        edges: junction(&body),
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    }];
    let got = with_cx(Proofs::Sample, |cx| {
        blend_with(&body, &asks, &set_back(piece, Some(foot)), cx).unwrap()
    });
    let out = &got.done.body;
    assert_eq!(
        [out.faces().len(), out.edges().len(), out.vertices().len()],
        [10, 27, 18]
    );
    let named = got.done.report.warnings.iter().any(|w| {
        w.kind
            == WarningKind::PickNotHonoured {
                why: NotHonoured::SetbackAtJoin { vertex: foot },
            }
    });
    assert!(named, "{:?}", got.done.report.warnings);
    for corner in [CornerChoice::Setback, CornerChoice::RollingBall] {
        let o = BlendOptions {
            corner_at: vec![CornerAt {
                vertex: foot,
                corner,
            }],
            ..BlendOptions::default()
        };
        assert_eq!(rounded_with(&body, &o), Ok([10, 27, 18]), "{corner:?}");
    }
    assert_eq!(
        rounded_with(&body, &swept(piece, Some(foot))),
        Ok([10, 27, 18])
    );
}
