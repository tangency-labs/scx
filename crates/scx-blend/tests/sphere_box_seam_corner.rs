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
use scx_brep::record::{EdgeShape, UseGeom};
use scx_brep::{Brep, Document, EdgeId, VertexId};
use scx_check::Scope;
use scx_make::{Span, block, extrude, sphere};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::domain::ParamDomain;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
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
    joined_to(w, d, turn, TOP, proofs)
}

/// [`joined`], the box's top at `top`.
fn joined_to(w: f64, d: f64, turn: f64, top: f64, proofs: Proofs) -> Brep {
    joined_on(&Frame::WORLD, w, d, turn, top, proofs)
}

/// [`joined_to`], the sphere's poles and seam `ball`'s.
fn joined_on(ball: &Frame, w: f64, d: f64, turn: f64, top: f64, proofs: Proofs) -> Brep {
    with_cx(proofs, |cx| {
        let ball = sphere(ball, mm(R), cx).unwrap().body;
        let hd = fmath::hypot(w, d) / 2.0;
        let bottom = (R * R - hd * hd).sqrt() - 1.0;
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
    rounded_to(w, d, turn, TOP, fillet, proofs, reversed)
}

/// [`rounded_in`], the box's top at `top`.
fn rounded_to(
    w: f64,
    d: f64,
    turn: f64,
    top: f64,
    fillet: f64,
    proofs: Proofs,
    reversed: bool,
) -> (Brep, [usize; 3]) {
    let body = joined_to(w, d, turn, top, proofs);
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

/// The same box and round with the sphere's poles on y, so its seam lies in the plane z = 0,
/// below the junction loop, on the NURBS twin (the case lab's `clear_nurbs`). The seam is
/// turned, and is then read against each edge of the net's face; its pole is a collapsed edge
/// whose image runs all along the net's end, across the seam's, and is the seam's own end
/// vertex, no crossing (row `PF6060`: read as a curve it was refused, `blend_seam_unresolved`).
#[test]
fn a_seam_below_the_junction_loop_is_clear_of_its_net_s_pole() {
    let poles = Frame::new(Point3::ORIGIN, Vec3::Y, Vec3::X).unwrap();
    let analytic = joined_on(&poles, 6.0, 4.0, 0.0, TOP, Proofs::Sample);
    let edges = junction(&analytic);
    let body = scx_bodyq::nurbs_twin(&analytic, &[]).unwrap().body;
    let asks = [BlendAsk {
        edges,
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    }];
    let out = with_cx_unpromoted(Proofs::Sample, |cx| {
        blend_with(&body, &asks, &BlendOptions::default(), cx)
            .unwrap_or_else(|e| panic!("{e}"))
            .done
            .body
    });
    let found = with_cx_unpromoted(Proofs::Sample, |cx| {
        scx_check::check(&out, cx, Scope::Full).unwrap()
    });
    assert!(
        found.list.is_empty() && found.undecided.is_empty(),
        "{found:?}"
    );
    same_solid(vol(&out), 4_268.327_969_297_9);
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

/// Row `PF6060`: the 6 x 4 box turned so the seam meets its 6-long face 0.1 of the way from its
/// corner, the sphere's face rewritten as its exact NURBS image (`scx_bodyq::nurbs_twin`), on
/// `proofs`: the round of 1 on the junction loop. The face's box runs a few ulps past one turn,
/// so the image has its period (row `PF5973`). With `promoted` false no net is read as the
/// surface it images (row `PF6194`).
fn periodic_image_rounded(proofs: Proofs, promoted: bool) -> (Brep, scx_check::Findings) {
    let (w, d) = (6.0, 4.0);
    let body = joined(w, d, -fmath::atan2(0.9 * d, w), proofs);
    let edges = junction(&body);
    let twin = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
    assert!(
        twin.faces().any(|f| matches!(
            f.surface(),
            Surface::Nurbs(n) if n.period(scx_nurbs_surface::ParamAxis::U).is_some()
        )),
        "{proofs:?}: no periodic image"
    );
    let asks = [BlendAsk {
        edges,
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    }];
    let settled = |f: &mut dyn FnMut(&mut Cx<'_>)| {
        if promoted {
            with_cx(proofs, f);
        } else {
            with_cx_unpromoted(proofs, f);
        }
    };
    let mut out = None;
    settled(&mut |cx| {
        out = Some(
            blend_with(&twin, &asks, &BlendOptions::default(), cx)
                .unwrap_or_else(|e| panic!("{proofs:?}, promoted {promoted}: {e}"))
                .done
                .body,
        );
    });
    let out = out.unwrap();
    let mut found = None;
    settled(&mut |cx| found = Some(scx_check::check(&out, cx, Scope::Full).unwrap()));
    (out, found.unwrap())
}

/// The closed form both kinds of face agree on: the seam-free box square to x
/// ([`a_sphere_seam_through_an_oblong_box_corner_rounds_in_both_modes`]).
const PERIODIC_IMAGE_ROUNDED: f64 = 4_268.327_969_297_9;

/// Row `PF6060`: on the periodic image the round past the Turn's mitre crosses the image's
/// seam before the corner. The seam is a knot line of the periodic net, and the march past it
/// takes the next copy's piece, so it reaches the mitre's crossing as on the open image (u
/// 5.1134) and the corner is mitred. Before, the march read the last piece's polynomial carried
/// on past the seam, its certified spans degraded, it stopped short (u 4.95 sampled, 5.007
/// proved, the crossing at 5.0095) and the corner was refused (`blend_mitre`) in both modes.
/// Since row `PF6209` the seam is first turned to the corner, and since `PF6007` each round's end
/// caps join the net they run on from: Prove has the seam-free solid's 10 faces, Full clean, the
/// closed form to 1e-7. Sample is
/// [`a_periodic_sphere_image_s_corner_rounds_clean_in_sample`].
#[test]
fn a_periodic_sphere_image_s_seam_beside_a_box_corner_rounds_as_the_sphere_does() {
    for promoted in [true, false] {
        let (out, found) = periodic_image_rounded(Proofs::Prove, promoted);
        assert_eq!(out.faces().len(), 10, "promoted {promoted}");
        assert!(
            found.list.is_empty() && found.undecided.is_empty(),
            "{found:?}"
        );
        assert!(
            (vol(&out) - PERIODIC_IMAGE_ROUNDED).abs() <= 1e-7,
            "{}",
            vol(&out)
        );
    }
}

/// The area of the rolling-ball round of radius 1 between the ball of radius 10 and the 6 x 4
/// box's four sides, from above, mm2. Beside a side at 3 (or 2) from the axis the ball's centre
/// runs at `A` = 4 (or 3) from it, on the sphere of radius 11: a circle of radius
/// `c = sqrt(121 - A^2)`. The round there is `(A - cos f, (c - sin f) sin h, (c - sin f) cos h)`,
/// `0 <= f <= a = acos(A/11)`, its area element `(c - sin f) df dh`. The assumption on the trim:
/// it ends each round inside `|y| <= B`, `B` = 3 (or 4) the box's half length along that side
/// widened by the round. There `c - sin f >= 10 c / 11`, so `|h| <= asin(1.1 B / c)`, and the
/// two pairs of rounds have at most `4 sum asin(1.1 B / c) (c a - 1 + A/11)` = 37.525.
const ROUNDS_AREA: f64 = 40.0;

/// The same round in Sample: the same 10 faces, Full clean (row `PF6070`: the mitre's march
/// met the sphere's image past its seam as the last span run on, gave up, and the two-point
/// trace taken in its place ended on the other branch of the two rounds' intersection, with an
/// undecided `LoopsCross`; a piece is now read on its own copy and the march reaches the
/// corner). The volume is the closed form's within the body's approximation tolerance over the
/// rounds' area, at most [`ROUNDS_AREA`]: to first order what rounds that far off the rolling
/// ball can differ by. It is a scale for a regression, not a proved bound of the volume, which
/// would need the trims' and the integration's errors too.
#[test]
fn a_periodic_sphere_image_s_corner_rounds_clean_in_sample() {
    for promoted in [true, false] {
        let (out, found) = periodic_image_rounded(Proofs::Sample, promoted);
        assert_eq!(out.faces().len(), 10, "promoted {promoted}");
        assert!(
            found.list.is_empty() && found.undecided.is_empty(),
            "{found:?}"
        );
        let allow = ROUNDS_AREA * out.resolution().approx().mm();
        assert!(
            (vol(&out) - PERIODIC_IMAGE_ROUNDED).abs() <= allow,
            "{} within {allow}",
            vol(&out)
        );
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
/// columns above the sphere up to `top`.
fn union_truth(a: f64, b: f64, top: f64) -> f64 {
    let above = integral(&|x| top * b - arc_area(R * R - x * x, b), 0.0, a, 1e-12);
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

/// [`capped_truth`] on a box whose top ([`TOP`]) no round reaches.
fn mitred_truth(a: f64, b: f64, r: f64) -> f64 {
    capped_truth(a, b, TOP, r)
}

/// `[0, end]` cut wherever one of `gs` changes sign, each change bisected between the 64
/// points it is looked for at: the pieces an integrand with those kinks is smooth on.
fn smooth(gs: &[&dyn Fn(f64) -> f64], end: f64) -> Vec<f64> {
    let n = 64_u32;
    let mut cuts = vec![0.0, end];
    for g in gs {
        for i in 0..n {
            let at = |i: u32| end * f64::from(i) / f64::from(n);
            let (mut lo, mut hi) = (at(i), at(i + 1));
            let above = g(lo) > 0.0;
            if above == (g(hi) > 0.0) {
                continue;
            }
            for _ in 0..80 {
                let m = (lo + hi) / 2.0;
                if above == (g(m) > 0.0) {
                    lo = m;
                } else {
                    hi = m;
                }
            }
            cuts.push((lo + hi) / 2.0);
        }
    }
    cuts.sort_unstable_by(f64::total_cmp);
    cuts
}

/// The closed form of the sphere and box (footprint `[-a, a] x [-b, b]`, top at `top`)
/// united, its foot rounded `r`, the rounds mitred at the box's upright edges (as both
/// kernels build every corner the seam does not touch) and every round's fill kept under the
/// top's plane: each side's round fills the curved triangle between the side's plane, the
/// sphere and its ball, revolved about the side's normal axis, whose columns over the plane
/// outside the box have closed-form tops (the lower of `sqrt(lower(x)^2 - y^2)` and `top`)
/// and bottoms (the sphere); at a corner the fill lies under both sides' tops. Taken by
/// quadrature to 1e-11, cut where a round meets the top's plane or the other round.
pub(crate) fn capped_truth(a: f64, b: f64, top: f64, r: f64) -> f64 {
    capped_truth_under(a, b, top, &|_| top, r)
}

/// [`capped_truth`] with the top going on past the sides `x = -a` and `x = a` at the height
/// `beside(|x|)`, `top` at `a`: a top that bends past its rim there.
pub(crate) fn capped_truth_under(
    a: f64,
    b: f64,
    top: f64,
    beside: &dyn Fn(f64) -> f64,
    r: f64,
) -> f64 {
    let (lx, xs) = side(a, r);
    let (ly, ys) = side(b, r);
    // along a round from its side (0) to the sphere: x = a + r - r cos(t)
    let (tx, ty) = (fmath::acos((a + r - xs) / r), fmath::acos((b + r - ys) / r));
    let at = |a: f64, t: f64| a + r - r * fmath::cos(t);
    let pieces = |f: &dyn Fn(f64) -> f64, cuts: &[f64], tol: f64| -> f64 {
        cuts.windows(2).map(|w| integral(f, w[0], w[1], tol)).sum()
    };
    let strip = |a: f64, b: f64, lower: &dyn Fn(f64) -> f64, end: f64, top: &dyn Fn(f64) -> f64| {
        // the circle of radius lower(x) stands over the top for y under `over(x)`
        let over2 = |x: f64| lower(x) * lower(x) - top(x) * top(x);
        let area = |t: f64| {
            let x = at(a, t);
            let c2 = lower(x) * lower(x);
            let y = over2(x).max(0.0).sqrt().min(b);
            let under = top(x) * y + arc_area(c2, b) - arc_area(c2, y);
            (under - arc_area(R * R - x * x, b)) * r * fmath::sin(t)
        };
        let cuts = smooth(&[&|t| over2(at(a, t)), &|t| over2(at(a, t)) - b * b], end);
        4.0 * pieces(&area, &cuts, 1e-12)
    };
    let sides = strip(a, b, &lx, tx, beside) + strip(b, a, &ly, ty, &|_| top);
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
            (zx.min(zy).min(beside(x)) - (R * R - x * x - y * y).sqrt()) * r * fmath::sin(p)
        };
        let apart = |p: f64| {
            let (zx, zy, _) = tops(p);
            zx - zy
        };
        let over = |p: f64| {
            let (zx, zy, _) = tops(p);
            zx.min(zy) - beside(x)
        };
        pieces(&inner, &smooth(&[&apart, &over], ty), 1e-13) * r * fmath::sin(t)
    };
    // the corner's columns reach the top's plane up to where the nearest one (y = b) does
    let over = |t: f64| {
        let x = at(a, t);
        (lx(x) * lx(x) - b * b).min(ly(b) * ly(b) - x * x) - beside(x) * beside(x)
    };
    union_truth(a, b, top) + sides + 4.0 * pieces(&column, &smooth(&[&over], tx), 1e-12)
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
    let truth = union_truth(3.0, 2.0, TOP);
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

/// The junction of the 6 x 4 box, turned `turn`, rounded 1 on its NURBS twin with geometry
/// promotion disabled: the seam-free solid. Built, Full-clean, no face read as a sphere or a
/// torus, one round per side of the box (the seam parts none), the mitred closed form's
/// volume, and the analytic body's counts, the box's four upright edges still the edges they
/// were. At each corner the side rail of the shallower round runs on past its side face, whose
/// net ends at the box's edge, by the 0.099 between the two rounds' ends there: the side runs on
/// under it as its plane does (row `PF6495`), each of two sides at both its ends. (Before, a face of
/// 1.5e-4 mm2 was built there, the pin's `bevel_gap_patch`, row `PF4342`, and joined to the side
/// after, row `PF6007`.) `reversed` asks the edges the other way round.
fn twin_rounds_as_the_seam_free_solid(turn: f64, proofs: Proofs, reversed: bool) {
    let analytic = joined(6.0, 4.0, turn, proofs);
    let mut edges = junction(&analytic);
    if reversed {
        edges.reverse();
    }
    let upright: Vec<EdgeId> = analytic
        .edges()
        .filter(|e| {
            let [a, b] = e.ends().map(|v| analytic.vertex(v).unwrap().point());
            let sides = e
                .fins()
                .all(|f| matches!(analytic.face(f.face).unwrap().surface(), Surface::Plane(_)));
            sides && (a.z - b.z).abs() > 1.0
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(upright.len(), 4);
    let body = scx_bodyq::nurbs_twin(&analytic, &[]).unwrap().body;
    let asks = [BlendAsk {
        edges,
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    }];
    let out = with_cx_unpromoted(proofs, |cx| {
        blend_with(&body, &asks, &BlendOptions::default(), cx)
            .unwrap_or_else(|e| panic!("turned {turn}, {proofs:?}: {e}"))
            .done
            .body
    });
    let found = with_cx_unpromoted(proofs, |cx| {
        scx_check::check(&out, cx, Scope::Full).unwrap()
    });
    assert!(
        found.list.is_empty() && found.undecided.is_empty(),
        "turned {turn}, {proofs:?}: {found:?}"
    );
    assert!(
        out.faces()
            .all(|f| !matches!(f.surface(), Surface::Torus(_) | Surface::Sphere(_))),
        "turned {turn}, {proofs:?}: a face was promoted"
    );
    let counts = [out.faces().len(), out.edges().len(), out.vertices().len()];
    assert_eq!(counts, [10, 27, 18], "turned {turn}, {proofs:?}");
    assert!(
        upright.iter().all(|&e| out.edge(e).is_some()),
        "turned {turn}, {proofs:?}: an upright edge lost its id"
    );
    let nets = out
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Procedural(_)))
        .count();
    assert_eq!(nets, 4, "turned {turn}, {proofs:?}: a round parted");
    same_solid(vol(&out), mitred_truth(3.0, 2.0, 1.0));
    ribs_hold_their_sides_growth(&body, &out, &format!("turned {turn}, {proofs:?}"));
    top_picked_later(&out, proofs, &format!("turned {turn}, {proofs:?}"));
}

/// The direction of `surface`'s normal at `uv`, by differences (unsigned use only).
fn across(surface: &Surface, uv: Point2) -> Vec3 {
    let h = 1e-6;
    let along = |a: Point2, b: Point2| surface.point(b) - surface.point(a);
    let du = along(Point2::new(uv.x - h, uv.y), Point2::new(uv.x + h, uv.y));
    let dv = along(Point2::new(uv.x, uv.y - h), Point2::new(uv.x, uv.y + h));
    let n = du.cross(dv);
    n * (1.0 / n.length())
}

/// Rows `PF6495`, `PF6348`: two of `out`'s sides, `body`'s flat nets, have run on past both
/// their ends, each end for the cut of a round there. Each cut was made on the side continued
/// over its own end's box, and the side took on one surface, over both boxes. The two boxes
/// differ by a rounding or not at all: a cut made on the box of both stands on the side's own
/// surface and owes nothing. One made on another continuation has its edge and its use on the
/// side charged at least the side's bound from the exact one, and each body here has one
/// (before, its edge was charged and its use still said it lay on the side exactly). Both its
/// uses then say what its edge does: what its march read, on that basis, and the growth.
/// Every cut lies as near the side as its use says, one with no bound to rounding. The other
/// edge past an end is the shallower round's rail, along which that round is tangent to the
/// side: it is no cut of the side, and holds its own edge's accuracy.
fn ribs_hold_their_sides_growth(body: &Brep, out: &Brep, what: &str) {
    let (mut grown, mut charged) = (0, 0);
    for side in out.faces() {
        let Some(own) = body.face(side.id()).map(|f| f.surface().clone()) else {
            continue;
        };
        let (had, has) = (own.domain(), side.surface().domain());
        // the ball's net is closed round its axis, and no side
        let bounded = |d: ParamDomain| match d {
            ParamDomain::Bounded(x) => Some(x),
            _ => None,
        };
        let (Some(u), Some(v), Some(to_u), Some(to_v)) = (
            bounded(had.u),
            bounded(had.v),
            bounded(has.u),
            bounded(has.v),
        ) else {
            continue;
        };
        if had == has {
            continue;
        }
        grown += 1;
        let more =
            scx_surface::extended_within(&own, Extent2d::from_intervals(to_u, to_v)).unwrap();
        assert!(more > 0.0, "{what}: nothing to charge");
        // the cuts past each side of the old domain
        let mut past = [0; 4];
        for used in side.uses() {
            let edge = out.edge(used.record().edge).unwrap();
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                continue;
            };
            let UseGeom::Pcurve { curve: on, .. } = &used.record().geom else {
                continue;
            };
            let at = |k: u32| interval.min() + f64::from(k) / 64.0 * interval.length();
            let mut beyond = [false; 4];
            for k in 0..=64 {
                let p = on.point(at(k));
                let off = [u.min() - p.x, p.x - u.max(), v.min() - p.y, p.y - v.max()];
                for (b, off) in beyond.iter_mut().zip(off) {
                    *b |= off > 1e-6;
                }
            }
            if beyond == [false; 4] {
                continue;
            }
            let acc = edge.accuracy().map_or(0.0, |r| r.acc.length().mm());
            let bound = used.bound().map_or(0.0, |r| r.acc.length().mm());
            let round = edge.uses().find(|x| x.face().id() != side.id()).unwrap();
            let UseGeom::Pcurve { curve: there, .. } = &round.record().geom else {
                panic!("{what}: a point use");
            };
            let sine = across(side.surface(), on.point(at(32)))
                .cross(across(round.face().surface(), there.point(at(32))))
                .length();
            let cut = sine > 1e-3;
            if cut {
                for (n, b) in past.iter_mut().zip(beyond) {
                    *n += i32::from(b);
                }
                if acc >= more && bound >= more {
                    charged += 1;
                    // the cut was marched: what was read of its images is on its edge, and both
                    // uses say as much, on the same basis, and not the growth alone as proved
                    let rec = edge.accuracy().unwrap();
                    assert!(acc > more, "{what}: the march read no gap");
                    for u in [used, round] {
                        let had = u.bound().unwrap();
                        assert_eq!(had.acc, rec.acc, "{what}: {had:?}, {rec:?}");
                        assert_eq!(had.basis, rec.basis, "{what}");
                    }
                }
            }
            let holds = if cut { bound.min(acc) } else { acc };
            for k in 0..=64 {
                let gap = (curve.point(at(k))).distance(side.surface().point(on.point(at(k))));
                // 1e-13: the rounding of the two evaluations at 13 mm
                assert!(gap <= holds + 1e-13, "{what}: {gap:e} over {holds:e}");
            }
        }
        let mut cuts = past;
        cuts.sort_unstable();
        assert_eq!(cuts, [0, 0, 1, 1], "{what}: one cut past each of two ends");
    }
    assert_eq!(grown, 2, "{what}: the sides that ran on");
    assert!(charged >= 1, "{what}: no cut charged its side's growth");
}

/// Row `PF6495`: a later pick on the grown sides: each of the four top edges of `out`, the 6 by
/// 4 box's top, rounded 0.5 by itself. Each bounds one side, two of the four grown. One more
/// face each, and the round takes `r^2 (1 - pi/4)` along the edge, ending square on the sides
/// beside it.
fn top_picked_later(out: &Brep, proofs: Proofs, what: &str) {
    let point = |v: VertexId| out.vertex(v).unwrap().point();
    let highest = out.vertices().map(|v| v.point().z).fold(0.0, f64::max);
    let top: Vec<EdgeId> = out
        .edges()
        .filter(|e| {
            e.ends()
                .iter()
                .all(|&v| (point(v).z - highest).abs() < 1e-9)
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(top.len(), 4, "{what}");
    let r: f64 = 0.5;
    for e in top {
        let [a, b] = out.edge(e).unwrap().ends().map(point);
        let asks = [BlendAsk {
            edges: vec![e],
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        }];
        let (then, found) = with_cx_unpromoted(proofs, |cx| {
            let then = blend_with(out, &asks, &BlendOptions::default(), cx)
                .unwrap_or_else(|x| panic!("{what}, then {e:?}: {x}"))
                .done
                .body;
            let found = scx_check::check(&then, cx, Scope::Full).unwrap();
            (then, found)
        });
        assert!(
            found.list.is_empty() && found.undecided.is_empty(),
            "{what}, then {e:?}: {found:?}"
        );
        assert_eq!(then.faces().len(), out.faces().len() + 1, "{what}, {e:?}");
        let gone = (b - a).length() * r * r * (1.0 - std::f64::consts::FRAC_PI_4);
        let got = vol(out) - vol(&then);
        assert!((got - gone).abs() < 1e-6, "{what}, {e:?}: {got} vs {gone}");
    }
}

/// Row `PF6352` (case-lab point `corner_nurbs`): the box's corner exactly on the seam of the
/// sphere's twin. The sphere's corner there is concave between the two rounded edges, as at the
/// box's other three corners, and the seam running into it is no edge of it. Read as one more
/// edge, it sent this corner alone down the stepped turn, refused `blend_corner_solve` with
/// the rails 0.31 apart. The pin refuses it (`Status`).
#[test]
fn a_box_corner_on_the_seam_of_the_sphere_s_nurbs_twin_rounds_as_one_off_it() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        twin_rounds_as_the_seam_free_solid(corner_turn(6.0, 4.0), proofs, false);
    }
}

/// Row `PF6209` (case-lab point `seam_off_corner_nurbs`): the box turned 40 degrees, the twin's
/// seam ending inside one round. It is turned in the net's `u` to the nearer corner first, as
/// the analytic sphere's is (row `PF6154`), and parts no round: before, 15 faces. The pin
/// refuses it (`BlendFailed`).
#[test]
fn a_seam_off_a_box_corner_adds_no_round_on_the_nurbs_twin() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        twin_rounds_as_the_seam_free_solid(40_f64.to_radians(), proofs, false);
    }
}

/// Row `PF6495`: the same with the edges asked in the other order.
#[test]
fn the_nurbs_twin_s_sides_run_on_alike_in_either_pick_order() {
    twin_rounds_as_the_seam_free_solid(40_f64.to_radians(), Proofs::Sample, true);
}

/// The pin's `tests/blend_sphere_seam_corner.rs` (SolidCraft #35498, row `PF6320`): the sphere
/// of radius 50 and the 50 x 50 x 75 box standing on z 0, centred on z and turned so its corner
/// (25, 25) lies `off` degrees past the sphere's seam (+x), joined; every edge between two
/// faces rounded 5, on the analytic body or, with `net`, on its NURBS twin with geometry
/// promotion disabled. Full-clean; the volume and the area.
fn all_rounded(off: f64, net: bool, proofs: Proofs) -> [f64; 2] {
    let mut body = with_cx(proofs, |cx| {
        let ball = sphere(&Frame::WORLD, mm(50.0), cx).unwrap().body;
        let (s, c) = fmath::sin_cos((off - 45.0).to_radians());
        let at = Point3::new(25.0 * (s - c), -25.0 * (s + c), 0.0);
        let f = Frame::new(at, Vec3::Z, Vec3::new(c, s, 0.0)).unwrap();
        let b = block(&f, [mm(50.0), mm(50.0), mm(75.0)], cx).unwrap().body;
        boolean(&ball, &b, BooleanOp::Union, cx).unwrap().body
    });
    if net {
        body = scx_bodyq::nurbs_twin(&body, &[]).unwrap().body;
    }
    let edges = body
        .edges()
        .filter(|e| {
            let f: Vec<_> = e.fins().map(|f| f.face).collect();
            f.len() == 2 && f[0] != f[1]
        })
        .map(scx_brep::Edge::id)
        .collect();
    let asks = [BlendAsk {
        edges,
        size: Size::Radius(mm(5.0)),
        section: Section::Circle,
    }];
    let run = |cx: &mut Cx<'_>| {
        let out = blend_with(&body, &asks, &BlendOptions::default(), cx)
            .unwrap_or_else(|e| panic!("{off} degrees off, {proofs:?}: {e}"))
            .done
            .body;
        let found = scx_check::check(&out, cx, Scope::Full).unwrap();
        (out, found)
    };
    let (out, found) = if net {
        with_cx_unpromoted(proofs, run)
    } else {
        with_cx(proofs, run)
    };
    assert!(
        found.list.is_empty() && found.undecided.is_empty(),
        "{off} degrees off, {proofs:?}: {found:?}"
    );
    let area = scx_mass::area(
        &out,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    [vol(&out), area]
}

/// Row `PF6320`, the pin's `a_corner_on_the_spheres_seam_rounds_as_one_off_it`: the sphere is
/// symmetric about z, so the box with a corner on its seam and the same box 15 degrees on are
/// one solid turned. The pin built the corner on the seam lopsided (volumes 5.5e-6 apart) and
/// turns the seam off the corner first; here the seam is no edge of the corner, so it is
/// built as the others are. The pin's bound, 1e-6 of each.
#[test]
fn a_corner_on_the_sphere_s_seam_rounds_as_one_off_it() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let (on, off) = (
            all_rounded(0.0, false, proofs),
            all_rounded(15.0, false, proofs),
        );
        for (x, y) in on.into_iter().zip(off) {
            assert!((x - y).abs() <= 1e-6 * x, "{proofs:?}: {on:?} vs {off:?}");
        }
    }
}

/// The `w` by `d` box standing 0.5 above the sphere's top, its foot rounded `fillet`: built
/// Full clean ([`rounded_to`]) at the capped closed form with `counts` faces, edges and vertices,
/// the box's top still there.
fn capped_by_the_top(w: f64, d: f64, fillet: f64, counts: [usize; 3], proofs: Proofs) {
    let top = R + 0.5;
    let truth = capped_truth(w / 2.0, d / 2.0, top, fillet);
    let (out, got) = rounded_to(w, d, 0.0, top, fillet, proofs, false);
    let v = vol(&out);
    assert!(
        (v - truth).abs() <= 1e-6,
        "{w} x {d}, {fillet}, {proofs:?}: {v} vs {truth}"
    );
    // the box's top and the sphere, a round per side (the long sides' parted by the seam where
    // it crosses one), and what is left of the sides; one edge where two pieces of one circle
    // meet, in either mode (row `PF6511`)
    assert_eq!(got, counts, "{w} x {d}, {fillet}, {proofs:?}");
    let top_face = out.faces().any(|f| {
        matches!(f.surface(), Surface::Plane(p)
            if (p.frame().origin().z - top).abs() <= 1e-9
                && Vec3::from(p.frame().z()).cross(Vec3::Z).length() <= 1e-12)
    });
    assert!(top_face, "{w} x {d}, {fillet}, {proofs:?}: no top");
}

/// Row `PF6346`: a box standing only 0.5 above the sphere's top, its foot rounded so wide that
/// each round of the box's long sides would rise past the box's top edge where the sphere
/// rises highest under it (the round's rail on the side meets the top's plane once the round
/// is past about 0.62 on a 2 mm wide box). The pin's crease trim
/// (`concave_blend_walls_past`): every round's fill is kept under the top's plane continued,
/// the top run out to the round. scx routes the plan there up front from the sections (the
/// trace runs on the side's surface from end to end, so the plan has no overflow). The truth
/// is [`capped_truth`]; the pin 784a872481 builds this box at 4204.2268319327.
#[test]
fn a_foot_round_over_a_low_box_s_top_is_capped_by_the_top() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        capped_by_the_top(2.0, 8.0, 1.0, [12, 33, 22], proofs);
    }
}

/// Row `PF5763`: as [`a_foot_round_over_a_low_box_s_top_is_capped_by_the_top`] on a square box
/// whose rounds pass the top at its corners too, so the corners' common fill is capped with
/// them. The pin refuses it (`TooLarge`, docs/12 `sphere-box-capped-foot-round-refused`).
#[test]
fn a_foot_round_over_a_low_square_box_s_corners_is_capped_by_the_top() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        capped_by_the_top(2.0, 2.0, 1.5, [6, 22, 17], proofs);
    }
}

/// Row `PF6346`: just under the reach (0.6 on the 2 x 8 box) no rail passes the top's edge,
/// so the plan keeps the insert's route and its body: 10 faces, 27 edges, 18 vertices, as
/// before the crease trim took the capped rounds. [`capped_truth`]'s cap cuts nothing there.
#[test]
fn a_foot_round_under_a_low_box_s_top_keeps_the_insert_s_body() {
    let truth = capped_truth(1.0, 4.0, R + 0.5, 0.6);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let (out, counts) = rounded_to(2.0, 8.0, 0.0, R + 0.5, 0.6, proofs, false);
        assert_eq!(counts, [10, 27, 18], "{proofs:?}");
        let v = vol(&out);
        assert!((v - truth).abs() <= 1e-6, "{proofs:?}: {v} vs {truth}");
    }
}

/// The sphere united with the prism `|x| < 1` whose section in the (y, z) plane is a box of
/// `|y| < 4` under the roof `roof`, its points from y = 4 down to y = -4: the body, and it
/// with the foot rounded 1 (built, Full clean).
fn roofed(roof: &[[f64; 2]], proofs: Proofs) -> Result<(Brep, Brep), InsertError> {
    roofed_from(4.0, roof, proofs)
}

/// [`roofed`] on the bottom `|y| < half`, 1 under the foot's corners at `|y|` = 4.
fn roofed_from(half: f64, roof: &[[f64; 2]], proofs: Proofs) -> Result<(Brep, Brep), InsertError> {
    let bottom = (R * R - 17.0_f64).sqrt() - 1.0;
    let pts: Vec<Point2> = [[-half, bottom], [half, bottom]]
        .iter()
        .chain(roof)
        .map(|p| Point2::new(p[0], p[1]))
        .collect();
    let body = with_cx(proofs, |cx| {
        let segs = (0..pts.len())
            .map(|i| Segment::line(pts[i], pts[(i + 1) % pts.len()]))
            .collect();
        let region = Region::new(segs, vec![], cx.doc.resolution()).unwrap();
        let f = Frame::new(Point3::ORIGIN, Vec3::X, Vec3::Y).unwrap();
        let prism = extrude(&region, &f, Span::new(mm(-1.0), mm(1.0)), cx)
            .unwrap()
            .body;
        let ball = sphere(&Frame::WORLD, mm(R), cx).unwrap().body;
        boolean(&ball, &prism, BooleanOp::Union, cx).unwrap().body
    });
    let asks = [BlendAsk {
        edges: junction(&body),
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    }];
    let out = with_cx(proofs, |cx| {
        blend_with(&body, &asks, &BlendOptions::default(), cx).map(|b| b.done.body)
    })?;
    let found = with_cx(proofs, |cx| {
        scx_check::check(&out, cx, Scope::Full).unwrap()
    });
    assert!(
        found.list.is_empty() && found.undecided.is_empty(),
        "{roof:?}, {proofs:?}: {found:?}"
    );
    Ok((body, out))
}

/// t2 review 1221zzUU (PF6346, A3): only a rim the round's rail really reaches caps it. The
/// roof is flat at 11.2 up to y = 3 and rises from there to 11.4 at y = 4, so all of it lies
/// over the long sides' rails, whose highest point is sqrt(117) = 10.817 at y = 0. The rising
/// strip's plane continued is at 10.6 there, under the rail, and square to the side with the
/// foot wholly under it: read without its rim it cut the round where nothing ends it. The
/// round adds what it adds under a flat roof high above it.
#[test]
fn a_roof_over_the_foot_round_s_rail_does_not_cap_it() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let added = |roof: &[[f64; 2]]| {
            let (body, out) = roofed(roof, proofs).unwrap();
            vol(&out) - vol(&body)
        };
        let high = added(&[[4.0, 12.0], [-4.0, 12.0]]);
        let rising = added(&[[4.0, 11.4], [3.0, 11.2], [-4.0, 11.2]]);
        assert!(
            (rising - high).abs() <= 1e-6,
            "{proofs:?}: {rising} under the rising roof, {high} under the high one"
        );
    }
}

/// As above beside a rim the rails do reach: the roof is flat at 10.5 up to y = 3 and rises
/// from there to 10.7 at y = 4. The rail leaves the side across the flat part (at
/// |y| = sqrt(117 - 10.5^2) = 2.598) and passes under the rising strip, so the round is
/// capped at 10.5 alone and adds what it adds on the box 0.5 above the sphere
/// ([`capped_truth`]).
#[test]
fn a_foot_round_is_capped_by_the_part_of_the_roof_its_rail_crosses() {
    let truth = capped_truth(1.0, 4.0, R + 0.5, 1.0) - union_truth(1.0, 4.0, R + 0.5);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let (body, out) = roofed(&[[4.0, 10.7], [3.0, 10.5], [-4.0, 10.5]], proofs).unwrap();
        let added = vol(&out) - vol(&body);
        assert!(
            (added - truth).abs() <= 1e-6,
            "{proofs:?}: {added} vs {truth}"
        );
    }
}

/// What the ridged roof `z = 10.7 - |y| / 10` takes off the 2 x 8 box's foot rounds of 1, which
/// reach over it on the long sides only: at the distance x from the middle the round's top is
/// the circle `y^2 + z^2 = lower(x)^2` ([`side`]), over the roof between the roots of
/// `1.01 y^2 - 2.14 y + 10.7^2 - lower(x)^2`.
fn over_the_ridge() -> f64 {
    let (lower, xs) = side(1.0, 1.0);
    let x = |t: f64| 2.0 - fmath::cos(t);
    let c2 = |t: f64| lower(x(t)) * lower(x(t));
    let disc = |t: f64| 2.14 * 2.14 - 4.04 * (10.7 * 10.7 - c2(t));
    let area = |t: f64| {
        let root = disc(t).max(0.0).sqrt();
        let (lo, hi) = (((2.14 - root) / 2.02).max(0.0), (2.14 + root) / 2.02);
        let under = 10.7 * (hi - lo) - 0.05 * (hi * hi - lo * lo);
        let over = arc_area(c2(t), hi) - arc_area(c2(t), lo) - under;
        if disc(t) > 0.0 {
            over * fmath::sin(t)
        } else {
            0.0
        }
    };
    let cuts = smooth(&[&disc, &|t| c2(t) - 10.7 * 10.7], fmath::acos(2.0 - xs));
    4.0 * cuts
        .windows(2)
        .map(|w| integral(&area, w[0], w[1], 1e-11))
        .sum::<f64>()
}

/// A ridged roof, 10.3 at |y| = 4 up to 10.7 at y = 0: the ridge stands under the rail, so each
/// slope's rim ends inside the round. The roof turns down there, so each slope continued past
/// the ridge lies over the other: the round is kept under both.
#[test]
fn a_foot_round_over_a_ridged_roof_is_capped_by_both_slopes() {
    let truth = capped_truth(1.0, 4.0, TOP, 1.0) - union_truth(1.0, 4.0, TOP) - over_the_ridge();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let (body, out) = roofed(&[[4.0, 10.3], [0.0, 10.7], [-4.0, 10.3]], proofs).unwrap();
        let added = vol(&out) - vol(&body);
        assert!(
            (added - truth).abs() <= 1e-6,
            "{proofs:?}: {added} vs {truth}"
        );
    }
}

/// A valley, 10.7 at |y| = 4 down to 10.5 at y = 0: each slope continued past the valley runs
/// under the other, where the box's side goes on, so the two walls do not say what ends the
/// round. It is refused, not cut by both and not built as if its rail stayed on the side.
#[test]
fn a_foot_round_over_a_valley_roof_is_refused() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let made = roofed(&[[4.0, 10.7], [0.0, 10.5], [-4.0, 10.7]], proofs)
            .map(|(body, out)| vol(&out) - vol(&body));
        assert!(made.is_err(), "{proofs:?}: added {made:?}");
    }
}

/// The 2 x 8 box flared at 45 degrees along y (its foot's corners at |y| = 4 as before) under a
/// roof at 10.5, and the same with the roof stepped down to 9.7 beyond y = 4.4. The long sides'
/// rails run on past the arcs' ends, up to the leaning edges ((4.65, 9.76) on the side), where the
/// round turns: over the step's rim, all of which lies past the end ray (y / z = 0.439). So the
/// step's round is the flat roof's less what of it stands over the step, or refused.
fn flared_step(proofs: Proofs) -> (Result<f64, InsertError>, Result<f64, InsertError>) {
    let foot = (R * R - 17.0_f64).sqrt();
    let side = |z: f64| 4.0 + z - foot;
    let end = side(10.5);
    let flat = roofed_from(3.0, &[[end, 10.5], [-end, 10.5]], proofs);
    let step = [[side(9.7), 9.7], [4.4, 9.7], [4.4, 10.5], [-end, 10.5]];
    let stepped = roofed_from(3.0, &step, proofs).map(|(body, out)| vol(&out) - vol(&body));
    let truth = flat.map(|(body, out)| {
        // over the step: |x| < 4, 4.4 < y < 9, 9.7 < z < 13
        let over = |b: &Brep| {
            with_cx(proofs, |cx| {
                let f = Frame::new(Point3::new(-4.0, 4.4, 9.7), Vec3::Z, Vec3::X).unwrap();
                let tool = block(&f, [mm(8.0), mm(4.6), mm(3.3)], cx).unwrap().body;
                vol(&boolean(b, &tool, BooleanOp::Intersect, cx).unwrap().body)
            })
        };
        (vol(&out) - vol(&body)) - (over(&out) - over(&body))
    });
    (stepped, truth)
}

#[test]
fn a_mitred_round_past_a_flared_box_s_end_ray_is_not_built_over_a_step() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let (stepped, truth) = flared_step(proofs);
        if let Ok(v) = stepped {
            let truth = truth.unwrap();
            assert!((v - truth).abs() <= 1e-6, "{proofs:?}: {v} vs {truth}");
        }
    }
}

/// Row `PF6494`: the same body as its NURBS twin with geometry promotion disabled, its corner on
/// the seam and 15 degrees off it. Truth, no kernel in it: the sphere, the box over it, its top
/// and upright edges rounded, and the junction round's band integrated between the ball's two
/// contacts as it rolls on the sphere along the sides and round the upright rounds
/// (Gauss-Legendre at 20 and 32 points agreeing to 1e-13). Before, 15 degrees off the twin was
/// Full-clean and 31.39 over it (four corners filled, none of them the rolling ball's), and on
/// the seam it refused.
#[test]
fn the_pin_s_box_rounds_to_the_rolling_ball_on_the_nurbs_twin() {
    const TRUTH: f64 = 595_645.291_194_67;
    for net in [false, true] {
        for off in [0.0, 15.0] {
            let [v, _] = all_rounded(off, net, Proofs::Sample);
            assert!(
                (v - TRUTH).abs() <= 1e-9 * TRUTH,
                "{off} degrees off, net {net}: {v} vs {TRUTH}"
            );
        }
    }
}

/// Rows `PF6495`, `PF8645`, `PF8727`: a later pick of one upright edge beside the grown sides. The upright
/// ends at the top of the mitre of the two junction rounds and runs on smoothly there, between
/// one side and the other side's round, into an edge not asked.
///
/// The round ends square at that vertex, as beside a rounded foot, and takes off what an integral
/// without a kernel says (docs/research/88, "PF8645 as built"). The analytic body checks clean,
/// sampled; with proofs one pair stays undecided ([`right_but_for_the_run_on`]). On the NURBS twin nothing definite is found wrong, and the body owes the touch beside the
/// junction's net (`PF8734`). At 0.8 (0.5 and 0.8 beside a junction of 0.6) the ball reaches both
/// sides' rounds first, and either form is refused by name.
#[test]
fn an_upright_picked_after_the_junction_ends_square_in_either_form() {
    use scx_blend::{InsertError, PlanError, TraceError};
    use scx_num::cert::Basis;
    // the junction's radius, the upright's, and what that round takes off (`None`: refused)
    const TAKEN: [(f64, f64, Option<f64>); 6] = [
        (1.0, 0.3, Some(0.055_048_2)),
        (1.0, 0.5, Some(0.152_842)),
        (1.0, 0.8, None),
        (0.6, 0.3, Some(0.061_222_2)),
        (0.6, 0.5, None),
        (0.6, 0.8, None),
    ];
    let analytic = joined(6.0, 4.0, 40_f64.to_radians(), Proofs::Sample);
    let edges = junction(&analytic);
    let twin = scx_bodyq::nurbs_twin(&analytic, &[]).unwrap().body;
    for (body, what) in [(&analytic, "analytic"), (&twin, "net")] {
        let blend = |body: &Brep, edges: Vec<EdgeId>, r: f64| {
            let asks = [BlendAsk {
                edges,
                size: Size::Radius(mm(r)),
                section: Section::Circle,
            }];
            with_cx_unpromoted(Proofs::Sample, |cx| {
                blend_with(body, &asks, &BlendOptions::default(), cx).map(|x| x.done.body)
            })
        };
        for junction_r in [1.0, 0.6] {
            let out = blend(body, edges.clone(), junction_r).unwrap();
            let point = |v: VertexId| out.vertex(v).unwrap().point();
            let upright: Vec<EdgeId> = (out.edges())
                .filter(|e| {
                    let [a, b] = e.ends().map(point);
                    // the twin's lower ends are its traced rounds'
                    fmath::hypot(a.x - b.x, a.y - b.y) < 1e-3 && (a.z - b.z).abs() > 0.5
                })
                .map(scx_brep::Edge::id)
                .collect();
            assert_eq!(upright.len(), 4, "{what}");
            for (k, &e) in upright.iter().enumerate() {
                for (_, r, taken) in TAKEN.into_iter().filter(|t| t.0 == junction_r) {
                    let case = format!("{what} junction {junction_r} upright {k} r {r}");
                    let done = match (blend(&out, vec![e], r), taken) {
                        (Ok(done), Some(_)) => done,
                        (Err(InsertError::Corner { kind, .. }), None) if what == "analytic" => {
                            use scx_blend::{CornerKind::End, EndKind::AtSmooth};
                            assert!(matches!(kind, End(AtSmooth { .. })), "{case}: {kind:?}");
                            continue;
                        }
                        (Err(InsertError::Plan(PlanError::Trace { cause, .. })), None)
                            if what == "net" =>
                        {
                            let named = matches!(cause, TraceError::ContinuesTangentially { .. });
                            assert!(named, "{case}: {cause:?}");
                            continue;
                        }
                        (other, _) => panic!("{case}: {:?}", other.map(|b| vol(&b))),
                    };
                    let got = vol(&out) - vol(&done);
                    let taken = taken.unwrap();
                    assert!((got - taken).abs() < 3e-6, "{case}: {got} for {taken}");
                    assert_eq!(done.faces().count(), out.faces().count() + 3, "{case}");
                    if what == "net" {
                        let owed = Owed::TangentContact;
                        assert!(done.noted().contains(&Basis::Sampled { owed }), "{case}");
                    } else if k == 0 {
                        // the four are alike but for where the sphere's seam lies: one is checked
                        let report = with_cx(Proofs::Sample, |cx| {
                            scx_check::check(&done, cx, Scope::Full).unwrap()
                        });
                        assert!(report.is_clean(), "{case}: {report:?}");
                    }
                }
            }
        }
    }
}

/// The full check with proofs finds nothing wrong with `b`, and leaves at most one pair undecided
/// (`PF8734`): an upright's round and the lower of the two junction rounds beside it, where the
/// upright's round, run on past its cap, would touch the other. The two are apart: the junction's
/// round stands outside the box's side both touch, the upright's inside it, so they could meet only
/// on that side, and there the one's rail ends short of the other's.
fn right_but_for_the_run_on(case: &str, b: &Brep) {
    let report = with_cx(Proofs::Prove, |cx| {
        scx_check::check(b, cx, Scope::Full).unwrap()
    });
    assert!(
        report.list.is_empty() && report.class == scx_check::Class::Solid,
        "{case}: {report:?}"
    );
    assert!(report.undecided.len() <= 1, "{case}: {report:?}");
    for u in &report.undecided {
        let scx_check::Undecided::SsiRefused { a, b: other, .. } = u else {
            panic!("{case}: {u:?}")
        };
        let of = |torus: bool| {
            [*a, *other]
                .into_iter()
                .find(|&f| matches!(b.face(f).unwrap().surface(), Surface::Torus(_)) == torus)
                .unwrap_or_else(|| panic!("{case}: {u:?}"))
        };
        let (foot, piece) = (of(true), of(false));
        let between = |x, y| {
            b.edges().find(move |e| {
                let on: Vec<_> = e.fins().map(|f| f.face).collect();
                on.contains(&x) && on.contains(&y)
            })
        };
        assert!(between(foot, piece).is_none(), "{case}: they share an edge");
        // the box's side both touch, and a point's distance out of it
        let (side, plane) = b
            .faces()
            .find_map(|f| match f.surface() {
                Surface::Plane(p)
                    if between(f.id(), foot).is_some() && between(f.id(), piece).is_some() =>
                {
                    Some((f.id(), p))
                }
                _ => None,
            })
            .unwrap();
        let (origin, n) = (plane.frame().origin(), Vec3::from(plane.frame().z()));
        let out = if (Point3::ORIGIN - origin).dot(n) > 0.0 {
            -n
        } else {
            n
        };
        let stands = |f, sign: f64| {
            let face = b.face(f).unwrap();
            let over = face.uv_box().unwrap();
            let (u, v) = (over.x_interval(), over.y_interval());
            for i in 0..=40 {
                for j in 0..=40 {
                    let (s, t) = (f64::from(i) / 40.0, f64::from(j) / 40.0);
                    let at = Point2::new(u.min() + s * u.length(), v.min() + t * v.length());
                    let off = sign * (face.surface().point(at) - origin).dot(out);
                    assert!(off > -1e-6, "{case}: {f:?} {off}");
                }
            }
        };
        stands(foot, 1.0);
        stands(piece, -1.0);
        let along = |f| {
            let e = between(f, side).unwrap();
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                panic!("{case}: no curve")
            };
            (0..=400)
                .map(|i| curve.point(interval.min() + interval.length() * f64::from(i) / 400.0))
                .collect::<Vec<_>>()
        };
        let (rail, start) = (along(piece), along(foot));
        let gap = (rail.iter())
            .flat_map(|p| start.iter().map(|q| p.distance(*q)))
            .fold(f64::MAX, f64::min);
        assert!(gap > 4e-3, "{case}: {gap}");
    }
}

/// Row `PF8727`: the same round with proofs, on the analytic body.
#[test]
fn an_upright_picked_after_the_junction_ends_square_with_proofs() {
    // the junction's radius, the upright's, and the volume left (the integral above)
    for (junction_r, r, truth) in [(1.0, 0.5, 4_268.175_127_57), (0.6, 0.3, 4_266.848_638_06)] {
        let mut body = joined(6.0, 4.0, 40_f64.to_radians(), Proofs::Prove);
        let foot = junction(&body);
        let mut round = |edges: Vec<EdgeId>, r: f64| {
            let asks = [BlendAsk {
                edges,
                size: Size::Radius(mm(r)),
                section: Section::Circle,
            }];
            let done = with_cx_unpromoted(Proofs::Prove, |cx| {
                blend_with(&body, &asks, &BlendOptions::default(), cx)
                    .unwrap()
                    .done
                    .body
            });
            body = done.clone();
            done
        };
        let out = round(foot, junction_r);
        let upright = (out.edges())
            .find(|e| {
                let [a, b] = e.ends().map(|v| out.vertex(v).unwrap().point());
                fmath::hypot(a.x - b.x, a.y - b.y) < 1e-9 && (a.z - b.z).abs() > 0.5
            })
            .unwrap()
            .id();
        let done = round(vec![upright], r);
        let case = format!("junction {junction_r} r {r}");
        assert!((vol(&done) - truth).abs() < 3e-6, "{case}: {}", vol(&done));
        right_but_for_the_run_on(&case, &done);
    }
}
