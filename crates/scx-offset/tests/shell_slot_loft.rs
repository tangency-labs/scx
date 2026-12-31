// Written for solidcorex. Apache-2.0.
// After solidcore at commit ba1011fe0d: `crates/engine/src/tests.rs`
// (`shell_loft_slot_to_circle_builds_across_thicknesses`, #26579).
// Changes: the pin's test drives its engine (sketches, loft, shell, measure); here the loft and
// the shell are called directly, and each shell is also checked Full.
//! The pin's #26579 (#25895): a slot loft to a circle, shelled. The pin's surface-drop fix-ups
//! bent the offset walls' bottom trims into 2D cusps there (flattening a monotone crossing at a
//! knot, a pole sliver at the extended wall's knot line); scx fits each pcurve over its edge's
//! interval with no boundary fix-up moves (`scx_surface::fit_pcurve`). Since row PF2409 the
//! walls' offsets go on Ruled past the corner rulings, where they part. At 1 the shell builds
//! in both modes at the pin's volume, the march tracing the walls' offsets as the pin traces
//! them (row PF2941); at 0.5 it is refused by name at the slot's tangent corner ends in both
//! modes, as the pin kernel refuses. At 2 the pin kernel refuses, as scx does under
//! `Proofs::Sample` (PF2487, PF2779); under `Proofs::Prove` scx builds it at the integrated
//! volume (beyond the pin).
//! The same sketches lofted as the pin's engine lofts them (walls tangent along the corner
//! rulings) shell with both caps open (row PF2722).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_local::{LocalCause, LocalError, ReplaceUnsupported};
use scx_make::loft::{Loft, LoftRules, Section, loft, loft_piecewise};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::consts::ZONE_DEFAULT;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_offset::{Join, OffsetError, shell};
use scx_planar::Segment;
use scx_ssi::SsiError;
use scx_surface::Surface;

fn with_cx<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    with_proofs(Proofs::Prove, f)
}

fn with_proofs<R>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let d = Document::default();
    let (settings, mut scratch, stop) = (
        Settings::new().with_proofs(proofs),
        Scratch::new(),
        Stop::new(),
    );
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn level(z: f64) -> Frame {
    Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap()
}

/// The pin's sketches: the slot from (-20, 0) to (20, 0), 20 wide, on XY, and the circle of
/// radius 8 on the plane 20 above.
///
/// Lofted piece by piece ([`loft_piecewise`], the pin kernel's own `loft`, which these
/// tests' pin figures were made on): each segment skinned at its own parameter, so the walls
/// crease along the corner rulings (11843.941).
fn slot_to_circle() -> Brep {
    slot_to_circle_as(Some(false))
}

/// [`slot_to_circle`] lofted as the pin's engine (and SolidCraft) lofts the sketches: each
/// segment a curve drawn on its own ([`Section::with_joins`]), so the walls meet tangentially
/// all along the corner rulings, where the sections do (11808.963, the pin engine's loft).
fn slot_to_circle_joined() -> Brep {
    slot_to_circle_as(Some(true))
}

/// [`slot_to_circle`] by the ordinary loft with no joins given (PF5353): the same loft as
/// [`slot_to_circle_joined`], the joins taken as all `false`.
fn slot_to_circle_ordinary() -> Brep {
    slot_to_circle_as(None)
}

/// The sketches lofted: piece by piece (`Some(false)`), by the ordinary loft with joins all
/// `false` (`Some(true)`), or by the ordinary loft with none given (`None`).
fn slot_to_circle_as(joined: Option<bool>) -> Brep {
    let pt = Point2::new;
    let slot = vec![
        Segment::line(pt(-20.0, -10.0), pt(20.0, -10.0)),
        Segment::arc(
            pt(20.0, 0.0),
            pt(20.0, -10.0),
            pt(20.0, 10.0),
            Sense::Forward,
        ),
        Segment::line(pt(20.0, 10.0), pt(-20.0, 10.0)),
        Segment::arc(
            pt(-20.0, 0.0),
            pt(-20.0, 10.0),
            pt(-20.0, -10.0),
            Sense::Forward,
        ),
    ];
    let circle = vec![Segment::circle(pt(0.0, 0.0), 8.0, Sense::Forward)];
    let (mut bottom, mut top) = (
        Section::new(level(0.0), slot),
        Section::new(level(20.0), circle),
    );
    if joined == Some(true) {
        bottom = bottom.with_joins(vec![false; 4]);
        top = top.with_joins(vec![false]);
    }
    with_cx(|cx| {
        if joined == Some(false) {
            loft_piecewise(&[bottom, top], LoftRules::as_saved(), cx)
        } else {
            loft(&[bottom, top], &Loft::new(LoftRules::as_saved()), cx)
        }
    })
    .unwrap()
    .body
}

/// The flat face at height `z`.
fn cap(b: &Brep, z: f64) -> FaceId {
    b.faces()
        .find(|f| match f.surface() {
            Surface::Plane(s) => (s.frame().origin().z - z).abs() < 1e-9,
            _ => false,
        })
        .map(scx_brep::Face::id)
        .unwrap()
}

/// The loft shelled `t` thick inward with `open` removed: a solid with no Full-check finding.
fn shelled(b: &Brep, open: &[FaceId], t: f64) -> Brep {
    shelled_under(Proofs::Prove, b, open, t)
}

/// [`shelled`] under `proofs`.
fn shelled_under(proofs: Proofs, b: &Brep, open: &[FaceId], t: f64) -> Brep {
    let made = with_proofs(proofs, |cx| {
        shell(b, open, Length::from_mm(-t), Join::Extend, cx)
    })
    .unwrap_or_else(|e| panic!("t {t}: {e:?}"))
    .body;
    let found = with_cx(|cx| scx_check::check(&made, cx, Scope::Full)).unwrap();
    assert_eq!(found.class, Class::Solid, "t {t}");
    assert!(found.list.is_empty(), "t {t}: {:?}", found.list);
    made
}

/// The volume of the shell `t` thick open at its bottom, integrated independently of the
/// shell: the loft's volume less the cavity's, the cavity integrated over its height (Simpson,
/// 400 levels, `0..20 - t`) of the area each level cuts from the walls' inward offsets
/// `S + t n` (each wall's point at the level found by Newton along its ruling, 6000 per wall,
/// the loop's area by the shoelace rule); converged to about 1e-7 relative.
///
/// The shoelace loop runs straight from one wall's offset to the next across each corner
/// ruling, where the walls crease (up to about 0.17 rad at mid-height): the extended walls'
/// offsets meet past that chord, so the shell keeps a sliver more ([`corner_wedges`]).
///
/// The pin's test gives 4182.252655, 2226.593454 and 1148.229002, about 1.1e-3 under these,
/// because its engine lofts another solid from the same sketches (11808.963 against this
/// loft's 11843.941, which the pin kernel's own `loft` builds to 1e-12); the pin kernel's
/// `shell` of this loft is 2229.107755 at 1, within 6.2e-6 of these, and refuses at 2 and 0.5.
const INTEGRATED: [(f64, f64); 3] = [(2.0, 4187.454), (1.0, 2229.0944), (0.5, 1149.4497)];

/// The volume the shell `t` thick keeps past the chords of [`INTEGRATED`]'s loops, where the
/// extended walls' offsets meet at the corner rulings (`Join::Extend`), worked from the loft
/// alone: at each level (Simpson, 200 levels over `0..20 - t`), at each ruling between two
/// walls, the triangle between the chord's ends (each wall's offset of the ruling at that level)
/// and the point where the two walls' offset tangent planes meet there: 0.053 at 2, 0.013 at 1,
/// 0.003 at 0.5, which close the integrated values to within 2e-6 of the shells at all three.
fn corner_wedges(b: &Brep, t: f64) -> f64 {
    let (stop, mut budget) = (Stop::new(), Budget::unlimited());
    let mut total = 0.0;
    for e in b.edges() {
        let uses: Vec<_> = e.uses().collect();
        let walls: Vec<&Surface> = uses.iter().map(|u| u.face().surface()).collect();
        let (EdgeShape::Curve { curve, interval }, [s0, s1]) = (e.shape(), walls.as_slice()) else {
            continue;
        };
        if !matches!((s0, s1), (Surface::Nurbs(_), Surface::Nurbs(_))) {
            continue;
        }
        // Wall `w`'s offset of the ruling at level `z`: the point there and its inward normal.
        let mut end = |w: &Surface, z: f64| -> (Point3, Vec3) {
            let (mut lo, mut hi) = (interval.min(), interval.max());
            let mut at = (curve.point(lo), Vec3::new(0.0, 0.0, 1.0));
            for _ in 0..80 {
                let mid = 0.5 * (lo + hi);
                let p = curve.point(mid);
                let uv = w
                    .invert(p, None, None, &mut budget, &stop)
                    .unwrap()
                    .foot()
                    .at;
                let n = w.normal(uv, [Approach::Above; 2]).unwrap().as_vec();
                let n = if n.dot(Vec3::new(p.x, p.y, 0.0)) > 0.0 {
                    -n
                } else {
                    n
                };
                let q = p + n * t;
                at = (q, n);
                if q.z < z { lo = mid } else { hi = mid }
            }
            at
        };
        let mut wedge = |z: f64| {
            let ((e0, n0), (e1, n1)) = (end(s0, z), end(s1, z));
            // the tangent planes n.x = n.e at level z, met in x, y
            let (r0, r1) = (
                n0.dot(e0 - Point3::ORIGIN) - n0.z * z,
                n1.dot(e1 - Point3::ORIGIN) - n1.z * z,
            );
            let det = n0.x * n1.y - n0.y * n1.x;
            let c = Point3::new(
                (r0 * n1.y - r1 * n0.y) / det,
                (n0.x * r1 - n1.x * r0) / det,
                z,
            );
            let (a, b) = (e0 - c, e1 - c);
            0.5 * (a.x * b.y - a.y * b.x).abs()
        };
        let levels = 200;
        let h = (20.0 - t) / f64::from(levels);
        // Both ends are tangent, where the triangle closes.
        for k in 1..levels {
            let z = h * f64::from(k);
            total += wedge(z) * h * if k % 2 == 1 { 4.0 } else { 2.0 } / 3.0;
        }
    }
    total
}

/// The pin kernel's `shell` of this loft 1 thick open at its bottom ([`INTEGRATED`]).
const PIN_ONE_THICK: f64 = 2_229.107_754_700_646;

/// What `b` owes: its records' (`scx_brep::op::deferred`) and its body-level notes'
/// (`Brep::noted`), where a section's sampled march notes what it owes.
fn owed(b: &Brep) -> Vec<Owed> {
    scx_brep::op::deferred(b)
        .into_iter()
        .map(|(_, o)| o)
        .chain(b.noted().iter().filter_map(scx_num::cert::Basis::owes))
        .collect()
}

/// Open at its bottom at 1, in both modes: a solid with no Full-check finding at the
/// integrated volume and its corner wedges, within 1e-5 relative (the offset walls' fit), and
/// at the pin's within 1e-6 (row PF2941). Before row PF2409 scx built it with the walls'
/// offsets continued Natural past the corner rulings: the volume held, but the cavity's corner
/// edges lay 0.9e-3 to 3.6e-3 off the walls' Ruled meet, the extension's truth, which the
/// pin's shell keeps within 3.3e-5 (docs/12 `slot-loft-shell-tangent-corner-ends-refused`).
/// With the walls Ruled, two walls' offsets meet in three curves about each tangent corner
/// end, which pass beside each other near tangentially (0.08 apart below the open bottom,
/// 0.004 near the top) with no crossing; the pin traces them from its start points. The
/// march does the same: the survey's nodes there are no crossings (`Owed::NodeNotCrossing`),
/// and a trace whose start or first step is on a curve already found is dropped
/// (`Owed::TraceOnFoundCurve`), both sampled arms whose Prove arms are pending, so Prove takes
/// them too. Under `Proofs::Sample` each step also passes the pin's span test (the sampled arm
/// of `MarchCert`), so no step hops from one curve to the next; under Prove the spans are
/// certified. At 0.5 it is refused in both modes, as the pin's shell is
/// ([`a_slot_to_circle_loft_shells_open_at_its_bottom_is_refused_at_its_tangent_corner_ends`]).
#[test]
fn a_slot_to_circle_loft_shells_open_at_its_bottom_to_the_integrated_volumes() {
    let b = slot_to_circle();
    let bottom = cap(&b, 0.0);
    let (t, integrated) = INTEGRATED[1];
    let want = integrated + corner_wedges(&b, t);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let made = shelled_under(proofs, &b, &[bottom], t);
        let v = vol(&made);
        assert!(
            (v - want).abs() <= 1e-5 * want,
            "{proofs:?} t {t}: {v} against the integrated {want}"
        );
        assert!(
            (v - PIN_ONE_THICK).abs() <= 1e-6 * PIN_ONE_THICK,
            "{proofs:?} t {t}: {v} against the pin's {PIN_ONE_THICK}"
        );
        // Under Sample the sections' spans are the march's sampled arm's (`Owed::MarchCert`).
        // What the march itself owes (`Traced::owed`) is not carried onto the body by the
        // replacement (row PF4654).
        let owes = owed(&made);
        assert_eq!(
            owes.contains(&Owed::MarchCert),
            proofs == Proofs::Sample,
            "{proofs:?}: {owes:?}"
        );
    }
}

/// Row PF2409: at 0.5, open at its bottom. The slot's lines meet its arcs tangentially, so at
/// each corner ruling's bottom end the two walls' normals agree, and their inward offsets meet
/// tangentially at that end's offset, below the open bottom, off both walls in their
/// continuations: the corner ruling's walls part above it, so both are continued Ruled there.
/// The general intersector does not make the section through that tangent contact (unresolved
/// beside it under Prove, stalled under Sample), and the shell names it in both modes:
/// `TangentEndOutside` at the edge and its tangent end, the section's own refusal kept as the
/// source. The pin's shell refuses at 0.5 too. At 1 both modes build since row PF2941
/// ([`a_slot_to_circle_loft_shells_open_at_its_bottom_to_the_integrated_volumes`]).
#[test]
fn a_slot_to_circle_loft_shells_open_at_its_bottom_is_refused_at_its_tangent_corner_ends() {
    let b = slot_to_circle();
    let t = INTEGRATED[2].0;
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let e = with_proofs(proofs, |cx| {
            shell(&b, &[cap(&b, 0.0)], Length::from_mm(-t), Join::Extend, cx)
        })
        .map(|_| ())
        .unwrap_err();
        let OffsetError::TangentEndOutside { at, cause, .. } = e else {
            panic!("{proofs:?} t {t}: {e:?}");
        };
        assert!(
            (at.x.abs() - 20.0).abs() < 1e-9
                && (at.y.abs() - 10.0).abs() < 1e-9
                && at.z.abs() < 1e-9,
            "{proofs:?} t {t}: {at:?}"
        );
        assert!(
            matches!(
                cause,
                SsiError::Stalled { .. } | SsiError::Unresolved { .. }
            ),
            "{proofs:?} t {t}: {cause:?}"
        );
    }
}

/// Row PF2487: at 2 the replacement's section of two walls' offsets has branches it keeps
/// loose near a tangency of the extended offsets beyond the corner, refused only where an edge
/// or vertex takes one. Since PF2628 the walls' offset nets are fitted by the error forms
/// (bounds 3.9e-6 and 4.6e-6 against the aim 5e-6, where the interval measure's fit had about
/// 4.9e-6 and 5.0e-6): their section traces those branches elsewhere, one 6.7e-6 off a wall,
/// and edge 2 takes it, so the shell is refused with the branch's point. The pin kernel's
/// `shell` of this loft refuses at 2 too ([`INTEGRATED`]). Certifying that branch is row
/// PF2779. Since row PF2409 (the walls continued Ruled past the corner rulings) the march
/// stalls at that tangency near the top ((-5.70, -2.85, 18.83), PF2533's) before any branch is
/// kept; under `Proofs::Sample` it still does (parity with the pin). Since row PF2941 the
/// proved march traces the offsets' near-tangent curves from the seeds (no crossing node
/// there, no trace along a curve already found) and the shell builds under `Proofs::Prove` at
/// the integrated volume and its corner wedges, Full clean: beyond the pin.
#[test]
fn a_slot_to_circle_loft_shells_two_thick_open_at_its_bottom_builds_proved_only() {
    let b = slot_to_circle();
    let (t, integrated) = INTEGRATED[0];
    let want = integrated + corner_wedges(&b, t);
    let v = vol(&shelled(&b, &[cap(&b, 0.0)], t));
    assert!(
        (v - want).abs() <= 1e-5 * want,
        "t {t}: {v} against the integrated {want}"
    );
    let e = with_proofs(Proofs::Sample, |cx| {
        shell(&b, &[cap(&b, 0.0)], Length::from_mm(-t), Join::Extend, cx)
    })
    .map(|_| ())
    .unwrap_err();
    assert!(
        matches!(
            e,
            OffsetError::Local(LocalError::Unsupported(LocalCause::Replace(
                ReplaceUnsupported::Section {
                    cause: SsiError::Uncertified { .. } | SsiError::Stalled { .. },
                    ..
                }
            )))
        ),
        "t {t}: {e:?}"
    );
}

/// Row PF2487: both caps removed at 2 and 1, an open duct, a solid smaller than the shell open
/// at its bottom alone. scx refuses both: the offset's gate leaves neighbouring walls
/// `FacesUndecided` (`AtAllowance`), held by one traced branch per pair that runs from the
/// extended offsets' tangency near the top (`(5.70, -2.85, 18.83)` and its mirrors) down beside
/// the corner, whose certificate (8.3e-3) is far past the allowance (row PF2533). The pin kernel
/// refuses this loft's duct too, at 2, 1 and 0.5 and for every start segment of the slot (its
/// own check at 2 and 0.5, an unbridged gap in an offset's loops at 1), so the refusal is
/// parity. The pin's engine test (#26579) builds the duct from another loft of the same
/// sketches (11808.963 against this loft's 11843.941) and asserts only a closed solid smaller
/// than the cup.
#[test]
#[ignore = "pin refuses too (parity); PF2533"]
fn a_slot_to_circle_loft_shells_open_at_both_ends() {
    let b = slot_to_circle();
    let (bottom, top) = (cap(&b, 0.0), cap(&b, 20.0));
    for t in [2.0, 1.0] {
        let duct = vol(&shelled(&b, &[bottom, top], t));
        let cup = vol(&shelled(&b, &[bottom], t));
        assert!(duct > 0.0 && duct < cup, "t {t}: {duct} against {cup}");
    }
}

/// Row PF2571: with the walls' offsets continued ruled (row PF2409), at 1 the corner rulings'
/// offsets meet a second strand, the side continuations' own meet, in a V just below the open
/// bottom, and both strands cross the bottom's plane about 0.05 apart. The bottom corner is the
/// meet of the faces themselves, so the corner edges between two walls (the loft's four and the
/// cavity's four) run up from the open bottom without turning back: no V is kept in any of them.
/// In both modes (row PF2941).
#[test]
fn the_shell_one_thick_keeps_no_v_in_its_corner_edges() {
    let b = slot_to_circle();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        corner_edges_turn_no_v(&shelled_under(proofs, &b, &[cap(&b, 0.0)], 1.0), proofs);
    }
}

/// The corner edges between two walls of `made` (eight) run up from the open bottom without
/// turning back.
fn corner_edges_turn_no_v(made: &Brep, proofs: Proofs) {
    let mut corners = 0;
    for e in made.edges() {
        let walls: Vec<&Surface> = e.uses().map(|u| u.face().surface()).collect();
        let (EdgeShape::Curve { curve, interval }, [Surface::Nurbs(_), Surface::Nurbs(_)]) =
            (e.shape(), walls.as_slice())
        else {
            continue;
        };
        let z: Vec<f64> = (0..=64)
            .map(|k| {
                curve
                    .point(interval.min() + interval.length() * f64::from(k) / 64.0)
                    .z
            })
            .collect();
        let (lo, hi) = (z[0].min(z[64]), z[0].max(z[64]));
        if lo.abs() > 1e-6 || hi < 10.0 {
            continue;
        }
        corners += 1;
        let up = z[64] > z[0];
        assert!(
            z.windows(2).all(|w| (w[1] > w[0]) == up),
            "{proofs:?}: a corner edge turns back: {z:?}"
        );
    }
    assert_eq!(corners, 8, "{proofs:?}");
}

/// The area at height `z` inside the inward offsets `t` thick of [`slot_to_circle_joined`]'s
/// walls, worked from the loft's walls alone: each wall is the union of the straight lines
/// from its bottom curve to its top curve (a NURBS surface of degree 1 across), continued past
/// both, its unit normal there `(T - B) x (B' + s (T' - B'))`, turned inward. At each of 2000
/// points along each wall the offset ruling's point at `z` is found by Newton's method, and
/// each wall's share of the area is its shoelace sum about the axis (the loop goes once round
/// it, so each share is taken positive). The walls are tangent along the corner rulings, so
/// the loop has no corner there.
fn cavity_area(b: &Brep, t: f64, z: f64) -> f64 {
    const N: u32 = 2000;
    let mut total = 0.0;
    for f in b.faces() {
        let (Surface::Nurbs(_), Some(bx)) = (f.surface(), f.uv_box()) else {
            continue;
        };
        let s = f.surface();
        let at = |u: f64, v: f64| s.point(Point2::new(u, v));
        let (v0, v1) = (bx.y_min(), bx.y_max());
        let ends = |u: f64| {
            let (b, t) = (at(u, v0), at(u, v1));
            if b.z <= t.z { (b, t) } else { (t, b) }
        };
        let h = 1e-6 * (bx.x_max() - bx.x_min());
        let offset = |u: f64, k: f64| -> Point3 {
            let (b, tp) = ends(u);
            let ((b0, t0), (b1, t1)) = (ends(u - h), ends(u + h));
            let (db, dt) = ((b1 - b0) * (0.5 / h), (t1 - t0) * (0.5 / h));
            let p = b + (tp - b) * k;
            let n = (tp - b).cross(db + (dt - db) * k);
            let n = n * (1.0 / n.length());
            let n = if n.dot(Vec3::new(p.x, p.y, 0.0)) > 0.0 {
                -n
            } else {
                n
            };
            p + n * t
        };
        let mut share = 0.0;
        let mut last: Option<Point3> = None;
        let mut k = z / 20.0;
        for i in 0..=N {
            let u = bx.x_min() + (bx.x_max() - bx.x_min()) * f64::from(i) / f64::from(N);
            for _ in 0..30 {
                let (q, q1) = (offset(u, k), offset(u, k + 1e-6));
                let step = (q.z - z) / ((q1.z - q.z) / 1e-6);
                k -= step;
                if step.abs() < 1e-15 {
                    break;
                }
            }
            let q = offset(u, k);
            if let Some(p) = last {
                share += p.x * q.y - q.x * p.y;
            }
            last = Some(q);
        }
        total += 0.5 * share.abs();
    }
    total
}

/// The volume inside the joined loft's inward offsets `t` thick between heights `lo` and
/// `hi` (Simpson, 64 levels, over [`cavity_area`]).
fn cavity(b: &Brep, t: f64, lo: f64, hi: f64) -> f64 {
    let levels = 64;
    let h = (hi - lo) / f64::from(levels);
    (0..=levels)
        .map(|k| {
            let w = if k == 0 || k == levels {
                1.0
            } else if k % 2 == 1 {
                4.0
            } else {
                2.0
            };
            w * cavity_area(b, t, lo + h * f64::from(k))
        })
        .sum::<f64>()
        * h
        / 3.0
}

/// The pin's engine test's own volumes of the joined loft shelled open at its bottom
/// (#26579, integrated by Gauss-Legendre over the exact surfaces and their offsets): the
/// integration here ([`cavity`]) reaches them to 1.1e-6 relative, so it stands for the truth of
/// the duct below.
#[test]
fn the_joined_loft_cavity_integrates_to_the_pin_engine_volumes() {
    let b = slot_to_circle_joined();
    let whole = vol(&b);
    for (t, pin) in [(2.0, 4182.252655), (1.0, 2226.593454), (0.5, 1148.229002)] {
        let cup = whole - cavity(&b, t, 0.0, 20.0 - t);
        assert!(
            (cup - pin).abs() <= 2e-6 * pin,
            "t {t}: {cup} against {pin}"
        );
    }
}

/// The ordinary loft with no joins given is the joined one (PF5353), and shelled open at its
/// bottom it builds the joined cavity's volumes, the pin engine's (#26579) at 2, 1 and 0.5,
/// within the integration's 2e-6: no refusal at 0.5, where the piece-by-piece loft's shell
/// refuses ([`a_slot_to_circle_loft_shells_open_at_its_bottom_is_refused_at_its_tangent_corner_ends`]).
#[test]
fn the_ordinary_loft_with_no_joins_shells_to_the_joined_cavity_volumes() {
    let b = slot_to_circle_ordinary();
    let joined = vol(&slot_to_circle_joined());
    let whole = vol(&b);
    assert!(
        (whole - joined).abs() <= 1e-9 * joined,
        "{whole} against the joined loft's {joined}"
    );
    let bottom = cap(&b, 0.0);
    for (t, pin) in [(2.0, 4182.252655), (1.0, 2226.593454), (0.5, 1148.229002)] {
        let v = vol(&shelled(&b, &[bottom], t));
        assert!((v - pin).abs() <= 2e-6 * pin, "t {t}: {v} against {pin}");
    }
}

/// Row PF2722 (SolidCraft's engine test, #26579, the pin engine's loft): both caps removed,
/// at 2 and 1. The walls are tangent along the corner rulings, so each ruling's offset is the
/// ruling moved (`stations::smooth_image`); the inward offsets lean below the open top, so
/// each moved ruling ends under the top's plane and the corner edge stopped short of its
/// vertex there (`Pcurves(LoopOpen)`, a gap growing as the wall). It now runs on past the
/// ruling's end along both walls continued. A solid with no Full-check finding at the
/// integrated volume, the loft's less its cavity over the whole height, within 1e-5 relative.
#[test]
fn the_joined_slot_to_circle_loft_shells_open_at_both_ends() {
    let b = slot_to_circle_joined();
    let whole = vol(&b);
    let (bottom, top) = (cap(&b, 0.0), cap(&b, 20.0));
    for t in [2.0, 1.0] {
        let want = whole - cavity(&b, t, 0.0, 20.0);
        let v = vol(&shelled(&b, &[bottom, top], t));
        assert!(
            (v - want).abs() <= 1e-5 * want,
            "t {t}: {v} against the integrated {want}"
        );
    }
}

/// One wall at a corner ruling: its surface, the `u` of its box side the ruling lies on, the
/// sign of the outward `u` direction there, and its box's `v` range.
struct Wall {
    s: Surface,
    u: f64,
    out: f64,
    v: (f64, f64),
}

/// The loft's corner rulings (edges between two NURBS walls), each with its two walls.
fn corner_rulings(b: &Brep) -> Vec<[Wall; 2]> {
    let (stop, mut budget) = (Stop::new(), Budget::unlimited());
    let mut out = Vec::new();
    for e in b.edges() {
        let faces: Vec<_> = e.uses().map(scx_brep::Use::face).collect();
        let (EdgeShape::Curve { curve, interval }, [f0, f1]) = (e.shape(), faces.as_slice()) else {
            continue;
        };
        if !matches!(
            (f0.surface(), f1.surface()),
            (Surface::Nurbs(_), Surface::Nurbs(_))
        ) {
            continue;
        }
        let mid = curve.point(interval.min() + 0.5 * interval.length());
        let mut side = |f: &scx_brep::Face<'_>| {
            let s = f.surface().clone();
            let bx = f.uv_box().unwrap();
            let uv = s
                .invert(mid, None, None, &mut budget, &stop)
                .unwrap()
                .foot()
                .at;
            let (u, out) = if (uv.x - bx.x_min()).abs() < (uv.x - bx.x_max()).abs() {
                (bx.x_min(), -1.0)
            } else {
                (bx.x_max(), 1.0)
            };
            Wall {
                s,
                u,
                out,
                v: (bx.y_min(), bx.y_max()),
            }
        };
        out.push([side(f0), side(f1)]);
    }
    out
}

/// The inward offset `t` of wall surface `s` at `(u, v)`.
fn off(s: &Surface, t: f64, u: f64, v: f64) -> Point3 {
    let p = s.point(Point2::new(u, v));
    let n = s
        .normal(Point2::new(u, v), [Approach::Above; 2])
        .unwrap()
        .as_vec();
    let n = if n.dot(Vec3::new(p.x, p.y, 0.0)) > 0.0 {
        -n
    } else {
        n
    };
    p + n * t
}

/// Wall `w`'s offset continued Ruled past its side, the extension's truth (the pin's
/// `Continuity::Ruled`, row PF2409): `O(u0, v) + d O_u(u0, v)`, `O_u` taken one sided from
/// inside the box (second order, step 1e-4: an error near 1e-8 per unit `d`).
fn ruled(w: &Wall, t: f64, d: f64, v: f64) -> Point3 {
    let h = 1e-4;
    let (a, b, c) = (
        off(&w.s, t, w.u, v),
        off(&w.s, t, w.u - w.out * h, v),
        off(&w.s, t, w.u - w.out * 2.0 * h, v),
    );
    let du = ((a - Point3::ORIGIN) * 3.0 - (b - Point3::ORIGIN) * 4.0 + (c - Point3::ORIGIN))
        * (1.0 / (2.0 * h));
    a + du * d
}

/// Where both walls' Ruled continuations meet at level `z` (Newton in `d0, v0, d1, v1` from
/// `v`), or `None` where it does not converge to 1e-10.
fn ruled_meet(r: &[Wall; 2], t: f64, z: f64, v: [f64; 2]) -> Option<Point3> {
    let mut x = [0.0, v[0], 0.0, v[1]];
    let f = |x: &[f64; 4]| {
        let (p, q) = (ruled(&r[0], t, x[0], x[1]), ruled(&r[1], t, x[2], x[3]));
        [p.x - q.x, p.y - q.y, p.z - q.z, p.z - z]
    };
    for _ in 0..60 {
        let f0 = f(&x);
        let mut a = [[0.0; 4]; 4];
        for k in 0..4 {
            let mut y = x;
            y[k] += 1e-7;
            let f1 = f(&y);
            for i in 0..4 {
                a[i][k] = (f1[i] - f0[i]) / 1e-7;
            }
        }
        // Gauss with partial pivoting.
        let mut b = f0.map(|v| -v);
        for c in 0..4 {
            let p = (c..4)
                .max_by(|&i, &k| a[i][c].abs().total_cmp(&a[k][c].abs()))
                .unwrap();
            a.swap(c, p);
            b.swap(c, p);
            for i in c + 1..4 {
                let m = a[i][c] / a[c][c];
                for k in c..4 {
                    a[i][k] -= m * a[c][k];
                }
                b[i] -= m * b[c];
            }
        }
        let mut dx = [0.0; 4];
        for c in (0..4).rev() {
            let s: f64 = (c + 1..4).map(|k| a[c][k] * dx[k]).sum();
            dx[c] = (b[c] - s) / a[c][c];
        }
        for k in 0..4 {
            x[k] += dx[k];
        }
        if dx.iter().all(|d| d.abs() < 1e-14) {
            break;
        }
    }
    f(&x)
        .iter()
        .all(|v| v.abs() < 1e-10)
        .then(|| ruled(&r[0], t, x[0], x[1]))
}

/// The shell's cavity corner edges (between two NURBS walls, off the loft) and the largest
/// distance of each from the walls' Ruled meet at its level, read at 39 levels each:
/// `(edges, worst)`.
fn cavity_corners_off_the_ruled_meet(loft: &Brep, made: &Brep, t: f64) -> (usize, f64) {
    let rulings = corner_rulings(loft);
    let (mut edges, mut worst) = (0, 0.0_f64);
    for e in made.edges() {
        let walls: Vec<&Surface> = e.uses().map(|u| u.face().surface()).collect();
        let (EdgeShape::Curve { curve, interval }, [Surface::Nurbs(_), Surface::Nurbs(_)]) =
            (e.shape(), walls.as_slice())
        else {
            continue;
        };
        let (a, b) = (curve.point(interval.min()), curve.point(interval.max()));
        let mid = curve.point(interval.min() + 0.5 * interval.length());
        // The loft's own corner edges lie on the loft.
        let on_loft = rulings.iter().any(|r| {
            let f = r[0]
                .s
                .invert(mid, None, None, &mut Budget::unlimited(), &Stop::new())
                .unwrap();
            (r[0].s.point(f.foot().at) - mid).length() < 1e-6
        });
        if on_loft {
            continue;
        }
        edges += 1;
        let (lo_z, hi_z) = (a.z.min(b.z), a.z.max(b.z));
        let up = b.z > a.z;
        for k in 1..40 {
            let z = lo_z + (hi_z - lo_z) * f64::from(k) / 40.0;
            let (mut lo, mut hi) = (interval.min(), interval.max());
            for _ in 0..80 {
                let m = 0.5 * (lo + hi);
                if (curve.point(m).z < z) == up {
                    lo = m;
                } else {
                    hi = m;
                }
            }
            let p = curve.point(0.5 * (lo + hi));
            let near = |r: &[Wall; 2]| {
                let q = off(&r[0].s, t, r[0].u, 0.5 * (r[0].v.0 + r[0].v.1));
                scx_num::fmath::hypot(q.x - p.x, q.y - p.y)
            };
            let r = rulings
                .iter()
                .min_by(|r0, r1| near(r0).total_cmp(&near(r1)))
                .unwrap();
            // Each wall's v at level z along its offset ruling.
            let at_level = |w: &Wall| {
                let (mut lo, mut hi) = w.v;
                let rising = off(&w.s, t, w.u, w.v.1).z > off(&w.s, t, w.u, w.v.0).z;
                for _ in 0..60 {
                    let m = 0.5 * (lo + hi);
                    if (off(&w.s, t, w.u, m).z < z) == rising {
                        lo = m;
                    } else {
                        hi = m;
                    }
                }
                0.5 * (lo + hi)
            };
            let q = ruled_meet(r, t, z, [at_level(&r[0]), at_level(&r[1])])
                .unwrap_or_else(|| panic!("t {t} z {z}: no Ruled meet"));
            worst = worst.max((q - p).length());
        }
    }
    (edges, worst)
}

/// Row PF2409: the joined loft's walls are tangent along the corner rulings, so their offsets
/// meet there with no gap, and the cavity's four corner edges lie on the walls' Ruled meet
/// (the extension's truth) within the zone at 1 and 0.5 (1e-7 to 6e-7 when measured, 12-11).
#[test]
fn the_joined_loft_s_cavity_corners_lie_on_the_ruled_meet() {
    let b = slot_to_circle_joined();
    for t in [1.0, 0.5] {
        let made = shelled(&b, &[cap(&b, 0.0)], t);
        let (edges, worst) = cavity_corners_off_the_ruled_meet(&b, &made, t);
        assert_eq!(edges, 4, "t {t}");
        assert!(worst <= ZONE_DEFAULT, "t {t}: {worst:e} off the Ruled meet");
    }
}
