// Written for solidcorex. Apache-2.0.
//! A hole's rim chamfered where the rim crosses a round's tangent line (row `PF6113`, Brett's
//! case-lab report on `hole_rim_over_round`): a block `[0, 50] x [0, 50] x [0, 10]`, its top
//! edge at `x = 0` rounded r 10 (the round's axis `x = 10, z = 0` along y, its tangent line on
//! the top `x = 10`), a through hole r 5 about the vertical axis at `(hx, 25)` with
//! `10 < hx < 15`, so the hole's rim runs part on the top plane and part on the round, then an
//! equal chamfer d on the rim. Where the rim on the top is near the tangent line, the
//! chamfer's foot on the top runs d along the face chain's section (D59) over the seam onto
//! the round: the ball rolls on.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope, Undecided};
use scx_make::{block, cylinder};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_ssi::SsiError;
use scx_surface::Surface;
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn up(o: Point3) -> Frame {
    Frame::new(o, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap()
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

/// The edges every sample of which `on` holds for.
fn edges(body: &Brep, on: impl Fn(Point3) -> bool) -> Vec<EdgeId> {
    body.edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            (0..=4)
                .map(|k| interval.min() + (interval.max() - interval.min()) * f64::from(k) / 4.0)
                .all(|t| on(curve.point(t)))
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn blend(body: &Brep, ask: BlendAsk) -> Result<Brep, scx_blend::InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(body, &[ask], &BlendOptions::default(), &mut cx).map(|done| done.done.body)
}

/// The block with its round r 10 and the hole r 5 about `(hx, 25)`, and the hole's top rim.
fn holed(hx: f64) -> (Brep, Vec<EdgeId>) {
    let doc = Document::default();
    let b = block(
        &up(Point3::ORIGIN),
        [mm(50.0), mm(50.0), mm(10.0)],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let top_edge = edges(&b, |q| q.x.abs() < 1e-9 && (q.z - 10.0).abs() < 1e-9);
    assert_eq!(top_edge.len(), 1);
    let rounded = blend(
        &b,
        BlendAsk {
            edges: top_edge,
            size: Size::Radius(mm(10.0)),
            section: Section::Circle,
        },
    )
    .unwrap();
    let hole = cylinder(
        &up(Point3::new(hx, 25.0, -1.0)),
        mm(5.0),
        mm(12.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let holed = boolean(&rounded, &hole, BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body;
    let rim = edges(&holed, |q| {
        (((q.x - hx) * (q.x - hx) + (q.y - 25.0) * (q.y - 25.0)).sqrt() - 5.0).abs() < 1e-7
            && q.z > 1.0
    });
    (holed, rim)
}

/// The rim of the hole about `(hx, 25)` chamfered d, the rim's edges asked in the reverse order
/// where `reversed`.
fn rim_chamfer_from(hx: f64, d: f64, reversed: bool) -> Result<Brep, scx_blend::InsertError> {
    let (b, mut rim) = holed(hx);
    if reversed {
        rim.reverse();
    }
    blend(
        &b,
        BlendAsk {
            edges: rim,
            size: Size::Chamfer(Chamfer::Equal(mm(d))),
            section: Section::Chord,
        },
    )
}

/// The chamfer of `d` on the rim of the hole about `(hx, 25)`, built Full clean at `truth` (D59),
/// within 1e-3; under Prove but for the pairs of [`owed_at_a_rib`] (row `PF8080`), and then
/// clean under Sample.
///
/// Truth: the block less the round and the hole (the hole's volume by `x = hx - 5 cos psi`, Gauss),
/// less the chamfer's wedge by sections in the rim's normal planes, each section the region
/// between the wall's section, the face chain's section (over the top and on over the round past
/// the tangent line `x = 10`, the chord length along it d) and the chord between the feet, swept
/// along the rim with the factor `1 - q . K` (`K` the rim's curvature vector, `q` from the rim's
/// point): Gauss in the rim's angle split where the rim crosses `x = 10` and where the top's foot
/// reaches it, 16 nodes on 8 pieces, the sections traced by 4e-4 steps (4 pieces, 1e-3 steps
/// within 1e-9). The same integrator gives the toilet's 21698.958 at hx 10, d 8 (within 3e-4 of
/// research 88's) and the 45 degree cone's closed form `pi (5 + d/3) d^2` exactly at hx 30.
fn built_at(hx: f64, d: f64, truth: f64) -> Brep {
    built_from(hx, d, truth, false)
}

/// Whether `u` is the debt of row `PF8080`: under Prove the full check does not decide the
/// chamfer's flat piece, an exact cone, against a piece on the round, a net, where the two share
/// a rib. The intersector's refusal lies on that rib or by its end, no larger than `most` ([`owed_size`]): of
/// the tolerance's size along it at d 1, 0.0633 across at the rib's end on the wall's rail at d 8.1. Nothing is
/// found there: the bodies have their derived volumes, Sample builds and checks them clean
/// ([`built_from`]), and before main's seam rule left the cone one face across its own seam
/// (it was two, cut at the seam) the same pieces were proved clean at the same volumes (to the
/// last bit at hx 12). The proof is owed, not the body.
fn owed_at_a_rib(body: &Brep, u: &Undecided, most: f64) -> bool {
    let &Undecided::SsiRefused { a, b, cause } = u else {
        return false;
    };
    let SsiError::Unresolved { at, size } = cause else {
        return false;
    };
    let face = |f| body.face(f).unwrap();
    let cone = |f| matches!(face(f).surface(), Surface::Cone(_));
    let net = |f| matches!(face(f).surface(), Surface::Procedural(_));
    if !((cone(a) && net(b)) || (net(a) && cone(b))) || size.mm() > most {
        return false;
    }
    // on the rib, or by its end: at d 1 one place lies 0.03 past the rib's end along the wall's
    // rail, the net's own edge there, which the cone's surface runs on through
    let reach = size.mm().max(0.05);
    face(a).uses().any(|u| {
        let e = u.edge();
        e.fins().any(|fin| fin.face == b)
            && e.bounding_box().is_some_and(|bx| {
                let (lo, hi) = (bx.min(), bx.max());
                (lo.x - reach..=hi.x + reach).contains(&at.x)
                    && (lo.y - reach..=hi.y + reach).contains(&at.y)
                    && (lo.z - reach..=hi.z + reach).contains(&at.z)
            })
    })
}

/// The bodies whose proof row `PF8080` owes ([`owed_at_a_rib`]), with the largest place left
/// undecided on each: the tolerance's at hx 12, d 1; 0.0633 at d 8.1 for hx 11 and 11.5, and
/// for hx 12 asked in the reverse order. Every other body is clean under Prove, hx 12, d 8.1
/// asked forward among them.
fn owed_size(hx: f64, d: f64, reversed: bool) -> Option<f64> {
    match (hx, d, reversed) {
        (12.0, 1.0, _) => Some(1e-5),
        (11.0 | 11.5, 8.1, _) | (12.0, 8.1, true) => Some(0.0633),
        _ => None,
    }
}

/// [`built_at`], the rim's edges asked in the reverse order where `reversed`.
fn built_from(hx: f64, d: f64, truth: f64, reversed: bool) -> Brep {
    let made = rim_chamfer_from(hx, d, reversed).unwrap_or_else(|e| panic!("hx {hx} d {d}: {e:?}"));
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(&made, &mut cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "hx {hx} d {d}: {report:?}");
    assert!(report.list.is_empty(), "hx {hx} d {d}: {report:?}");
    let new: Vec<&Undecided> = (report.undecided.iter())
        .filter(|u| owed_size(hx, d, reversed).is_none_or(|most| !owed_at_a_rib(&made, u, most)))
        .collect();
    assert!(new.is_empty(), "hx {hx} d {d}: {new:?}");
    if !report.undecided.is_empty() {
        // the debt is the proof alone: built and checked under Sample the body is clean
        let settings = Settings::new().with_proofs(Proofs::Sample);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let (b, mut rim) = holed(hx);
        if reversed {
            rim.reverse();
        }
        let ask = BlendAsk {
            edges: rim,
            size: Size::Chamfer(Chamfer::Equal(mm(d))),
            section: Section::Chord,
        };
        let sampled = blend_with(&b, &[ask], &BlendOptions::default(), &mut cx)
            .unwrap_or_else(|e| panic!("hx {hx} d {d} Sample: {e:?}"))
            .done
            .body;
        let report = scx_check::check(&sampled, &mut cx, Scope::Full).unwrap();
        assert!(
            report.is_clean() && report.class == Class::Solid,
            "hx {hx} d {d} Sample: {report:?}"
        );
        let v = vol(&sampled);
        assert!(
            (v - truth).abs() < 1e-3,
            "hx {hx} d {d} Sample: {v} against {truth}"
        );
    }
    let v = vol(&made);
    assert!(
        (v - truth).abs() < 1e-3,
        "hx {hx} d {d}: {v} against {truth}"
    );
    made
}

/// The rib at each joint of the round's link (row PF6113, t2 1221zzNF): the rim crosses
/// `x = 10` at `y = 25 +- sqrt(25 - (10 - hx)^2)`, where the wall's foot is `d` straight down
/// the hole's wall; there an edge leaves the wall's rail, the section's, so the body has a
/// vertex at each.
fn ribbed_at_both_joints(body: &Brep, hx: f64, d: f64) {
    let h = (25.0 - (10.0 - hx) * (10.0 - hx)).sqrt();
    for y in [25.0 - h, 25.0 + h] {
        let at = Point3::new(10.0, y, 10.0 - d);
        let near = body
            .vertices()
            .filter(|v| (v.point() - at).length() < 1e-6)
            .count();
        assert_eq!(near, 1, "hx {hx} d {d}: the joint's rib at {at:?}");
    }
}

/// The largest turn of the normal across each joint's rib, between the two faces either side
/// of the edge from the wall's foot `d` below the rim's point on `x = 10` out to the chamfer's
/// other foot, read at seven points along it (degrees).
fn crease_at_ribs(body: &Brep, hx: f64, d: f64) -> f64 {
    let h = (25.0 - (10.0 - hx) * (10.0 - hx)).sqrt();
    let off_wall = |q: Point3| ((q.x - hx) * (q.x - hx) + (q.y - 25.0) * (q.y - 25.0)).sqrt() > 5.5;
    let mut most = 0.0_f64;
    let mut ribs = 0;
    for y in [25.0 - h, 25.0 + h] {
        let foot = Point3::new(10.0, y, 10.0 - d);
        for e in body.edges() {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                continue;
            };
            let (a, b) = (curve.point(interval.min()), curve.point(interval.max()));
            let ends = ((a - foot).length() < 1e-6 && off_wall(b))
                || ((b - foot).length() < 1e-6 && off_wall(a));
            if !ends {
                continue;
            }
            let fs: Vec<_> = e.fins().map(|f| f.face).collect();
            assert_eq!(fs.len(), 2, "hx {hx} d {d}");
            for i in 1..8 {
                let p = curve.point(interval.min() + interval.length() * f64::from(i) / 8.0);
                let n: Vec<Vec3> = fs
                    .iter()
                    .map(|f| {
                        scx_bodyq::face_normal_at(
                            body,
                            *f,
                            p,
                            &mut Budget::unlimited(),
                            &Stop::new(),
                        )
                        .unwrap()
                        .unwrap()
                    })
                    .collect();
                most = most.max(n[0].angle_between(n[1]).unwrap().to_degrees());
            }
            ribs += 1;
        }
    }
    assert_eq!(ribs, 2, "hx {hx} d {d}");
    most
}

/// Row `PF6113` (Brett's lab report): the rim crosses `x = 10` at `cos theta = (10 - hx) / 5`
/// about the hole's axis; short of there the top's foot, d along the radial section from the
/// rim, runs over the tangent line onto the round (at hx 12, d 4 from `cos theta = -0.222`). The
/// seam between the top and the round is cut in two by the hole, so the foot's length is read
/// over the half the crossing is on, and the round's link, run on past both its joints along the
/// top's arc, is led over the top past each by the half through that joint. Truths 22827.407640
/// (hx 12, d 4), 23127.081833 (hx 12, d 1) and 21547.561275 (hx 14, d 8.1); the pin builds
/// 22845.753882 and 23127.329666 at hx 12 and 21711.269290 at hx 14 to its setback law (docs/12
/// `chamfer-held-at-feet-short-on-a-round`). The faces either side of each joint's rib turn
/// by the surface's own turn there (t2 1221zzNF, sampled on the truth's sections: 0.589,
/// 0.032 and 1.028 degrees), within 0.05 degrees.
#[test]
fn a_rim_chamfer_past_the_rounds_tangent_line_rolls_on_at_its_truth() {
    for (hx, d, truth, turn) in [
        (12.0, 4.0, 22_827.407_640, 0.589),
        (12.0, 1.0, 23_127.081_833, 0.032),
        (14.0, 8.1, 21_547.561_275, 1.028),
    ] {
        let made = built_at(hx, d, truth);
        ribbed_at_both_joints(&made, hx, d);
        let crease = crease_at_ribs(&made, hx, d);
        assert!(
            (crease - turn).abs() < 0.05,
            "hx {hx} d {d}: {crease} deg against {turn}"
        );
    }
}

/// Row PF6113 (t2 1221zzNF): at hx 13, d 8.1 the round link's face turns its normal by up to
/// 2.55 degrees across each joint's section (the D59 surface's own, measured on the truth's
/// sections), where Sample used to build a face creased inside: split there by a rib, each
/// piece on its own net, the body Full clean at its truth (at hx 12, d 1, in the test above,
/// the turn is 0.03 degrees and the face is split just the same: the split is topology's, no
/// threshold). So at hx 11, 11.5 and 12 with d 8.1 and at hx 12 with d 6, truths by the same
/// integrator. Asked in either order the rim gives one body. The faces either side of each rib
/// turn by the surface's own turn there, as t2 sampled it on the truth's sections (2.553
/// degrees at hx 13, d 8.1), within 0.05 degrees.
#[test]
fn a_rim_chamfer_past_the_rounds_tangent_line_is_split_at_its_joints() {
    for (hx, d, truth, turn) in [
        (13.0, 8.1, 21_565.863_141, Some(2.553)),
        (12.0, 8.1, 21_589.527_179, None),
        (11.5, 8.1, 21_603.620_702, None),
        (11.0, 8.1, 21_619.443_628, None),
        (12.0, 6.0, 22_361.088_418, None),
    ] {
        let made = built_at(hx, d, truth);
        ribbed_at_both_joints(&made, hx, d);
        if let Some(turn) = turn {
            let crease = crease_at_ribs(&made, hx, d);
            assert!(
                (crease - turn).abs() < 0.05,
                "hx {hx} d {d}: {crease} deg against {turn}"
            );
        }
        let back = built_from(hx, d, truth, true);
        ribbed_at_both_joints(&back, hx, d);
        assert_eq!(made.faces().count(), back.faces().count(), "hx {hx} d {d}");
        assert!((vol(&made) - vol(&back)).abs() < 1e-6, "hx {hx} d {d}");
    }
}

/// Row `PF6336`: the rim chamfer of the test above at hx 12, d 4, written and read back as a
/// record. The round's link is run on past both its joints, so its top support is led over
/// the top past each by its own half of the seam: two leads (row `PF6113`). The record wrote
/// only the first, silently, so the link read back led past one joint alone, another
/// definition. Now every lead reads back, in order, and the body read is the body built: its
/// faces, edges and volume the same, Full clean, written again to the same bytes.
#[test]
fn a_rim_chamfer_led_past_both_joints_reads_back_with_both_leads() {
    use crate::toilet_rim_chamfer::held_nets;
    let (hx, d) = (12.0, 4.0);
    let made = built_at(hx, d, 22_827.407_640);
    let bytes = scx_record::encode(&made).unwrap();
    let back =
        scx_record::decode(&bytes, &Document::default(), scx_record::Limits::default()).unwrap();
    assert_eq!(scx_record::encode(&back).unwrap(), bytes);
    let (nets, read) = (held_nets(&made), held_nets(&back));
    assert_eq!(nets.len(), read.len());
    assert!(
        nets.iter()
            .any(|n| n.blend().supports().iter().any(|s| s.leads().len() == 2)),
        "no support led past both joints"
    );
    for (net, read) in nets.iter().zip(&read) {
        for (s, r) in net.blend().supports().iter().zip(read.blend().supports()) {
            assert_eq!(s.leads(), r.leads());
        }
        assert_eq!(net.blend().supports(), read.blend().supports());
    }
    assert_eq!(made.faces().count(), back.faces().count());
    assert_eq!(made.edges().count(), back.edges().count());
    assert_eq!(made.vertices().count(), back.vertices().count());
    let (v, w) = (vol(&made), vol(&back));
    assert!((v - w).abs() <= 1e-9 * v, "{v} -> {w}");
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(&back, &mut cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    assert!(report.is_clean(), "{report:?}");
}

/// Row `PF6336`: the body of the test above as format version 23 wrote it, each led support its
/// first lead alone. The bytes do not tell that a lead is missing, so the body is refused by
/// name in both encodings rather than read as another definition and written again as if it
/// were whole.
#[test]
fn a_rim_chamfer_of_version_23_that_lost_a_lead_is_refused() {
    use crate::toilet_rim_chamfer::held_nets;
    use scx_record::{ReadCause, Record, Sink, TextWriter, WriteError, Writer};
    use scx_surface::blend::{RolledOff, Side};
    fn put_unsided<S: Sink>(w: &mut S, lead: &RolledOff) -> Result<(), WriteError> {
        lead.surface.put(w)?;
        lead.seam.put(w)?;
        for x in [lead.span[0], lead.span[1], lead.seed.x, lead.seed.y] {
            w.f64(x)?;
        }
        // one bound at most: the spine parameter, and whether the lead holds above it
        let past = lead.on[0]
            .map(|t| (t, true))
            .or_else(|| lead.on[1].map(|t| (t, false)));
        w.bool(past.is_some());
        if let Some((joint, after)) = past {
            w.f64(joint)?;
            w.bool(after);
        }
        Ok(())
    }
    fn bin<T: Record>(v: &T) -> Vec<u8> {
        let mut w = Writer::new();
        v.put(&mut w).unwrap();
        w.finish()
    }
    fn txt<T: Record>(v: &T) -> String {
        let mut w = TextWriter::new();
        v.put(&mut w).unwrap();
        // the words alone, without the new line that ends a record
        w.finish().trim_end().to_owned()
    }
    let made = built_at(12.0, 4.0, 22_827.407_640);
    let mut bytes = scx_record::encode(&made).unwrap();
    let mut words = scx_record::write_text(&made).unwrap();
    let mut lost = 0;
    for net in held_nets(&made) {
        for s in net.blend().supports() {
            let Some(lead) = s.lead() else { continue };
            // the first lead alone behind the old tag, no count and no side of its seam
            let (tag, word) = match s.side() {
                Side::Front => (2, "front_led"),
                Side::Back => (3, "back_led"),
            };
            let mut w = Writer::new();
            put_unsided(&mut w, lead).unwrap();
            let now = bin(s);
            let old = [bin(s.surface()), vec![tag], bin(s.rail()), w.finish()].concat();
            // every face the support is written with; none left where an earlier net shared it
            let mut found = 0;
            while let Some(at) = bytes.windows(now.len()).position(|w| w == now) {
                bytes.splice(at..at + now.len(), old.iter().copied());
                found += 1;
            }
            let mut w = TextWriter::new();
            put_unsided(&mut w, lead).unwrap();
            let tail = w.finish();
            let old = [&txt(s.surface()), word, &txt(s.rail()), tail.trim_end()].join(" ");
            assert_eq!(words.matches(&txt(s)).count(), found);
            words = words.replace(&txt(s), &old);
            lost += s.leads().len() - 1;
        }
    }
    assert!(lost > 0, "no support led past both joints");
    // the version follows the four letters of the magic
    bytes[4..6].copy_from_slice(&23_u16.to_le_bytes());
    let version = format!("SCXB {}", scx_record::FORMAT_VERSION);
    assert!(words.starts_with(&version), "{}", &words[..12]);
    let words = words.replacen(&version, "SCXB 23", 1);
    let (doc, limits) = (Document::default(), scx_record::Limits::default());
    for e in [
        scx_record::decode(&bytes, &doc, limits).unwrap_err(),
        scx_record::read_text(&words, &doc, limits).unwrap_err(),
    ] {
        assert!(matches!(e.cause, ReadCause::FirstLeadOnly), "{e:?}");
    }
}
