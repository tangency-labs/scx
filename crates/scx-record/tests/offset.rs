// Written for solidcorex. Apache-2.0.
//! The offset sheet's record (pin `OffsetDefinition::to_record` and its reader): an offset
//! written reads back as the same procedural surface to the bit, in binary and in text,
//! over a NURBS base, an analytic base and an offset nested in an offset, reversed and
//! moved; its net is proved against the definition again on read, so a net moved off the
//! definition past its stated bound is refused, not taken on the writer's word.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::unwrap_used
)]

use std::sync::Arc;

use scx_num::Length;
use scx_num::Proofs;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::error::ErrorKind;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_record::{ReadCause, ReadError, Reader, Record, Source, TextReader, TextWriter, Writer};
use scx_surface::{
    Cylinder, Definition, NetProof, Offset, OffsetProof, Procedural, ProceduralError, Surface,
    SurfaceError, WholeBox,
};

const AIM: f64 = 1e-4;

fn bin<T: Record>(v: &T) -> Vec<u8> {
    let mut w = Writer::new();
    v.put(&mut w).unwrap();
    w.finish()
}

fn txt<T: Record>(v: &T) -> String {
    let mut w = TextWriter::new();
    v.put(&mut w).unwrap();
    w.finish()
}

fn from_bin<T: Record>(bytes: &[u8]) -> Result<T, ReadError> {
    let mut r = Reader::new(bytes);
    let v = T::take(&mut r)?;
    r.finish()?;
    Ok(v)
}

fn from_txt<T: Record>(text: &str) -> Result<T, ReadError> {
    let mut r = TextReader::new(text);
    let v = T::take(&mut r)?;
    r.finish()?;
    Ok(v)
}

/// `s` through both encodings: the surface read is the surface written to the bit (equal
/// `Debug` text is equal bits, `-0` and `0` apart), it writes the same record again, and
/// binary -> text -> binary gives the same bytes.
fn round_trips(s: &Surface) {
    let b = bin(s);
    let back: Surface = from_bin(&b).unwrap_or_else(|e| panic!("binary: {e:?}"));
    assert!(*s == back, "binary changed the surface");
    assert_eq!(format!("{s:?}"), format!("{back:?}"));
    assert_eq!(bin(&back), b);
    let t = txt(s);
    let back: Surface = from_txt(&t).unwrap_or_else(|e| panic!("text: {e:?}"));
    assert!(*s == back, "text changed the surface");
    assert_eq!(txt(&back), t);
    let via: Surface = from_txt(&txt(&from_bin::<Surface>(&b).unwrap())).unwrap();
    assert_eq!(bin(&via), b);
}

/// A bicubic bump over `[0, 10]^2`: a free-form base, gently curved so its offsets do not
/// fold.
fn bump() -> Surface {
    let kv = || KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 10.0, 10.0, 10.0, 10.0]).unwrap();
    let mut pts = Vec::new();
    for i in 0..4 {
        for j in 0..4 {
            let (x, y) = (f64::from(i) * 10.0 / 3.0, f64::from(j) * 10.0 / 3.0);
            let z = if (1..3).contains(&i) && (1..3).contains(&j) {
                1.0
            } else {
                0.0
            };
            pts.push([x, y, z]);
        }
    }
    let net = Net::new(4, 4, pts).unwrap();
    Surface::Nurbs(Arc::new(NurbsSurface::new(kv(), kv(), net, None).unwrap()))
}

fn cylinder() -> Surface {
    let f = Frame::new(
        Point3::new(1.0, 2.0, 3.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    Surface::Cylinder(Cylinder::new(f, Length::from_mm(4.0), Sense::Forward).unwrap())
}

fn offset(base: &Surface, d: f64, over: Extent2d) -> Offset {
    let o = Offset::new(
        base.clone(),
        Length::from_mm(d),
        over,
        AIM,
        &mut Budget::new(50_000_000),
        &Stop::new(),
    )
    .unwrap();
    assert_eq!(o.proof(), OffsetProof::Certified);
    o
}

fn face(o: Offset) -> Surface {
    Surface::Procedural(Arc::new(Procedural::new(o).unwrap()))
}

fn procedural(s: &Surface) -> &Procedural {
    let Surface::Procedural(p) = s else {
        panic!("not procedural")
    };
    p
}

fn boxed(u0: f64, v0: f64, u1: f64, v1: f64) -> Extent2d {
    Extent2d::from_bounds(u0, v0, u1, v1).unwrap()
}

/// A turn of a quarter about z and a shift: a placed offset's net is its own net mapped.
fn turn() -> Affine {
    Affine::from_axes(
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(-1.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Point3::new(1.0, 2.0, 3.0),
    )
}

/// Every variant of `s` a body can hold: as made, reversed in u, in v and in both, and
/// moved (reversed or not).
fn variants(s: &Surface) -> Vec<Surface> {
    let p = procedural(s);
    let ru = p.reversed(ParamAxis::U).0;
    let rv = p.reversed(ParamAxis::V).0;
    let ruv = ru.reversed(ParamAxis::V).0;
    let moved = p.transformed(&turn()).unwrap().0;
    let moved_rv = rv.transformed(&turn()).unwrap().0;
    [p.clone(), ru, rv, ruv, moved, moved_rv]
        .into_iter()
        .map(|q| Surface::Procedural(Arc::new(q)))
        .collect()
}

/// An offset's net is proved again as it is read, within the reader's budget and its stop flag, in
/// both encodings.
#[test]
fn an_offset_reads_within_a_budget_and_ends_on_a_stop() {
    let s = face(offset(&bump(), 0.5, boxed(0.0, 0.0, 10.0, 10.0)));
    let (bytes, text) = (bin(&s), txt(&s));
    let read = |limit: u64, stop: &Stop| {
        let mut b = Reader::new(&bytes).within(Budget::new(limit), stop);
        let mut t = TextReader::new(&text).within(Budget::new(limit), stop);
        let (from_b, from_t) = (Surface::take(&mut b), Surface::take(&mut t));
        let used = b.work().0.used();
        assert_eq!(used, t.work().0.used());
        assert_eq!(from_b.as_ref().ok(), from_t.as_ref().ok());
        assert_eq!(
            from_b.as_ref().err().map(ReadError::kind),
            from_t.err().map(|e| e.kind())
        );
        (from_b, used)
    };
    let (whole, used) = read(u64::MAX, &Stop::new());
    assert_eq!(whole.unwrap(), s);
    assert!(used > 1);
    assert_eq!(read(used, &Stop::new()).0.unwrap(), s);
    for limit in [0, 1, used / 2, used - 1] {
        let e = read(limit, &Stop::new()).0.unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Exhausted, "{limit}: {e:?}");
    }
    let stop = Stop::new();
    stop.set();
    let e = read(u64::MAX, &stop).0.unwrap_err();
    assert_eq!(e.kind(), ErrorKind::Cancelled, "{e:?}");
}

/// The pin's offset sheet record, over a free-form base: the sheet read back is the sheet
/// written, net, bound, aim and placement to the bit, however it was reversed or moved.
#[test]
fn a_nurbs_offset_round_trips_reversed_and_moved() {
    let s = face(offset(&bump(), 0.5, boxed(0.0, 0.0, 10.0, 10.0)));
    for v in variants(&s) {
        round_trips(&v);
    }
}

/// Row PF2827: a net fitted under `Proofs::Defer` reads back deferred (the `ended` tag's
/// deferred values), its stated estimate kept as written and not proved, however it was
/// reversed or moved; nothing reads it as certified.
#[test]
fn a_deferred_offset_round_trips_deferred() {
    let over = boxed(0.0, 0.0, 10.0, 10.0);
    let o = Offset::regular_on(
        bump(),
        Length::from_mm(0.5),
        over,
        (over, &WholeBox),
        (AIM, Proofs::Defer),
        &mut Budget::new(50_000_000),
        &Stop::new(),
    )
    .unwrap();
    assert!(matches!(o.proof(), OffsetProof::Deferred { .. }));
    let s = face(o);
    for v in variants(&s) {
        round_trips(&v);
        let back: Surface = from_bin(&bin(&v)).unwrap();
        let NetProof::Deferred { estimate, basis } = procedural(&back).proof() else {
            panic!("{:?}", procedural(&back).proof());
        };
        assert!(estimate <= AIM);
        assert_eq!(
            basis,
            Basis::Deferred {
                owed: Owed::OffsetFit
            }
        );
    }
}

/// An analytic base is written as its own record (the pin writes its NURBS form): it reads
/// back a cylinder, and the offset over a part of it is the one written.
#[test]
fn an_analytic_base_reads_back_analytic() {
    let s = face(offset(&cylinder(), -1.5, boxed(0.2, -1.0, 1.4, 2.0)));
    for v in variants(&s) {
        round_trips(&v);
    }
    let back: Surface = from_bin(&bin(&s)).unwrap();
    let Definition::Offset(o) = procedural(&back).definition() else {
        panic!("not an offset")
    };
    assert!(matches!(o.base(), Surface::Cylinder(_)));
}

/// An offset of an offset: the base is written as its own offset record, nested.
#[test]
fn a_nested_offset_round_trips() {
    let inner = face(offset(&cylinder(), 0.25, boxed(0.2, -1.0, 1.4, 2.0)));
    let s = face(offset(&inner, 0.25, boxed(0.4, -0.5, 1.2, 1.5)));
    for v in variants(&s) {
        round_trips(&v);
    }
}

/// A net is not taken on the writer's word: one moved off the definition by more than its
/// stated bound is refused with the constructor's cause, `NotAsStated`.
#[test]
fn a_net_off_its_definition_is_refused() {
    let s = face(offset(&bump(), 0.5, boxed(0.0, 0.0, 10.0, 10.0)));
    let Definition::Offset(o) = procedural(&s).definition() else {
        panic!("not an offset")
    };
    // the record with the net shifted along z by ten bounds: the net is the record's tail
    let good = txt(&s);
    let net_text = txt(o.net());
    assert!(good.ends_with(&net_text));
    let shifted = NurbsSurface::clone(o.net())
        .transformed(&Affine::translation(Vec3::new(0.0, 0.0, 10.0 * AIM)))
        .unwrap();
    let bad = format!("{}{}", &good[..good.len() - net_text.len()], txt(&shifted));
    let e = from_txt::<Surface>(&bad).unwrap_err();
    assert_eq!(e.kind(), ErrorKind::Refused);
    let ReadCause::Surface(cause) = &e.cause else {
        panic!("{e}")
    };
    assert!(
        matches!(
            **cause,
            SurfaceError::Procedural(ProceduralError::NotAsStated { .. })
        ),
        "{cause:?}"
    );
}

/// `s`'s text record with the first number after its base (the distance) replaced by
/// `distance`: the line before the net.
fn with_distance(s: &Surface, net: &NurbsSurface<3>, distance: f64) -> String {
    let good = txt(s);
    let net_text = txt(net);
    let head = &good[..good.len() - net_text.len()];
    let body = head.trim_end_matches('\n');
    let cut = body.rfind('\n').unwrap() + 1;
    let line = &body[cut..];
    let rest = &line[line.find(' ').unwrap()..];
    format!(
        "{}{distance}{rest}{}{net_text}",
        &good[..cut],
        &head[body.len()..]
    )
}

fn net_of(s: &Surface) -> NurbsSurface<3> {
    let Definition::Offset(o) = procedural(s).definition() else {
        panic!("not an offset")
    };
    NurbsSurface::clone(o.net())
}

fn not_as_stated(e: &ReadError) -> bool {
    matches!(
        &e.cause,
        ReadCause::Surface(c) if matches!(
            **c,
            SurfaceError::Procedural(ProceduralError::NotAsStated { .. })
        )
    )
}

/// The pin's `a_read_sheet_is_certified_again_and_a_moved_one_is_refused`: the sheet read
/// keeps its bound; one control point moved by 1e-3, and the distance changed by 1e-3, are
/// each past the bound and refused, not kept.
#[test]
fn a_read_sheet_keeps_its_bound_and_a_moved_one_is_refused() {
    let s = face(offset(&bump(), 2.0, boxed(0.0, 0.0, 10.0, 10.0)));
    let net = net_of(&s);
    let back: Surface = from_txt(&txt(&s)).unwrap();
    let Definition::Offset(o) = procedural(&back).definition() else {
        panic!("not an offset")
    };
    let Definition::Offset(written) = procedural(&s).definition() else {
        panic!("not an offset")
    };
    assert_eq!(o.bound().to_bits(), written.bound().to_bits());
    // the distance's spelling is what this test edits
    assert_eq!(
        from_txt::<Surface>(&with_distance(&s, &net, 2.0)).unwrap(),
        s
    );
    let e = from_txt::<Surface>(&with_distance(&s, &net, 2.0 + 1e-3)).unwrap_err();
    assert!(not_as_stated(&e), "{e}");
    // one control point moved by 1e-3 along z
    let mut pts = net.points().points().to_vec();
    pts[0][2] += 1e-3;
    let moved = NurbsSurface::new(
        net.knot_vector(ParamAxis::U).clone(),
        net.knot_vector(ParamAxis::V).clone(),
        Net::new(net.points().nrows(), net.points().ncols(), pts).unwrap(),
        None,
    )
    .unwrap();
    let good = txt(&s);
    let net_text = txt(&net);
    let bad = format!("{}{}", &good[..good.len() - net_text.len()], txt(&moved));
    let e = from_txt::<Surface>(&bad).unwrap_err();
    assert!(not_as_stated(&e), "{e}");
}

/// The pin's `a_reversed_sheet_on_a_base_knotted_at_a_third_goes_round`: a base with an
/// interior knot at a third, the sheet reversed in u, round trips.
#[test]
fn a_reversed_sheet_on_a_knotted_base_round_trips() {
    let Surface::Nurbs(b) = bump() else {
        panic!("a net")
    };
    let knotted = Surface::Nurbs(Arc::new(
        b.insert_knot(ParamAxis::U, 10.0 / 3.0, 1).unwrap(),
    ));
    let s = face(offset(&knotted, 2.0, boxed(0.0, 0.0, 10.0, 10.0)));
    let rev = Surface::Procedural(Arc::new(procedural(&s).reversed(ParamAxis::U).0));
    round_trips(&rev);
}

/// The pin's `the_definition_follows_a_motion_and_a_uniform_scale` and
/// `a_non_uniform_scale_drops_the_definition`: scx keeps the definition under any affine map
/// (the exact image, [`Offset::place`]), so a sheet scaled uniformly and one scaled by two
/// along y both read back as written.
#[test]
fn a_scaled_sheet_round_trips_uniform_or_not() {
    let s = face(offset(&bump(), 0.5, boxed(0.0, 0.0, 10.0, 10.0)));
    let p = procedural(&s);
    for a in [
        Affine::from_axes(
            Vec3::new(2.0, 0.0, 0.0),
            Vec3::new(0.0, 2.0, 0.0),
            Vec3::new(0.0, 0.0, 2.0),
            Point3::new(3.0, -4.0, 5.0),
        ),
        Affine::from_axes(
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 2.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            Point3::new(0.0, 0.0, 0.0),
        ),
    ] {
        round_trips(&Surface::Procedural(Arc::new(p.transformed(&a).unwrap().0)));
    }
}

/// The pin's weight tests. A net stored rational with every weight one is the polynomial net,
/// and reads back with the bound written. Every weight two is the same surface too: the pin
/// refuses it (its certificate takes polynomial nets only), scx's proof reads rational nets
/// and keeps it, the more correct answer. One weight changed is another surface, off the
/// definition, and is refused for that (`NotAsStated`).
#[test]
fn a_rational_net_is_read_by_the_surface_it_is() {
    let s = face(offset(&bump(), 2.0, boxed(0.0, 0.0, 10.0, 10.0)));
    let net = net_of(&s);
    let good = txt(&s);
    let net_text = txt(&net);
    let head = &good[..good.len() - net_text.len()];
    let pts = net.points();
    let rational = |weights: Net<f64>| {
        let r = NurbsSurface::new(
            net.knot_vector(ParamAxis::U).clone(),
            net.knot_vector(ParamAxis::V).clone(),
            pts.clone(),
            Some(weights),
        )
        .unwrap();
        from_txt::<Surface>(&format!("{head}{}", txt(&r)))
    };
    for w in [1.0, 2.0] {
        let back = rational(pts.map(|_| w)).unwrap_or_else(|e| panic!("weight {w}: {e:?}"));
        assert_eq!(net_bound_of(&back).to_bits(), net_bound_of(&s).to_bits());
    }
    let mut one = pts.map(|_| 1.0).into_points();
    one[5] = 2.0;
    let one = Net::new(pts.nrows(), pts.ncols(), one).unwrap();
    let e = rational(one).unwrap_err();
    assert!(not_as_stated(&e), "{e:?}");
}

fn net_bound_of(s: &Surface) -> f64 {
    let Definition::Offset(o) = procedural(s).definition() else {
        panic!("not an offset")
    };
    o.bound()
}
