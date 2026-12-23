// Written for solidcorex. Apache-2.0.
//! [`Surface::offset`] of the kinds with no closed form (research 80 OF2, on 77's PK2): a NURBS
//! or procedural surface offsets to [`Definition::Offset`] in its own uv, its points the
//! hand-written closed form `B + d N` of a biquadratic patch (the pin's `offset_surface.rs`
//! base) and `B + d N` of a revolution read from the base itself; an offset of an offset folds
//! into one offset of the base by the sum, and that folded surface agrees with the nested one
//! on a base that is not a closed form; zero is the surface; and each refusal is named.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::float_cmp,
    clippy::panic,
    clippy::disallowed_methods
)]

use std::sync::Arc;

use scx_curve::{Curve, Line};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{
    Cylinder, Definition, Extrusion, NetProof, Offset, OffsetError, OffsetProof, Procedural,
    ProceduralError, Revolution, Surface, UvMap,
};

/// Loose, so the debug build's fits stay short.
const AIM: f64 = 1e-2;
const ABOVE: [Approach; 2] = [Approach::Above; 2];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn boxed(u0: f64, v0: f64, u1: f64, v1: f64) -> Extent2d {
    Extent2d::from_bounds(u0, v0, u1, v1).unwrap()
}

fn small() -> Extent2d {
    boxed(0.25, 0.25, 0.5, 0.5)
}

/// The offset and the budget units it used.
fn off(s: &Surface, d: f64, over: Extent2d) -> (Result<(Surface, UvMap), OffsetError>, u64) {
    let mut budget = Budget::new(50_000_000);
    let made = s.offset(mm(d), over, AIM, &mut budget, &Stop::new());
    (made, budget.used())
}

/// `B(u, v) = (u + u^2 v, v + u v^2, u v)`, the pin's biquadratic base.
fn biquadratic() -> Surface {
    let k = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let mut pts = Vec::new();
    for i in 0..3_u32 {
        for j in 0..3_u32 {
            let (a, b) = (f64::from(i) / 2.0, f64::from(j) / 2.0);
            let x = a + if i == 2 { b } else { 0.0 };
            let y = b + if j == 2 { a } else { 0.0 };
            pts.push([x, y, a * b]);
        }
    }
    let n = NurbsSurface::new(k(), k(), Net::new(3, 3, pts).unwrap(), None).unwrap();
    Surface::Nurbs(Arc::new(n))
}

/// `B + d N` of [`biquadratic`], written out by hand: `B_u = (1 + 2uv, v^2, v)`, `B_v = (u^2,
/// 1 + 2uv, u)`.
fn want(uv: Point2, d: f64) -> Point3 {
    let (u, v) = (uv.x, uv.y);
    let bu = Vec3::new(1.0 + 2.0 * u * v, v * v, v);
    let bv = Vec3::new(u * u, 1.0 + 2.0 * u * v, u);
    let m = bu.cross(bv);
    Point3::new(u + u * u * v, v + u * v * v, u * v) + m * (d / m.length())
}

fn grid(over: Extent2d) -> Vec<Point2> {
    let (lo, hi) = (over.min(), over.max());
    let mut out = Vec::new();
    for i in 0..=6 {
        for j in 0..=6 {
            let (a, b) = (f64::from(i) / 6.0, f64::from(j) / 6.0);
            out.push(Point2::new(
                lo.x + (hi.x - lo.x) * a,
                lo.y + (hi.y - lo.y) * b,
            ));
        }
    }
    out
}

fn definition(s: &Surface) -> &Offset {
    match s {
        Surface::Procedural(p) => match p.definition() {
            Definition::Offset(o) => o,
            d => panic!("{d:?}"),
        },
        s => panic!("{s:?}"),
    }
}

#[test]
fn a_nurbs_surface_offsets_to_its_definition_in_its_own_uv() {
    let base = biquadratic();
    for d in [0.125, -0.125] {
        let (made, used) = off(&base, d, small());
        let (o, map) = made.unwrap();
        assert_eq!(map, UvMap::IDENTITY);
        assert!(used > 0);
        let def = definition(&o);
        assert_eq!((def.base(), def.distance().mm()), (&base, d));
        assert_eq!(def.proof(), OffsetProof::Certified);
        let Surface::Procedural(p) = &o else {
            unreachable!()
        };
        assert!(matches!(p.proof(), NetProof::Certified { bound } if bound <= AIM));
        for uv in grid(small()) {
            let w = want(uv, d);
            let got = o.point(uv);
            assert!(got.distance(w) <= 1e-12, "{d} {uv:?}: {got:?} {w:?}");
            let n = p.net().point([uv.x, uv.y], ABOVE).unwrap();
            let n = Point3::new(n[0], n[1], n[2]);
            assert!(n.distance(got) <= p.bound() + 1e-12);
        }
    }
}

/// The base's normal survives an offset proved regular, so moving again is moving the base by
/// the sum: the folded surface is the offset of the base itself, and it agrees with the nested
/// definition (an offset of the offset) at every sample. Back by the whole distance is the base.
#[test]
fn an_offset_of_an_offset_is_the_base_moved_by_the_sum() {
    let base = biquadratic();
    let (first, _) = off(&base, 0.1, small()).0.unwrap();
    let (twice, map) = off(&first, -0.04, small()).0.unwrap();
    assert_eq!(map, UvMap::IDENTITY);
    let def = definition(&twice);
    assert_eq!((def.base(), def.distance().mm()), (&base, 0.1 + -0.04));
    let mut budget = Budget::new(50_000_000);
    let nested = Procedural::new(
        Offset::new(
            first.clone(),
            mm(-0.04),
            small(),
            AIM,
            &mut budget,
            &Stop::new(),
        )
        .unwrap(),
    )
    .unwrap();
    for uv in grid(small()) {
        let got = twice.point(uv);
        assert!(got.distance(want(uv, 0.1 + -0.04)) <= 1e-12, "{uv:?}");
        assert!(got.distance(nested.point(uv)) <= 1e-12, "{uv:?}");
    }
    let (back, used) = off(&first, -0.1, small());
    assert_eq!(back.unwrap(), (base.clone(), UvMap::IDENTITY));
    assert_eq!(used, 0);
    // A box the first offset's fold check did not cover: nested, not folded.
    let wider = boxed(0.2, 0.25, 0.5, 0.5);
    let (outer, _) = off(&first, -0.04, wider).0.unwrap();
    assert_eq!(definition(&outer).base(), &first);
}

#[test]
fn zero_is_the_surface_itself_at_no_cost() {
    let base = biquadratic();
    let (made, used) = off(&base, 0.0, small());
    assert_eq!(made.unwrap(), (base, UvMap::IDENTITY));
    assert_eq!(used, 0);
}

/// A procedural base: an extrusion of a line leaning off z, along y (a plane strip, but
/// procedural), its offset `B + d N` read from the base's own point and normal.
#[test]
fn a_procedural_surface_offsets_to_its_definition() {
    let line =
        Curve::Line(Line::new(Point3::new(2.0, 0.0, 0.0), Vec3::new(0.5, 0.0, 1.0)).unwrap());
    let ext = Extrusion::new(
        &line,
        Extent1d::new(0.0, 1.0).unwrap(),
        Vec3::Y,
        Extent1d::new(0.0, 1.0).unwrap(),
    )
    .unwrap();
    let base = Surface::Procedural(Arc::new(Procedural::new(ext).unwrap()));
    let over = boxed(0.05, 0.25, 0.15, 0.75);
    let d = 0.3;
    let (o, map) = off(&base, d, over).0.unwrap();
    assert_eq!(map, UvMap::IDENTITY);
    assert_eq!(definition(&o).base(), &base);
    for uv in grid(over) {
        let w = base.point(uv) + *base.normal(uv, ABOVE).unwrap() * d;
        assert!(o.point(uv).distance(w) <= 1e-12, "{uv:?}");
    }
}

/// A procedural revolution (of a line leaning off the axis: a cone, but procedural) offsets
/// by its kind to the revolution of its offset meridian (io5 slice 2), not a definition: on
/// the same uv, every point `B + d N` within the aim, over the whole turn whatever `over` is.
#[test]
fn a_procedural_revolution_offsets_to_its_offset_meridian_revolution() {
    let line =
        Curve::Line(Line::new(Point3::new(2.0, 0.0, 0.0), Vec3::new(0.5, 0.0, 1.0)).unwrap());
    let rev = Revolution::new(
        &line,
        Extent1d::new(0.0, 1.0).unwrap(),
        Point3::ORIGIN,
        Vec3::Z,
    )
    .unwrap();
    let base = Surface::Procedural(Arc::new(Procedural::new(rev).unwrap()));
    let over = boxed(0.05, 0.25, 0.15, 0.75);
    let d = 0.3;
    let (o, map) = off(&base, d, over).0.unwrap();
    assert_eq!(map, UvMap::IDENTITY);
    let Surface::Procedural(p) = &o else {
        panic!("{o:?}");
    };
    assert!(matches!(p.definition(), Definition::Revolution(_)));
    for uv in grid(over)
        .into_iter()
        .chain(grid(boxed(0.0, 0.0, 6.0, 1.0)))
    {
        let w = base.point(uv) + *base.normal(uv, ABOVE).unwrap() * d;
        assert!(o.point(uv).distance(w) <= AIM, "{uv:?}");
    }
}

#[test]
fn refusals_are_named() {
    let base = biquadratic();
    for d in [f64::NAN, f64::INFINITY] {
        let (made, used) = off(&base, d, small());
        assert!(matches!(made, Err(OffsetError::NotFinite { .. })));
        assert_eq!(used, 0);
    }
    // A cylinder of radius 1 as a NURBS surface, moved 1.5 towards its axis: a fold, found by
    // the curvature enclosure before any fit.
    let f = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).unwrap();
    let cyl = Cylinder::new(f, mm(1.0), Sense::Forward).unwrap();
    let over = boxed(0.0, 0.0, 1.0, 1.0);
    let nurbs = Surface::Nurbs(Arc::new(cyl.to_nurbs(&over).unwrap()));
    let e = off(&nurbs, -1.5, over).0.unwrap_err();
    assert!(
        matches!(
            e,
            OffsetError::Definition(ProceduralError::SelfIntersecting { .. })
        ),
        "{e:?}"
    );
    assert_eq!(
        (e.kind(), e.name()),
        (ErrorKind::Refused, "offset_definition")
    );
    assert!(std::error::Error::source(&e).is_some());
    let _ = format!("{e}");
    // The budget and the stop.
    let mut tiny = Budget::new(3);
    let e = base
        .offset(mm(0.1), small(), AIM, &mut tiny, &Stop::new())
        .unwrap_err();
    assert_eq!(e.kind(), ErrorKind::Exhausted, "{e:?}");
    let stop = Stop::new();
    stop.set();
    let e = base
        .offset(mm(0.1), small(), AIM, &mut Budget::unlimited(), &stop)
        .unwrap_err();
    assert!(matches!(e, OffsetError::Definition(_)), "{e:?}");
}

/// Ported from the pin (81 §9): a plane patch only C0 in u across `u = 1` (`x = u` before,
/// `x = 1 + 3 (u - 1)` past; `y = v`). The offset of a plane has its base's derivatives, so
/// on that line `Su` is `(1, 0, 0)` from below and `(3, 0, 0)` from above, and the point is
/// the base's moved by `d` along z.
#[test]
fn an_offset_answers_from_the_side_asked_at_a_c0_knot_of_its_base() {
    let u = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0]).unwrap();
    let v = KnotVector::new(1, vec![0.0, 0.0, 2.0, 2.0]).unwrap();
    let mut pts = Vec::new();
    for x in [0.0, 1.0, 4.0] {
        pts.push([x, 0.0, 0.0]);
        pts.push([x, 2.0, 0.0]);
    }
    let base = Surface::Nurbs(Arc::new(
        NurbsSurface::new(u, v, Net::new(3, 2, pts).unwrap(), None).unwrap(),
    ));
    let at = Point2::new(1.0, 0.5);
    for d in [0.25, -1e-9] {
        let (o, map) = off(&base, d, boxed(0.5, 0.25, 1.5, 0.75)).0.unwrap();
        assert_eq!(map, UvMap::IDENTITY);
        for (side, speed) in [(Approach::Below, 1.0), (Approach::Above, 3.0)] {
            let j = o.jet::<1>(at, [side, Approach::Above]);
            let (su, sv) = (j.get(1, 0).unwrap(), j.get(0, 1).unwrap());
            assert!(
                (su - Vec3::new(speed, 0.0, 0.0)).length() <= 1e-12,
                "{d} {side:?}: {su:?}"
            );
            assert!(
                (sv - Vec3::new(0.0, 1.0, 0.0)).length() <= 1e-12,
                "{d}: {sv:?}"
            );
            assert!(
                (j.point() - Vec3::new(1.0, 0.5, d)).length() <= 1e-12,
                "{d}"
            );
        }
    }
}

/// PF1052: the pin's certified sheet offset of its parabola base (`sheets.rs` `parabola`, one
/// span, 20 high) at 2 refuses `NotConverged` at a tolerance of 1e-13, where "Certify geometry"
/// off builds a sampled net (probed on the pin at 303f928276). Under "Certify geometry" on,
/// SolidCraft's default, no net claims a bound it has not proved: scx's offset states its
/// certified bound, within the aim where the fit reaches it and as it is where not, and a
/// consumer asking the aim (`scx_offset::certified_offset_net`) refuses the looser one
/// (`NotCertified`).
#[test]
fn an_offset_net_states_its_certified_bound_never_a_sampled_one() {
    let pts = [(-10.0, 0.0), (0.0, 10.0), (10.0, 0.0)]
        .iter()
        .flat_map(|&(x, y)| [[x, y, 0.0], [x, y, 20.0]])
        .collect();
    let n = NurbsSurface::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(3, 2, pts).unwrap(),
        None,
    )
    .unwrap();
    let base = Surface::Nurbs(Arc::new(n));
    let made = |aim: f64| {
        let mut budget = Budget::new(50_000_000);
        Offset::new(
            base.clone(),
            mm(2.0),
            boxed(0.0, 0.0, 1.0, 1.0),
            aim,
            &mut budget,
            &Stop::new(),
        )
        .unwrap()
        .bound()
    };
    assert!(made(1e-7) <= 1e-7);
    let tight = made(1e-13);
    assert!(tight.is_finite() && tight > 1e-13, "{tight}");
}

/// The pin's implicit offset (`create_offset_surface`, row PF5792): `B + d N` read from the
/// definition with nothing fitted, so a join can decide its meets before any net is. Its
/// points are the hand-written ones over the whole box; a point's foot on it, found from the
/// base's net and polished on the definition, has the point's own parameters; it states no
/// bound and is not certified; and making it spends nothing (a fit spends 10^4 units and more).
#[test]
fn an_implicit_offset_is_read_from_its_definition_with_nothing_fitted() {
    let base = biquadratic();
    let whole = boxed(0.0, 0.0, 1.0, 1.0);
    for d in [0.25, -0.25] {
        let o = Offset::implicit(base.clone(), mm(d), whole).unwrap();
        assert_eq!((o.base(), o.distance().mm()), (&base, d));
        assert!(!o.proof().is_certified());
        assert_eq!(o.bound(), f64::INFINITY);
        let s = Surface::Procedural(Arc::new(Procedural::new(o).unwrap()));
        let mut budget = Budget::new(1_000_000);
        for uv in grid(small()) {
            let w = want(uv, d);
            let got = s.point(uv);
            assert!(got.distance(w) <= 1e-12, "{d} {uv:?}: {got:?} {w:?}");
            let foot = s.invert(w, None, None, &mut budget, &Stop::new()).unwrap();
            let at = foot.foot().at;
            assert!(at.distance(uv) <= 1e-7, "{d} {uv:?}: {at:?}");
        }
        assert!(budget.used() < 1_000_000);
    }
}

/// An implicit offset is refused by name where its distance is not finite, its box is not
/// wide, or its base has no net.
#[test]
fn an_implicit_offset_names_its_refusals() {
    let base = biquadratic();
    let whole = boxed(0.0, 0.0, 1.0, 1.0);
    assert_eq!(
        Offset::implicit(base.clone(), mm(f64::NAN), whole).unwrap_err(),
        ProceduralError::NotFinite
    );
    let flat = Extent2d::from_bounds(0.0, 0.5, 1.0, 0.5).unwrap();
    assert!(matches!(
        Offset::implicit(base, mm(0.25), flat),
        Err(ProceduralError::Fit(_))
    ));
}

/// The pin's `issue_33140_inset_past_both_principal_radii_is_not_certified_regular` (SolidCraft
/// #33190) and its pointed net: past both principal radii the two factors `1 - d k` are both
/// negative and their product is positive again, but the offset is inside out. An octant of the
/// sphere r 5, pole and all and short of it, folds at 10 in, naming 5, and is regular out and
/// short of the radius. The dome `z = -(x^2 / 4 + y^2 / 10)`, radii 2 and 5 at its top, folds
/// past the first, both, or at the second, naming 2. A pointed ogive folds at 10 in.
#[test]
fn an_inset_past_both_principal_radii_folds() {
    let quad = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let rational = |rows: Vec<Vec<([f64; 3], f64)>>| {
        let (points, weights): (Vec<_>, Vec<_>) = rows.into_iter().flatten().unzip();
        let net = Net::new(3, 3, points).unwrap();
        let weights = Net::new(3, 3, weights).unwrap();
        Surface::Nurbs(Arc::new(
            NurbsSurface::new(quad(), quad(), net, Some(weights)).unwrap(),
        ))
    };
    let c = core::f64::consts::FRAC_1_SQRT_2;
    let quarter = [([1.0, 0.0], 1.0), ([1.0, 1.0], c), ([0.0, 1.0], 1.0)];
    // the profile (radius, height, weight) turned a quarter about z
    let turned = |profile: [(f64, f64, f64); 3]| {
        let row = |([x, y], w): ([f64; 2], f64)| {
            profile.map(|(r, z, q)| ([r * x, r * y, z], w * q)).to_vec()
        };
        rational(quarter.map(row).to_vec())
    };
    let octant = turned([(5.0, 0.0, 1.0), (5.0, 5.0, c), (0.0, 5.0, 1.0)]);
    // the ogive's profile (1 - t^2, 2 t)
    let ogive = turned([(1.0, 0.0, 1.0), (1.0, 1.0, 1.0), (0.0, 2.0, 1.0)]);
    let bz = |a: f64| [-0.25 * a, 0.25 * a, -0.25 * a];
    let (zx, zy) = (bz(0.25), bz(0.1));
    let at = [-0.5, 0.0, 0.5];
    let dome = rational(
        (0..3)
            .map(|i| {
                (0..3)
                    .map(|j| ([at[i], at[j], zx[i] + zy[j]], 1.0))
                    .collect()
            })
            .collect(),
    );
    let (whole, off_pole) = (boxed(0.0, 0.0, 1.0, 1.0), boxed(0.0, 0.0, 1.0, 0.5));
    let mut wrong = Vec::new();
    // the fold's named radius, or none for a regular offset
    let cases = [
        ("octant", &octant, whole, 10.0, None),
        ("octant", &octant, whole, -2.0, None),
        ("octant", &octant, whole, -10.0, Some(5.0)),
        ("octant off its pole", &octant, off_pole, 10.0, None),
        ("octant off its pole", &octant, off_pole, -2.0, None),
        ("octant off its pole", &octant, off_pole, -10.0, Some(5.0)),
        ("dome", &dome, whole, 10.0, None),
        ("dome", &dome, whole, -1.0, None),
        ("dome", &dome, whole, -3.0, Some(2.0)),
        ("dome", &dome, whole, -5.0, Some(2.0)),
        ("dome", &dome, whole, -10.0, Some(2.0)),
        ("ogive off its point", &ogive, off_pole, 1.0, None),
        (
            "ogive off its point",
            &ogive,
            off_pole,
            -10.0,
            Some(f64::NAN),
        ),
        ("ogive", &ogive, whole, -10.0, Some(f64::NAN)),
    ];
    for (what, s, over, d, fold) in cases {
        let made = off(s, d, over).0;
        let right = match (&made, fold) {
            (Ok(_), None) => true,
            (
                Err(OffsetError::Definition(ProceduralError::SelfIntersecting { radius, .. })),
                Some(r),
            ) => r.is_nan() || (radius - r).abs() < 1e-3,
            // the point itself has no normal
            (Err(OffsetError::Definition(ProceduralError::NoNormal { .. })), Some(r)) => r.is_nan(),
            _ => false,
        };
        if !right {
            let got = made.map(|(o, _)| definition(&o).proof());
            wrong.push(format!("{what} by {d}: {got:?} for {fold:?}"));
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}
