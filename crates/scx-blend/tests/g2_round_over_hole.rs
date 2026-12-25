// Written for solidcorex. Apache-2.0.
//! A G2 round over a hole (row `PF5365`, Brett's `the_toilet` case, a SolidCraft user design):
//! a block `[0, 50] x [0, 50] x [0, 10]` with a through hole r 5 about the vertical axis at
//! `(10, 25)`, then its top edge at `x = 0` rounded r 10 with a G2 (curvature) section. The
//! round runs from its foot on the face `x = 0` at `z = 0` to its rail on the top at `x = 10`,
//! so the hole cuts it: the hole's top rim is two arcs on the top plane (`x >= 10`) and one
//! edge on the round, from the rail's point `(10, 20, 10)` to `(10, 30, 10)`, as the pin (one
//! edge, 16.040) and scx's circular round give.
//!
//! The smallest solid that shows the user design's failure, built here from plain values. The
//! G2 section meets the top plane to the third order at the rail, so the hole's top circle
//! stays within the tolerance of the round for millimetres off the rail, and its touch was read
//! where that run's search stopped (6e-3 and 7.6e-3 off the rail under Sample, 1e-3 under
//! Prove): the rim on the round was cut there, sliver edges beside the main one, and an equal
//! chamfer on the rim refused past 2.3. The touch is now placed on the side of the face's
//! extent its run reaches (`scx-surface`'s `nurbs_hits::side_touch`).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::{block, cylinder};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath::{atan2, cos, sin};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::blend::{Fullness, Section, SmoothOrder};

const G2: Section = Section::Smooth {
    order: SmoothOrder::G2,
    fullness: Fullness::EqualArea,
};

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

/// On the hole's wall, above its bottom.
fn on_hole(q: Point3) -> bool {
    (((q.x - 10.0) * (q.x - 10.0) + (q.y - 25.0) * (q.y - 25.0)).sqrt() - 5.0).abs() < 1e-7
        && q.z > 1.0
}

/// The block with its hole, its top edge at `x = 0` rounded r 10 in `section`.
fn rounded(section: Section, proofs: Proofs) -> Brep {
    let doc = Document::default();
    let b = block(
        &up(Point3::ORIGIN),
        [mm(50.0), mm(50.0), mm(10.0)],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let hole = cylinder(
        &up(Point3::new(10.0, 25.0, -1.0)),
        mm(5.0),
        mm(12.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let holed = boolean(&b, &hole, BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body;
    let top_edge = edges(&holed, |q| q.x.abs() < 1e-9 && (q.z - 10.0).abs() < 1e-9);
    assert_eq!(top_edge.len(), 1);
    blend_with(
        &holed,
        &[BlendAsk {
            edges: top_edge,
            size: Size::Radius(mm(10.0)),
            section,
        }],
        &BlendOptions::default(),
        &mut cx,
    )
    .unwrap()
    .done
    .body
}

/// The body's Full check is clean and its class a solid.
fn clean(body: &Brep) {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(body, &mut cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    assert!(report.list.is_empty(), "{:?}", report.list);
}

/// The hole's rim on the G2 round is one edge from rail point to rail point, under both proofs
/// modes: the rim is three edges, the one off the top plane ending within rounding of
/// `(10, 20, 10)` and `(10, 30, 10)`, where the circle crosses the rail. The volume is the
/// pin's, 23152.050927 (row PF5365).
#[test]
fn a_holes_rim_on_a_g2_round_ends_on_the_rails_points() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let body = rounded(G2, proofs);
        let rim = edges(&body, on_hole);
        assert_eq!(rim.len(), 3, "{proofs:?}");
        let on_round: Vec<[Point3; 2]> = rim
            .iter()
            .filter_map(|&e| {
                let EdgeShape::Curve { curve, interval } = body.edge(e)?.shape() else {
                    return None;
                };
                (curve.point(interval.mid()).x < 10.0 - 1e-3)
                    .then(|| [curve.point(interval.min()), curve.point(interval.max())])
            })
            .collect();
        assert_eq!(on_round.len(), 1, "{proofs:?}");
        let [a, b] = on_round[0];
        let (lo, hi) = if a.y < b.y { (a, b) } else { (b, a) };
        assert!(
            (lo - Point3::new(10.0, 20.0, 10.0)).length() < 1e-12,
            "{proofs:?} {lo:?}"
        );
        assert!(
            (hi - Point3::new(10.0, 30.0, 10.0)).length() < 1e-12,
            "{proofs:?} {hi:?}"
        );
        clean(&body);
        let v = vol(&body);
        // the round's net is within the resolution 1e-5 of its definition over its area
        // (under 800), so the volume within 8e-3; both modes read within 2e-5 of the pin's
        assert!((v - 23_152.050_927).abs() < 1e-4, "{proofs:?} {v}");
    }
}

/// The rim's equal chamfer after the G2 round builds as after the circular round (row PF5365:
/// it refused past 2.3 while the rim on the round was cut in three): Full clean, with only
/// sampled warnings, at 5 and 7. From 7.5 the chamfer's face creases at a knot, its leg on the
/// hole's wall kinked there, where the circular round's stays clean to 8.6: a separate cause,
/// its own row. By 8 its sheet folds and it is refused (row PF1992, below).
#[test]
fn a_g2_rounds_hole_rim_chamfers_as_the_circular_rounds() {
    let body = rounded(G2, Proofs::Prove);
    for d in [5.0, 7.0] {
        let rim = edges(&body, on_hole);
        assert_eq!(rim.len(), 3);
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let done = blend_with(
            &body,
            &[BlendAsk {
                edges: rim,
                size: Size::Chamfer(Chamfer::Equal(mm(d))),
                section: Section::Chord,
            }],
            &BlendOptions::default(),
            &mut cx,
        )
        .unwrap_or_else(|e| panic!("{d}: {e:?}"))
        .done;
        assert!(
            done.report
                .warnings
                .iter()
                .all(|w| matches!(w.kind, WarningKind::Sampled { .. })),
            "{d}: {:?}",
            done.report.warnings
        );
        clean(&done.body);
    }
}

/// The G2 round's section as `z(x)` with `dz/dx`, read from the round's net (a translation
/// along `y`): the iso curve across it, solved for `x` by bisection on its parameter.
struct Profile(scx_nurbs::NurbsCurve<3>);

impl Profile {
    fn of(body: &Brep) -> Self {
        use scx_nurbs_surface::ParamAxis;
        let s = body
            .faces()
            .find_map(|f| match f.surface() {
                scx_surface::Surface::Nurbs(s) => Some(s.as_ref().clone()),
                scx_surface::Surface::Procedural(p) => Some(p.net().clone()),
                _ => None,
            })
            .unwrap();
        let dom = s.domain();
        let (um, vm) = (
            0.5 * (dom.x_min() + dom.x_max()),
            0.5 * (dom.y_min() + dom.y_max()),
        );
        let at = |u, v| s.point([u, v], [Approach::Above; 2]).unwrap();
        // the axis along y is the one whose ends differ in y
        let along_u = (at(dom.x_min(), vm)[1] - at(dom.x_max(), vm)[1]).abs() > 1.0;
        Self(if along_u {
            s.iso(ParamAxis::U, um).unwrap()
        } else {
            s.iso(ParamAxis::V, vm).unwrap()
        })
    }

    fn at(&self, x: f64) -> (f64, f64) {
        let d = self.0.domain();
        let xs = |t: f64| self.0.point(t, Approach::Above).unwrap()[0];
        let (mut lo, mut hi) = (d.min(), d.max());
        let up = xs(hi) > xs(lo);
        for _ in 0..200 {
            let mid = 0.5 * (lo + hi);
            if (xs(mid) < x) == up {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let (p, [d1]) = self.0.jet::<1>(0.5 * (lo + hi), Approach::Above).unwrap();
        (p[2], d1[2] / d1[0])
    }

    /// The rim angle (degrees about the hole's axis) of the station whose normal plane holds
    /// `q`: the root of `(q - C(p)) . C'(p)` near `q`'s own angle, by bisection.
    fn station(&self, q: [f64; 3]) -> f64 {
        let phi = |p: f64| {
            let (s, c) = (sin(p), cos(p));
            let (z, dz) = self.at(10.0 + 5.0 * c);
            let cp = [10.0 + 5.0 * c, 25.0 + 5.0 * s, z];
            let t = [-5.0 * s, 5.0 * c, -5.0 * s * dz];
            (0..3).map(|i| (q[i] - cp[i]) * t[i]).sum::<f64>()
        };
        let p0 = atan2(q[1] - 25.0, q[0] - 10.0);
        let (mut lo, mut hi) = (p0 - 0.5, p0 + 0.5);
        let neg = phi(lo) < 0.0;
        assert!(neg != (phi(hi) < 0.0), "no station about {q:?}");
        for _ in 0..200 {
            let mid = 0.5 * (lo + hi);
            if (phi(mid) < 0.0) == neg {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        (0.5 * (lo + hi)).to_degrees()
    }
}

/// Row PF1992 (was PF5490's double-curve check): the rim's equal chamfer of 8 and of 8.6
/// after the G2 round folds, its sheet crossing itself just short of its foot on the hole's
/// wall (t2's seeds, review 1218w, from the supplied profile tables: at 8 the pinches at
/// 106.91° and 114.59° about the hole's axis, fractions 0.99952 and 0.99108 from the top foot,
/// and a triple point over 104.77° to 119.08°; at 8.6 one over 101.30° to 121.20°). There the
/// wall foot lies past the polar axis of the rim, `|C'|^2 - (F - C) . C'' < 0` (row BL44 read
/// at a held chamfer's feet), and the foot is on the wall, so the fold is in the kept sheet:
/// the plan finds [`TraceError::Folds`] at a station within that band, on either symmetric half
/// (the body is symmetric across the plane `y = 25`), and the blend refuses the chamfer as too
/// large, with no size named.
#[test]
fn the_g2_rim_chamfers_past_the_rims_fold_are_refused_where_the_sheet_crosses_itself() {
    use scx_blend::{InsertError, PlanError, TraceError};
    let body = rounded(G2, Proofs::Prove);
    let profile = Profile::of(&body);
    for (d, band) in [(8.0, (104.0, 120.0)), (8.6, (101.0, 122.0))] {
        let rim = edges(&body, on_hole);
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let ask = BlendAsk {
            edges: rim,
            size: Size::Chamfer(Chamfer::Equal(mm(d))),
            section: Section::Chord,
        };
        let planned = scx_blend::plan(
            &body,
            std::slice::from_ref(&ask),
            body.resolution().zone(),
            &mut Budget::unlimited(),
            &stop,
        );
        let (edge, t) = match planned {
            Err(PlanError::Trace {
                cause: TraceError::Folds { edge, t },
                ..
            }) => (edge, t),
            Err(e) => panic!("{d}: {e:?}"),
            Ok(_) => panic!("{d}: planned"),
        };
        match blend_with(&body, &[ask], &BlendOptions::default(), &mut cx) {
            Err(InsertError::TooLarge { edge: e, fits, .. }) => {
                assert_eq!((e, fits), (edge, 0.0), "{d}");
            }
            Err(e) => panic!("{d}: {e:?}"),
            Ok(_) => panic!("{d}: built"),
        }
        let EdgeShape::Curve { curve, .. } = body.edge(edge).unwrap().shape() else {
            panic!("{d}: edge {edge:?} has no curve");
        };
        let q = curve.point(t);
        let angle = profile.station([q.x, q.y, q.z]).abs();
        assert!(
            band.0 <= angle && angle <= band.1,
            "{d}: folds at {angle}° (t {t}), outside {band:?}"
        );
    }
}
