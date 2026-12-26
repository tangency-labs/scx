// Written for solidcorex. Apache-2.0.
//! A chamfer by two distances on a closed rim whose wedge varies (row PF5512, pin #34313):
//! SolidCraft's `chamfer_two_distance_saved` design, a 40 x 40 x 10 plate with a hole of
//! radius 5 leaning 30 degrees, its top rim chamfered 1 on the top and 0.8 on the hole's wall.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// `b` is a solid with no finding at all at [`Scope::Full`] (review 1218zz67: [`solid`] reads
/// only the import scope's class).
fn full_clean(b: &Brep, what: &str) {
    let report = with_cx(|cx| scx_check::check(b, cx, Scope::Full).unwrap());
    assert_eq!(report.class, Class::Solid, "{what}: {report:?}");
    assert!(report.is_clean(), "{what}: {report:?}");
}

/// The plate with its leaning hole, the hole's rim on the top (one closed edge) and the top.
fn plate() -> (Brep, EdgeId, FaceId) {
    leaning(5.0, 15.0)
}

/// [`plate`] with a hole of radius `r` cut by a rod reaching `reach` either way along its axis.
fn leaning(r: f64, reach: f64) -> (Brep, EdgeId, FaceId) {
    let (sn, cs) = (0.5_f64, 3f64.sqrt() / 2.0);
    let at = Frame::new(
        Point3::new(-20.0, -20.0, -10.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let block = with_cx(|cx| scx_make::block(&at, [40.0, 40.0, 10.0].map(mm), cx))
        .unwrap()
        .body;
    let axis = Frame::new(
        Point3::new(-reach * sn, 0.0, -reach * cs),
        Vec3::new(sn, 0.0, cs),
        Vec3::new(cs, 0.0, -sn),
    )
    .unwrap();
    let rod = with_cx(|cx| scx_make::cylinder(&axis, mm(r), mm(2.0 * reach), cx))
        .unwrap()
        .body;
    let b = with_cx(|cx| boolean(&block, &rod, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let rim: Vec<EdgeId> = b
        .edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            (0..=4).all(|i| {
                let p = curve.point(interval.min() + interval.length() * f64::from(i) / 4.0);
                let t = p.x * sn + p.z * cs;
                let off = Vec3::new(p.x - t * sn, p.y, p.z - t * cs).length();
                p.z.abs() < 1e-7 && (off - r).abs() < 1e-6
            })
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(rim.len(), 1, "the rim is one closed edge");
    let top = b
        .edge(rim[0])
        .unwrap()
        .fins()
        .map(|f| f.face)
        .find(|&f| matches!(b.face(f).unwrap().surface(), Surface::Plane(_)))
        .unwrap();
    (b, rim[0], top)
}

fn chamfered(d1: f64, d2: f64) -> Brep {
    chamfered_on(plate(), d1, d2)
}

fn chamfered_on((b, rim, top): (Brep, EdgeId, FaceId), d1: f64, d2: f64) -> Brep {
    let ask = BlendAsk {
        edges: vec![rim],
        size: Size::Chamfer(Chamfer::Distances {
            first: mm(d1),
            second: mm(d2),
            along: top,
        }),
        section: Section::Chord,
    };
    with_cx(|cx| blend(&b, &[ask], cx))
        .unwrap_or_else(|e| panic!("{d1} / {d2}: {e:?}"))
        .done
        .body
}

/// The rim is one closed edge whose wedge runs from 60 to 120 degrees round the leaning hole.
/// Every chamfer of distances holds them at every station (row PF1992, Brett's ruling D70 = B):
/// each foot its distance from the edge along its face's section in the plane square to the
/// edge, the chord between them. Before D70 both kernels took one pair of offsets at the rim's
/// narrowest wedge (pin #25530) and unfolded them (scx 5.373820128 removed at 1 / 0.8,
/// SolidCraft 0.67.0's 15087.72649724808 left; the setbacks fell to 0.600 / 0.011 at the
/// 120 degree side: `bug:equal-chamfer-distance-held-at-one-station`).
///
/// Derived independently of scx (notes d70-examples-1, t2 1218zz90 integrated the 1 / 0.8 case
/// alike): sections square to the edge round the closed ellipse, the foot on the top at the
/// distance along its line, the foot on the hole at the distance along the hole's section
/// (an ellipse's arc), the chord between them; the area less the edge's curvature against the
/// section's first moment, trapezoid in the angle round the hole, 64 and 128 stations agreeing
/// to 1e-10: 13.427791238 at 1 / 0.8, 16.751347649 at 1 / 1, 10.609653412 at 0.8 / 0.8.
#[test]
fn a_leaning_holes_rim_chamfered_by_two_distances_holds_them_at_every_station() {
    let before = vol(&plate().0);
    for (d1, d2, expect) in [
        (1.0, 0.8, 13.427791238),
        (1.0, 1.0, 16.751347649),
        (0.8, 0.8, 10.609653412),
    ] {
        let b = chamfered(d1, d2);
        full_clean(&b, &format!("{d1} / {d2} rim"));
        let removed = before - vol(&b);
        assert!(
            (removed - expect).abs() < RIM_TOL,
            "{d1} / {d2}: {removed} vs {expect} ({:+e})",
            removed - expect
        );
    }
}

/// How far a held chamfer's foot may stand from its distance: the tolerance its rails are traced
/// to.
const WIDTH_TOL: f64 = 1e-5;

/// Row PF1992, from solidcraft #36151 (its fix #36160): a chamfer round a closed slanted rim is as
/// wide as asked all round. The hole of radius 8 leaning 30 degrees, its rim one closed edge whose
/// wedge runs from 60 to 120 degrees. Measured on the body, at points along both of the chamfer's
/// edges: from the station of the old rim whose square plane holds the point, the foot on the top
/// stands `d1` straight out from the rim, and the foot on the wall `d2` along the wall's section
/// from it (marched here on the cylinder, apart from the kernel). Before D70 = B the chamfer kept
/// the offsets of the narrowest wedge, and 1 asked was 0.333 to 1.000 wide on the top.
///
/// The volumes removed are an integral apart from the kernel too, the one of
/// [`a_leaning_holes_rim_chamfered_by_two_distances_holds_them_at_every_station`] (which it gives
/// to all digits at radius 5): 26.279295240 at 1 / 1, 19.738081490 at 1 / 0.75.
#[test]
fn a_chamfer_round_a_closed_slanted_rim_is_as_wide_as_asked_all_round() {
    const R: f64 = 8.0;
    let (sn, cs) = (0.5_f64, 3f64.sqrt() / 2.0);
    let out_of_axis = |p: Point3| {
        let t = p.x * sn + p.z * cs;
        Vec3::new(p.x - t * sn, p.y, p.z - t * cs)
    };
    // the rim at the angle `f` round the hole, and its unit tangent
    let rim = |f: f64| Point3::new(R * fmath::cos(f) / cs, R * fmath::sin(f), 0.0);
    let along = |f: f64| {
        let t = Vec3::new(-R * fmath::sin(f) / cs, R * fmath::cos(f), 0.0);
        t * (1.0 / t.length())
    };
    // the angle of the rim's station whose square plane holds `q`
    let station = |q: Point3| {
        let mut f = fmath::atan2(q.y, q.x * cs);
        for _ in 0..50 {
            let g = |f: f64| (q - rim(f)).dot(along(f));
            let slope = (g(f + 1e-6) - g(f - 1e-6)) / 2e-6;
            f -= g(f) / slope;
        }
        f
    };
    // the point `d` along the wall's section down from the rim at `f`
    let down_wall = |f: f64, d: f64| {
        let t = along(f);
        let way = |p: Point3| {
            let w = t.cross(out_of_axis(p));
            w * (if w.z < 0.0 { 1.0 } else { -1.0 } / w.length())
        };
        let (n, mut p) = (64, rim(f));
        let h = d / f64::from(n);
        for _ in 0..n {
            let k1 = way(p);
            let k2 = way(p + k1 * (0.5 * h));
            let k3 = way(p + k2 * (0.5 * h));
            let k4 = way(p + k3 * h);
            p += (k1 + (k2 + k3) * 2.0 + k4) * (h / 6.0);
        }
        p
    };
    for (d1, d2, expect) in [(1.0, 1.0, 26.279295240), (1.0, 0.75, 19.738081490)] {
        let what = format!("{d1} / {d2}");
        let part = leaning(R, 30.0);
        let before = vol(&part.0);
        let b = chamfered_on(part, d1, d2);
        full_clean(&b, &what);
        let removed = before - vol(&b);
        // each foot within its rails' tolerance moves a section's area by at most half the two
        // distances times it, round a rim no longer than the circle of its long half-axis
        // (6.3e-5 under at 1 / 1)
        let room = 0.5 * (d1 + d2) * WIDTH_TOL * core::f64::consts::TAU * R / cs;
        assert!((removed - expect).abs() < room, "{what}: {removed}");
        // which twelfths of the rim were measured, on the top and on the wall
        let mut seen = [[false; 12]; 2];
        for e in b.edges() {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                continue;
            };
            let points: Vec<Point3> = (0..=48)
                .map(|i| curve.point(interval.min() + interval.length() * f64::from(i) / 48.0))
                .collect();
            let near = |p: &Point3| p.x.abs() < 19.0 && p.y.abs() < 19.0;
            let top = points.iter().all(|p| near(p) && p.z.abs() < 1e-6);
            let wall = points
                .iter()
                .all(|p| p.z < -1e-3 && p.z > -5.0 && (out_of_axis(*p).length() - R).abs() < 1e-5);
            if !top && !wall {
                continue;
            }
            for q in points {
                let f = station(q);
                let off = if top {
                    (q - rim(f)).length() - d1
                } else {
                    (q - down_wall(f, d2)).length()
                };
                assert!(off.abs() < WIDTH_TOL, "{what} top {top} at {f}: {off:e}");
                let twelfth =
                    (f.rem_euclid(core::f64::consts::TAU) * 6.0 / core::f64::consts::PI) as usize;
                seen[usize::from(wall)][twelfth.min(11)] = true;
            }
        }
        assert_eq!(seen, [[true; 12]; 2], "{what}: measured all round");
    }
}

/// How near a held chamfer round a closed rim comes to its derivation: its sections are fitted
/// nets round the whole rim (sampled, `Owed::ChamferAlong`), 2.1e-5 under at 1 / 0.8 (1.6e-6
/// of the volume removed).
const RIM_TOL: f64 = 5e-5;

/// How near a held chamfer's removed volume comes to its derivation: scx's held sections are
/// fitted nets (sampled, `Owed::ChamferAlong`), a few millionths over on these sizes.
const TOL: f64 = 1e-5;

/// A 20 x 20 x 10 block, its upright edge at (20, 20) rounded 5, its top cut by the plane
/// z = 10 - y tan 20 deg; the tilted top's rim (five edges: four lines, and the arc on the round
/// between the sides x = 20 and y = 20) and the top.
fn tilted() -> (Brep, Vec<EdgeId>, FaceId) {
    tilted_at(20.0, 10.0, 10.0)
}

/// [`tilted`]'s block `height` high, its top cut by the plane z = `z0` - y tan `tilt` (degrees).
fn tilted_at(tilt: f64, height: f64, z0: f64) -> (Brep, Vec<EdgeId>, FaceId) {
    let t = tilt.to_radians();
    let (sn, cs) = (fmath::sin(t), fmath::cos(t));
    let at = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let block = with_cx(|cx| scx_make::block(&at, [20.0, 20.0, height].map(mm), cx))
        .unwrap()
        .body;
    let upright: Vec<EdgeId> = block
        .edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            [interval.min(), interval.max()].iter().all(|&s| {
                let p = curve.point(s);
                (p.x - 20.0).abs() < 1e-9 && (p.y - 20.0).abs() < 1e-9
            })
        })
        .map(scx_brep::Edge::id)
        .collect();
    let ask = BlendAsk {
        edges: upright,
        size: Size::Radius(mm(5.0)),
        section: Section::Circle,
    };
    let rounded = with_cx(|cx| blend(&block, &[ask], cx)).unwrap().done.body;
    // the cutter's frame: x along x, z the plane's normal (0, sin, cos), its corner at
    // (-10, -10) in the plane through (0, 0, 10)
    let corner = Point3::new(-10.0, -10.0 * cs, z0 + 10.0 * sn);
    let f = Frame::new(corner, Vec3::new(0.0, sn, cs), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let cutter = with_cx(|cx| scx_make::block(&f, [40.0, 60.0, 30.0].map(mm), cx))
        .unwrap()
        .body;
    let b = with_cx(|cx| boolean(&rounded, &cutter, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let rim: Vec<EdgeId> = b
        .edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            (0..=4).all(|i| {
                let p = curve.point(interval.min() + interval.length() * f64::from(i) / 4.0);
                (p.z - (z0 - p.y * fmath::tan(t))).abs() < 1e-7
            })
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(rim.len(), 5, "{rim:?}");
    let top = b
        .edge(rim[0])
        .unwrap()
        .fins()
        .map(|f| f.face)
        .find(|&f| {
            rim.iter()
                .all(|&e| b.edge(e).unwrap().fins().any(|g| g.face == f))
        })
        .unwrap();
    (b, rim, top)
}

/// Which of the tilted top's rim edges are chamfered.
#[derive(Clone, Copy, Debug)]
enum Pick {
    /// The whole rim.
    Rim,
    /// The smooth run alone: the lines along x = 20 and y = 20 and the arc between them.
    Run,
    /// The arc on the round alone.
    Arc,
}

/// The tilted top's rim edges `pick` names chamfered `d1` on the top and `d2` on the sides.
fn tilted_chamfered(d1: f64, d2: f64, pick: Pick) -> Result<Brep, String> {
    let (b, rim, top) = tilted();
    let size = Size::Chamfer(Chamfer::Distances {
        first: mm(d1),
        second: mm(d2),
        along: top,
    });
    picked_chamfered((b, rim), size, pick)
}

/// The rim edges of `b` that `pick` names chamfered by `size`.
fn picked_chamfered((b, rim): (Brep, Vec<EdgeId>), size: Size, pick: Pick) -> Result<Brep, String> {
    let rim = rim
        .into_iter()
        .filter(|&e| {
            let EdgeShape::Curve { curve, interval } = b.edge(e).unwrap().shape() else {
                return false;
            };
            let p = curve.point(interval.min() + 0.5 * interval.length());
            let run = p.x.abs() > 1e-6 && p.y.abs() > 1e-6;
            match pick {
                Pick::Rim => true,
                Pick::Run => run,
                Pick::Arc => run && p.x < 20.0 - 1e-6 && p.y < 20.0 - 1e-6,
            }
        })
        .collect();
    let ask = BlendAsk {
        edges: rim,
        size,
        section: Section::Chord,
    };
    with_cx(|cx| blend(&b, &[ask], cx))
        .map(|o| o.done.body)
        .map_err(|e| format!("{e:?}"))
}

/// The tilted top's rim is a closed chain of five links whose wedges differ (the planar
/// ones conflict), so pin #34313 holds both setbacks at every station: at 6ead6f50ca the
/// chamfer 1 / 0.8 removes 30.217539025 (between the equal chamfers' 24.328720923 and
/// 37.766452503), where the pin before it (0c0da31e54) refused it (`NoRoom`).
///
/// The run x = 20, arc, y = 20 is smooth and its round bends in the section, so scx holds it
/// from the edge, its lines too (row PF5145, ruling D50 b): at the sharp corner (20, 0, 10) the
/// line along x = 20 is a held chamfer's net and the line along y = 0 keeps its own plane, and
/// their side rails reach the upright edge apart (z 8.936 and 9 at 1 / 1). That turn is the
/// pin's `FilletXSideFace`, the deeper (the net) cut by the other's side face (row PF5596;
/// refused `NotNet` before).
///
/// Derived: the lines along y = 0 and x = 0 and the three sharp corners lie between planes,
/// where every chamfer is its plane of the asked setbacks, so the whole rim less the smooth run
/// alone removes what the four chamfer planes cut from the same block with no round less what
/// the planes at x = 20 and y = 20 alone cut (convex polytopes by their half-spaces):
/// 15.256540890, 19.070676113 and 12.329140272. The pin matches these to 1e-9.
///
/// The run alone is derived too (row PF5606, review 1218zz67: a drift shared by the rim and the
/// run passes the difference above). Held from the edge (ruling D59: each foot its distance
/// along its face's section in the plane square to the edge, the chord between them), it is
/// two plane chamfers and the arc's sweep. Along x = 20 (wedge 90 degrees) the section is the
/// triangle of legs d1, d2, from the face y = 0 to the plane square to the edge at (20, 15):
/// its area times its centroid's run along the edge between the two. Along y = 20 (wedge 110
/// degrees: the top's normal (0, sin 20, cos 20) against (0, 1, 0)) it is
/// `d1 d2 sin 110 / 2` times 15, from that plane at x = 15 to the face x = 0. On the arc the
/// sections in the edge's normal planes are swept along it, the area less the edge's
/// curvature against the section's first moment, Gauss-Legendre split where a section's foot
/// on the side crosses the round's seams, the foot on the round marched along the section
/// (onto the plane past a seam) by polylines of 400 and 800 chords (Richardson), converged to
/// 1e-9: 6.346243143 + 2.985947355 + 5.638155725 = 14.970346223 at 1 / 0.8, 18.714963610 at
/// 1 / 1, 12.009604059 at 0.8 / 0.8. scx's held nets are fitted (sampled): its runs come out
/// 3.4e-6 to 4.2e-6 over these; held to 1e-5, which parts the D59 law from the chord held
/// straight from the edge (2.7e-5 apart on the arc alone at 1 / 0.8) and from the pin's law,
/// which sets the feet back in their tangent planes and falls short on the round
/// (`chamfer-held-at-feet-short-on-a-round`: the pin's run alone removes 14.960998135,
/// 18.695776390 and 11.999580650). Every body is a solid with no finding at `Scope::Full`.
#[test]
fn a_tilted_tops_rim_holds_two_distances_on_its_round() {
    let before = vol(&tilted().0);
    assert!((before - 2527.342072277).abs() < 1e-6, "{before}");
    let removed = |d1, d2, pick| {
        let b = tilted_chamfered(d1, d2, pick).unwrap_or_else(|e| panic!("{d1} / {d2}: {e}"));
        full_clean(&b, &format!("{d1} / {d2} {pick:?}"));
        before - vol(&b)
    };
    // (top, side, the planes' share in closed form, the run held from the edge, derived)
    let cases = [
        (1.0, 0.8, 15.256540890, 14.970346223),
        (1.0, 1.0, 19.070676113, 18.714963610),
        (0.8, 0.8, 12.329140272, 12.009604059),
    ];
    let mut whole = Vec::new();
    for (d1, d2, planes, held) in cases {
        let (rim, run) = (removed(d1, d2, Pick::Rim), removed(d1, d2, Pick::Run));
        assert!(
            (rim - run - planes).abs() < 1e-6,
            "{d1} / {d2}: {rim} {run}"
        );
        assert!((run - held).abs() < 1e-5, "{d1} / {d2}: {run} vs {held}");
        whole.push(rim);
    }
    let [unequal, wide, narrow] = whole[..] else {
        panic!("three cases")
    };
    assert!(
        narrow < unequal && unequal < wide,
        "{narrow} {unequal} {wide}"
    );
}

/// The arc on the round chamfered alone (rows PF5606, PF1992): a chain of one open link whose
/// wedge runs from 90 to 110 degrees. Every chamfer of distances holds them at every station
/// (Brett's ruling D70 = B, D59): each foot its distance from the edge along its face's section
/// in the plane square to the edge (onto the plane x = 20 past the round's seam), the chord
/// between them; at (20, 15) it runs on past its spine's end along the line's planes. The same
/// arc chamfered in its run ([`a_tilted_tops_rim_holds_two_distances_on_its_round`]) is held
/// alike, so chamfering a neighbour no longer changes this edge's chamfer.
///
/// Before D70 both kernels read the sizes as offsets at the edge's middle (3.308149130,
/// 3.368778163 and 4.155103074 removed; the pin ca90a33b45 still does:
/// `bug:equal-chamfer-distance-held-at-one-station`).
///
/// Derived independently of scx (area-arc-link-1's sweep, t2 1218zz90 alike): sections in the
/// edge's normal planes swept along it (the area less the edge's curvature against the
/// section's first moment), Gauss-Legendre split where a foot crosses the round's seams, the
/// foot on the round marched along the section by polylines (Richardson): 2.985947355 at
/// 1 / 0.8, 3.039516606 at 0.8 / 1, 3.746597366 at 1 / 1, 2.422084964 at 0.8 / 0.8.
#[test]
fn the_arc_alone_holds_its_distances_at_every_station() {
    let before = vol(&tilted().0);
    for (d1, d2, expect) in [
        (1.0, 0.8, 2.985947355),
        (0.8, 1.0, 3.039516606),
        (1.0, 1.0, 3.746597366),
        (0.8, 0.8, 2.422084964),
    ] {
        let b = tilted_chamfered(d1, d2, Pick::Arc).unwrap_or_else(|e| panic!("{d1} / {d2}: {e}"));
        full_clean(&b, &format!("{d1} / {d2} arc"));
        let removed = before - vol(&b);
        assert!(
            (removed - expect).abs() < TOL,
            "{d1} / {d2}: {removed} vs {expect} ({:+e})",
            removed - expect
        );
    }
}

/// [`the_arc_alone_holds_its_distances_at_every_station`] with the top tilted 45 degrees
/// (a block 30 high, its top z = 25 - y; the wedge runs from 90 to 135 degrees), chamfered
/// equal 1: an equal chamfer on a varying wedge is held too (Brett's ruling D70 = B), and
/// `Equal(d)` is `Distances(d, d)` along either face. Derived (notes d70-examples-1, t2
/// 1218zz90): 4.134725810; before D70 6.885334454, its offsets 1.732 at the middle wedge.
#[test]
fn an_equal_chamfer_on_a_steep_tops_arc_holds_its_distance_at_every_station() {
    let (b0, rim0, top) = tilted_at(45.0, 30.0, 25.0);
    let before = vol(&b0);
    // the round's face: the arc's other face
    let wall = rim0
        .iter()
        .filter_map(|&e| {
            let EdgeShape::Curve { curve, interval } = b0.edge(e).unwrap().shape() else {
                return None;
            };
            let p = curve.point(interval.min() + 0.5 * interval.length());
            (p.x > 15.0 && p.y > 15.0 && p.x < 20.0 - 1e-6 && p.y < 20.0 - 1e-6).then_some(e)
        })
        .flat_map(|e| {
            b0.edge(e)
                .unwrap()
                .fins()
                .map(|f| f.face)
                .collect::<Vec<_>>()
        })
        .find(|&f| f != top)
        .unwrap();
    let sizes = [
        Size::Chamfer(Chamfer::Equal(mm(1.0))),
        Size::Chamfer(Chamfer::Distances {
            first: mm(1.0),
            second: mm(1.0),
            along: top,
        }),
        Size::Chamfer(Chamfer::Distances {
            first: mm(1.0),
            second: mm(1.0),
            along: wall,
        }),
    ];
    for size in sizes {
        let what = format!("{size:?}");
        let c = picked_chamfered((b0.clone(), rim0.clone()), size, Pick::Arc)
            .unwrap_or_else(|e| panic!("{what}: {e}"));
        full_clean(&c, &what);
        let removed = before - vol(&c);
        assert!(
            (removed - 4.134725810).abs() < TOL,
            "{what}: {removed} ({:+e})",
            removed - 4.134725810
        );
    }
}
