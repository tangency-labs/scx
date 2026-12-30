// Written for solidcorex. Apache-2.0.
//! PF819: a blend whose end section does not lie on its end face (the pin's WR-631,
//! `wr631_a307480_end_section_off_its_end_face`): a lip, a boss, a notch or a pocket of the
//! face stands in the corner the blend cuts off. The blend is the body less its region, so
//! what stands on the corner stays over it; a piece that stood on nothing else is refused.
//!
//! Each body is made in the frame `F`, so the rotated siblings are the same bodies.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::disallowed_methods
)]

use core::f64::consts::PI;

use scx_blend::{BlendAsk, Chamfer, EdgeLaw, InsertError, RollWhy, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, Face, VertexId};
use scx_check::{Class, Scope};
use scx_make::Span;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::{Fullness, LawRound, Measure, Section, SmoothOrder};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// Where the bodies stand.
#[derive(Clone, Copy)]
struct At(Frame);

impl At {
    fn world() -> Self {
        Self(Frame::WORLD)
    }

    /// Turned about no axis of the world's.
    fn turned() -> Self {
        Self(
            Frame::new(
                Point3::new(3.0, -7.0, 11.0),
                Vec3::new(0.3, -0.5, 0.8),
                Vec3::new(1.0, 0.4, 0.1),
            )
            .unwrap(),
        )
    }

    fn point(&self, [x, y, z]: [f64; 3]) -> Point3 {
        self.0.origin() + self.0.x() * x + self.0.y() * y + self.0.z() * z
    }

    fn extrude(&self, segs: Vec<Segment>, z: [f64; 2]) -> Brep {
        with_cx(|cx| {
            let region = Region::new(segs, vec![], cx.doc.resolution()).unwrap();
            scx_make::extrude(&region, &self.0, Span::new(mm(z[0]), mm(z[1])), cx)
                .unwrap()
                .body
        })
    }

    fn prism(&self, pts: &[[f64; 2]], z: [f64; 2]) -> Brep {
        let p = |i: usize| Point2::new(pts[i % pts.len()][0], pts[i % pts.len()][1]);
        self.extrude(
            (0..pts.len())
                .map(|i| Segment::line(p(i), p(i + 1)))
                .collect(),
            z,
        )
    }

    fn slab(&self, [x0, y0]: [f64; 2], [x1, y1]: [f64; 2], z: [f64; 2]) -> Brep {
        self.prism(&[[x0, y0], [x1, y0], [x1, y1], [x0, y1]], z)
    }

    fn post(&self, [x, y]: [f64; 2], r: f64, z: [f64; 2]) -> Brep {
        self.extrude(
            vec![Segment::circle(Point2::new(x, y), r, Sense::Forward)],
            z,
        )
    }

    /// The box `80 x 50 x 30` shelled 2, open at the top, a lip `1 x 2` on the inner half of
    /// its rim: `V0 = 22608`.
    fn lipped(&self) -> Brep {
        let shell = cut(
            &self.slab([0.0, 0.0], [80.0, 50.0], [0.0, 30.0]),
            &self.slab([2.0, 2.0], [78.0, 48.0], [2.0, 32.0]),
        );
        let lip = cut(
            &self.slab([1.0, 1.0], [79.0, 49.0], [30.0, 32.0]),
            &self.slab([2.0, 2.0], [78.0, 48.0], [29.0, 33.0]),
        );
        join(&shell, &lip)
    }

    /// The block `20 x 20 x 10` with `boss` on its top.
    fn bossed(&self, boss: &Brep) -> Brep {
        join(&self.slab([0.0, 0.0], [20.0, 20.0], [0.0, 10.0]), boss)
    }

    /// The edge of `b` with these ends.
    fn edge(&self, b: &Brep, p: [f64; 3], q: [f64; 3]) -> EdgeId {
        let (p, q) = (self.point(p), self.point(q));
        let at = |v: VertexId| b.vertex(v).unwrap().point();
        let near = |a: Point3, b: Point3| (a - b).length() < 1e-9;
        b.edges()
            .find(|e| {
                let [s, t] = e.ends().map(at);
                (near(s, p) && near(t, q)) || (near(s, q) && near(t, p))
            })
            .expect("edge")
            .id()
    }
}

fn op(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    with_cx(|cx| boolean(a, b, op, cx).unwrap().body)
}

fn cut(a: &Brep, b: &Brep) -> Brep {
    op(a, b, BooleanOp::Subtract)
}

fn join(a: &Brep, b: &Brep) -> Brep {
    op(a, b, BooleanOp::Union)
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

/// Faces, edges and vertices.
fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().count(), b.edges().count(), b.vertices().count()]
}

fn chamfer(b: &Brep, edge: EdgeId, d: f64) -> Result<Brep, InsertError> {
    let ask = BlendAsk {
        edges: vec![edge],
        size: Size::Chamfer(Chamfer::Equal(mm(d))),
        section: Section::Chord,
    };
    with_cx(|cx| blend(b, &[ask], cx)).map(|m| m.done.body)
}

fn round(b: &Brep, edge: EdgeId, r: f64) -> Result<Brep, InsertError> {
    let ask = BlendAsk {
        edges: vec![edge],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    with_cx(|cx| blend(b, &[ask], cx)).map(|m| m.done.body)
}

/// Whether two edges of `face`, a plane, cross: each edge as its chords, in the plane.
fn crossed(face: Face<'_>) -> bool {
    let Surface::Plane(_) = face.surface() else {
        return false;
    };
    let mut chords: Vec<(EdgeId, [Point3; 2])> = Vec::new();
    for u in face.uses() {
        let e = u.edge();
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        let n = if matches!(curve, scx_curve::Curve::Line(_)) {
            1
        } else {
            64
        };
        let at =
            |i: u32| curve.point(interval.min() + interval.length() * f64::from(i) / f64::from(n));
        chords.extend((0..n).map(|i| (e.id(), [at(i), at(i + 1)])));
    }
    let n = {
        // any two chords not parallel give the normal
        let d = |i: usize| chords[i].1[1] - chords[i].1[0];
        (1..chords.len())
            .map(|i| d(0).cross(d(i)))
            .max_by(|a, b| a.length().total_cmp(&b.length()))
            .unwrap()
    };
    let n = n / n.length();
    // `p`'s side of the chord's line, in mm
    let side = |c: &[Point3; 2], p: Point3| {
        let d = c[1] - c[0];
        n.dot(d.cross(p - c[0])) / d.length()
    };
    chords.iter().enumerate().any(|(i, (e, a))| {
        chords[i + 1..].iter().any(|(f, b)| {
            let apart = |s: f64, t: f64| s * t < 0.0 && s.abs().min(t.abs()) > 1e-6;
            e != f && apart(side(a, b[0]), side(a, b[1])) && apart(side(b, a[0]), side(b, a[1]))
        })
    })
}

/// A valid solid of volume `want` with no face whose edges cross.
fn assert_solid(b: &Brep, want: f64, what: &str) {
    assert_solid_in(b, want, what, Scope::Import);
}

/// [`assert_solid`] by the full check: nothing is found, two faces that cross neither, and nothing left undecided.
fn assert_whole(b: &Brep, want: f64, what: &str) {
    assert_solid_in(b, want, what, Scope::Full);
}

fn assert_solid_in(b: &Brep, want: f64, what: &str, scope: Scope) {
    let full = matches!(scope, Scope::Full);
    let found = with_cx(|cx| scx_check::check(b, cx, scope).unwrap());
    assert_eq!(found.class, Class::Solid, "{what}");
    assert!(
        !full || (found.list.is_empty() && found.undecided.is_empty()),
        "{what}"
    );
    let v = vol(b);
    assert!(
        (v - want).abs() <= 1e-8 * want,
        "{what}: volume {v} against {want}"
    );
    for f in b.faces() {
        assert!(!crossed(f), "{what}: the edges of {:?} cross", f.id());
    }
}

/// The refusal, by its reason.
fn why(r: Result<Brep, InsertError>) -> RollWhy {
    match r {
        Err(InsertError::Unrolled { why, .. }) => why,
        Err(e) => panic!("refused otherwise: {e:?}"),
        Ok(b) => panic!("built: volume {}, {:?}", vol(&b), counts(&b)),
    }
}

/// The pin's `a307480_chamfer_end_section_under_the_lip_overflows_its_end_face`: the corner
/// edge at `(0, 50)` chamfered 3. Its line on the ledge, `(3, 50)` to `(0, 47)`, passes the
/// lip's corner `(1, 49)`, so the lip overhangs the chamfer by the triangle `(2, 49)`,
/// `(1, 48)`, `(1, 49)`.
#[test]
fn a_lip_over_a_chamfered_corner_stays_and_overhangs() {
    for at in [At::world(), At::turned()] {
        let body = at.lipped();
        assert!((vol(&body) - 22608.0).abs() < 1e-6);
        // the four corners: each the mirror image of its neighbours
        for (x, y, sx, sy) in [
            (0.0, 50.0, 1.0, -1.0),
            (0.0, 0.0, 1.0, 1.0),
            (80.0, 0.0, -1.0, 1.0),
            (80.0, 50.0, -1.0, -1.0),
        ] {
            let e = at.edge(&body, [x, y, 0.0], [x, y, 30.0]);
            let out = chamfer(&body, e, 3.0).unwrap();
            assert_solid(&out, 22473.0, "the lipped box");
            // the pin's body has its inner walls parted at the ledge, 4 faces, 8 edges and 4
            // vertices more: 22, 51, 32
            assert_eq!(counts(&out), [18, 43, 28]);
            // the underside of the lip over the chamfer
            let want = [[2.0, 1.0], [1.0, 2.0], [1.0, 1.0]]
                .map(|[a, b]| at.point([x + sx * a, y + sy * b, 30.0]));
            let under = out.faces().filter(|f| {
                let ends: Vec<Point3> = f
                    .uses()
                    .flat_map(|u| u.edge().ends().map(|v| out.vertex(v).unwrap().point()))
                    .collect();
                f.uses().count() == 3
                    && want
                        .iter()
                        .all(|w| ends.iter().any(|p| (*p - *w).length() < 1e-9))
            });
            assert_eq!(under.count(), 1, "the lip's underside at ({x}, {y})");
        }
    }
}

/// The line of a chamfer `d` reaches the lip's corner at `d = 2`: the ledge is the whole end
/// face just before, touched there at 2, and cut through just after. The wall is 2 thick, so
/// the region stays in it until `d = 4`.
#[test]
fn a_chamfer_just_short_of_the_lip_just_past_it_and_on_its_corner() {
    for at in [At::world(), At::turned()] {
        let body = at.lipped();
        let e = at.edge(&body, [0.0, 50.0, 0.0], [0.0, 50.0, 30.0]);
        for d in [1.0_f64, 1.999, 2.0, 2.001, 2.5, 3.9] {
            let out = chamfer(&body, e, d).unwrap_or_else(|x| panic!("{d}: {x:?}"));
            assert_solid(&out, 22608.0 - 15.0 * d * d, &format!("{d}"));
            // at 2 the lip's corner parts the rib; past it the lip's two edges are parted and
            // its underside is a face
            let more = match d {
                2.0 => [1, 4, 2],
                d if d > 2.0 => [2, 7, 4],
                _ => [1, 3, 2],
            };
            let before = counts(&body);
            assert_eq!(
                counts(&out),
                std::array::from_fn(|i| before[i] + more[i]),
                "{d}"
            );
        }
    }
}

/// The same with a round: its arc about `(r, r)` reaches the lip's corner at
/// `r = 2 + sqrt 2`.
#[test]
fn a_round_under_the_lip() {
    for at in [At::world(), At::turned()] {
        let body = at.lipped();
        let e = at.edge(&body, [0.0, 50.0, 0.0], [0.0, 50.0, 30.0]);
        for r in [3.0, 3.414, 3.4145, 4.0, 6.0] {
            let out = round(&body, e, r).unwrap_or_else(|x| panic!("{r}: {x:?}"));
            let want = 22608.0 - 30.0 * r * r * (1.0 - PI / 4.0);
            assert_solid(&out, want, &format!("{r}"));
        }
    }
}

/// The shelled box of [`At::lipped`] without its lip: `V0 = 22112`, the lip 496.
fn unlipped(at: &At) -> Brep {
    cut(
        &at.slab([0.0, 0.0], [80.0, 50.0], [0.0, 30.0]),
        &at.slab([2.0, 2.0], [78.0, 48.0], [2.0, 32.0]),
    )
}

/// The rounds of row PF822 on the corner edge `e` of `body`, whose foot is `foot`: radius
/// laws, a curvature section and a cross-section law, each named.
fn net_asks(e: EdgeId, foot: VertexId) -> Vec<(&'static str, BlendAsk)> {
    let law = |kind: LawRound, radii: &[f64]| {
        let radii: Vec<Length> = radii.iter().map(|&r| mm(r)).collect();
        Size::law(EdgeLaw::new(Measure::Radius, kind, &radii, foot).unwrap())
    };
    let ask = |size: Size, section: Section| BlendAsk {
        edges: vec![e],
        size,
        section,
    };
    let g2 = Section::Smooth {
        order: SmoothOrder::G2,
        fullness: Fullness::EqualArea,
    };
    vec![
        (
            "ball 4 to 5",
            ask(law(LawRound::RollingBall, &[4.0, 5.0]), Section::Circle),
        ),
        (
            "ball 4, 5, 4",
            ask(
                law(LawRound::RollingBall, &[4.0, 5.0, 4.0]),
                Section::Circle,
            ),
        ),
        ("curvature r4", ask(Size::Radius(mm(4.0)), g2)),
        (
            "cross-section 4 to 5",
            ask(law(LawRound::CrossSection, &[4.0, 5.0]), Section::Circle),
        ),
    ]
}

/// Row PF822: the corner edge under the lip rounded by a law (a cone for a linear one, a net
/// for a curved one), a curvature section or a cross-section law (nets). Each end section on
/// the ledge is judged as the round's is: on main each was built with the ledge's edges
/// crossing. The laws are built, the lip whole over them: the volume is the same round's on
/// the box without the lip, plus the lip (row PF1746: the crease trim takes the cross-section
/// law's net too; the pin has no cross-section law, the truth is the plain round's 61/3 30
/// (1 - pi/4) removed). The curvature section is built too (row PF1753): its net meets the
/// supports to the third order along its rails, which the field path's rim contact proves.
/// The pin builds it at its plain round's volume plus 496 (pin probe, 12-07:
/// 22504.99111843).
#[test]
fn a_law_or_curvature_round_under_the_lip() {
    for at in [At::world(), At::turned()] {
        let (body, plain) = (at.lipped(), unlipped(&at));
        let ask = |b: &Brep| {
            let e = at.edge(b, [0.0, 50.0, 0.0], [0.0, 50.0, 30.0]);
            let foot = at.point([0.0, 50.0, 0.0]);
            let v = b
                .edge(e)
                .unwrap()
                .ends()
                .into_iter()
                .find(|v| (b.vertex(*v).unwrap().point() - foot).length() < 1e-9);
            net_asks(e, v.unwrap())
        };
        for ((name, ask), (_, bare)) in ask(&body).into_iter().zip(ask(&plain)) {
            let got = with_cx(|cx| blend(&body, &[ask], cx)).map(|m| m.done.body);
            let out = got.unwrap_or_else(|x| panic!("{name}: {x:?}"));
            let without = with_cx(|cx| blend(&plain, &[bare], cx)).unwrap().done.body;
            assert_solid(&out, vol(&without) + 496.0, name);
        }
    }
}

/// Bosses the chamfer's line crosses: they stay whole over the corner. The corner edge
/// stands at `(0, 0)` and is chamfered 5.
#[test]
fn a_boss_the_chamfer_passes_under_stays() {
    for at in [At::world(), At::turned()] {
        let z = [10.0, 15.0];
        let cases: [(&str, Brep); 5] = [
            ("a box", at.bossed(&at.slab([1.0, 1.0], [6.0, 6.0], z))),
            ("a post", at.bossed(&at.post([3.0, 3.0], 1.5, z))),
            (
                "two",
                join(
                    &at.bossed(&at.slab([0.5, 3.0], [1.5, 6.0], z)),
                    &at.post([3.5, 1.2], 0.9, z),
                ),
            ),
            // the end face is an L: its one loop crosses itself
            ("a step", at.bossed(&at.slab([2.0, 2.0], [20.0, 20.0], z))),
            // a corner of the boss just over the line
            (
                "a point",
                at.bossed(&at.prism(&[[2.4, 2.4], [6.0, 3.0], [3.0, 6.0]], z)),
            ),
        ];
        for (what, body) in &cases {
            let v0 = vol(body);
            let e = at.edge(body, [0.0, 0.0, 0.0], [0.0, 0.0, 10.0]);
            let out = chamfer(body, e, 5.0).unwrap_or_else(|x| panic!("{what}: {x:?}"));
            assert_solid(&out, v0 - 125.0, what);
        }
    }
}

/// A boss outside the corner that only touches the chamfer's line, at a vertex of it or
/// along an edge.
#[test]
fn a_boss_that_touches_the_line_from_outside() {
    for at in [At::world(), At::turned()] {
        let z = [10.0, 15.0];
        for (what, boss) in [
            (
                "a vertex",
                at.prism(&[[2.5, 2.5], [6.0, 3.0], [3.0, 6.0]], z),
            ),
            (
                "an edge",
                at.prism(&[[3.0, 2.0], [6.0, 6.0], [2.0, 3.0]], z),
            ),
        ] {
            let body = at.bossed(&boss);
            let v0 = vol(&body);
            let e = at.edge(&body, [0.0, 0.0, 0.0], [0.0, 0.0, 10.0]);
            let out = chamfer(&body, e, 5.0).unwrap_or_else(|x| panic!("{what}: {x:?}"));
            assert_solid(&out, v0 - 125.0, what);
        }
    }
}

/// What opens a pocket is refused as a round into a cavity is, with no body made; a pocket
/// whole in the corner goes with it.
#[test]
fn a_chamfer_that_opens_a_pocket_is_refused() {
    let opens = |b: &Brep, e: EdgeId, d: f64, what: &str| {
        let r = chamfer(b, e, d);
        assert!(
            matches!(r, Err(InsertError::BreaksThrough(_))),
            "{what}: {r:?}"
        );
    };
    for at in [At::world(), At::turned()] {
        let edge = |b: &Brep| at.edge(b, [0.0, 0.0, 0.0], [0.0, 0.0, 10.0]);
        let block = at.slab([0.0, 0.0], [20.0, 20.0], [0.0, 10.0]);
        let pocket = cut(&block, &at.slab([1.0, 1.0], [8.0, 8.0], [6.0, 12.0]));
        opens(&pocket, edge(&pocket), 5.0, "a pocket");
        assert_solid(
            &chamfer(&pocket, edge(&pocket), 1.99).unwrap(),
            vol(&pocket) - 5.0 * 1.99 * 1.99,
            "short of the pocket",
        );
        // the end face is an L, its other part 5 lower
        let step = cut(&block, &at.slab([2.0, 2.0], [22.0, 22.0], [5.0, 12.0]));
        opens(&step, edge(&step), 5.0, "a step down");
        // the crease trim alone would open the hollow under the lip
        let lipped = at.lipped();
        let e = at.edge(&lipped, [0.0, 50.0, 0.0], [0.0, 50.0, 30.0]);
        opens(&lipped, e, 4.5, "the lipped wall");
        // a pocket whose corner is on the line would touch the chamfer along its upright edge
        // (bug:pocket-corner-on-chamfer-line-non-manifold); half as deep as the edge is long,
        // the trim's Boolean once stopped at the middle of that upright edge (PF902)
        for pocket in [
            at.slab([2.5, 2.5], [6.5, 6.5], [6.0, 12.0]),
            at.prism(&[[2.5, 2.5], [6.0, 3.0], [3.0, 6.0]], [6.0, 12.0]),
            at.slab([2.5, 2.5], [6.5, 6.5], [5.0, 12.0]),
        ] {
            let touched = cut(&block, &pocket);
            assert!(matches!(
                why(chamfer(&touched, edge(&touched), 5.0)),
                RollWhy::Blocked { .. }
            ));
        }
        let along = cut(
            &block,
            &at.prism(&[[3.0, 2.0], [6.0, 6.0], [2.0, 3.0]], [6.0, 12.0]),
        );
        opens(
            &along,
            edge(&along),
            5.0,
            "a pocket with a side on the line",
        );
        let whole = cut(&block, &at.slab([1.0, 1.0], [2.0, 2.0], [6.0, 12.0]));
        let out = chamfer(&whole, edge(&whole), 5.0).unwrap();
        assert_solid(&out, 4000.0 - 125.0, "a pocket in the corner");
        assert_eq!(counts(&out), [7, 15, 10]);
    }
}

/// A boss that stands on nothing but the corner cut off would be left loose: refused. The
/// same boss with a foot past the line stays (bug:boss-on-chamfered-corner-dropped).
#[test]
fn a_boss_only_on_the_corner_is_refused() {
    for at in [At::world(), At::turned()] {
        let z = [10.0, 15.0];
        for (what, boss) in [
            ("a box", at.slab([0.5, 0.5], [1.5, 1.5], z)),
            ("a post", at.post([1.5, 1.5], 0.5, z)),
        ] {
            let body = at.bossed(&boss);
            let e = at.edge(&body, [0.0, 0.0, 0.0], [0.0, 0.0, 10.0]);
            for r in [chamfer(&body, e, 5.0), round(&body, e, 9.0)] {
                assert_eq!(why(r), RollWhy::Loose { edge: e }, "{what}");
            }
            // a chamfer that stops before it is the plain one
            let out = chamfer(&body, e, 0.9).unwrap();
            assert_solid(&out, vol(&body) - 4.05, what);
        }
        // an arch: one foot on the corner, the other past the line
        let arch = join(
            &join(
                &at.slab([1.0, 1.0], [2.0, 2.0], z),
                &at.slab([8.0, 1.0], [9.0, 2.0], z),
            ),
            &at.slab([1.0, 1.0], [9.0, 2.0], [14.0, 16.0]),
        );
        let body = at.bossed(&arch);
        let e = at.edge(&body, [0.0, 0.0, 0.0], [0.0, 0.0, 10.0]);
        let out = chamfer(&body, e, 5.0).unwrap();
        assert_solid(&out, vol(&body) - 125.0, "an arch");
    }
}

/// A boss in the corner that touches the line from inside would hang on by a vertex or an
/// edge alone: refused.
#[test]
fn a_boss_left_on_a_vertex_or_an_edge_is_refused() {
    let at = At::world();
    let z = [10.0, 15.0];
    for (what, boss) in [
        (
            "a vertex",
            at.prism(&[[2.5, 2.5], [1.0, 2.0], [2.0, 1.0]], z),
        ),
        (
            "an edge",
            at.prism(&[[3.0, 2.0], [2.0, 3.0], [1.0, 1.0]], z),
        ),
    ] {
        let body = at.bossed(&boss);
        let e = at.edge(&body, [0.0, 0.0, 0.0], [0.0, 0.0, 10.0]);
        assert_eq!(
            why(chamfer(&body, e, 5.0)),
            RollWhy::Loose { edge: e },
            "{what}"
        );
    }
}

/// A concave corner edge whose floor end stands over a pocket in the floor: the chamfer ends on the
/// floor's plane and stands across the pocket, its whole section over the room's height (row `PF12383`).
#[test]
fn a_concave_edge_over_a_pocket_is_filled_across_it() {
    let at = At::world();
    let room = cut(
        &at.slab([-2.0, -2.0], [20.0, 20.0], [-5.0, 10.0]),
        &at.slab([0.0, 0.0], [18.0, 18.0], [0.0, 12.0]),
    );
    let body = cut(&room, &at.slab([1.0, 1.0], [6.0, 6.0], [-2.0, 1.0]));
    let e = at.edge(&body, [0.0, 0.0, 0.0], [0.0, 0.0, 10.0]);
    let out = chamfer(&body, e, 5.0).unwrap();
    assert_whole(&out, vol(&body) + 10.0 * 12.5, "across the pocket");
    // clear of the pocket it is made
    let out = chamfer(&body, e, 1.5).unwrap();
    assert_whole(&out, vol(&body) + 10.0 * 1.125, "before the pocket");
}

/// The same edge asked with one across the room (row PF10754): each filled as alone, in either order.
#[test]
fn a_concave_edge_over_a_pocket_is_filled_beside_another() {
    let at = At::world();
    let room = cut(
        &at.slab([-2.0, -2.0], [20.0, 20.0], [-5.0, 10.0]),
        &at.slab([0.0, 0.0], [18.0, 18.0], [0.0, 12.0]),
    );
    let body = cut(&room, &at.slab([1.0, 1.0], [6.0, 6.0], [-2.0, 1.0]));
    let over = at.edge(&body, [0.0, 0.0, 0.0], [0.0, 0.0, 10.0]);
    let across = at.edge(&body, [18.0, 0.0, 0.0], [18.0, 0.0, 10.0]);
    for edges in [vec![over, across], vec![across, over]] {
        let ask = BlendAsk {
            edges,
            size: Size::Chamfer(Chamfer::Equal(mm(5.0))),
            section: Section::Chord,
        };
        let out = with_cx(|cx| blend(&body, &[ask], cx)).unwrap().done.body;
        assert_whole(&out, vol(&body) + 2.0 * 10.0 * 12.5, "both");
    }
}

/// A chamfer ending on a round continues onto the top plane. Its
/// original vertex is on the round, away from the top loop. Drilling
/// through the other end of the plate before the chamfer must give
/// the same solid as drilling afterwards.
#[test]
fn the_loop_where_the_ribs_meet_is_not_a_pocket_in_the_corner() {
    let tilted = At(Frame::new(
        Point3::new(0.6, -1.5, 0.1),
        Vec3::new(0.04, -0.5, 0.8),
        Vec3::new(1.0, 0.4, 0.1),
    )
    .unwrap());
    for at in [At::world(), tilted] {
        let points = [
            [-10.89, 11.25, 9.9],
            [-10.89, -11.25, 9.9],
            [11., -11.25, 10.],
            [11., 11.25, 10.],
            [-11., 11.25, -10.],
            [-11., -11.25, -10.],
            [11., -11.25, -10.],
            [11., 11.25, -10.],
        ]
        .map(|p| at.point(p));
        let faces = [
            [0, 1, 2, 3],
            [0, 3, 7, 4],
            [0, 4, 5, 1],
            [1, 5, 6, 2],
            [2, 6, 7, 3],
            [4, 7, 6, 5],
        ];
        let stock = with_cx(|cx| scx_make::polyhedron(&points, &faces, cx).unwrap().body);
        let drill = at.post([-3., 2.], 3., [-15., 15.]);
        let rolled = |b: &Brep| {
            let id = at.edge(b, [-10.89, -11.25, 9.9], [-10.89, 11.25, 9.9]);
            let body = round(b, id, 0.3).unwrap();
            let foot = at.point([-11., 11.25, -10.]);
            let head = at.point([-10.89, 11.25, 9.9]);
            let edge = body
                .edges()
                .find(|e| {
                    let a = e.start().point();
                    let z = e.end().point();
                    (a.distance(foot) < 1e-8 && z.distance(head) < 1.)
                        || (z.distance(foot) < 1e-8 && a.distance(head) < 1.)
                })
                .unwrap()
                .id();
            (body, edge)
        };
        let (plain, plain_edge) = rolled(&stock);
        let (bored, bored_edge) = rolled(&cut(&stock, &drill));
        for d in [0.25, 0.3, 0.35, 1.] {
            let expected = cut(&chamfer(&plain, plain_edge, d).unwrap(), &drill);
            let got = chamfer(&bored, bored_edge, d).unwrap();
            assert_solid(&got, vol(&expected), "hole away from the end");
            assert_eq!(counts(&got), counts(&expected));
            let check = with_cx(|cx| scx_check::check(&got, cx, Scope::Full).unwrap());
            assert!(check.is_clean(), "{check:?}");

            // The bottom loses a circular bore and a right triangle. One
            // leg is d. The other is the setback normal to the inclined
            // upright projected onto the base (rise 19.9, run 0.11).
            let bottom = got
                .faces()
                .find(|f| {
                    f.loops().len() == 2
                        && f.uses().any(|u| {
                            u.edge()
                                .start()
                                .point()
                                .distance(at.point([11., -11.25, -10.]))
                                < 1e-8
                        })
                })
                .unwrap();
            let area = scx_mass::face_area(
                bottom,
                RelAccuracy::new(1e-11).unwrap(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value;
            let leg = d * Vec3::new(0.11, 0., 19.9).length() / 19.9;
            let want = 22. * 22.5 - 9. * PI - d * leg / 2.;
            assert!((area - want).abs() < 1e-8, "{d}: {area} against {want}");
        }
    }
}

/// A box `20 x 20 x 10` whose top edge at `x = 0` is rounded by 2, then its upright at the
/// origin blended by `d`: the end is the round, then the top beyond it. The top's part given up
/// is the triangle `(2, 0)`, `(d, 0)`, `(2, d - 2)` for a chamfer.
fn over_a_round(at: &At, tool: Option<&Brep>) -> (Brep, EdgeId) {
    let stock = at.slab([0.0, 0.0], [20.0, 20.0], [0.0, 10.0]);
    let top = at.edge(&stock, [0.0, 0.0, 10.0], [0.0, 20.0, 10.0]);
    let mut body = round(&stock, top, 2.0).unwrap();
    if let Some(tool) = tool {
        body = op(&body, tool, BooleanOp::Subtract);
    }
    let upright = at.edge(&body, [0.0, 0.0, 0.0], [0.0, 0.0, 8.0]);
    (body, upright)
}

/// A bar square to the top at `c`, its seam or first corner turned by `turn`.
fn bar(at: &At, c: [f64; 2], r: f64, square: bool, turn: u32) -> Brep {
    let [x, y] = c;
    if square {
        let q = [
            [x - r, y - r],
            [x + r, y - r],
            [x + r, y + r],
            [x - r, y + r],
        ];
        let k = turn as usize;
        return at.prism(
            &[q[k % 4], q[(k + 1) % 4], q[(k + 2) % 4], q[(k + 3) % 4]],
            [-1.0, 11.0],
        );
    }
    let a = f64::from(turn) * PI / 2.0 + 0.6;
    let f = at.0;
    let turned = Frame::new(
        at.point([x, y, 0.0]),
        Vec3::from(f.z()),
        f.x() * a.cos() + f.y() * a.sin(),
    )
    .unwrap();
    At(turned).post([0.0, 0.0], r, [-1.0, 11.0])
}

/// The corner of the top cut off is seen from the top's own vertex, not from the upright's end,
/// which lies on the round below. A bore clear of the blend by a few tenths is no loop of the
/// corner, wherever its loop starts: the blend is the one of the body not bored, less the bore.
#[test]
fn a_bore_beside_the_corner_past_a_round_is_not_in_it() {
    let bore = PI * 0.04 * 10.0;
    for at in [At::world(), At::turned()] {
        let (plain, e) = over_a_round(&at, None);
        for (blend, places) in [
            (
                chamfer as fn(&Brep, EdgeId, f64) -> _,
                [[3.0, 1.6], [3.7, 1.7], [2.5, 2.1]],
            ),
            (round, [[3.0, 1.0], [3.7, 1.7], [2.5, 2.1]]),
        ] {
            let less = vol(&blend(&plain, e, 4.0).unwrap());
            if places[0] == [3.0, 1.6] {
                // the box less the round of 2 along its top, less the chamfer's prism of base 8
                // up to 10, or under the round where that is lower
                let want = 4000.0 - 20.0 * (4.0 - PI) - (80.0 - (12.0 - 2.0 * PI - 8.0 / 3.0));
                assert!((less - want).abs() < 1e-7, "{less} against {want}");
            }
            for c in places {
                for (square, hole) in [(false, bore), (true, 1.6)] {
                    for turn in 0..4 {
                        let (body, e) = over_a_round(&at, Some(&bar(&at, c, 0.2, square, turn)));
                        let what = format!("{c:?} square {square} turn {turn}");
                        let out = blend(&body, e, 4.0).unwrap_or_else(|x| panic!("{what}: {x:?}"));
                        assert_solid(&out, less - hole, &what);
                    }
                }
            }
        }
    }
}

/// A bore through the part of the top given up is still seen there, wherever its loop starts,
/// and refused as before: it is never lost, nor left as a loop of a face that is gone.
#[test]
fn a_bore_in_the_corner_past_a_round_is_refused() {
    for at in [At::world(), At::turned()] {
        for square in [false, true] {
            for turn in 0..4 {
                let (body, e) = over_a_round(&at, Some(&bar(&at, [2.6, 0.5], 0.2, square, turn)));
                why(chamfer(&body, e, 4.0));
            }
        }
    }
}

/// The box `20 x 20 x 10` whose corner at the origin is cut by the plane through `(0, 0, 8)`,
/// `(3, 0, 10)` and `(0, 12, 10)`, or its image with `x` and `y` changed over, and a bar out of it.
/// The upright chamfered 5 leaves that triangle on one side only: one rail runs past `(3, 0)` onto
/// the top, the other stays on the triangle, whose third corner `(0, 12)` stays too.
fn over_a_triangle(at: &At, swap: bool, tool: Option<&Brep>) -> (Brep, EdgeId) {
    let put = |[x, y, z]: [f64; 3]| at.point(if swap { [y, x, z] } else { [x, y, z] });
    let points = [
        [0.0, 0.0, 0.0],
        [20.0, 0.0, 0.0],
        [20.0, 20.0, 0.0],
        [0.0, 20.0, 0.0],
        [0.0, 0.0, 8.0],
        [3.0, 0.0, 10.0],
        [20.0, 0.0, 10.0],
        [20.0, 20.0, 10.0],
        [0.0, 20.0, 10.0],
        [0.0, 12.0, 10.0],
    ]
    .map(put);
    let mut faces: Vec<Vec<usize>> = vec![
        vec![0, 3, 2, 1],
        vec![0, 1, 6, 5, 4],
        vec![1, 2, 7, 6],
        vec![2, 3, 8, 7],
        vec![3, 0, 4, 9, 8],
        vec![5, 6, 7, 8, 9],
        vec![4, 5, 9],
    ];
    if swap {
        for f in &mut faces {
            f.reverse();
        }
    }
    let mut body = with_cx(|cx| scx_make::polyhedron(&points, &faces, cx).unwrap().body);
    if let Some(tool) = tool {
        body = cut(&body, tool);
    }
    let upright = at.edge(&body, [0.0, 0.0, 0.0], [0.0, 0.0, 8.0]);
    (body, upright)
}

/// Both ends of the edge the triangle shares with the top are far ends of edges at the upright's
/// vertex. The top's corner is seen from the one its rail ran past, on either side: a bore clear
/// of the chamfer is kept, one whole in the corner goes with it.
#[test]
fn the_corner_past_a_triangle_is_seen_from_the_side_its_rail_ran_past() {
    // the box less the corner cut; less the chamfer's prism of base 12.5 up to 10, less what the
    // corner cut had taken of that prism
    let less = 4000.0 - 12.0 - (125.0 - (8.0 / 3.0 + 665.0 / 108.0));
    for at in [At::world(), At::turned()] {
        for swap in [false, true] {
            let (plain, e) = over_a_triangle(&at, swap, None);
            assert_solid(&chamfer(&plain, e, 5.0).unwrap(), less, "no bore");
            let side = |[x, y]: [f64; 2]| if swap { [y, x] } else { [x, y] };
            for turn in 0..4 {
                for c in [[3.5, 2.2], [4.5, 1.5]] {
                    let tool = bar(&at, side(c), 0.2, false, turn);
                    let (body, e) = over_a_triangle(&at, swap, Some(&tool));
                    let what = format!("{c:?} swap {swap} turn {turn}");
                    let out = chamfer(&body, e, 5.0).unwrap_or_else(|x| panic!("{what}: {x:?}"));
                    assert_solid(&out, less - PI * 0.4, &what);
                }
                let tool = bar(&at, side([3.5, 0.5]), 0.2, false, turn);
                let (body, e) = over_a_triangle(&at, swap, Some(&tool));
                let what = format!("in the corner, swap {swap} turn {turn}");
                let out = chamfer(&body, e, 5.0).unwrap_or_else(|x| panic!("{what}: {x:?}"));
                assert_solid(&out, less, &what);
            }
        }
    }
}
