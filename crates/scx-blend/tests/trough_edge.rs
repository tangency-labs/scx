// Written for solidcorex. Apache-2.0.
//! Row `PF12158`: the edge where a sloping flat sheet meets the arc of a trough, rounded: a
//! plane that leans along the trough's axis beside a cylinder about it, the edge an ellipse. Each of
//! the two is a sheet of its own, sewn along that edge. At both ends the free edges lie on one
//! plane, whose cut of the round bows out past the rails' ends: the net is run on to hold it.
//! The truth is the solid between the two with flat ends, its edge rounded: the same round, cut
//! by the same planes; and for the issue's sizes areas integrated by hand.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Chamfer, InsertError, Size, blend_with};
use scx_bodyq::nurbs_twin_of;
use scx_boolean::{BooleanOp, boolean, trim};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, Face, FaceId};
use scx_check::Undecided;
use scx_local::{Continuation, Measure};
use scx_make::{Span, block, extrude, extrude_sheet, sheet};
use scx_mass::{RelAccuracy, face_area};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_planar::{Polycurve, Region, Segment};
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn with_cx<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

const MODES: [Proofs; 2] = [Proofs::Sample, Proofs::Prove];

/// The trough: an arc of radius `big` about the y axis, from y 2 to `2 + long`. The flat sheet
/// passes `z = -big / 5` over the axis at y 2, falls by `slope` per unit of y and rises by `lean`
/// per unit of x.
#[derive(Debug, Clone, Copy)]
struct Trough {
    big: f64,
    slope: f64,
    lean: f64,
    long: f64,
    /// The ball rolls above the sheet, not under it.
    above: bool,
    nurbs: bool,
    /// The arc is the first sheet sewn.
    swap: bool,
}

/// The issue's trough.
const PLAIN: Trough = Trough {
    big: 5.0,
    slope: 1.0 / 3.0,
    lean: 0.0,
    long: 6.0,
    above: false,
    nurbs: false,
    swap: false,
};

impl Trough {
    fn sheet_z(&self, x: f64, y: f64) -> f64 {
        -self.big / 5.0 - (y - 2.0) * self.slope + self.lean * x
    }

    /// Between the arc and the sheet, from `x = -big / 2` out to the arc, its ends flat.
    fn solid(&self) -> Brep {
        let b = self.big;
        let (x0, low) = (-b / 2.0, -b * 0.75_f64.sqrt());
        let at = Point2::new;
        // the profile in xz; the frame has x along x, y along z, z along -y
        let segs = vec![
            Segment::arc(at(0.0, 0.0), at(x0, low), at(b, 0.0), Sense::Forward),
            Segment::line(at(b, 0.0), at(x0, 0.0)),
            Segment::line(at(x0, 0.0), at(x0, low)),
        ];
        let doc = Document::default();
        let region = Region::new(segs, Vec::new(), doc.resolution()).unwrap();
        let frame = Frame::new(
            Point3::new(0.0, 2.0 + self.long, 0.0),
            Vec3::new(0.0, -1.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let span = Span {
            start: mm(0.0),
            end: mm(self.long),
        };
        // what lies over the sheet: a block standing on it
        let up = Vec3::new(-self.lean, self.slope, 1.0);
        let across = Vec3::new(1.0, 0.0, self.lean);
        let (u, v) = (across * (1.0 / across.length()), up.cross(across));
        let half = 10.0 * b;
        let corner =
            Point3::new(0.0, 2.0, self.sheet_z(0.0, 2.0)) - u * half - v * (half / v.length());
        let over = Frame::new(corner, up, across).unwrap();
        let body = with_cx(Proofs::Prove, |cx| {
            let trough = extrude(&region, &frame, span, cx).unwrap().body;
            let over = block(&over, [mm(2.0 * half), mm(2.0 * half), mm(half)], cx)
                .unwrap()
                .body;
            let how = if self.above {
                BooleanOp::Intersect
            } else {
                BooleanOp::Subtract
            };
            boolean(&trough, &over, how, cx).unwrap().body
        });
        if self.nurbs {
            let faces: Vec<_> = body.faces().map(Face::id).collect();
            nurbs_twin_of(&body, &faces).unwrap().body
        } else {
            body
        }
    }

    /// The faces of `solid` on the sheet and on the arc.
    fn walls(&self, solid: &Brep) -> [FaceId; 2] {
        let e = self.edge(solid);
        let mut two: Vec<_> = solid.edge(e).unwrap().fins().map(|f| f.face).collect();
        assert_eq!(two.len(), 2);
        // the arc's face is no plane: its normals at two corners of its box part
        let bent = |f: FaceId| {
            let face = solid.face(f).unwrap();
            let b = face.uv_box().unwrap();
            let at = |x: f64, y: f64| {
                let (u, v) = (b.x_interval(), b.y_interval());
                let p = Point2::new(u.min() + x * u.length(), v.min() + y * v.length());
                Vec3::from(face.surface().normal(p, [Approach::Above; 2]).unwrap())
            };
            at(0.0, 0.0).cross(at(1.0, 1.0)).length() > 1e-3
        };
        two.sort_by_key(|f| bent(*f));
        assert!(!bent(two[0]) && bent(two[1]), "{self:?}");
        [two[0], two[1]]
    }

    /// The sheet and the arc of `solid`, each on its own, sewn.
    fn sheets(&self, solid: &Brep) -> Brep {
        let mut two = self.walls(solid);
        if self.swap {
            two.reverse();
        }
        with_cx(Proofs::Prove, |cx| {
            let [a, b] = two.map(|k| {
                let others: Vec<_> = solid.faces().map(Face::id).filter(|f| *f != k).collect();
                scx_local::remove_faces(solid, &others, cx)
                    .unwrap()
                    .done
                    .body
            });
            scx_stitch::stitch(&[&a, &b], scx_stitch::Want::Sheets, cx)
                .unwrap()
                .done
                .body
        })
    }

    /// The same two sheets as they are drawn: a flat one whose straight far edge ends `short` of
    /// the arc over both ends of the trough (past it where negative), run on by 1.5 where it does
    /// not pass it, and the whole arc; each then trimmed by the other, and the two sewn.
    fn drawn(&self, short: f64) -> Brep {
        let doc = Document::default();
        let b = self.big;
        let ends = [2.0, 2.0 + self.long].map(|y| {
            let z = self.sheet_z(0.0, y);
            (y, z, (b * b - z * z).sqrt() - short)
        });
        let [(y0, z0, x0), (y1, z1, x1)] = ends;
        let down = Vec3::new(0.0, y1 - y0, z1 - z0);
        let along = Vec3::new(1.0, 0.0, 0.0);
        let on = Frame::new(Point3::new(0.0, y0, z0), along.cross(down), along).unwrap();
        let left = -b / 2.0;
        let at = Point2::new;
        let corners = [
            at(left, 0.0),
            at(x0, 0.0),
            at(x1, down.length()),
            at(left, down.length()),
        ];
        let sides = (0..4).map(|i| Segment::line(corners[i], corners[(i + 1) % 4]));
        let flat = Region::new(sides.collect(), Vec::new(), doc.resolution()).unwrap();
        let low = -b * 0.75_f64.sqrt();
        let arc = Segment::arc(at(0.0, 0.0), at(left, low), at(b, 0.0), Sense::Forward);
        let arc = Polycurve::new(vec![arc], doc.resolution()).unwrap();
        let across = Frame::new(
            Point3::new(0.0, y1, 0.0),
            Vec3::new(0.0, -1.0, 0.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        let span = Span {
            start: mm(0.0),
            end: mm(self.long),
        };
        with_cx(Proofs::Prove, |cx| {
            let mut flat = sheet(&[flat], &on, cx).unwrap().body;
            if short >= 0.0 {
                let far = Point3::new(0.5 * (x0 + x1), 0.5 * (y0 + y1), 0.5 * (z0 + z1));
                let far: Vec<_> = flat
                    .edges()
                    .filter(|e| {
                        let EdgeShape::Curve { curve, interval } = e.shape() else {
                            return false;
                        };
                        curve.point(interval.mid()).distance(far) < 1e-6
                    })
                    .map(scx_brep::Edge::id)
                    .collect();
                assert_eq!(far.len(), 1);
                flat = scx_local::extend_sheet(
                    &flat,
                    &far,
                    mm(1.5),
                    Continuation::Natural,
                    Measure::AllAlong,
                    cx,
                )
                .unwrap()
                .body;
            }
            let arc = extrude_sheet(&arc, &across, span, cx).unwrap().body;
            let y = 0.5 * (y0 + y1);
            let keep = [
                Point3::new(0.0, y, 0.5 * (z0 + z1)),
                Point3::new(0.0, y, -b),
            ];
            let a = trim(&flat, &arc, &keep[..1], cx).unwrap().body;
            let b = trim(&arc, &flat, &keep[1..], cx).unwrap().body;
            scx_stitch::stitch(&[&a, &b], scx_stitch::Want::Sheets, cx)
                .unwrap()
                .done
                .body
        })
    }

    /// The edge the sheet and the arc share: through the point where they meet halfway along.
    fn edge(&self, body: &Brep) -> EdgeId {
        let c = self.sheet_z(0.0, 2.0 + 0.5 * self.long);
        let m = self.lean;
        // x^2 + (c + m x)^2 = big^2, the meeting at the right
        let (qa, qb, qc) = (1.0 + m * m, 2.0 * m * c, c * c - self.big * self.big);
        let x = (-qb + (qb * qb - 4.0 * qa * qc).sqrt()) / (2.0 * qa);
        let q = Point3::new(x, 2.0 + 0.5 * self.long, c + m * x);
        let found: Vec<_> = body
            .edges()
            .filter(|e| {
                let EdgeShape::Curve { curve, interval } = e.shape() else {
                    return false;
                };
                (0..=2000).any(|i| {
                    let t = interval.min() + interval.length() * f64::from(i) / 2000.0;
                    curve.point(t).distance(q) < 1e-3 * self.big
                })
            })
            .map(scx_brep::Edge::id)
            .collect();
        assert_eq!(found.len(), 1, "{self:?}");
        found[0]
    }
}

fn blended(body: &Brep, edge: EdgeId, size: &Size, how: Proofs) -> Result<Brep, InsertError> {
    let section = match size {
        Size::Chamfer(_) => Section::Chord,
        _ => Section::Circle,
    };
    let asks = [BlendAsk {
        edges: vec![edge],
        size: size.clone(),
        section,
    }];
    with_cx(how, |cx| {
        blend_with(body, &asks, &BlendOptions::default(), cx).map(|o| o.done.body)
    })
}

fn area_of(f: Face<'_>) -> f64 {
    face_area(
        f,
        RelAccuracy::new(1e-8).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The areas of the faces kept (`walls`: the sheet, the arc) and of the one face made.
fn areas(b: &Brep, walls: [FaceId; 2], before: &Brep) -> [f64; 3] {
    let made: Vec<_> = (b.faces())
        .filter(|f| before.face(f.id()).is_none())
        .collect();
    assert_eq!(made.len(), 1);
    let [s, a] = walls.map(|w| area_of(b.face(w).unwrap()));
    [s, a, area_of(made[0])]
}

/// The sheets of `t` with their edge blended by `size`: clean, the corners of the blend on the end
/// planes, and the three areas those of the solid between them blended alike.
fn as_its_solid(t: Trough, size: &Size, how: Proofs) -> [f64; 3] {
    sewn_as_its_solid(t, size, how, Trough::sheets)
}

/// [`as_its_solid`] of the sheets `sewn` makes of `t` and its solid.
fn sewn_as_its_solid(
    t: Trough,
    size: &Size,
    how: Proofs,
    sewn: impl Fn(&Trough, &Brep) -> Brep,
) -> [f64; 3] {
    let what = format!("{t:?} {size:?} {how:?}");
    let solid = t.solid();
    let of_solid = blended(&solid, t.edge(&solid), size, how)
        .unwrap_or_else(|e| panic!("{what}: the solid: {e}"));
    let want = areas(&of_solid, t.walls(&solid), &solid);
    let sheets = sewn(&t, &solid);
    let b = blended(&sheets, t.edge(&sheets), size, how)
        .unwrap_or_else(|e| panic!("{what}: the sheets: {e:?}: {e}"));
    let report = with_cx(how, |cx| {
        scx_check::check(&b, cx, scx_check::Scope::Full).unwrap()
    });
    assert_eq!(report.class, scx_check::Class::Sheet, "{what}");
    assert!(report.list.is_empty(), "{what}: {:?}", report.list);
    // the check under Prove may not decide whether a small round and the spline copy of the arc
    // it touches along the rail also cross near its end; it leaves that open on solids too
    let made = |f: FaceId| sheets.face(f).is_none();
    let open = |u: &Undecided| {
        let Undecided::SsiRefused { a, b: other, cause } = u else {
            return false;
        };
        let untraced = matches!(cause, scx_ssi::SsiError::Untraced { .. });
        let arc = t.walls(&sheets)[1];
        let on_arc = (*a == arc && made(*other)) || (*other == arc && made(*a));
        t.nurbs && how == Proofs::Prove && untraced && on_arc
    };
    assert!(
        report.undecided.iter().all(open),
        "{what}: {:?}",
        report.undecided
    );
    assert_eq!(b.faces().len(), 3, "{what}");
    for v in b.vertices() {
        let y = v.point().y;
        let off = (y - 2.0).abs().min((y - 2.0 - t.long).abs());
        assert!(off < 1e-5, "{what}: a corner at y {y}");
    }
    let got = areas(&b, t.walls(&sheets), &sheets);
    for (g, w) in got.iter().zip(want) {
        assert!((g - w).abs() < 1e-5 * w, "{what}: {got:?} want {want:?}");
    }
    got
}

fn round(r: f64) -> Size {
    Size::Radius(mm(r))
}

/// The issue's two sizes. By hand, a ball under the sheet and inside the arc takes from the sheet
/// 0.488540 and 5.349844, leaves of the arc 49.888034 and 44.683148, and its round between the end
/// planes is 0.6335 and 6.954.
#[test]
fn the_edge_of_a_sloping_sheet_and_a_troughs_arc_is_rounded() {
    let solid = PLAIN.solid();
    let whole = area_of(solid.face(PLAIN.walls(&solid)[0]).unwrap());
    for (r, taken, arc, made) in [
        (0.05, 0.488_540, 49.888_034, 0.6335),
        (0.5, 5.349_844, 44.683_148, 6.954),
    ] {
        for nurbs in [false, true] {
            for how in MODES {
                let got = as_its_solid(Trough { nurbs, ..PLAIN }, &round(r), how);
                let what = format!("r {r} nurbs {nurbs} {how:?}: {got:?}");
                assert!((whole - got[0] - taken).abs() < 1e-5, "{what}");
                assert!((got[1] - arc).abs() < 1e-5, "{what}");
                assert!((got[2] - made).abs() < 5e-4, "{what}");
            }
        }
    }
}

/// The flat sheet ends 0.6 before the arc, on it, or runs through it: one round.
#[test]
fn a_sheet_ending_short_of_the_arc_and_extended_to_it_is_rounded() {
    for short in [0.6, 0.0, -1.0] {
        for r in [0.05, 0.5] {
            for how in MODES {
                sewn_as_its_solid(PLAIN, &round(r), how, |t, _| t.drawn(short));
            }
        }
    }
}

/// Slopes from none to 1 in 1, arcs of 2 to 20, the edge turned, a short one, the other side of
/// the sheet, either sheet first.
#[test]
fn rounds_between_a_sheet_and_an_arc_are_those_of_their_solid() {
    let up = Trough {
        above: true,
        ..PLAIN
    };
    let table = [
        (
            Trough {
                slope: 0.0,
                ..PLAIN
            },
            0.5,
        ),
        (
            Trough {
                slope: 0.1,
                ..PLAIN
            },
            0.5,
        ),
        (
            Trough {
                slope: 0.5,
                ..PLAIN
            },
            0.05,
        ),
        (
            Trough {
                slope: 1.0,
                big: 20.0,
                ..PLAIN
            },
            0.5,
        ),
        (
            Trough {
                slope: 0.1,
                big: 2.0,
                ..PLAIN
            },
            0.05,
        ),
        (Trough { lean: 0.2, ..PLAIN }, 0.5),
        (
            Trough {
                lean: -0.1,
                slope: 0.1,
                ..PLAIN
            },
            0.05,
        ),
        (Trough { long: 1.0, ..PLAIN }, 0.05),
        (
            Trough {
                swap: true,
                ..PLAIN
            },
            0.5,
        ),
        (up, 0.05),
        (up, 0.5),
        (
            Trough {
                lean: 0.1,
                swap: true,
                ..up
            },
            0.05,
        ),
    ];
    for (t, r) in table {
        for nurbs in [false, true] {
            for how in MODES {
                as_its_solid(Trough { nurbs, ..t }, &round(r), how);
            }
        }
    }
}

/// The chamfer of the same edge ends on the same planes.
#[test]
fn a_chamfer_between_a_sheet_and_an_arc_is_that_of_its_solid() {
    for d in [0.05, 0.5] {
        for how in MODES {
            as_its_solid(PLAIN, &Size::Chamfer(Chamfer::Equal(mm(d))), how);
        }
    }
}
