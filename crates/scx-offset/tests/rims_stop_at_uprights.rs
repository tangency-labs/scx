// Written for solidcorex. Apache-2.0.
//! The rims of a block stop square beside its rounded upright edges, each in a flat of its own (row
//! `PF9234`). The flat parts the upright round's rail, and an edit of a face they stand on takes them
//! all along: the rims come off, the upright follows, the rims go back.
//!
//! **Truth.** Closed forms of the block after the edit: its box, less each upright round's section over
//! its height, less each rim's section over its own edge, plus what two rims wider than the upright one
//! between them both cut off.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::many_single_char_names
)]

use core::f64::consts::PI;
use std::sync::Arc;

use crate::in_plane as direct;
use crate::in_plane::offset_faces;
use scx_blend::{BlendAsk, Chamfer, Size};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, FaceId};
use scx_check::{Class, Scope};
use scx_local::Motion;
use scx_mass::RelAccuracy;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, draft_faces, shell};
use scx_surface::blend::Section;
use scx_surface::{Plane, Surface};

/// The options of a blend asked to stop at the end of its edge.
fn stopping() -> scx_blend::BlendOptions {
    scx_blend::BlendOptions {
        ends: scx_blend::EndStyle::Square,
        ..scx_blend::BlendOptions::default()
    }
}

/// The block's half side.
const H: f64 = 10.0;
/// The part of a corner square of side one outside its quarter circle.
const K: f64 = 1.0 - PI / 4.0;

const fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// A rim: on the side towards -Y or -X, at the top or the bottom.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Rim {
    Front,
    Left,
    Below,
}

/// The part: the corners (signs of x and y) whose upright edges are rounded, and the rims.
#[derive(Debug, Clone, Copy)]
struct Part {
    corners: &'static [(f64, f64)],
    rims: &'static [Rim],
    /// The uprights' radius.
    big: f64,
    /// The rims' radius, or setback.
    r: f64,
    /// The rims are chamfers.
    flat: bool,
}

const NEAR: (f64, f64) = (-1.0, -1.0);
const ONE: &[(f64, f64)] = &[NEAR];
const THREE: &[(f64, f64)] = &[NEAR, (1.0, -1.0), (-1.0, 1.0)];
/// The corners rounded, and the rims.
type Shape = (&'static [(f64, f64)], &'static [Rim]);
const SHAPES: [Shape; 5] = [
    (ONE, &[Rim::Front]),
    (ONE, &[Rim::Front, Rim::Left]),
    (ONE, &[Rim::Front, Rim::Left, Rim::Below]),
    (THREE, &[Rim::Front]),
    (THREE, &[Rim::Front, Rim::Left]),
];
/// Rims smaller than the upright round, equal to it and larger.
const SIZES: [(f64, f64); 5] = [(2.0, 1.25), (2.0, 2.0), (2.0, 3.0), (3.0, 1.25), (1.0, 2.0)];

impl Part {
    /// The rounded corners at the ends of a rim's edge.
    fn ends(&self, rim: Rim) -> usize {
        let on = |c: &&(f64, f64)| {
            if rim == Rim::Left {
                c.0 < 0.0
            } else {
                c.1 < 0.0
            }
        };
        self.corners.iter().filter(on).count()
    }

    fn section(&self) -> f64 {
        if self.flat {
            self.r * self.r / 2.0
        } else {
            K * self.r * self.r
        }
    }

    /// What the two rims at the top both cut off beside the upright round between them.
    fn shared(&self) -> f64 {
        let (r, big) = (self.r, self.big);
        let both = [Rim::Front, Rim::Left]
            .iter()
            .all(|x| self.rims.contains(x));
        if !both || r <= big {
            return 0.0;
        }
        let n = 20_000_u32;
        let h = (r - big) / f64::from(n);
        // by the depth `s` in from the sides: the height over which the rims reach so far
        let high = |s: f64| {
            if self.flat {
                r - s
            } else {
                r - (r * r - (r - s) * (r - s)).sqrt()
            }
        };
        let at = |i: u32| {
            let s = h * (f64::from(i) + 0.5);
            2.0 * s * high(big + s)
        };
        (0..n).map(at).sum::<f64>() * h
    }

    /// What of a rim's section over a length `far` lies within the depth an upright round has fallen: the
    /// round has already fallen away under it there.
    fn past_tangent(&self, far: f64) -> f64 {
        let (r, big) = (self.r, self.big);
        let n = 200_u32;
        let step = far / f64::from(n);
        let mid = |i: u32, step: f64| (f64::from(i) + 0.5) * step;
        // the round is `s` in from the side at `x` along it, and the rim's section to there is lost
        let lost = |x: f64| {
            let s = big - (big * big - x * x).sqrt();
            let h = s / f64::from(n);
            (0..n)
                .map(|i| r - (r * r - (r - mid(i, h)) * (r - mid(i, h))).sqrt())
                .sum::<f64>()
                * h
        };
        (0..n).map(|i| lost(mid(i, step))).sum::<f64>() * step
    }

    /// Whether the edit `what` may still be refused by name, and nothing else: two rims at the top as
    /// wide as the upright round between them or wider, which leave the lid in two pieces that meet
    /// in a point or not at all, a shell, where the flats move apart from the round, and a front moved
    /// with a named chamfer that stops at an upright at both its ends, and a lid moved whose chamfers are
    /// not named.
    fn owed(&self, what: &str) -> bool {
        let both = [Rim::Front, Rim::Left];
        let parted = self.r >= self.big && both.iter().all(|x| self.rims.contains(x));
        let named = self.flat && self.corners.len() == 3 && what.starts_with("front");
        let unnamed = what.ends_with("unnamed");
        (parted && what != "as drawn") || what.starts_with("shell") || named || unnamed
    }

    /// Whether the edit `what` has one refusal and no other: a shell outward grows a rim and the upright
    /// round it stops at from one point of the side, and where their radii differ that is not built.
    fn stops_at(&self, what: &str) -> bool {
        what == "shell 0.5" && (self.r - self.big).abs() > 1e-9
    }

    /// The volume of the part in a box of these sides.
    fn volume(&self, [x, y, z]: [f64; 3]) -> f64 {
        let along = |rim: Rim| if rim == Rim::Left { y } else { x };
        let long = |rim: Rim| along(rim) - self.big * self.ends(rim) as f64;
        let rims: f64 = self
            .rims
            .iter()
            .map(|&rim| long(rim) * self.section())
            .sum();
        let n = self.corners.len() as f64;
        x * y * z - n * K * self.big * self.big * z - rims + self.shared()
    }

    fn made(&self, cx: &mut Cx<'_>) -> Brep {
        let at = Frame::new(Point3::new(-H, -H, -H), Vec3::Z, Vec3::X).unwrap();
        let b = scx_make::block(&at, [mm(2.0 * H); 3], cx).unwrap().body;
        let posts = self.corners.iter();
        let posts = posts.map(|&(x, y)| edge(&b, |p| (p.x - x * H).abs() + (p.y - y * H).abs()));
        let posts = posts.collect();
        let b = blended(&b, posts, Size::Radius(mm(self.big)), Section::Circle, cx);
        let rims = self.rims.iter().map(|rim| {
            let off = |p: Point3| match rim {
                Rim::Front => (p.y + H).abs() + (p.z - H).abs(),
                Rim::Left => (p.x + H).abs() + (p.z - H).abs(),
                Rim::Below => (p.y + H).abs() + (p.z + H).abs(),
            };
            edge(&b, off)
        });
        let rims = rims.collect();
        let (size, section) = if self.flat {
            (Size::Chamfer(Chamfer::Equal(mm(self.r))), Section::Chord)
        } else {
            (Size::Radius(mm(self.r)), Section::Circle)
        };
        blended(&b, rims, size, section, cx)
    }

    /// The rims' faces of `b`, the front one at the top first.
    fn rims(&self, b: &Brep) -> Vec<FaceId> {
        let c = H - self.r;
        let d = H - self.r / 2.0;
        self.rims
            .iter()
            .map(|rim| {
                let on = |f: &scx_brep::Face<'_>| match f.surface() {
                    Surface::Cylinder(k) => {
                        let (o, z) = (k.frame().origin(), k.frame().z().as_vec());
                        let off = match rim {
                            Rim::Front => {
                                (o.y + c).abs() + (o.z - c).abs() + z.cross(Vec3::X).length()
                            }
                            Rim::Left => {
                                (o.x + c).abs() + (o.z - c).abs() + z.cross(Vec3::Y).length()
                            }
                            Rim::Below => {
                                (o.y + c).abs() + (o.z + c).abs() + z.cross(Vec3::X).length()
                            }
                        };
                        off < 1e-6
                    }
                    Surface::Plane(p) if self.flat => {
                        let at = match rim {
                            Rim::Front => Point3::new(0.0, -d, d),
                            Rim::Left => Point3::new(-d, 0.0, d),
                            Rim::Below => Point3::new(0.0, -d, -d),
                        };
                        let n = p.frame().z().as_vec();
                        let slant = n.x.abs().max(n.y.abs()).max(n.z.abs()) < 0.9;
                        slant && (at - p.frame().origin()).dot(n).abs() < 1e-6
                    }
                    _ => false,
                };
                b.faces().find(|f| on(f)).unwrap().id()
            })
            .collect()
    }
}

/// The edge `off` gives nought for all along.
fn edge(b: &Brep, off: impl Fn(Point3) -> f64) -> EdgeId {
    let on = |e: &scx_brep::Edge<'_>| {
        let ends = [e.start().point(), e.end().point()];
        ends.into_iter().all(|p| off(p) < 1e-9)
    };
    b.edges().find(on).unwrap().id()
}

fn blended(b: &Brep, edges: Vec<EdgeId>, size: Size, section: Section, cx: &mut Cx<'_>) -> Brep {
    let ask = BlendAsk {
        edges,
        size,
        section,
    };
    scx_blend::blend_with(b, &[ask], &stopping(), cx)
        .unwrap()
        .done
        .body
        .compact()
        .0
}

/// The plane side of `b` that lies at 10 along `n`.
fn side(b: &Brep, n: Vec3) -> FaceId {
    let on = |f: &scx_brep::Face<'_>| {
        f.uses()
            .all(|u| ((u.edge().start().point() - Point3::ORIGIN).dot(n) - H).abs() < 1e-9)
    };
    // the widest: two wide rims leave a piece of the lid of its own over the upright round
    let wide = |f: &scx_brep::Face<'_>| -> f64 {
        f.uses()
            .map(|u| u.edge().start().point().distance(u.edge().end().point()))
            .sum()
    };
    let sides = b.faces().filter(on);
    sides
        .max_by(|f, g| wide(f).total_cmp(&wide(g)))
        .unwrap()
        .id()
}

fn holds(got: Result<Brep, String>, want: f64, cx: &mut Cx<'_>) -> Result<usize, String> {
    let b = got.map_err(|e| format!("REFUSED {}", e.chars().take(170).collect::<String>()))?;
    let full = scx_check::check(&b, cx, Scope::Full).map_err(|e| format!("{e:?}"))?;
    let v = scx_mass::volume(
        &b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    if (v - want).abs() > 1e-5 {
        return Err(format!(
            "WRONG {v:.6}, not {want:.6}, F{}",
            b.faces().count()
        ));
    }
    if !full.is_clean() || full.class != Class::Solid {
        let list = format!("{:?}", full.list);
        return Err(format!(
            "UNCLEAN {}",
            list.chars().take(170).collect::<String>()
        ));
    }
    Ok(b.faces().count())
}

/// `b` turned and shifted, every id kept.
fn placed(b: &Brep, by: &Affine) -> Brep {
    let mut d = b.edit();
    d.transform(by, &Document::default()).unwrap();
    d.finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// `b` with every face on the NURBS image of its surface, every id kept.
fn on_nets(b: &Brep) -> Brep {
    let (mut budget, stop, doc) = (Budget::unlimited(), Stop::new(), Document::default());
    let faces: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
    let mut d = b.edit();
    for &f in &faces {
        let face = b.face(f).unwrap();
        let net = face.surface().to_nurbs(&face.uv_box().unwrap()).unwrap();
        d.face_mut(f).unwrap().surface = Surface::Nurbs(Arc::new(net));
    }
    for &f in &faces {
        d.write_pcurves_fitting(f, &doc, Proofs::Prove, &mut budget, &stop)
            .unwrap();
    }
    d.finish(&doc).map_err(|u| u.cause).unwrap().0
}

type Said = Vec<(String, Result<usize, String>)>;

fn told<T>(x: Result<T, scx_offset::OffsetError>, of: impl Fn(T) -> Brep) -> Result<Brep, String> {
    x.map(of).map_err(|e| format!("{e:?}"))
}

/// Every edit of `part`, in place `by`, on `nets`: the volume it should have and what it got.
fn edits(part: Part, by: &Affine, nets: bool, cx: &mut Cx<'_>) -> Said {
    let drawn = part.made(cx);
    let (front, lid, back) = (
        side(&drawn, -Vec3::Y),
        side(&drawn, Vec3::Z),
        side(&drawn, Vec3::Y),
    );
    let floor = side(&drawn, -Vec3::Z);
    let rims = part.rims(&drawn);
    let post = drawn.faces().find(|f| {
        matches!(f.surface(), Surface::Cylinder(c)
            if c.frame().z().as_vec().cross(Vec3::Z).length() < 1e-9
                && (c.frame().origin().x + H - part.big).abs() + (c.frame().origin().y + H - part.big).abs() < 1e-6)
    });
    let post = post.unwrap().id();
    let b = placed(&drawn, by);
    let b = if nets { on_nets(&b) } else { b };
    let way = |v: Vec3| by.apply_vec(v);
    let mut said: Said = Vec::new();
    let whole = part.volume([20.0; 3]);
    said.push(("as drawn".into(), holds(Ok(b.clone()), whole, cx)));
    for d in [-1.0, 0.3] {
        let faces = [
            ("front", front, -Vec3::Y, [20.0, 20.0 + d, 20.0]),
            ("lid", lid, Vec3::Z, [20.0, 20.0, 20.0 + d]),
            ("back", back, Vec3::Y, [20.0, 20.0 + d, 20.0]),
        ];
        for (name, f, n, to) in faces {
            let want = part.volume(to);
            let motion = Motion::Translate(way(n * d));
            if part.flat {
                // the chamfers that stand on the face are named, and no others
                let stands = |rim: Rim| match name {
                    "front" => rim != Rim::Left,
                    "lid" => rim != Rim::Below,
                    _ => false,
                };
                let named = part.rims.iter().zip(&rims).filter(|(rim, _)| stands(**rim));
                let named: Vec<FaceId> = named.map(|(_, &f)| f).collect();
                if name == "lid" && !part.rims.contains(&Rim::Below) && part.r + d <= part.big {
                    // not named, a chamfer stays on its plane and the lid runs on to it: its
                    // setbacks grow or shrink by the lid's way, and it ends where it did
                    let slid = Part {
                        r: part.r + d,
                        ..part
                    };
                    // As large as the one upright between them, the two chamfers leave its top a face of its own, which
                    // touches the lid in a point and stays. The lid stops on their planes: of the quarter disc by its way it
                    // takes the pyramid between the two.
                    let own = part.corners.len() == 1 && part.rims.len() == 2;
                    let stays = if own && part.r == part.big && d < 0.0 {
                        PI / 4.0 * part.big * part.big * -d + d * d * d / 3.0
                    } else {
                        0.0
                    };
                    let got = direct::move_faces(&b, &[f], motion, cx);
                    said.push((
                        format!("{name} {d} unnamed"),
                        holds(told(got, |m| m.body), slid.volume(to) + stays, cx),
                    ));
                }
                if named.is_empty() {
                    continue;
                }
                let got = direct::prepare_with_chamfers(&b, &[f], &named, cx)
                    .and_then(|p| p.apply(motion, cx));
                said.push((
                    format!("{name} {d} named"),
                    holds(told(got, |m| m.body), want, cx),
                ));
                continue;
            }
            let got = direct::move_faces(&b, &[f], motion, cx);
            said.push((
                format!("{name} {d} move"),
                holds(told(got, |m| m.body), want, cx),
            ));
            let got = offset_faces(&b, &[(f, mm(d))], Join::Extend, cx);
            said.push((
                format!("{name} {d} offset"),
                holds(told(got, |m| m.body), want, cx),
            ));
            let to = Affine::translation(way(n * d));
            let on = |f: FaceId| (f, b.face(f).unwrap().surface().transformed(&to).unwrap().0);
            let got = direct::replace_faces(&b, &[on(f)], cx);
            said.push((
                format!("{name} {d} replace"),
                holds(told(got, |m| m.body), want, cx),
            ));
            if name != "back" {
                let got = direct::move_faces(&b, &[f, rims[0]], motion, cx);
                said.push((
                    format!("{name} {d} with rim"),
                    holds(told(got, |m| m.body), want, cx),
                ));
                let got = direct::replace_faces(&b, &[on(rims[0]), on(f)], cx);
                said.push((
                    format!("{name} {d} replace with rim"),
                    holds(told(got, |m| m.body), want, cx),
                ));
            }
        }
    }
    if part.flat {
        return said;
    }
    // the rims go, one or all
    let less = Part {
        rims: &part.rims[1..],
        ..part
    };
    let got = direct::delete_faces(&b, &rims[..1], cx);
    said.push((
        "delete front rim".into(),
        holds(told(got, |m| m.body), less.volume([20.0; 3]), cx),
    ));
    let none = Part { rims: &[], ..part };
    let got = direct::delete_faces(&b, &rims, cx);
    said.push((
        "delete all rims".into(),
        holds(told(got, |m| m.body), none.volume([20.0; 3]), cx),
    ));
    // the near upright goes: its rims run on to the corner, two mitred there
    let bare = Part {
        corners: &part.corners[1..],
        ..part
    };
    let mitre = if part.rims.contains(&Rim::Left) {
        (5.0 / 3.0 - PI / 2.0) * part.r * part.r * part.r
    } else {
        0.0
    };
    let want = Part {
        big: part.big,
        ..bare
    }
    .volume([20.0; 3])
        - bare.shared()
        + mitre;
    let got = direct::delete_faces(&b, &[post], cx);
    said.push((
        "delete upright".into(),
        holds(told(got, |m| m.body), want, cx),
    ));
    if part.r > part.big {
        return said;
    }
    if !part.rims.contains(&Rim::Below) {
        // the front leans in by 2 degrees about its foot: its uprights go along its leaning edges,
        // its rim is in the wider angle there
        let a = 2_f64.to_radians();
        let (tan, cos) = (fmath::tan(a), fmath::cos(a));
        let (big, r) = (part.big, part.r);
        let fronts = part.corners.iter().filter(|c| c.1 < 0.0).count() as f64;
        let backs = part.corners.len() as f64 - fronts;
        let open = PI / 2.0 + a;
        let wide = r * r * (1.0 / fmath::tan(open / 2.0) - (PI - open) / 2.0);
        let mut want = 8000.0 - 4000.0 * tan - K * big * big * 20.0 * (fronts / cos + backs);
        want -= wide * (20.0 - big * part.ends(Rim::Front) as f64);
        if part.rims.contains(&Rim::Left) {
            let far = part.ends(Rim::Left) as f64 - 1.0;
            want -= K * r * r * (20.0 - 20.0 * tan - big / cos - big * far);
        }
        let foot = Frame::new(
            by.apply(Point3::new(0.0, 0.0, -H)),
            way(Vec3::Z),
            way(Vec3::X),
        );
        let foot = Plane::new(foot.unwrap());
        let got = draft_faces(
            &b,
            &[front],
            &foot,
            foot.frame().z(),
            scx_local::DraftAngle::FromPull(a),
            cx,
        );
        said.push(("draft front".into(), holds(told(got, |m| m.body), want, cx)));
    }
    if !part.rims.contains(&Rim::Below) {
        for t in [-0.5, 0.5] {
            // each face goes by `t` along its normal, the flats too: they look along the rims
            let other = Part {
                big: part.big + t,
                r: part.r + t,
                ..part
            };
            let w = 20.0 + 2.0 * t;
            let z = 20.0 + t;
            let n = part.corners.len() as f64;
            let mut skin = w * w * z - n * K * other.big * other.big * z;
            for &rim in part.rims {
                let ends = part.ends(rim) as f64;
                let long = 20.0 - ends * part.big + t * (2.0 - ends) - t * ends;
                skin -= long * other.section();
                // Over the rim the flat meets the upright round itself, so grown the round runs on
                // past its tangent line and falls away there; shrunk, the rim runs in over it.
                skin -= t.signum() * ends * other.past_tangent(t.abs());
            }
            let want = (whole - skin).abs();
            let got = shell(&b, &[floor], mm(t), Join::Extend, cx);
            said.push((format!("shell {t}"), holds(told(got, |m| m.body), want, cx)));
        }
    }
    said
}

/// Every shape and size under `proofs`, said together.
fn table(proofs: Proofs, flat: bool, by: &Affine, nets: bool) -> Vec<String> {
    let mut wrong = Vec::new();
    for (corners, rims) in SHAPES {
        for (big, r) in SIZES {
            let part = Part {
                corners,
                rims,
                big,
                r,
                flat,
            };
            let doc = Document::default();
            let settings = Settings::new().with_proofs(proofs);
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            for (what, got) in edits(part, by, nets, cx) {
                if let Err(e) = got {
                    let named = e.contains("StopsAt") || !part.stops_at(&what) || nets;
                    if e.contains("REFUSED") && part.owed(&what) && named {
                        continue;
                    }
                    let line = format!(
                        "{} uprights {big}, {rims:?} {r}, {what}: {e}",
                        corners.len()
                    );
                    println!("ROW {line}");
                    wrong.push(line);
                }
            }
        }
    }
    wrong
}

#[test]
fn rims_follow_a_face_they_stand_on() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let wrong = table(proofs, false, &Affine::IDENTITY, false);
        assert!(
            wrong.is_empty(),
            "{proofs:?} {}:\n{}",
            wrong.len(),
            wrong.join("\n")
        );
    }
}

#[test]
fn named_chamfers_follow_a_face_they_stand_on() {
    let wrong = table(Proofs::Prove, true, &Affine::IDENTITY, false);
    assert!(wrong.is_empty(), "{}:\n{}", wrong.len(), wrong.join("\n"));
}

#[test]
fn rims_follow_on_a_part_placed_askew() {
    let turn = Affine::rotation(Point3::new(3.0, -7.0, 11.0), Vec3::new(1.0, 2.0, 3.0), 0.7);
    let wrong = table(Proofs::Sample, false, &turn.unwrap(), false);
    assert!(wrong.is_empty(), "{}:\n{}", wrong.len(), wrong.join("\n"));
}

/// Right, or refused by name.
#[test]
fn rims_on_nets_follow_or_are_refused() {
    let mut wrong = table(Proofs::Sample, false, &Affine::IDENTITY, true);
    wrong.retain(|w| !w.contains("REFUSED"));
    assert!(wrong.is_empty(), "{}:\n{}", wrong.len(), wrong.join("\n"));
}

/// Two rims run on by the rule before D166 meet in a mitre over the upright round between them: the
/// three share one point and no face stands there. Made again in one blend they get the corner of three
/// rounds, which is up to 0.68 less, at any distance. On nets such a part is refused by name, as on
/// planes, or right; the upright without a rim over its mitre follows.
#[test]
fn rims_mitred_over_an_upright_keep_their_mitre_or_are_refused() {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(Proofs::Sample);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let all: &[Rim] = &[Rim::Front, Rim::Left, Rim::Below];
    let ways = [
        ("front", Vec3::new(0.0, -1.0, 0.0)),
        ("lid", Vec3::Z),
        ("back", Vec3::Y),
    ];
    let (mut refused, mut right) = (0, 0);
    for (posts, rims, big, r) in [
        (ONE, all, 2.0, 2.0),
        (ONE, all, 3.0, 1.25),
        (THREE, &all[..2], 2.0, 2.0),
        (THREE, &all[..2], 2.0, 1.25),
        (THREE, &all[..2], 3.0, 1.25),
    ] {
        let round = |b: &Brep, at: Vec<EdgeId>, r: f64, cx: &mut Cx<'_>| {
            let ask = BlendAsk {
                edges: at,
                size: Size::Radius(mm(r)),
                section: Section::Circle,
            };
            let done = scx_blend::blend(b, &[ask], cx).unwrap().done;
            done.body.compact().0
        };
        let at = Frame::new(Point3::new(-H, -H, -H), Vec3::Z, Vec3::X).unwrap();
        let b = scx_make::block(&at, [mm(2.0 * H); 3], cx).unwrap().body;
        let up = |&(x, y): &(f64, f64)| edge(&b, |p| (p.x - x * H).abs() + (p.y - y * H).abs());
        let b = round(&b, posts.iter().map(up).collect(), big, cx);
        let rim = |rim: &Rim| {
            edge(&b, |p| match rim {
                Rim::Front => (p.y + H).abs() + (p.z - H).abs(),
                Rim::Left => (p.x + H).abs() + (p.z - H).abs(),
                Rim::Below => (p.y + H).abs() + (p.z + H).abs(),
            })
        };
        let b = round(&b, rims.iter().map(rim).collect(), r, cx);
        let was = scx_mass::volume(
            &b,
            RelAccuracy::new(1e-10).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        let b = on_nets(&b);
        for (what, n) in ways {
            // the rounds that run along the way moved
            let along = if what == "lid" {
                posts.len() as f64 * K * big * big
            } else {
                K * r * r
            };
            let f = side(&b, n);
            for d in [-1.0, 0.3] {
                let want = was + d * (4.0 * H * H - along);
                let got = offset_faces(&b, &[(f, mm(d))], Join::Extend, cx);
                let name = format!("{} posts {big}, rims {r}, {what} {d}", posts.len());
                match got {
                    Err(scx_offset::OffsetError::Unsupported(
                        scx_offset::OffsetUnsupported::Blend {
                            why: scx_offset::BlendWhy::Chain,
                            ..
                        },
                    )) => refused += 1,
                    got => {
                        holds(told(got, |d| d.body), want, cx)
                            .unwrap_or_else(|e| panic!("{name}: {e}"));
                        right += 1;
                    }
                }
            }
        }
    }
    assert!(
        refused <= 26 && right >= 4,
        "{refused} refused, {right} right"
    );
}

/// The same mitre with the front drafted, on planes too: refused by name both ways. The part drafted sharp
/// and rounded after, in the order it was, holds 7831.215701 and 8109.083109 at 2 degrees in and out; one
/// blend of the three rounds gives 0.31 and 0.34 less.
#[test]
fn a_front_drafted_under_rims_mitred_over_an_upright_is_refused() {
    let doc = Document::default();
    let foot = Frame::new(Point3::new(0.0, 0.0, -H), Vec3::Z, Vec3::X);
    let foot = Plane::new(foot.unwrap());
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let settings = Settings::new().with_proofs(proofs);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let at = Frame::new(Point3::new(-H, -H, -H), Vec3::Z, Vec3::X).unwrap();
        let mut b = scx_make::block(&at, [mm(2.0 * H); 3], cx).unwrap().body;
        let up = edge(&b, |p| (p.x + H).abs() + (p.y + H).abs());
        for (edges, r) in [(vec![up], 2.0), (Vec::new(), 1.25)] {
            let edges = if edges.is_empty() {
                vec![
                    edge(&b, |p| (p.y + H).abs() + (p.z - H).abs()),
                    edge(&b, |p| (p.x + H).abs() + (p.z - H).abs()),
                ]
            } else {
                edges
            };
            let ask = BlendAsk {
                edges,
                size: Size::Radius(mm(r)),
                section: Section::Circle,
            };
            b = scx_blend::blend(&b, &[ask], cx).unwrap().done.body;
            b = b.compact().0;
        }
        let front = side(&b, Vec3::new(0.0, -1.0, 0.0));
        for degrees in [2.0_f64, -2.0] {
            let got = draft_faces(
                &b,
                &[front],
                &foot,
                foot.frame().z(),
                scx_local::DraftAngle::FromPull(degrees.to_radians()),
                cx,
            );
            assert!(
                matches!(
                    got,
                    Err(scx_offset::OffsetError::Unsupported(
                        scx_offset::OffsetUnsupported::Blend {
                            why: scx_offset::BlendWhy::Chain,
                            ..
                        }
                    ))
                ),
                "{proofs:?} {degrees}: {:?}",
                got.map(|d| d.body.faces().count())
            );
        }
    }
}
