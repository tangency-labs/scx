// Written for solidcorex. Apache-2.0.
//! Two prisms of one elliptic wall, parted at different edges, cut from each other (PF8353).
//!
//! The section is the last bead of a groove weld: a groove 12 deep, its sides 30 degrees off
//! the vertical, 2 wide at the root, so `1 + 12 tan 30` to either side at the plate's top. Its
//! layers are equally deep and the beads of a layer equally wide, every bead on an ellipse
//! about the middle of its cell with the half axes `sqrt(2)` times the cell's. With the other
//! beads cut from the weld, what is left is the last bead's section, its elliptic wall parted
//! at the cell's corner; the bead's own wall is parted elsewhere. So a face of one lies on two
//! of the other's, as nets whose spans differ, one wall to rounding: a bound proved for one
//! pair of pieces and not for the next was read as a film, and the cut refused.
//!
//! - The rest less the bead, and the bead (kept under the plate) less the rest: nothing.
//! - The whole bead less the rest: the cap standing proud of the plate, a segment of the ellipse.
//! - A film that is there is still one: refused where it is not proved under the resolution, and
//!   removed and recorded where it is, though the walls touch at the edges asked.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// The operands' geometry and the closed forms the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use scx_boolean::{BooleanError, BooleanOp, BooleanRefusal, NoItems, boolean};
use scx_brep::op::{Cx, Done, NoTrace, PlainCx, Proofs, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_make::{Span, extrude};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, RegionOp, Segment};

const LONG: f64 = 40.0;
/// The groove's half width at the plate's top.
fn top() -> f64 {
    1.0 + 12.0 * lean()
}
fn lean() -> f64 {
    (std::f64::consts::PI / 6.0).tan()
}

/// A layer's last bead: its cell's half width `w` and half depth `d`.
#[derive(Clone, Copy)]
struct Bead {
    w: f64,
    d: f64,
    /// How far the wall is grown off the ellipse, both half axes alike.
    more: f64,
}

impl Bead {
    /// The last of three in the top one of three layers.
    fn last() -> Self {
        Self {
            w: top() / 3.0,
            d: 2.0,
            more: 0.0,
        }
    }
    fn centre(self) -> Point2 {
        Point2::new(top() - self.w, -self.d)
    }
    fn axes(self) -> [f64; 2] {
        let r = std::f64::consts::SQRT_2;
        [r * self.w + self.more, r * self.d + self.more]
    }
    /// The ellipse's point at `degrees`.
    fn at(self, degrees: f64) -> Point2 {
        let (s, c) = degrees.to_radians().sin_cos();
        let (o, [a, b]) = (self.centre(), self.axes());
        Point2::new(o.x + a * c, o.y + b * s)
    }
    /// The parameter, in degrees in `(0, 360)`, of the lower point where the groove's side
    /// `x = top + y tan 30` meets the ellipse.
    fn side(self) -> f64 {
        let (o, [a, b]) = (self.centre(), self.axes());
        // a cos t - lean b sin t = top + lean o.y - o.x
        let (p, q, k) = (a, -lean() * b, top() + lean() * o.y - o.x);
        let (phase, r) = (q.atan2(p), p.hypot(q));
        (phase - (k / r).acos()).to_degrees() + 360.0
    }
    /// The parameters where the wall meets the plate's top.
    fn tops(self) -> [f64; 2] {
        let t = (-self.centre().y / self.axes()[1]).asin().to_degrees();
        [t, 180.0 - t]
    }
    /// The area of the section under the plate, between the wall and the groove's side.
    fn section(self) -> f64 {
        let (t0, t1) = (self.tops()[1], self.side());
        let (p, q) = (
            self.at(t0) - Point2::new(top(), 0.0),
            self.at(t1) - Point2::new(top(), 0.0),
        );
        0.5 * (p.x * q.y - p.y * q.x) + 0.5 * self.segment(t0, t1)
    }
    /// Twice the area between the ellipse's arc from `t0` to `t1` degrees and its chord.
    fn segment(self, t0: f64, t1: f64) -> f64 {
        let turn = (t1 - t0).to_radians();
        let [a, b] = self.axes();
        a * b * (turn - turn.sin())
    }
}

/// The prism over the elliptic wall through the parameters `wall` (each stretch a face), closed
/// by the groove's side up to the plate's top, and along it where the wall ends there.
fn prism(b: Bead, wall: &[f64], frame: &Frame, doc: Document) -> Brep {
    let major = Vec2::new(b.axes()[0], 0.0);
    let corner = Point2::new(top(), 0.0);
    let mut segs: Vec<Segment> = wall
        .iter()
        .zip(wall.iter().skip(1))
        .map(|(&t0, &t1)| Segment::Ellipse {
            centre: b.centre(),
            major,
            ratio: b.axes()[1] / b.axes()[0],
            start: b.at(t0),
            end: b.at(t1),
            sense: Sense::Forward,
        })
        .collect();
    let (first, last) = (b.at(*wall.first().unwrap()), b.at(*wall.last().unwrap()));
    segs.push(Segment::line(last, corner));
    if (first - corner).length() > 1e-9 {
        segs.push(Segment::line(corner, first));
    } else if let Some(Segment::Ellipse { start, .. }) = segs.first_mut() {
        *start = corner;
    }
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    extruded(&region, frame, LONG, doc)
}

fn extruded(region: &Region, frame: &Frame, long: f64, doc: Document) -> Brep {
    let span = Span::new(Length::ZERO, Length::from_mm(long));
    let mut px = PlainCx::new();
    extrude(region, frame, span, &mut px.cx(&doc)).unwrap().body
}

/// How many warnings name a feature removed.
fn named(d: &Done<NoItems>) -> usize {
    let removed = |k: &WarningKind| matches!(k, WarningKind::FeatureRemoved { .. });
    (d.report.warnings.iter())
        .filter(|w| removed(&w.kind))
        .count()
}

/// Whether the body owes the proof that no film went unrecorded between two nets.
fn film_owed(d: &Done<NoItems>) -> bool {
    let owed = Owed::FilmReadApart;
    d.body.noted().contains(&Basis::Sampled { owed })
}

fn cut(a: &Brep, b: &Brep, proofs: Proofs) -> Result<Done<NoItems>, BooleanError> {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = boolean(a, b, BooleanOp::Subtract, &mut cx)?;
    if done.body.faces().next().is_some() {
        let found = scx_check::check(&done.body, &mut cx, Scope::Full).unwrap();
        assert!(found.is_clean(), "{proofs:?}: {found:?}");
    }
    Ok(done)
}

fn volume(b: &Brep) -> f64 {
    let acc = scx_mass::RelAccuracy::new(1e-12).unwrap();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    scx_mass::volume(b, acc, &mut Scratch::new(), &mut budget, &stop)
        .unwrap()
        .value
}

/// Where the prisms stand: as drawn, and moved and turned.
fn places() -> [Frame; 2] {
    let turned = Frame::new(
        Point3::new(31.0, -17.0, 8.0),
        Vec3::new(0.36, 0.48, 0.8),
        Vec3::new(0.8, -0.6, 0.0),
    );
    [Frame::WORLD, turned.unwrap()]
}

/// `f` on the rest, the bead kept under the plate and the whole bead: as made, and turned and
/// moved as NURBS twins, in both modes.
fn each(b: Bead, f: impl Fn(&str, [&Brep; 3], Proofs)) {
    let doc = Document::default();
    let ([t0, t1], side) = (b.tops(), b.side());
    // The cell's lower corner, where the bead before it ended: 225 degrees by the half axes.
    let rest = [t1, 225.0, side];
    // The beads' own parting, anywhere else on the wall.
    let kept = [t1, 201.4, side];
    let whole = [t0, 119.0, 201.4, side];
    for (i, frame) in places().iter().enumerate() {
        let mut made = [&rest[..], &kept, &whole].map(|w| prism(b, w, frame, doc));
        // The turned ones as nets on every face.
        if i == 1 {
            made = made.map(|p| scx_bodyq::nurbs_twin(&p, &[]).unwrap().body);
        }
        let [r, k, w] = &made;
        for proofs in [Proofs::Prove, Proofs::Sample] {
            f(&format!("place {i}, {proofs:?}"), [r, k, w], proofs);
        }
    }
}

/// The rest and the bead kept under the plate are one solid: either less the other is nothing,
/// and nothing is named removed; that no film was there is read at points, and owed.
#[test]
fn one_wall_parted_elsewhere_leaves_nothing() {
    each(Bead::last(), |tag, [rest, kept, _], proofs| {
        for (a, b) in [(rest, kept), (kept, rest)] {
            let d = cut(a, b, proofs).unwrap_or_else(|e| panic!("{tag}: {e:?}"));
            assert_eq!(d.body.faces().count(), 0, "{tag}");
            assert!(d.body.regions().all(|r| !r.is_solid()), "{tag}");
            assert_eq!(named(&d), 0, "{tag}");
            assert!(film_owed(&d), "{tag}: contact read at points, not said");
        }
    });
}

/// The whole bead less the rest leaves the cap over the plate: the ellipse's segment over the
/// cell's top edge. The rest less the whole bead leaves nothing.
#[test]
fn the_cap_over_the_plate_is_left() {
    let b = Bead::last();
    let [t0, t1] = b.tops();
    let cap = 0.5 * b.segment(t0, t1) * LONG;
    each(b, |tag, [rest, _, whole], proofs| {
        let d = cut(whole, rest, proofs).unwrap_or_else(|e| panic!("{tag}: {e:?}"));
        let v = volume(&d.body);
        assert!((v - cap).abs() < 1e-9 * cap, "{tag}: {v} for {cap}");
        assert_eq!(
            d.body.regions().filter(|r| r.is_solid()).count(),
            1,
            "{tag}"
        );
        let d = cut(rest, whole, proofs).unwrap_or_else(|e| panic!("{tag}: {e:?}"));
        assert_eq!(d.body.faces().count(), 0, "{tag}");
    });
}

/// A wall grown off the ellipse leaves a film. `3e-6` thick, under the resolution but not proved
/// so along the whole wall, it is refused, not passed over as contact; `1e-3` thick, it is a
/// solid of its own.
#[test]
fn a_film_that_is_there_is_not_passed_over() {
    let doc = Document::default();
    let b = Bead::last();
    let rest = prism(b, &[b.tops()[1], 225.0, b.side()], &Frame::WORLD, doc);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let less = |more: f64| {
            let g = Bead { more, ..b };
            let grown = prism(g, &[g.tops()[1], 201.4, g.side()], &Frame::WORLD, doc);
            (
                cut(&grown, &rest, proofs),
                (g.section() - b.section()) * LONG,
            )
        };
        let (film, _) = less(3e-6);
        assert!(
            matches!(
                film,
                Err(BooleanError::Refused(
                    BooleanRefusal::ThinnerThanResolution { .. }
                ))
            ),
            "{proofs:?}: {film:?}"
        );
        let (skin, exact) = less(1e-3);
        let v = volume(&skin.unwrap().body);
        assert!(
            (v - exact).abs() < 1e-7 * exact,
            "{proofs:?}: {v} for {exact}"
        );
    }
}

/// The groove filled by `layers` layers, the lowest of one bead and each of one more, and the
/// beads laid in it: each an ellipse about its cell, kept to the groove, less every bead laid
/// after it, all in the section.
fn filled(layers: u32, doc: Document) -> (Brep, Vec<Brep>) {
    let deep = 12.0 / f64::from(layers);
    let at = |x: f64, y: f64| Point2::new(x, y);
    let ring = [
        at(-top(), 0.0),
        at(-1.0, -12.0),
        at(1.0, -12.0),
        at(top(), 0.0),
    ];
    let segs = ring
        .iter()
        .zip(ring.iter().cycle().skip(1))
        .map(|(&p, &q)| Segment::line(p, q));
    let groove = Region::new(segs.collect(), vec![], doc.resolution()).unwrap();
    let mut whole = Vec::new();
    for layer in 1..=layers {
        let over = -deep * f64::from(layers - layer);
        let half = 1.0 + (12.0 + over) * lean();
        let w = half / f64::from(layer);
        for k in 0..layer {
            let o = at(-half + w * f64::from(2 * k + 1), over - 0.5 * deep);
            let [a, b] = [w, 0.5 * deep].map(|x| x * std::f64::consts::SQRT_2);
            let ends = [at(o.x + a, o.y), at(o.x - a, o.y)];
            let arc = |start, end| Segment::Ellipse {
                centre: o,
                major: Vec2::new(a, 0.0),
                ratio: b / a,
                start,
                end,
                sense: Sense::Forward,
            };
            let arcs = vec![arc(ends[0], ends[1]), arc(ends[1], ends[0])];
            whole.push(Region::new(arcs, vec![], doc.resolution()).unwrap());
        }
    }
    let one = |a: &Region, b: &[&Region], op| {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let res = doc.resolution();
        let mut left = scx_planar::boolean(&[a], b, op, res, &mut budget, &stop).unwrap();
        assert_eq!(left.len(), 1);
        left.remove(0).region
    };
    let solid = |r: &Region| extruded(r, &Frame::WORLD, LONG, doc);
    let beads = whole.iter().enumerate().map(|(i, bead)| {
        let mut own = one(bead, &[&groove], RegionOp::Intersect);
        for later in whole.iter().skip(i + 1) {
            own = one(&own, &[later], RegionOp::Subtract);
        }
        solid(&own)
    });
    let (weld, beads) = (solid(&groove), beads.collect());
    (weld, beads)
}

/// The beads of `layers` layers cut from the weld one by one, in the order laid and from the
/// last to the first, leave nothing.
fn cut_one_by_one(layers: u32) {
    let doc = Document::default();
    let (weld, laid) = filled(layers, doc);
    let mut back = laid.clone();
    back.reverse();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for (way, beads) in [("as laid", &laid), ("last first", &back)] {
            let mut left = weld.clone();
            for (i, bead) in beads.iter().enumerate() {
                let tag = format!("{proofs:?}, {way}, cut {}", i + 1);
                let d = cut(&left, bead, proofs).unwrap_or_else(|e| panic!("{tag}: {e:?}"));
                assert_eq!(d.body.faces().count() == 0, i + 1 == beads.len(), "{tag}");
                left = d.body;
            }
        }
    }
}

#[test]
fn the_beads_of_two_layers_cut_one_by_one_leave_nothing() {
    cut_one_by_one(2);
}

#[test]
fn the_beads_of_three_layers_cut_one_by_one_leave_nothing() {
    cut_one_by_one(3);
}

/// Two arched blocks that share their arch's two rims and its middle line, one arch parted
/// there: the other's inner control heights move by `up` and `down`, so the arches part by up
/// to 5e-6 between the lines they share. Each block less the other leaves nothing, and what was
/// between the arches is named and recorded: a film, though the edge inside it lies in contact.
#[test]
fn walls_that_touch_at_an_edge_and_open_beside_it_are_a_film() {
    let doc = Document::default();
    let at = |x: f64, y: f64| Point2::new(x, y);
    let block = |arch: &[[f64; 4]]| {
        let step = 10.0 / f64::from(u32::try_from(arch.len()).unwrap());
        let mut segs = vec![
            Segment::line(at(0.0, 5.0), at(0.0, 0.0)),
            Segment::line(at(0.0, 0.0), at(10.0, 0.0)),
            Segment::line(at(10.0, 0.0), at(10.0, 5.0)),
        ];
        let mut right = 10.0;
        for y in arch {
            let x = |k: f64| right - step * k / 3.0;
            segs.push(Segment::Cubic {
                start: at(right, y[0]),
                c1: at(x(1.0), y[1]),
                c2: at(x(2.0), y[2]),
                end: at(right - step, y[3]),
            });
            right -= step;
        }
        let region = Region::new(segs, vec![], doc.resolution()).unwrap();
        extruded(&region, &Frame::WORLD, 4.0, doc)
    };
    // The arch of heights 5, 6, 6, 5 and its two halves (de Casteljau).
    let parted = block(&[[5.0, 5.5, 5.75, 5.75], [5.75, 5.75, 5.5, 5.0]]);
    // The heights part by `3 t (1 - t) (1 - 2 t) e`, at most `e / (2 sqrt 3)`: 4.9e-6.
    let e = 1.7e-5;
    let moved = block(&[[5.0, 6.0 + e, 6.0 - e, 5.0]]);
    // Over half the width, `10 e 3 / 32`, by 4 long.
    let between = 3.75 * e;
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for (tag, a, b) in [("parted", &parted, &moved), ("moved", &moved, &parted)] {
            let d = cut(a, b, proofs).unwrap_or_else(|x| panic!("{tag} {proofs:?}: {x:?}"));
            assert_eq!(d.body.faces().count(), 0, "{tag} {proofs:?}");
            assert!(named(&d) > 0, "{tag} {proofs:?}: nothing named");
            let bound: f64 = d.body.removed().iter().map(|r| r.bound).sum();
            assert!(bound >= between, "{tag} {proofs:?}: {bound} for {between}");
            // The arches change sides at the middle line: one half's film goes and is recorded; on
            // the other nothing goes where it is read, and that is owed.
            assert_eq!(d.body.removed().len(), 1, "{tag} {proofs:?}");
            assert!(film_owed(&d), "{tag} {proofs:?}");
        }
    }
}
