// Written for solidcorex. Apache-2.0.
//! A full disc swept round a stadium whose ends are tighter than the disc (row PF3573): end
//! radius 2, disc radius 3. Each end's wall is a spindle revolution whose generator crosses
//! the bend's axis, tangent to the stretch's cylinder along the rim half-circle they share;
//! the cylinder's seam line touches the wall at its end. The pin builds it (`swept_run`'s
//! unions); scx refused the first union at those two contacts (`Nurbs { EdgeSurface }`).
//!
//! Judged by the full check and the volume: a stretch and one end by Pappus (the end's disc
//! part past the axis turns inside the stretch's cylinder), the whole stadium against the
//! sweep harness's truth, from each of its ten starts.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings, sampled_warnings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_make::{MakeError, Path, PathFrame, Piece, Shape, sweep};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};

/// The disc's radius.
const R: f64 = 3.0;
/// The ends' radius: under `R`, so each end's disc crosses its axis.
const D: f64 = 2.0;
/// The stretches' length.
const L: f64 = 10.0;
/// The stadium's volume in closed form, `(2A - lens) L + 2 pi (A D - M)`: the two stretches'
/// cylinder union and two Pappus ends, each end's disc part past its axis turning inside the
/// cylinder (edge-review-1; the pin builds 866.7507849000611, the sweep harness's numeric
/// integral is 866.750774).
const STADIUM: f64 = 866.750_784_900_061;

fn p3(x: f64, z: f64) -> Point3 {
    Point3::new(x, 0.0, z)
}

fn line(a: [f64; 2], b: [f64; 2]) -> Piece {
    Piece::Line {
        from: p3(a[0], a[1]),
        to: p3(b[0], b[1]),
    }
}

/// An arc about the y axis through `c`, from `a`, by `angle` (signed about +y).
fn arc(c: [f64; 2], a: [f64; 2], angle: f64) -> Piece {
    Piece::Arc {
        centre: p3(c[0], c[1]),
        axis: Vec3::new(0.0, angle.signum(), 0.0).normalized().unwrap(),
        start: p3(a[0], a[1]),
        angle: angle.abs(),
    }
}

/// The stadium: the lower stretch, the right end, the upper stretch, the left end.
fn stadium() -> Vec<Piece> {
    vec![
        line([0.0, -D], [L, -D]),
        arc([L, 0.0], [L, -D], -PI),
        line([L, D], [0.0, D]),
        arc([0.0, 0.0], [0.0, D], -PI),
    ]
}

/// `p`'s two ends (an arc's turned about its y axis by the right-hand rule).
fn ends(p: &Piece) -> (Point3, Point3) {
    match *p {
        Piece::Line { from, to } => (from, to),
        Piece::Arc {
            centre,
            axis,
            start,
            angle,
        } => {
            let phi = angle * axis.as_vec().y;
            let (s, c) = (fmath::sin(phi), fmath::cos(phi));
            let w = start - centre;
            let end = centre + Vec3::new(w.x * c + w.z * s, 0.0, -w.x * s + w.z * c);
            (start, end)
        }
        Piece::Helix { .. } => panic!("no helix here"),
    }
}

/// `p` run the other way.
fn reversed(p: &Piece) -> Piece {
    match *p {
        Piece::Line { from, to } => Piece::Line { from: to, to: from },
        Piece::Arc {
            centre,
            axis,
            angle,
            ..
        } => Piece::Arc {
            centre,
            axis: -axis,
            start: ends(p).1,
            angle,
        },
        Piece::Helix { .. } => panic!("no helix here"),
    }
}

/// The stadium's ten starts: each piece first, either way, and the middle of the first
/// stretch.
fn starts() -> Vec<(String, Vec<Piece>)> {
    let fwd = stadium();
    let back: Vec<Piece> = fwd.iter().rev().map(reversed).collect();
    let mut out = Vec::new();
    for (way, round) in [("f", fwd), ("r", back)] {
        for k in 0..round.len() {
            let mut q = round.clone();
            q.rotate_left(k);
            out.push((format!("{way}{k}"), q));
        }
        // from the middle of the first stretch
        let mut q = round.clone();
        let k = q
            .iter()
            .position(|p| matches!(p, Piece::Line { .. }))
            .unwrap();
        q.rotate_left(k);
        let (a, b) = ends(&q[0]);
        let m = a.lerp(b, 0.5);
        q[0] = Piece::Line { from: m, to: b };
        q.push(Piece::Line { from: a, to: m });
        out.push((format!("{way}mid"), q));
    }
    out
}

fn full_disc(doc: Document, r: f64) -> Region {
    let (a, b) = (Point2::new(0.0, -r), Point2::new(0.0, r));
    let o = Point2::new(0.0, 0.0);
    Region::new(
        vec![
            Segment::arc(o, a, b, Sense::Forward),
            Segment::arc(o, b, a, Sense::Forward),
        ],
        vec![],
        doc.resolution(),
    )
    .unwrap()
}

/// The plain sweep of the full disc along `pieces`, square to the path at its start.
fn swept(pieces: &[Piece], doc: Document) -> Brep {
    swept_disc(pieces, doc, R)
}

/// [`swept`] with a disc of radius `r`.
fn swept_disc(pieces: &[Piece], doc: Document, r: f64) -> Brep {
    swept_under(pieces, doc, r, Proofs::Prove)
}

/// [`swept_disc`] under `proofs`.
fn swept_under(pieces: &[Piece], doc: Document, r: f64, proofs: Proofs) -> Brep {
    swept_region(&full_disc(doc, r), pieces, doc, proofs).unwrap_or_else(|e| panic!("{e:?}"))
}

/// The plain sweep of `region` along `pieces`, square to the path at its start.
fn swept_region(
    region: &Region,
    pieces: &[Piece],
    doc: Document,
    proofs: Proofs,
) -> Result<Brep, MakeError> {
    let t = pieces[0].tangents().unwrap().0.as_vec();
    let start = ends(&pieces[0]).0;
    let frame = Frame::new(start, t, Vec3::new(0.0, 1.0, 0.0).cross(t)).unwrap();
    let path = Path::new(pieces, doc.resolution()).unwrap();
    let (settings, mut scratch, stop) = (
        Settings::new().with_proofs(proofs),
        Scratch::new(),
        Stop::new(),
    );
    sweep(
        region,
        &frame,
        &path,
        &PathFrame::Shaped(Shape::PLAIN),
        &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace),
    )
    .map(|made| made.body)
}

/// Checked clean as one solid; its volume.
fn clean_volume(b: &Brep, doc: Document) -> f64 {
    let found = scx_check::check(b, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
    assert!(found.list.is_empty(), "{found:?}");
    assert!(found.undecided.is_empty(), "{:?}", found.undecided);
    assert_eq!(found.class, Class::Solid);
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap());
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

/// A stretch and the end after it: the stretch's cylinder, and Pappus over the disc's part
/// on the far side of the end's axis (its part across the axis turns into the cylinder):
/// `pi r^2 L + pi (A D - M)`, `M` the first moment about the axis of the segment past it.
fn stretch_and_end(r: f64) -> f64 {
    let a = PI * r * r;
    let h = (r * r - D * D).sqrt();
    let segment = r * r * fmath::acos(D / r) - D * h;
    let m = D * segment - 2.0 / 3.0 * h * h * h;
    a * L + PI * (a * D - m)
}

#[test]
fn a_spindle_end_unites_with_its_stretch_tangent_along_the_rim() {
    // The Boolean alone: the end's spindle wall against the stretch's cylinder, tangent along
    // the rim half-circle (a circle edge on a revolution in a plane through its axis) and
    // touched at the rim's end by the cylinder's seam line.
    let doc = Document::default();
    let st = stadium();
    let stretch = swept(&st[..1], doc);
    let end = swept(&st[1..2], doc);
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(&stretch, &end, BooleanOp::Union, &mut cx)
        .unwrap_or_else(|e| panic!("{e:?}"))
        .body;
    let v = clean_volume(&body, doc);
    let want = stretch_and_end(R);
    assert!((v - want).abs() <= 1e-9 * want, "volume {v} want {want}");
}

#[test]
fn a_stretch_and_its_spindle_end_sweep_as_one() {
    let doc = Document::default();
    let v = clean_volume(&swept(&stadium()[..2], doc), doc);
    let want = stretch_and_end(R);
    assert!((v - want).abs() <= 1e-9 * want, "volume {v} want {want}");
}

#[test]
fn a_full_disc_round_a_tight_stadium_sweeps_from_every_start() {
    let doc = Document::default();
    for (name, pieces) in starts() {
        let v = clean_volume(&swept(&pieces, doc), doc);
        assert!(
            (v - STADIUM).abs() <= 1e-9 * STADIUM,
            "{name}: volume {v} want {STADIUM}"
        );
    }
}

/// The stadium's volume with a disc of radius `r` (over `D`, under `2 D`), as [`STADIUM`]:
/// the two stretches' cylinders less their lens, and two Pappus ends, each end's disc part
/// past its axis turning inside the cylinder.
fn stadium_volume(r: f64) -> f64 {
    let a = PI * r * r;
    let lens = 2.0 * r * r * fmath::acos(D / r) - D * (4.0 * r * r - 4.0 * D * D).sqrt();
    let h = (r * r - D * D).sqrt();
    let segment = r * r * fmath::acos(D / r) - D * h;
    let m = D * segment - 2.0 / 3.0 * h * h * h;
    (2.0 * a - lens) * L + 2.0 * PI * (a * D - m)
}

#[test]
fn a_smaller_full_disc_round_a_tight_stadium_sweeps_from_each_pieces_end() {
    // PF3638: a disc of radius 2.5. The second union (the stretch and its end against the
    // next stretch) left pairs of pieces of the next stretch's cylinder against the end's
    // spindle wall undecided (`SsiPair { Cylinder, Procedural, Unresolved }`). The pin searches
    // such pairs from their middles (`find_interior_curves_from_node_pairs`) and finds nothing
    // there; so does the general intersector's sampled arm now (`Owed::InteriorStart`). From
    // the middle of a stretch the pair is the next stretch's cylinder against a half of the
    // end's spindle wall whose meridian lies along the cylinder's end rim, tangent there: the
    // search landed on that tangency and its march stalled. The pin passes over the pairs
    // near its boundary curves before its local solve (`is_near_curve`), and so does the
    // sampled arm now, with the rims found even where a side is undecided. From every start
    // it builds Full clean at the closed form, the pin's 620.2973730119826.
    let (doc, r) = (Document::default(), 2.5);
    let want = stadium_volume(r);
    assert!(
        (want - 620.297_373_011_982_6).abs() <= 1e-9 * want,
        "{want}"
    );
    for (name, pieces) in starts() {
        let v = clean_volume(&swept_disc(&pieces, doc, r), doc);
        assert!(
            (v - want).abs() <= 1e-9 * want,
            "{name}: volume {v} want {want}"
        );
    }
}

/// Row PF3663: under `Proofs::Sample` the last union's spindle wall, tangent to the next
/// stretch's cylinder along that face's rim at `v = 0`, is traced as the pin traces it, a foot
/// within the pin's margin past the rim read as on the face (`Owed::TraceMargin`), and the rim
/// is one curve where the certified reading gave thousands of pieces. Both discs build Full
/// clean at the closed form, the pin's volumes, and the body is marked sampled.
#[test]
fn a_full_disc_round_a_tight_stadium_sweeps_under_sample() {
    let doc = Document::default();
    for (r, want) in [(R, STADIUM), (2.5, stadium_volume(2.5))] {
        let body = swept_under(&stadium(), doc, r, Proofs::Sample);
        let v = clean_volume(&body, doc);
        assert!(
            (v - want).abs() <= 1e-9 * want,
            "r {r}: volume {v} want {want}"
        );
        assert!(
            !sampled_warnings(&body).is_empty(),
            "r {r}: not marked sampled"
        );
    }
}

/// The disc's circle drawn whole, so that each piece's wall is one face with a seam (row PF4788): the seam in
/// the path's plane, on the side of the ends' axes or away from them, or square to it. The same bodies as
/// from two half circles, whose walls end where a seam lies here.
#[test]
fn a_disc_of_one_whole_circle_sweeps_as_one_of_two_halves() {
    let (doc, r) = (Document::default(), 2.5);
    let st = stadium();
    let mut wrong = Vec::new();
    for seam in [[1.0, 0.0], [-1.0, 0.0], [0.0, 1.0], [0.0, -1.0]] {
        let circle = Segment::Circle {
            centre: Point2::new(0.0, 0.0),
            radius: r,
            seam: Vec2::new(seam[0], seam[1]).normalized().unwrap(),
            sense: Sense::Forward,
        };
        let region = Region::new(vec![circle], vec![], doc.resolution()).unwrap();
        for (pieces, want) in [(&st[..2], stretch_and_end(r)), (&st[..], stadium_volume(r))] {
            let body = match swept_region(&region, pieces, doc, Proofs::Prove) {
                Ok(body) => body,
                Err(e) => {
                    wrong.push(format!("{seam:?} {} pieces: {e:?}", pieces.len()));
                    continue;
                }
            };
            let v = clean_volume(&body, doc);
            if (v - want).abs() > 1e-9 * want {
                wrong.push(format!(
                    "{seam:?} {} pieces: volume {v} want {want}",
                    pieces.len()
                ));
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}
