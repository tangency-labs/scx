// Written for solidcorex. Apache-2.0.
//! The skinned sweep (PF1044): a profile carried along a smooth open path by guide rails, or
//! along a path with a helix piece, its walls the loft through the profile placed at the
//! stations, as the pin's controlled sweep builds every law sweep
//! (`solidcore_ops::sweep::controlled::sweep_controlled`: the kernel's `sweep::stations`, the
//! profile's affine image at each, `create_skin_primitive_with_sources`).
//!
//! - **The stations** are [`super::fractions`]' (SolidCraft's convention), each placed by
//!   [`super::placements`]: the laws or the rails, the path's frames in closed form (a
//!   helix's too). The section is the profile's image under the placement, a similarity for
//!   shape laws and [`RailFit::Scale`](super::RailFit::Scale), an affine map for
//!   [`RailFit::Stretch`](super::RailFit::Stretch), and for a leaning profile that a rail sizes
//!   either way, only its part square to the path growing (PF7963) (each profile circle then held as
//!   two halves from its seam, [`halves`], as a segment holds no whole ellipse; the halves are
//!   one curve of every section, so they make one closed wall with its seam at the circle's,
//!   as the pin skins the full arc as one curve, PF7366).
//! - **The walls** of each loop are [`loft`](crate::loft::loft)'s skin through its sections,
//!   whose certificate bounds the skin's distance from each section; a hole's tube is cut from
//!   the outer one's by one Boolean each. Nothing bounds the skin's distance from the law
//!   surface between the stations, as in the pin: the faces are
//!   [`Basis::Sampled`](scx_num::cert::Basis::Sampled) owing
//!   [`Owed::PathSkin`](scx_num::cert::Owed::PathSkin), as `scx_paths::sweep_point_path`'s
//!   skin is.
//! - **A chain** (`sweep_open` by rails, KC-18 item 4) is one sheet lofted through its
//!   sections ([`loft_sheet`], cubic across them), no caps; each segment's wall the sheet's
//!   faces whose column covers it. A whole circle carried by a similarity
//!   ([`RailFit::Scale`](super::RailFit::Scale)) goes in as the circle over a turn, one wall
//!   with a seam, as the pin skins the full arc as one curve (PF2674).
//! - **Why not the procedural walls** (module `along`): a helix's net does not certify in
//!   reasonable time (CO31), and rails have no closed-form motion (each station's rail
//!   crossing is a root).
//!
//! Profile segments: lines, arcs and circles (their images circles or ellipse arcs),
//! ellipse arcs (ellipse arcs), and cubic, conic and higher Beziers (the Beziers of their
//! controls' images, weights kept), as the pin takes any profile curve's affine image.

use std::sync::Arc;

use scx_boolean::{BooleanOp, NoItems, boolean_with};
use scx_brep::op::{Cx, Done, MergeFaces};
use scx_brep::{Brep, Entity, FaceId, Operand, Origin};
use scx_curve::{Circle, Curve, CurveError, Ellipse};
use scx_num::cert::{Basis, Owed};
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::{Length, Resolution};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::NurbsCurve;
use scx_planar::{
    PlanarError, Polycurve, Region, Segment, one_wall_across, one_wall_over_cut, surely_one_curve,
};

use super::walls::Profile;
use super::{Placement, SweepFaces};
use crate::Made;
use crate::PatchSide;
use crate::error::{Defect, MakeError, Unsupported, of_boolean};
use crate::extrude::{
    free_form_degree, given, joins_in_loop, loops_of, one_curve_kinds, piece_nurbs, runs_of,
};
use crate::loft::{Leave, Loft, LoftRules, Section, loft, loft_sheet};
use crate::revolve::Wall;

/// Why a loop was not carried onto a section ([`mapped`]).
#[derive(Debug, Clone, PartialEq)]
pub enum MapFault {
    /// Segment `i` is of a kind with no image here, or its image is not a segment.
    Segment(usize),
    /// A circle's frame or the section's is degenerate.
    Frame,
    /// A circle or its image was not made.
    Curve(CurveError),
}

/// A frame on the section a placement puts the profile's plane on (origin `origin`, the
/// images `x`, `y` of the plane's axes), its x the image of the profile's, and the map of the
/// profile's plane into that frame's own (`z` kept): a scaling for a square section, an
/// affine map for a stretched one. `None` where `x` and `y` do not span a plane.
#[must_use]
pub fn section_frame(origin: Point3, x: Vec3, y: Vec3) -> Option<(Frame, Affine)> {
    let f = Frame::new(origin, x.cross(y), x)?;
    let (fx, fy) = (f.x().as_vec(), f.y().as_vec());
    let map = Affine::from_axes(
        Vec3::new(x.length(), 0.0, 0.0),
        Vec3::new(y.dot(fx), y.dot(fy), 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Point3::new(0.0, 0.0, 0.0),
    );
    Some((f, map))
}

/// `segments` carried by `map`, an affine map of their plane (`z` kept): an arc's image is
/// the circle's or ellipse's `Circle::transformed` gives; a whole circle's must be a circle
/// (one stretched is cut in halves first, [`halves`]).
///
/// # Errors
///
/// [`MapFault`]: a segment of another kind, a whole circle's image not a circle, or a
/// degenerate circle.
pub fn mapped(segments: &[Segment], map: &Affine) -> Result<Vec<Segment>, MapFault> {
    let flat = |q: Point2| Point3::new(q.x, q.y, 0.0);
    let p = |q: Point2| {
        let r = map.apply(flat(q));
        Point2::new(r.x, r.y)
    };
    // the image of the circle about `centre` through `from`, run in `sense`
    let image = |centre: Point2, from: Point2, sense: Sense| -> Result<Curve, MapFault> {
        let frame = Frame::new(
            flat(centre),
            Vec3::new(0.0, 0.0, 1.0),
            flat(from) - flat(centre),
        )
        .ok_or(MapFault::Frame)?;
        let radius = Length::from_mm(centre.distance(from));
        let circle = Circle::new(frame, radius, sense).map_err(MapFault::Curve)?;
        Ok(circle.transformed(map).map_err(MapFault::Curve)?.0)
    };
    // the image runs in its sense about its own frame's normal, which a mirror turns to face
    // down: seen from above, the way a segment's sense is read, it runs the other way
    let from_above = |f: &Frame, sense: Sense| {
        if f.z().as_vec().z < 0.0 {
            sense.reversed()
        } else {
            sense
        }
    };
    let arc = |i: usize, curve: &Curve, start: Point2, end: Point2| -> Result<Segment, MapFault> {
        let centre = |f: &Frame| Point2::new(f.origin().x, f.origin().y);
        match curve {
            Curve::Circle(c) => Ok(Segment::Arc {
                centre: centre(c.frame()),
                start,
                end,
                sense: from_above(c.frame(), c.sense()),
            }),
            Curve::Ellipse(e) => {
                let x = e.frame().x().as_vec() * e.semi_x().mm();
                Ok(Segment::Ellipse {
                    centre: centre(e.frame()),
                    major: Vec2::new(x.x, x.y),
                    ratio: e.semi_y().mm() / e.semi_x().mm(),
                    start,
                    end,
                    sense: from_above(e.frame(), e.sense()),
                })
            }
            _ => Err(MapFault::Segment(i)),
        }
    };
    let mut out = Vec::with_capacity(segments.len());
    for (i, s) in segments.iter().enumerate() {
        match *s {
            Segment::Line { start, end } => out.push(Segment::Line {
                start: p(start),
                end: p(end),
            }),
            Segment::Arc {
                centre,
                start,
                end,
                sense,
            } => out.push(arc(i, &image(centre, start, sense)?, p(start), p(end))?),
            Segment::Circle {
                centre,
                radius: _,
                seam: _,
                sense,
            } => {
                let Curve::Circle(c) = image(centre, s.start(), sense)? else {
                    return Err(MapFault::Segment(i));
                };
                // the image's seam, where its frame's x runs from the centre
                let x = c.frame().x().as_vec();
                out.push(Segment::Circle {
                    centre: p(centre),
                    radius: c.radius().mm(),
                    seam: Vec2::new(x.x, x.y)
                        .normalized()
                        .ok_or(MapFault::Segment(i))?,
                    sense: from_above(c.frame(), c.sense()),
                });
            }
            Segment::Ellipse {
                centre,
                major,
                ratio,
                start,
                end,
                sense,
            } => {
                // the ellipse's image, its ends carried as points (the segment holds no
                // parameters): exact, as an arc's
                let frame = Frame::new(
                    flat(centre),
                    Vec3::new(0.0, 0.0, 1.0),
                    Vec3::new(major.x, major.y, 0.0),
                )
                .ok_or(MapFault::Frame)?;
                let a = major.length();
                let ellipse =
                    Ellipse::new(frame, Length::from_mm(a), Length::from_mm(a * ratio), sense)
                        .map_err(MapFault::Curve)?;
                let (im, _) = ellipse.transformed(map).map_err(MapFault::Curve)?;
                out.push(arc(i, &Curve::Ellipse(im), p(start), p(end))?);
            }
            // a polynomial or rational Bezier's image is the Bezier of its controls'
            // images, its weights kept: exact under any affine map (the pin's
            // `affine_image` of the profile's B-spline)
            Segment::Cubic { start, c1, c2, end } => {
                out.push(Segment::cubic(p(start), p(c1), p(c2), p(end)));
            }
            Segment::Conic {
                start,
                apex,
                end,
                weight,
            } => out.push(
                Segment::rational(p(start), p(apex), p(end), weight).ok_or(MapFault::Segment(i))?,
            ),
            Segment::Bezier(ref b) => {
                let controls: Vec<Point2> = b.controls().iter().map(|&q| p(q)).collect();
                out.push(Segment::bezier(&controls).ok_or(MapFault::Segment(i))?);
            }
            _ => return Err(MapFault::Segment(i)),
        }
    }
    Ok(out)
}

/// `segments` with each whole circle as its two halves from its seam, and the index in
/// `segments` each comes from.
fn split_circles(segments: &[Segment]) -> (Vec<Segment>, Vec<usize>) {
    let mut out = Vec::with_capacity(segments.len());
    let mut from = Vec::with_capacity(segments.len());
    for (i, s) in segments.iter().enumerate() {
        match *s {
            Segment::Circle {
                centre,
                radius,
                seam: dir,
                sense,
            } => {
                let seam = s.start();
                let far = scx_planar::circle_point(centre, dir, -radius, 0.0);
                out.extend([
                    Segment::arc(centre, seam, far, sense),
                    Segment::arc(centre, far, seam, sense),
                ]);
                from.extend([i, i]);
            }
            other => {
                out.push(other);
                from.push(i);
            }
        }
    }
    (out, from)
}

/// Which segments of a loop go on the curve of the one before; `None` where none does.
pub type LoopJoins = Option<Vec<bool>>;

/// Which of the pieces [`split_circles`] made of a loop's segments, `from` the segment each
/// comes from, go on the piece before: a circle's second half on its first, where the two run
/// on smoothly ([`one_wall_over_cut`]; a crease is an edge). The first half goes on nothing: the
/// wall's seam stays at the circle's. `None` where nothing was cut.
fn half_joins(pieces: &[Segment], from: &[usize]) -> LoopJoins {
    let mut joins = vec![false; pieces.len()];
    let pairs = pieces.windows(2).zip(from.windows(2));
    for (joined, pair) in joins.iter_mut().skip(1).zip(pairs) {
        *joined = matches!(pair, ([a, b], [i, j]) if i == j && one_wall_over_cut(a, b));
    }
    joins.contains(&true).then_some(joins)
}

/// `region` with each whole circle as its two halves from its seam: an affine image of it
/// (a stretch across) is then an ellipse in two arcs, which every section pairs alike. With
/// it the joins of its loops, outer then holes, by which the halves make one wall
/// ([`Section::with_joins`]).
///
/// # Errors
///
/// The region's own refusal of the cut loops ([`Region::new`]).
pub fn halves(region: &Region, res: Resolution) -> Result<(Region, Vec<LoopJoins>), PlanarError> {
    let mut joins = Vec::with_capacity(1 + region.holes().len());
    let mut split = |segments: &[Segment]| {
        let (pieces, from) = split_circles(segments);
        joins.push(half_joins(&pieces, &from));
        pieces
    };
    let outer = split(region.outer().segments());
    let holes = region.holes().iter().map(|h| split(h.segments())).collect();
    Ok((Region::new(outer, holes, res)?, joins))
}

/// [`halves`] for the chain `chain`: each whole circle as its two halves from its seam, and the
/// chain's joins.
///
/// # Errors
///
/// The chain's refusal of the split segments.
pub fn halves_chain(
    chain: &Polycurve,
    res: Resolution,
) -> Result<(Polycurve, LoopJoins), PlanarError> {
    let (pieces, from) = split_circles(chain.segments());
    let joins = half_joins(&pieces, &from);
    Ok((Polycurve::new(pieces, res)?, joins))
}

/// Whether `placed` carries `plane`'s axes to two that are not square to each other or not of
/// one length, to 8 roundings: half of what a circle's image is held to
/// (`Circle::transformed`), so a circle of a section that is not stretched stays one.
pub(super) fn stretched(plane: &Frame, placed: &Placement) -> bool {
    let (x, y) = (
        placed.apply(plane.x().as_vec()),
        placed.apply(plane.y().as_vec()),
    );
    let (xx, yy) = (x.dot(x), y.dot(y));
    let round = gamma(8) * xx.max(yy);
    (xx - yy).abs() > round || x.dot(y).abs() > round
}

/// The profile `profile`, drawn in `plane`'s `x, y` plane, placed by each of `placed` (the
/// stations in order along the path) and skinned (module docs). `stretch` holds each
/// circle as two halves, for sections that are affine images of the profile.
///
/// The walls are given as one entry for the whole path (`walls[0][loop][segment]`, each
/// running its length), a circle's one closed face with its seam at the circle's.
///
/// # Errors
///
/// [`Unsupported::Segment`] for a profile segment of a kind [`mapped`] does not carry;
/// the loft's refusals ([`MakeError::Loft`]); [`Unsupported::SkinHole`] when a hole's tube
/// is not cut from the outer one, and [`MakeError::Stopped`] when the caller stops that cut; a
/// [`Defect`] for a degenerate section or a face the cut did not keep as one.
pub(super) fn build(
    profile: Profile<'_>,
    joins: &[Vec<bool>],
    plane: &Frame,
    placed: &[Placement],
    (own, stretch): (bool, bool),
    cx: &mut Cx<'_>,
) -> Result<Made<SweepFaces>, MakeError> {
    let (x, y) = (plane.x().as_vec(), plane.y().as_vec());
    let carried: Vec<[Vec3; 2]> = placed.iter().map(|p| [p.apply(x), p.apply(y)]).collect();
    let carried = own.then_some(carried.as_slice());
    let mut frames = Vec::with_capacity(placed.len());
    for pl in placed {
        frames.push(
            section_frame(pl.place(plane.origin()), pl.apply(x), pl.apply(y))
                .ok_or(MakeError::Defect(Defect::PlaneFrame))?,
        );
    }
    match profile {
        Profile::Region(region) => tubes(region, joins, (&frames, carried), stretch, cx),
        Profile::Chain(_) => chain_sheet(profile, joins, (&frames, carried), stretch, cx),
    }
}

/// The sections' frames, each with the map of the profile's plane into it, and where the sweep
/// joins smooth pieces by itself the images of the plane's axes ([`joined_in_sections`]).
type Sections<'a> = (&'a [(Frame, Affine)], Option<&'a [[Vec3; 2]]>);

/// The skin of an open (or closed) chain (KC-18 item 4): one sheet lofted through its
/// sections ([`loft_sheet`], cubic across them as the pin's skin primitive), no caps; each
/// segment's walls the sheet's faces whose column covers it on the first section.
fn chain_sheet(
    profile: Profile<'_>,
    joins: &[Vec<bool>],
    (frames, carried): Sections<'_>,
    stretch: bool,
    cx: &mut Cx<'_>,
) -> Result<Made<SweepFaces>, MakeError> {
    let [(stored, turned, id)] = *profile.loops().as_slice() else {
        return Err(MakeError::Defect(Defect::Interval));
    };
    let n = stored.len();
    let (segments, from) = if stretch {
        split_circles(stored)
    } else {
        (stored.to_vec(), (0..n).collect())
    };
    let at = |i: usize| given(id, turned, n, from.get(i).copied().unwrap_or(i));
    let res = cx.doc.resolution();
    let asked = joins_in_loop(joins.first().map_or(&[][..], Vec::as_slice), turned, n);
    // a circle's two halves are one curve of every section, from its seam round to it, as a run
    // is: joined once in the profile's plane, so every section's form has the same knots
    let joined = joined_in_sections(
        &segments,
        !profile.open(),
        &asked,
        carried.is_some(),
        carried.unwrap_or(&[]),
        res,
    )
    .or_else(|| half_joins(&segments, &from))
    .unwrap_or_else(|| vec![false; segments.len()]);
    let runs = runs_of(&joined, segments.len());
    let mut forms: Vec<Option<NurbsCurve<3>>> = Vec::with_capacity(runs.len());
    for run in &runs {
        let of: Vec<Segment> = run
            .iter()
            .filter_map(|&i| segments.get(i).copied())
            .collect();
        forms.push(if of.len() > 1 {
            Some(run_form(&of, res.zone().mm())?)
        } else {
            None
        });
    }
    let mut sections = Vec::with_capacity(frames.len());
    for (f, map) in frames {
        let (o, fx, fy) = (f.origin(), f.x().as_vec(), f.y().as_vec());
        let lift = |q: Point2| (o + fx * q.x + fy * q.y).to_array();
        let placed = |form: &NurbsCurve<3>| -> Result<PatchSide, MakeError> {
            let carried = |&[x, y, z]: &[f64; 3]| {
                let q = map.apply(Point3::new(x, y, z));
                lift(Point2::new(q.x, q.y))
            };
            let points = form.points().iter().map(carried).collect();
            let weights = form.weights().map(<[f64]>::to_vec);
            let form = NurbsCurve::new(form.knot_vector().clone(), points, weights)
                .map_err(CurveError::Nurbs)?;
            let domain = form.domain();
            Ok(PatchSide::new(Curve::Nurbs(Arc::new(form)), domain))
        };
        let on = mapped(&segments, map).map_err(|e| match e {
            MapFault::Segment(i) => MakeError::Unsupported(Unsupported::Segment(at(i))),
            MapFault::Frame => MakeError::Defect(Defect::PlaneFrame),
            MapFault::Curve(c) => c.into(),
        })?;
        let mut sides = Vec::with_capacity(runs.len());
        for (run, form) in runs.iter().zip(&forms) {
            if let Some(form) = form {
                sides.push(placed(form)?);
                continue;
            }
            let Some((i, seg)) = run.first().and_then(|&i| Some((i, on.get(i)?))) else {
                return Err(MakeError::Defect(Defect::Interval));
            };
            // a whole circle (unsplit under a similarity, PF2674) is its own closed section:
            // the circle itself over a turn, as the pin's skin takes the full arc as one curve
            let side = if let Segment::Circle {
                centre,
                radius,
                seam,
                sense,
            } = *seg
            {
                let frame = Frame::new(
                    o + fx * centre.x + fy * centre.y,
                    f.z().as_vec(),
                    scx_planar::seam_axis(fx, fy, seam),
                )
                .ok_or(MakeError::Defect(Defect::PlaneFrame))?;
                let circle = Circle::new(frame, Length::from_mm(radius), sense)?;
                let turn = Extent1d::new(0.0, core::f64::consts::TAU)
                    .ok_or(MakeError::Defect(Defect::Interval))?;
                PatchSide::new(Curve::Circle(circle), turn)
            } else {
                let form = piece_nurbs(seg, &lift, at(i))?;
                let domain = form.domain();
                PatchSide::new(Curve::Nurbs(Arc::new(form)), domain)
            };
            sides.push(side);
        }
        sections.push(sides);
    }
    let sheet = loft_sheet(&sections, CHAIN_DEGREE, [Leave::default(); 2], cx)?;
    let mut walls: Vec<Vec<FaceId>> = vec![Vec::new(); n];
    for face in &sheet.faces.faces {
        for src in face.sources.iter().filter(|c| c.section == 0) {
            let run = runs
                .get(src.curve)
                .ok_or(MakeError::Defect(Defect::Interval))?;
            for &k in run {
                let s = *from.get(k).ok_or(MakeError::Defect(Defect::Interval))?;
                let wall = walls
                    .get_mut(s)
                    .ok_or(MakeError::Defect(Defect::Interval))?;
                if !wall.contains(&face.face) {
                    wall.push(face.face);
                }
            }
        }
    }
    if turned {
        walls.reverse();
    }
    let walls = walls
        .into_iter()
        .map(|faces| match *faces.as_slice() {
            [f] => Ok(Wall::Face(f)),
            [before, after] => Ok(Wall::Split { before, after }),
            _ => Err(MakeError::Defect(Defect::Interval)),
        })
        .collect::<Result<Vec<_>, _>>()?;
    Ok(Made {
        body: sheet.body,
        faces: SweepFaces {
            start: Vec::new(),
            end: Vec::new(),
            walls: vec![vec![walls]],
            corners: Vec::new(),
            warnings: sheet.faces.warnings,
            basis: Some(Basis::Sampled {
                owed: Owed::PathSkin,
            }),
        },
    })
}

/// The degree across a chain's sections: cubic, as the pin's skin primitive
/// (`solidcore_ops::sweep::controlled`'s `create_skin_primitive_with_sources`).
const CHAIN_DEGREE: usize = 3;

/// A region's tubes through the sections, a hole's cut from the outer one's (module docs).
fn tubes(
    profile: &Region,
    joins: &[Vec<bool>],
    (frames, carried): Sections<'_>,
    stretch: bool,
    cx: &mut Cx<'_>,
) -> Result<Made<SweepFaces>, MakeError> {
    let mut body: Option<Brep> = None;
    let (mut start, mut end) = (None, None);
    // each loop's wall faces by stored segment, as made (then traced through the cuts)
    let mut loops: Vec<Vec<Vec<FaceId>>> = Vec::new();
    for (l, (lp, turned, id)) in loops_of(profile).enumerate() {
        let stored = lp.segments();
        let n = stored.len();
        let (segments, from) = if stretch {
            split_circles(stored)
        } else {
            (stored.to_vec(), (0..n).collect())
        };
        // a whole circle is a loop of its own, so a loop has joins asked for or halves, and
        // `segments` are the stored ones where any are asked for
        let asked = joins_in_loop(joins.get(l).map_or(&[][..], Vec::as_slice), turned, n);
        let runs = joined_in_sections(
            &segments,
            true,
            &asked,
            carried.is_some(),
            carried.unwrap_or(&[]),
            cx.doc.resolution(),
        );
        let runs = runs.or_else(|| half_joins(&segments, &from));
        let mut sections = Vec::with_capacity(frames.len());
        for (f, map) in frames {
            let on = mapped(&segments, map).map_err(|e| match e {
                MapFault::Segment(i) => MakeError::Unsupported(Unsupported::Segment(given(
                    id,
                    turned,
                    n,
                    from.get(i).copied().unwrap_or(i),
                ))),
                MapFault::Frame => MakeError::Defect(Defect::PlaneFrame),
                MapFault::Curve(c) => c.into(),
            })?;
            let section = Section::new(*f, on);
            sections.push(match &runs {
                Some(j) => section.with_joins(j.clone()),
                None => section,
            });
        }
        let tube = loft(&sections, &Loft::new(LoftRules::as_saved()), cx)?;
        // each wall's segments on the first section, by the stored segment they cut from
        let first = tube
            .faces
            .sources
            .first()
            .ok_or(MakeError::Defect(Defect::Interval))?;
        let mut walls: Vec<Vec<FaceId>> = vec![Vec::new(); n];
        // a joined run's wall covers each of its segments (PF2617)
        for (face, on) in tube.faces.walls.iter().zip(first) {
            if on.is_empty() || (on.len() > 1 && runs.is_none()) {
                return Err(MakeError::Defect(Defect::Interval));
            }
            for k in on {
                let s = *from.get(*k).ok_or(MakeError::Defect(Defect::Interval))?;
                let wall = walls
                    .get_mut(s)
                    .ok_or(MakeError::Defect(Defect::Interval))?;
                // a circle's two halves are one wall
                if !wall.contains(face) {
                    wall.push(*face);
                }
            }
        }
        match body.take() {
            None => {
                (start, end) = (tube.faces.start, tube.faces.end);
                body = Some(tube.body);
            }
            Some(outer) => {
                let done = bored(&outer, &tube.body, cx)?;
                let kept = |f: FaceId| traced(&done.changes, f, Operand::from_raw(0), true);
                start = start.map(kept).transpose()?;
                end = end.map(kept).transpose()?;
                for faces in loops.iter_mut().flatten().flatten() {
                    *faces = kept(*faces)?;
                }
                for faces in walls.iter_mut().flatten() {
                    *faces = traced(&done.changes, *faces, Operand::from_raw(1), false)?;
                }
                body = Some(done.body);
            }
        }
        // stored order back to the order the region was given the loop
        if turned {
            walls.reverse();
        }
        loops.push(walls);
    }
    let body = body.ok_or(MakeError::Defect(Defect::Interval))?;
    let walls = loops
        .into_iter()
        .map(|lp| {
            lp.into_iter()
                .map(|faces| match *faces.as_slice() {
                    [f] => Ok(Wall::Face(f)),
                    [before, after] => Ok(Wall::Split { before, after }),
                    _ => Err(MakeError::Defect(Defect::Interval)),
                })
                .collect::<Result<Vec<_>, _>>()
        })
        .collect::<Result<Vec<_>, _>>()?;
    Ok(Made {
        body,
        faces: SweepFaces {
            start: start.into_iter().collect(),
            end: end.into_iter().collect(),
            walls: vec![walls],
            corners: Vec::new(),
            warnings: Vec::new(),
            basis: Some(Basis::Sampled {
                owed: Owed::PathSkin,
            }),
        },
    })
}

/// The skin `outer` with a hole's `tube` cut out of it. Both are the sweep's own bodies, so they
/// merge across their construction edges.
fn bored(outer: &Brep, tube: &Brep, cx: &mut Cx<'_>) -> Result<Done<NoItems>, MakeError> {
    let (op, merge) = (BooleanOp::Subtract, MergeFaces::AcrossOperandEdges);
    boolean_with(outer, tube, op, merge, cx).map_err(|e| of_boolean(e, Unsupported::SkinHole))
}

/// The runs a joined sweep's skin makes one wall of (PF2618, `scx_paths`' sweep along a
/// free-form path, the pin's `sweep_whole_sides` there): for each loop of `profile`, outer
/// then holes, in the stored order [`Region::outer`] and [`Region::holes`] hold it, which
/// segments go on the curve of the one before (a closed loop's first on its last), from
/// `joins` as given ([`sweep_joined`](crate::sweep_joined)), kept by the pin's rule
/// ([`one_curve_kinds`]: free-form segments of one degree); `None` for a loop with no run.
#[must_use]
pub fn skin_runs(profile: &Region, joins: &[Vec<bool>]) -> Vec<Option<Vec<bool>>> {
    let joins = crate::pieces::joins_of_region(profile, joins);
    loops_of(profile)
        .enumerate()
        .map(|(l, (lp, turned, _))| {
            let stored = lp.segments();
            let given = joins.get(l).map_or(&[][..], Vec::as_slice);
            let asked = joins_in_loop(given, turned, stored.len());
            joined_in_sections(stored, true, &asked, false, &[], profile.resolution())
        })
        .collect()
}

/// [`skin_runs`] for an open sweep's chain ([`sweep_open_joined`](crate::sweep_open_joined)):
/// its first segment goes on its last only where the chain is closed.
#[must_use]
pub fn chain_skin_runs(chain: &Polycurve, joins: &[bool]) -> Option<Vec<bool>> {
    let joins = crate::pieces::joins_of_chain(chain, joins);
    let (stored, res) = (chain.segments(), chain.resolution());
    joined_in_sections(stored, chain.closed(), &joins, false, &[], res)
}

/// Which `segments` of a loop or chain (`closed` for one whose first goes on its last) go on the
/// curve of the one before, in every section of a sweep; `None` where none does. `asked` are the
/// caller's joins in the same order, `carried` the sections, each as the images in space of the
/// profile plane's axes.
///
/// A joint asked for goes where both sides are free-form of one degree ([`one_curve_kinds`]).
/// With `own`, where the sweep's sections are skinned or shaped by a law (PF7381), a joint asked
/// for also needs tangents that meet ([`scx_planar::one_wall_across`]'s 0.5 degrees: a corner is
/// an edge), its curvature not asked, as `asked` holds the cuts of one drawn segment too
/// ([`scx_planar::one_wall_over_cut`], PF6690), and a joint not asked for goes where the two sides are surely one curve in every
/// section ([`scx_planar::surely_one_curve`]), of one degree and no lines (`merged` makes one
/// line of those). A loop that goes all the way round keeps its first joint, the wall's seam at
/// the drawn start.
#[must_use]
pub fn joined_in_sections(
    segments: &[Segment],
    closed: bool,
    asked: &[bool],
    own: bool,
    carried: &[[Vec3; 2]],
    res: Resolution,
) -> LoopJoins {
    let n = segments.len();
    let degree = |s: &Segment| match s {
        Segment::Arc { .. } => Some(2),
        _ => free_form_degree(s),
    };
    let goes_on = |i: usize, before: &Segment, here: &Segment| {
        let drawn = asked.get(i).copied().unwrap_or(false) && one_curve_kinds(before, here);
        if !own {
            return drawn;
        }
        (drawn
            && (one_wall_across(before, here, res.zone().mm()) || one_wall_over_cut(before, here)))
            || (degree(before).is_some_and(|d| degree(here) == Some(d))
                && surely_one_curve(before, here, res, carried))
    };
    let mut joins: Vec<bool> = (0..n)
        .map(|i| {
            n > 1
                && (closed || i > 0)
                && segments
                    .get((i + n - 1) % n)
                    .zip(segments.get(i))
                    .is_some_and(|(b, h)| goes_on(i, b, h))
        })
        .collect();
    if let (true, Some(first)) = (own && !joins.contains(&false), joins.first_mut()) {
        *first = false;
    }
    joins.contains(&true).then_some(joins)
}

/// The segments `run` (one segment, or the pieces of one drawn curve that [`joined_in_sections`]
/// keeps) as the one B-spline they are in their plane, lifted to `z = 0`: each piece's exact
/// NURBS form ([`piece_nurbs`]), the pieces joined within `zone`
/// ([`joined_pieces`](crate::loft::joined_pieces)), as `extrude_joined` joins a run. Exact:
/// a section's image of it is its control points carried by the section's affine map.
///
/// # Errors
///
/// [`Unsupported::Segment`] for a whole circle (a loop of its own, never a run's piece),
/// numbered in `run`; [`MakeError::Loft`] for pieces that do not meet.
pub fn run_form(run: &[Segment], zone: f64) -> Result<NurbsCurve<3>, MakeError> {
    let lift = |p: Point2| [p.x, p.y, 0.0];
    let pieces = run
        .iter()
        .enumerate()
        .map(|(i, s)| piece_nurbs(s, &lift, given(scx_planar::LoopId::Outer, false, 1, i)))
        .collect::<Result<Vec<_>, _>>()?;
    Ok(crate::loft::joined_pieces(&pieces, zone)?)
}

/// The face of a Boolean's result that is `f` of operand `operand`: `f` itself when the
/// edited body (`edited`) kept it, else the one new face made from it.
///
/// # Errors
///
/// [`Defect::Absent`] when `f` is not one face of the result.
fn traced(
    changes: &scx_brep::Changes,
    f: FaceId,
    operand: Operand,
    edited: bool,
) -> Result<FaceId, MakeError> {
    let faces = &changes.faces;
    let gone = faces.removed.contains(&f) || faces.split.iter().any(|s| s.from == f);
    if edited && !gone {
        return Ok(f);
    }
    let mut made = faces.created.iter().filter(|(_, o)| {
        o.as_slice().iter().any(|o| match *o {
            Origin::Operand(op, Entity::Face(g)) => op == operand && g == f,
            Origin::Face(g) => edited && g == f,
            _ => false,
        })
    });
    match (made.next(), made.next()) {
        (Some(&(g, _)), None) => Ok(g),
        _ => Err(MakeError::Defect(Defect::Absent(scx_brep::Absent {
            entity: Entity::Face(f),
        }))),
    }
}

#[cfg(test)]
mod tests {
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_num::budget::{Stop, Stopped};

    use super::*;
    use crate::block::block;

    /// A stop while a hole's tube is cut from the skin round it is a stop, not a hole that this
    /// build does not cut. It is set before the cut, which is made with it clear.
    #[test]
    fn a_stop_in_the_cut_of_a_hole_from_a_skin_is_told_as_a_stop() {
        let (doc, stop, mut plain) = (Document::default(), Stop::new(), PlainCx::new());
        let bar = |at: f64, side: f64| {
            let frame = Frame::new(Point3::new(at, at, 0.0), Vec3::Z, Vec3::X).unwrap();
            let size = [side, side, 10.0].map(Length::from_mm);
            block(&frame, size, &mut PlainCx::new().cx(&doc))
                .unwrap()
                .body
        };
        let (outer, tube) = (bar(0.0, 4.0), bar(1.0, 2.0));
        let mut faces = || {
            let done = bored(&outer, &tube, &mut plain.cx_stopping(&doc, &stop));
            done.map(|d| d.body.faces().count())
        };
        assert_eq!(faces(), Ok(10));
        stop.set();
        assert_eq!(faces(), Err(MakeError::Stopped(Stopped)));
    }

    /// A mirror image of an arc runs through the images of its points, on the same side, whether
    /// it is of a circle or of an ellipse, over less than a half turn or more. So does a turned one.
    #[test]
    fn a_mirrored_arc_runs_through_the_images_of_its_points() {
        let axes = |x: f64, y: f64| {
            let (x, y) = (Vec3::new(x, 0.0, 0.0), Vec3::new(0.0, y, 0.0));
            Affine::from_axes(x, y, Vec3::new(0.0, 0.0, 1.0), Point3::ORIGIN)
        };
        let c = Point2::new(0.5, 0.25);
        let on = |t: f64, b: f64| {
            let (sin, cos) = scx_num::fmath::sin_cos(t);
            Point2::new(c.x + 2.0 * cos, c.y + b * sin)
        };
        let mut given = vec![Segment::Circle {
            centre: c,
            radius: 2.0,
            seam: scx_num::vector2d::UnitVec2::X,
            sense: Sense::Forward,
        }];
        for sweep in [1.0, 4.0] {
            for (from, to, sense) in [
                (0.8, 0.8 + sweep, Sense::Forward),
                (0.8 + sweep, 0.8, Sense::Reversed),
            ] {
                let (major, ends) = (Vec2::new(2.0, 0.0), [on(from, 0.5), on(to, 0.5)]);
                given.push(Segment::ellipse(c, major, 0.25, ends, sense));
                given.push(Segment::arc(c, on(from, 2.0), on(to, 2.0), sense));
            }
        }
        for (x, y) in [(-1.0, 1.0), (1.0, -1.0), (-1.0, -1.0)] {
            let images = mapped(&given, &axes(x, y)).unwrap();
            for (s, image) in given.iter().zip(&images) {
                for k in 0..=8 {
                    let q = s.point_at(f64::from(k) / 8.0);
                    let far = image
                        .point_at(f64::from(k) / 8.0)
                        .distance(Point2::new(x * q.x, y * q.y));
                    assert!(far < 1e-12, "{s:?} by {x}, {y} at {k}: {far}");
                }
            }
        }
    }
}
