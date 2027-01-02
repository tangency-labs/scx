// Written for solidcorex. Apache-2.0.
//! What a face or an edge was given as beside its net, and the reader left out: the net is where
//! the face or edge is, so it is read whole, and only what it was made as is lost.

use scx_cadir_model::definition::{BallPatch, Claim, Defined, SurfaceDefinition, similarity};
use scx_cadir_model::{NurbsSurface, Placement};
use scx_num::frame::Frame;
use scx_num::interval::{Ivl, norm3_upper, round_up};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_step::BuildError;
use scx_step::carriers::Recognize;
use scx_surface::{RecognizeKinds, Sphere, Surface, SurfaceError, recognize_kinds, repaired_side};

use crate::cause::Cause;
use crate::key::Kind;

/// A face or an edge read from its net alone.
#[derive(Clone, Debug, PartialEq)]
pub struct LeftOut {
    /// [`Kind::Face`] or [`Kind::Edge`].
    pub kind: Kind,
    /// Its id.
    pub id: String,
    /// What was left out.
    pub of: NotKept,
    /// Why.
    pub why: WhyLeftOut,
    /// What the model says of the distance between the net and what was left out, its lengths in
    /// millimetres: the writer's word. Nothing here has checked it, and nothing is allowed for its
    /// sake. A length that the model does not give, or that is not finite or is below 0, is `None`.
    pub claim: Claim,
}

/// What a face or an edge was given as beside its net. More kinds may be added, so a match needs an arm
/// for the rest.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum NotKept {
    /// A round or a chamfer ([`SurfaceDefinition::Blend`]).
    Blend,
    /// A surface moved along its normal ([`SurfaceDefinition::Offset`]).
    Offset,
    /// A profile carried by a screw motion ([`SurfaceDefinition::ScrewWall`]).
    ScrewWall,
    /// A piece of a sphere ([`SurfaceDefinition::BallPatch`]).
    BallPatch,
    /// An analytic surface ([`SurfaceDefinition::Form`]).
    SurfaceForm,
    /// A line, a circle or an ellipse: an edge's, or that of the curve a face sweeps
    /// ([`CurveForm`](crate::definition::CurveForm)).
    CurveForm,
    /// A definition of a kind this enum has none for, by its name in the model
    /// ([`SurfaceDefinition::kind`]).
    Other(&'static str),
}

impl NotKept {
    pub(crate) fn of(d: &SurfaceDefinition) -> Self {
        match d {
            SurfaceDefinition::Blend(_) => Self::Blend,
            SurfaceDefinition::Offset(_) => Self::Offset,
            SurfaceDefinition::ScrewWall(_) => Self::ScrewWall,
            SurfaceDefinition::BallPatch(_) => Self::BallPatch,
            SurfaceDefinition::Form(_) => Self::SurfaceForm,
            other => Self::Other(other.kind()),
        }
    }
}

/// Why a definition or a form was left out. More reasons will be added as the reader learns to read
/// more kinds, so a match needs an arm for the rest.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub enum WhyLeftOut {
    /// The reader does not read one of its kind, or not where the surface is placed.
    NotRead,
    /// It cannot be used: its source is missing or given twice, its placement is no similarity, or
    /// its numbers make no surface.
    Unusable,
    /// The net is not shown to lie on it within the face's own tolerance.
    NotShown {
        /// The bound reached on the distance, in millimetres; `None` where none was. It is from the net
        /// as it is read, its points in millimetres and divided by their weights, to the definition by
        /// the file's own numbers, every rounding between those and the millimetre counted.
        bound: Option<f64>,
        /// The most allowed, in millimetres.
        limit: f64,
    },
}

/// `claim` with its lengths in millimetres, `mm` the size of its unit; `None` for one that is no
/// length.
pub(crate) fn in_mm(claim: &Claim, mm: f64) -> Claim {
    let length = |d: Option<f64>| d.map(|d| d * mm).filter(|d| d.is_finite() && *d >= 0.0);
    Claim {
        bound: length(claim.bound),
        aim: length(claim.aim),
        ..*claim
    }
}

/// The sphere that the net of a ball is shown to lie on, its side the net's, and how far off it the net
/// is at most; `None` where none is shown. `made` is the surface made from the net and how far that
/// moved it: the sphere, or the net still where one side of it is a point by rounding alone, which a
/// bare net is not replaced for. A ball patch says that it is one, so it is, once the net with
/// that side made a point is proved to take the sphere's side everywhere ([`repaired_side`]). The
/// distance is of the net as it stands, not of the repaired one, and is a distance from the sphere alone:
/// nothing is said of where on the sphere a parameter's point lies.
pub(crate) fn near(
    made: (&Surface, Option<Length>),
    rec: &mut Recognize<'_>,
) -> Result<Option<(Sphere, Length)>, Cause> {
    let halted = |e| match e {
        SurfaceError::Exhausted(x) => Err(Cause::Build(BuildError::Exhausted(x))),
        SurfaceError::Stopped => Err(Cause::Build(BuildError::Cancelled)),
        _ => Ok(None),
    };
    let moved = made.1.unwrap_or(Length::ZERO);
    let n = match made.0 {
        Surface::Sphere(s) => return Ok(Some((*s, moved))),
        Surface::Nurbs(n) => n,
        _ => return Ok(None),
    };
    let (over, kinds) = (n.domain(), RecognizeKinds::UpToCylinder);
    let found = recognize_kinds(made.0, &over, rec.accuracy, kinds, rec.budget, rec.stop);
    let found = match found {
        Ok(Some(r)) => r,
        Ok(None) => return Ok(None),
        Err(e) => return halted(e),
    };
    let Surface::Sphere(s) = &found.surface else {
        return Ok(None);
    };
    let side = match repaired_side(&found.surface, made.0, &over, rec.budget, rec.stop) {
        Ok(Some(side)) => side,
        Ok(None) => return Ok(None),
        Err(e) => return halted(e),
    };
    let sense = if side.opposed {
        s.sense().reversed()
    } else {
        s.sense()
    };
    let turned = Sphere::new(*s.frame(), s.radius(), sense);
    let off = Length::from_mm(round_up(moved.mm() + found.deviation.mm()));
    Ok(turned.ok().map(|s| (s, off)))
}

/// The sphere the ball patch `ball` of `d` states, and a bound on the distance of the net's every
/// point from it, in millimetres. `near` is the sphere the net is shown to lie on ([`near`]), `mm` the
/// size of the unit of the list `d` stands in and `inside` that of the definition's.
///
/// The bound is held to `limit`. It begins at the file's own numbers for the ball and its placement: the
/// centre and the radius are enclosed through the unit, the products and the translation, which may
/// cancel nearly all of a product, so it holds for the sphere the file states and for the one made. Of
/// the net it speaks as it is read, in millimetres and divided by its weights, not as it is written.
///
/// A ball patch states a centre and a radius and no frame, so the frame is this reader's to choose. Where
/// the sphere is the net's own to rounding it is the net's; else one with its poles and its seam away
/// from the net ([`clear`]), where it can have: in the net's frame a corner of the face at the pole would
/// stand just beside the new pole, and the build refuses an edge that ends so near one. That is a limit
/// of the build, still there for a sphere whose frame the file gives: that frame is kept.
pub(crate) fn sphere(
    (d, ball): (&Defined, &BallPatch),
    near: Option<(Sphere, Length)>,
    (mm, inside): (f64, Option<f64>),
    limit: f64,
) -> Result<(Surface, Length), WhyLeftOut> {
    let inside = inside.ok_or(WhyLeftOut::Unusable)?;
    let mut centre = ball.centre.map(|x| x * inside);
    let mut radius = ball.radius * inside;
    // Where the two are by the file's numbers; the two above lie in here, made by the same steps.
    let mut centre_in = ball.centre.map(|x| Ivl::from(x) * Ivl::from(inside));
    let mut radius_in = Ivl::from(ball.radius) * Ivl::from(inside);
    if let Some(p) = &d.placement {
        radius *= similarity(p).ok_or(WhyLeftOut::Unusable)?.scale;
        radius_in = (radius_in * stretch(p)).hull(Ivl::from(radius));
        let [x, y, z] = centre;
        centre = (p.rows).map(|[a, b, c, t]| a * x + b * y + c * z + t * mm);
        let [x, y, z] = centre_in;
        centre_in = (p.rows.map(|row| row.map(Ivl::from)))
            .map(|[a, b, c, t]| a * x + b * y + c * z + t * Ivl::from(mm));
    }
    let [x, y, z] = centre;
    let centre = Point3::new(x, y, z);
    if !(centre.is_finite() && radius.is_finite() && radius > 0.0) {
        return Err(WhyLeftOut::Unusable);
    }
    let Some((near, deviation)) = near else {
        return Err(WhyLeftOut::NotShown { bound: None, limit });
    };
    // A point within the deviation of the sphere the net was shown to be is within that, the distance
    // of the centres and the difference of the radii of this one.
    let at = near.frame();
    let o = at.origin();
    let [x_in, y_in, z_in] = centre_in;
    let apart = norm3_upper([
        (x_in - Ivl::from(o.x)).mag(),
        (y_in - Ivl::from(o.y)).mag(),
        (z_in - Ivl::from(o.z)).mag(),
    ]);
    let other = (radius_in - Ivl::from(near.radius().mm())).mag();
    let bound = (Ivl::from(deviation.mm()) + Ivl::from(apart) + Ivl::from(other)).hi;
    if !(bound.is_finite() && bound <= limit) {
        return Err(WhyLeftOut::NotShown {
            bound: Some(bound).filter(|b| b.is_finite()),
            limit,
        });
    }
    // Only which frame is taken hangs on this, no bound.
    let size = [x, y, z].iter().fold(radius, |m, c| m.max(c.abs()));
    let rounding = 16.0 * f64::EPSILON * size;
    let apart = (centre - o).length() + (radius - near.radius().mm()).abs();
    let frame = if apart > rounding {
        clear(centre, at, &d.net, d.weighted, mm)
    } else {
        None
    };
    let made = frame
        .or_else(|| Frame::new(centre, at.z().as_vec(), at.x().as_vec()))
        .and_then(|f| Sphere::new(f, Length::from_mm(radius), near.sense()).ok())
        .ok_or(WhyLeftOut::Unusable)?;
    Ok((Surface::Sphere(made), Length::from_mm(bound)))
}

/// The least and the most that `p`, a similarity but for rounding, makes of a length 1. Its columns are
/// square to each other and of one length only to rounding, so it makes of a sphere a surface between
/// two: the squares of its stretches are within the off-diagonal products of its columns of the
/// columns' squares (Gershgorin).
fn stretch(p: &Placement) -> Ivl {
    let [[ax, ay, az, _], [bx, by, bz, _], [cx, cy, cz, _]] = p.rows.map(|row| row.map(Ivl::from));
    let dot = |[a, b, c]: [Ivl; 3], [x, y, z]: [Ivl; 3]| a * x + b * y + c * z;
    let (x, y, z) = ([ax, bx, cx], [ay, by, cy], [az, bz, cz]);
    let (xy, xz, yz) = (dot(x, y).mag(), dot(x, z).mag(), dot(y, z).mag());
    let about = |own: Ivl, one: f64, other: f64| {
        let off = (Ivl::from(one) + Ivl::from(other)).hi;
        own + Ivl::new(-off, off)
    };
    let squares = about(dot(x, x), xy, xz)
        .hull(about(dot(y, y), xy, yz))
        .hull(about(dot(z, z), xz, yz));
    squares.sqrt()
}

/// The frame at `centre` of a sphere whose poles are square to the middle of the net's four corners, and
/// whose seam is opposite to it, turned about that by the axes of `near`; `None` where the corners give
/// no such direction. `mm` is the size of the net's unit.
fn clear(
    centre: Point3,
    near: &Frame,
    net: &NurbsSurface,
    weighted: bool,
    mm: f64,
) -> Option<Frame> {
    let (rows, cols) = (net.points.len(), net.points.first()?.len());
    let (last_row, last_col) = (rows.checked_sub(1)?, cols.checked_sub(1)?);
    let mut toward = Vec3::new(0.0, 0.0, 0.0);
    for (i, j) in [(0, 0), (0, last_col), (last_row, 0), (last_row, last_col)] {
        let [x, y, z] = *net.points.get(i)?.get(j)?;
        let weight = match &net.weights {
            Some(w) if weighted => *w.get(i)?.get(j)?,
            _ => 1.0,
        };
        let by = mm / weight;
        toward += Point3::new(x * by, y * by, z * by) - centre;
    }
    let (_, toward) = toward.length_and_unit()?;
    let toward = toward.as_vec();
    let (x, z) = (near.x().as_vec(), near.z().as_vec());
    let hint = if toward.dot(z).abs() < toward.dot(x).abs() {
        z
    } else {
        x
    };
    Frame::new(centre, toward.cross(hint), -toward)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

    use scx_cadir_model::definition::{Against, ClaimBasis};
    use scx_num::frame::Sense;

    use super::*;

    /// What [`sphere`] says of a ball of radius 2 about `centre`, made 1.5 times as large and moved by
    /// `by`, where the net lies within 1e-11 of the sphere of radius 3 about (27, 27, 27).
    fn placed(centre: [f64; 3], by: [f64; 3]) -> Result<(Surface, Length), WhyLeftOut> {
        let ball = BallPatch {
            centre,
            radius: 2.0,
        };
        let row = |k: usize| {
            let mut row = [0.0, 0.0, 0.0, by[k]];
            row[k] = 1.5;
            row
        };
        let d = Defined {
            net: NurbsSurface {
                u_degree: 1,
                v_degree: 1,
                u_knots: vec![0.0, 0.0, 1.0, 1.0],
                v_knots: vec![0.0, 0.0, 1.0, 1.0],
                points: vec![
                    vec![[30.0, 27.0, 27.0], [27.0, 30.0, 27.0]],
                    vec![[27.0, 27.0, 30.0], [30.0, 27.0, 27.0]],
                ],
                weights: None,
                u_periodic: false,
                v_periodic: false,
            },
            weighted: false,
            definition: SurfaceDefinition::BallPatch(ball),
            source: None,
            placement: Some(Placement {
                rows: [row(0), row(1), row(2)],
            }),
            map: None,
            claim: Claim {
                bound: None,
                basis: ClaimBasis::Estimated,
                against: Against::Definition,
                aim: None,
            },
        };
        let at = Frame::new(Point3::new(27.0, 27.0, 27.0), Vec3::Z, Vec3::X).unwrap();
        let near = Sphere::new(at, Length::from_mm(3.0), Sense::Forward).unwrap();
        let near = Some((near, Length::from_mm(1e-11)));
        sphere((&d, &ball), near, (1.0, Some(1.0)), 1e-5)
    }

    /// A centre far out that the translation brings back: the product's rounding is as large as what is
    /// left, and the bound holds it. The first is 1.0000018e-5 from the net's centre and the second
    /// 1.2207e-4, though each comes out nearer in numbers of 64 bits.
    #[test]
    fn a_translation_that_cancels_is_in_the_bound() {
        for axis in 0..3 {
            let on = |x: f64, t: f64| {
                let (mut centre, mut by) = ([18.0; 3], [0.0; 3]);
                (centre[axis], by[axis]) = (x, t);
                placed(centre, by)
            };
            for (x, t, off) in [
                (
                    524_288.000_000_000_1,
                    -786_405.000_010_000_2,
                    1.000_001_79e-5,
                ),
                (
                    1_099_511_627_776.000_2,
                    -1_649_267_441_637.000_5,
                    1.220_703e-4,
                ),
            ] {
                let Err(WhyLeftOut::NotShown {
                    bound: Some(bound), ..
                }) = on(x, t)
                else {
                    panic!("taken: {axis} {x}");
                };
                assert!(bound >= off, "{axis} {x}: {bound}");
            }
            for (x, t, off) in [
                (18.0, 0.0, 0.0),
                (118.0, -150.0, 0.0),
                (118.0, -149.999_995, 5e-6),
            ] {
                let (made, bound) = on(x, t).unwrap();
                let Surface::Sphere(s) = made else {
                    panic!("no sphere");
                };
                assert!((s.radius().mm() - 3.0).abs() < 1e-14);
                let bound = bound.mm();
                assert!(bound >= off && bound < off + 2e-11, "{axis} {x}: {bound}");
            }
        }
    }
}
