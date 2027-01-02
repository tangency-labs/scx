// Written for solidcorex. Apache-2.0.
//! Geometric validation properties (CAx-IF recommended practice): the volume, surface area and
//! centroid of a part, written beside its shape so a reader can check what it built, and read
//! back by [`crate::validation::read`]. What an assembly states of its structure and of the
//! parts it places is in [`assembly`], what single bodies, faces and edges state in [`items`],
//! what its meshes do in [`meshes`].
//!
//! A property is a `PROPERTY_DEFINITION` named `geometric validation property` on the part's
//! `PRODUCT_DEFINITION_SHAPE`, with a `PROPERTY_DEFINITION_REPRESENTATION` to a
//! `REPRESENTATION` of one `MEASURE_REPRESENTATION_ITEM` (`volume measure`, `surface area
//! measure`) or one `CARTESIAN_POINT` (`centre point`) for its solids, and of `independent surface
//! area measure` and `surface centre point` for its sheets. A caller gives the
//! figures in millimetres, square and cubic. In the file they are in the length unit it is written in
//! ([`WriteOptions::length_unit`](super::WriteOptions::length_unit)): each measure in a `DERIVED_UNIT`
//! of the context's length unit (a `VOLUME_UNIT` or `AREA_UNIT`), as the recommended practice
//! spells them, and the centroid in that length unit, like every coordinate.
//! [`crate::validation::read`] reads them back in millimetres.
//!
//! The part's box is the two `bounding box corner point`s of one representation, in the same
//! context (the practice's section 4.11): the tight box of its bodies, by the values their points
//! reach ([`scx_bodyq::tight_body_boxes`]).
//!
//! The values come from [`scx_mass::mass`] at the accuracy the caller asks for, and are written
//! only where the integrator's own estimate is within it (an estimate, with the faces' rounding
//! where they meet in it only in part: [`Validation::rounding_estimated`]). The file states a figure alone, not its
//! error: where the error counts gaps that are only sampled ([`Validation::gaps_proved`]), the file's
//! `not certified` lines say so ([`Owed::FigureGaps`], row PF8739). A receiver compares a figure with
//! its own to a tolerance the two sides agree on (the practice, 4.1), and the practice asks for no
//! proof. A part whose error is past the accuracy, or whose area has no error that bounds a fold in a
//! gap ([`Validation::area_owed`]), is listed in [`Written::omitted`](super::Written::omitted) with
//! the cause. The areas are those of the faces as the file has them: one between two solids, or
//! between two closed surfaces, is written for each and counts for each.
use std::collections::BTreeMap;

use scx_bodyq::{BodyqError, TightBox, tight_body_boxes};
use scx_brep::op::{Cx, Scratch};
use scx_brep::{Brep, Face, FaceId, FaceSide};
use scx_mass::{MassError, MassSpec, RelAccuracy, face_area_moment, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::extent3d::Extent3d;
use scx_num::interval::norm3_upper;
use scx_num::vector3d::{Point3, Vec3};
use scx_p21::exchange::{Instance, Param, Record};
use scx_p21::{P21Error, Writer};

use super::topology::in_surface_model;
use crate::validation::sums::{Total, known, norm};
use crate::validation::{Limits, Near};

pub(crate) mod assembly;
pub(crate) mod items;
pub(crate) mod meshes;

/// The name every geometric validation property carries.
const GEOMETRIC: &str = "geometric validation property";

/// The validation properties a part's bodies have, in millimetres.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Validation {
    /// The part (its index in the list written).
    pub part: usize,
    /// The volume of its solids, mm^3; `None` when it has none.
    pub volume: Option<f64>,
    /// The area of its faces, sheets included, mm^2: a face the file has twice, between two
    /// solids or between two closed surfaces, counts twice.
    pub area: f64,
    /// The centroid of its solids' volume; `None` when it has none.
    pub centroid: Option<[f64; 3]>,
    /// The area of its solids alone, mm^2; `None` when it has none.
    pub solid_area: Option<f64>,
    /// The area of its sheets alone, the faces the file has in surface models, mm^2: those with no
    /// material on either side, and a sheet inside a solid. `None` when it has none.
    pub sheet_area: Option<f64>,
    /// The centroid of its sheets' area; `None` when it has none.
    pub sheet_centroid: Option<[f64; 3]>,
    /// The box about all its bodies, by its least and its greatest corner; `None` when it could
    /// not be found ([`Omitted::Box`](super::Omitted::Box)) or not well enough
    /// ([`Omitted::InexactBox`](super::Omitted::InexactBox)).
    pub bounding_box: Option<[[f64; 3]; 2]>,
    /// How far each corner of the box may be from the true one, mm, which is a bound. Zero when
    /// there is none.
    pub bounding_box_error: f64,
    /// The integrator's error estimate of the volume.
    pub volume_error: f64,
    /// The integrator's error estimate of the area.
    pub area_error: f64,
    /// That of the solids' area.
    pub solid_area_error: f64,
    /// That of the sheets' area.
    pub sheet_area_error: f64,
    /// How far the centroid may be off, mm: the integrator's estimate and the rounding of the sums.
    /// Zero when there is none.
    pub centroid_error: f64,
    /// That of the sheets' centroid.
    pub sheet_centroid_error: f64,
    /// The diagonal of the box about the bodies, mm: what a centroid's error is held against, as
    /// where a point lies says nothing of its accuracy.
    pub size: f64,
    /// As [`scx_mass::Mass::owed`]: [`Owed::ScxRetry`] where a face was integrated by scx's own
    /// retry (PF1222). The writer has no result body to note it on, so it is reported here.
    pub owed: Option<Owed>,
    /// As [`scx_mass::Mass::area_owed`]: [`Owed::StripArea`] where the error of an area, the solids'
    /// or the sheets', is no bound.
    pub area_owed: Option<Owed>,
    /// As [`scx_mass::Mass::gaps_proved`]: whether the errors rest on proved gaps alone. The figures of
    /// a part where they don't are written, and owe [`Owed::FigureGaps`] in the file's provenance.
    pub gaps_proved: bool,
    /// As [`scx_mass::Mass::rounding_estimated`], of any of the bodies: whether the errors of the
    /// volume and the centroid leave out or estimate what the faces' stored places fail to meet
    /// by. It says nothing of the gaps (`gaps_proved`), is so for nearly every part, and stands
    /// here only: the file states a figure and no error.
    pub rounding_estimated: bool,
}

/// Whether [`mass`] has `f` in a body's area: not where it has material on both sides, between two
/// solids or as a sheet inside one.
fn in_mass(f: Face<'_>) -> bool {
    FaceSide::BOTH
        .iter()
        .any(|&side| !f.shell(side).region().is_solid())
}

/// The volume or the area of some bodies or faces, and its first moment about a reference.
#[derive(Clone, Copy, Default)]
struct Moment {
    amount: Total,
    first: [Total; 3],
    /// Whether there is any body or face.
    any: bool,
}

impl Moment {
    /// Adds `times` times an amount and its moment, each with its error estimate.
    fn add(&mut self, times: f64, amount: [f64; 2], first: [Vec3; 2]) {
        self.amount.add(times, amount[0], amount[1]);
        let [x, error] = first.map(|v| [v.x, v.y, v.z]);
        for (sum, (x, error)) in self.first.iter_mut().zip(x.into_iter().zip(error)) {
            sum.add(times, x, error);
        }
        self.any = true;
    }

    /// An amount and its first moment about a point, `by` from the point asked, each with its
    /// error: the moment about the point asked. The amount does not change.
    fn carried(by: Vec3, amount: [f64; 2], first: [Vec3; 2]) -> [Vec3; 2] {
        let [value, error] = amount;
        let axis = |by: f64, first: f64, off: f64| {
            let lever = by * value;
            let sum = first + lever;
            // `by` is one rounding, the product a second, the sum a third.
            let rounded = f64::EPSILON * (lever.abs() + sum.abs());
            (sum, off + by.abs() * error + rounded)
        };
        let [f, e] = first;
        let (x, y, z) = (
            axis(by.x, f.x, e.x),
            axis(by.y, f.y, e.y),
            axis(by.z, f.z, e.z),
        );
        [Vec3::new(x.0, y.0, z.0), Vec3::new(x.1, y.1, z.1)]
    }

    /// The amount; `None` for no face.
    fn value(&self) -> Option<f64> {
        self.any.then_some(self.amount.value)
    }

    /// The centroid, `about` being the reference, and how far it may be off; `None` for no amount.
    fn centroid(&self, about: Point3) -> Option<([f64; 3], f64)> {
        let Total { value, error } = self.amount;
        if value.is_nan() || value <= 0.0 {
            return None;
        }
        let axis = |sum: Total, about: f64| {
            let from = sum.value / value;
            let at = about + from;
            let off = (sum.error + from.abs() * error) / (value - error);
            (at, off + f64::EPSILON * (from.abs() + at.abs()))
        };
        let [x, y, z] = self.first;
        let [x, y, z] = [axis(x, about.x), axis(y, about.y), axis(z, about.z)];
        let off = if error < value {
            norm([x.1, y.1, z.1])
        } else {
            f64::INFINITY
        };
        Some(([x.0, y.0, z.0], off))
    }
}

/// The sums of a part's bodies, each with its faces as they were written (one written twice is
/// there twice).
pub(crate) fn totals<'b>(
    part: usize,
    bodies: impl IntoIterator<Item = (&'b Brep, &'b [(FaceId, u64)])> + Clone,
    accuracy: RelAccuracy,
    scratch: &mut Scratch,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Validation, MassError> {
    // Each body is measured about its own middle, where a mass is known best: about a point far
    // from it a volume is known no better than the faces' rounding times the distance (row
    // PF10174). Its first moments are then carried to the bodies' middle; about the origin those
    // of a part far from it would be known no better than its area times the distance.
    let boxes = bodies.clone().into_iter();
    let about_all = (boxes.filter_map(|(b, _)| b.bounding_box())).reduce(Extent3d::union);
    let about = about_all.map_or(Point3::ORIGIN, |b| b.mid());
    let size = about_all.map_or(0.0, |b| norm((b.max() - b.min()).to_array()));
    let (mut owed, mut area_owed, mut gaps_proved) = (None, None, true);
    let mut rounding_estimated = false;
    let mut volume = Moment::default();
    // Added up apart: the smaller of the two is lost in the digits of their sum.
    let (mut solids, mut sheets) = (Moment::default(), Moment::default());
    for (b, written) in bodies.into_iter().filter(|(b, _)| b.faces().len() > 0) {
        let own_middle = b.bounding_box().map_or(about, |b| b.mid());
        let by = own_middle - about;
        // The middle of the only body: nothing to carry, to the bit.
        let carried = |amount: [f64; 2], first: [Vec3; 2]| {
            if by.length() > 0.0 {
                Moment::carried(by, amount, first)
            } else {
                first
            }
        };
        let spec = MassSpec::new(accuracy).with_about(own_middle);
        let m = mass(b, &spec, scratch, budget, stop)?;
        let amount = [m.volume, m.error.volume];
        volume.add(1.0, amount, carried(amount, [m.first, m.error.first]));
        owed = owed.or(m.owed);
        area_owed = area_owed.or(m.area_owed);
        gaps_proved &= m.gaps_proved;
        rounding_estimated |= m.rounding_estimated;
        let mut skin = |f: Face<'_>, times: f64, area: [f64; 2], first: [Vec3; 2]| {
            let skin = if in_surface_model(f) {
                &mut sheets
            } else {
                &mut solids
            };
            skin.add(times, area, carried(area, first));
        };
        // The body's own area is that of some of its faces, once each: taken as it is where they
        // are all of one kind.
        let own = b.faces().find(|&f| in_mass(f)).filter(|&one| {
            let kind = in_surface_model(one);
            let mut own = b.faces().filter(|&f| in_mass(f));
            own.all(|f| in_surface_model(f) == kind)
        });
        if let Some(one) = own {
            let first = [m.area_first, m.error.area_first];
            skin(one, 1.0, [m.area, m.error.area], first);
        }
        let mut times: BTreeMap<FaceId, u32> = BTreeMap::new();
        for (id, _) in written {
            *times.entry(*id).or_default() += 1;
        }
        for (id, times) in times {
            let Some(face) = b.face(id) else { continue };
            let counted = u32::from(own.is_some() && in_mass(face));
            let more = f64::from(times.saturating_sub(counted));
            if more > 0.0 {
                let m = face_area_moment(face, own_middle, accuracy, scratch, budget, stop)?;
                let area = m.area;
                skin(
                    face,
                    more,
                    [area.value, area.error],
                    [m.first, m.first_error],
                );
                owed = owed.or(area.owed);
                // Not known from the body where it leaves the face out.
                area_owed = area_owed.or(area.area_owed);
                gaps_proved &= area.gaps_proved;
            }
        }
    }
    let (centroid, sheet_centroid) = (volume.centroid(about), sheets.centroid(about));
    Ok(Validation {
        part,
        volume: centroid.map(|_| volume.amount.value),
        area: solids.amount.value + sheets.amount.value,
        centroid: centroid.map(|c| c.0),
        solid_area: solids.value(),
        sheet_area: sheets.value(),
        sheet_centroid: sheet_centroid.map(|c| c.0),
        bounding_box: None,
        bounding_box_error: 0.0,
        volume_error: volume.amount.error,
        area_error: solids.amount.error + sheets.amount.error,
        solid_area_error: solids.amount.error,
        sheet_area_error: sheets.amount.error,
        centroid_error: centroid.map_or(0.0, |c| c.1),
        sheet_centroid_error: sheet_centroid.map_or(0.0, |c| c.1),
        size,
        owed,
        area_owed,
        gaps_proved,
        rounding_estimated,
    })
}

/// How far a corner of the box written may be from the true one, in millimetres, where the
/// accuracy asked allows less: the certified box is grown by the body's zone (0.00001 mm) and by
/// the accuracies its faces and edges record.
const CORNER: f64 = 1e-3;

/// A part's box, and how far each of its corners may be from the true one.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Bounds {
    /// The least and the greatest corner, by the values the bodies' points reach.
    pub corners: [[f64; 3]; 2],
    /// A bound: the true box is inside the certified one, and holds points proved to be the
    /// body's ([`TightBox::inner_error`]).
    pub error: f64,
}

impl Bounds {
    /// Whether it is known well enough to be stated: to [`CORNER`], or `accuracy` of its diagonal
    /// where that is more, and never to less than a reader compares by
    /// ([`Limits::PRACTICE`]).
    pub(crate) fn stands(&self, accuracy: RelAccuracy) -> bool {
        stands(self.corners, self.error, accuracy, Limits::PRACTICE.corner)
    }
}

/// Whether a point of something with this box, off by `error` at most, is known well enough to be
/// stated ([`Bounds::stands`]), where a reader compares it by `limit`.
fn stands(corners: [[f64; 3]; 2], error: f64, accuracy: RelAccuracy, limit: Near) -> bool {
    let [[ax, ay, az], [bx, by, bz]] = corners;
    let size = norm([bx - ax, by - ay, bz - az]);
    // None for a box too large to say how large.
    let read = limit.of(size);
    error.is_finite()
        && read.is_some_and(|read| error <= CORNER.max(accuracy.get() * size).min(read))
}

/// The box about a part's bodies; `None` when they have no face.
pub(crate) fn bounds(bodies: &[&Brep], cx: &mut Cx<'_>) -> Result<Option<Bounds>, BodyqError> {
    let mut all: Option<TightBox> = None;
    for b in bodies.iter().filter(|b| b.faces().len() > 0) {
        let one = tight_body_boxes(b, cx)?;
        all = Some(all.map_or(one, |all| all.union(one)));
    }
    Ok(all.map(|all| {
        let corner = |p: Point3| [p.x, p.y, p.z];
        let [low, high] = all.inner_error().map(norm3_upper);
        Bounds {
            corners: [corner(all.inner.min()), corner(all.inner.max())],
            error: low.max(high),
        }
    }))
}

/// Whether the estimate of each value is within `accuracy` of it: what the figures are written on.
/// Not where the error of an area, of the solids or of the sheets, may miss a fold in a gap (row
/// PF7143). A gap that is only sampled does not keep them out: the provenance states it (row
/// PF8739). A centroid is held against the size of the bodies, as the practice's own limit for it is
/// (section 4.13.3).
pub(crate) fn within(v: &Validation, accuracy: RelAccuracy) -> bool {
    let values = [
        (v.volume, v.volume_error),
        (v.solid_area, v.solid_area_error),
        (v.sheet_area, v.sheet_area_error),
    ];
    let centroids = [
        (v.centroid, v.centroid_error),
        (v.sheet_centroid, v.sheet_centroid_error),
    ];
    let near = |x: f64, error: f64| known(error, x, accuracy.get());
    v.area_owed.is_none()
        && (values.into_iter()).all(|(value, error)| value.is_none_or(|x| near(x, error)))
        && (centroids.into_iter()).all(|(c, error)| {
            c.is_none_or(|c| c.iter().all(|x| x.is_finite()) && near(v.size, error))
        })
}

fn s(text: &str) -> Param {
    Param::Str(text.to_owned())
}

fn r(id: u64) -> Param {
    Param::Ref(id)
}

/// The file's length unit to the power `exponent`, as the `kind` (`VOLUME_UNIT`, `AREA_UNIT`) it
/// is, shared.
pub(crate) fn derived(w: &mut Writer, kind: &str, exponent: f64) -> Result<u64, P21Error> {
    let length = super::length_unit(w)?;
    power(w, length, kind, exponent)
}

/// The length unit `#length` to the power `exponent`, as the `kind` it is, shared.
pub(crate) fn power(
    w: &mut Writer,
    length: u64,
    kind: &str,
    exponent: f64,
) -> Result<u64, P21Error> {
    let element = w.add(Instance::simple(
        "DERIVED_UNIT_ELEMENT",
        vec![r(length), Param::Real(exponent)],
    ))?;
    let mut records = vec![
        Record::new("DERIVED_UNIT", vec![Param::List(vec![r(element)])]),
        Record::new(kind, vec![]),
    ];
    records.sort_by(|a, b| a.name.cmp(&b.name));
    w.add(Instance::complex(records))
}

/// A property to write.
struct Property<'a> {
    /// The name of the property's family ([`GEOMETRIC`]).
    family: &'a str,
    /// What it is of: a shape, or an assembly's definition (entity id).
    of: u64,
    /// The property's description.
    description: &'a str,
    /// Its representation's name.
    name: &'a str,
    /// The items that state it (entity ids).
    items: &'a [u64],
    /// The context of its units (entity id).
    ctx: u64,
}

/// Writes `p` and its representation.
fn property(w: &mut Writer, p: &Property<'_>) -> Result<(), P21Error> {
    let rep = w.add_distinct(Instance::simple(
        "REPRESENTATION",
        vec![
            s(p.name),
            Param::List(p.items.iter().map(|i| r(*i)).collect()),
            r(p.ctx),
        ],
    ))?;
    let pd = w.add_distinct(Instance::simple(
        "PROPERTY_DEFINITION",
        vec![s(p.family), s(p.description), r(p.of)],
    ))?;
    w.add_distinct(Instance::simple(
        "PROPERTY_DEFINITION_REPRESENTATION",
        vec![r(pd), r(rep)],
    ))
    .map(|_| ())
}

/// The point named `name` at `c`, in millimetres.
fn point(w: &mut Writer, name: &str, c: [f64; 3]) -> Result<u64, P21Error> {
    w.add_distinct(Instance::simple(
        "CARTESIAN_POINT",
        vec![
            s(name),
            Param::List(c.map(|x| Param::Real(w.length(x))).to_vec()),
        ],
    ))
}

/// Writes the geometric property `description` of `of`, whose representation `name` has `item`.
fn value_of(
    w: &mut Writer,
    of: u64,
    description: &str,
    name: &str,
    item: u64,
    ctx: u64,
) -> Result<(), P21Error> {
    let p = Property {
        family: GEOMETRIC,
        of,
        description,
        name,
        items: &[item],
        ctx,
    };
    property(w, &p)
}

/// The item that states an area (mm²), of sheets or of solids.
fn area_item(w: &mut Writer, sheets: bool, area: f64) -> Result<u64, P21Error> {
    let name = if sheets {
        "independent surface area measure"
    } else {
        "surface area measure"
    };
    measure_item(w, name, area)
}

/// The item named `name` that states an area (mm²).
fn measure_item(w: &mut Writer, name: &str, area: f64) -> Result<u64, P21Error> {
    let unit = derived(w, "AREA_UNIT", 2.0)?;
    w.add_distinct(Instance::simple(
        "MEASURE_REPRESENTATION_ITEM",
        vec![
            s(name),
            Param::typed("AREA_MEASURE", Param::Real(w.area(area))),
            r(unit),
        ],
    ))
}

/// Writes the box of the part `name`, by its least and its greatest corner, on its
/// `PRODUCT_DEFINITION_SHAPE` `pds`, in the context `ctx`.
pub(crate) fn state_box(
    w: &mut Writer,
    [low, high]: [[f64; 3]; 2],
    name: &str,
    pds: u64,
    ctx: u64,
) -> Result<(), P21Error> {
    let low = point(w, BOX_CORNER, low)?;
    let high = point(w, BOX_CORNER, high)?;
    let p = Property {
        family: GEOMETRIC,
        of: pds,
        description: &format!("bounding box of {name}"),
        name: "bounding box",
        items: &[low, high],
        ctx,
    };
    property(w, &p)
}

/// Writes the totals of `v` on `of`, the shape of a part or some of it, `name` in words.
pub(crate) fn state(
    w: &mut Writer,
    v: &Validation,
    name: &str,
    of: u64,
    ctx: u64,
) -> Result<(), P21Error> {
    let state = |w: &mut Writer, what: &str, rep_name: &str, item: u64| {
        value_of(w, of, &format!("{what} of {name}"), rep_name, item, ctx)
    };
    if let Some(volume) = v.volume {
        let unit = derived(w, "VOLUME_UNIT", 3.0)?;
        let item = w.add_distinct(Instance::simple(
            "MEASURE_REPRESENTATION_ITEM",
            vec![
                s("volume measure"),
                Param::typed("VOLUME_MEASURE", Param::Real(w.volume(volume))),
                r(unit),
            ],
        ))?;
        state(w, "volume", "volume", item)?;
    }
    // A part of no face at all has an area too: none.
    let none = v.sheet_area.is_none().then_some(0.0);
    if let Some(solids) = v.solid_area.or(none) {
        let item = area_item(w, false, solids)?;
        state(w, "area", "surface area", item)?;
    }
    if let Some(c) = v.centroid {
        let item = point(w, "centre point", c)?;
        state(w, "centroid", "centroid", item)?;
    }
    if let Some(sheets) = v.sheet_area {
        let item = area_item(w, true, sheets)?;
        state(w, "sheet area", "independent surface area", item)?;
    }
    if let Some(c) = v.sheet_centroid {
        let item = point(w, "surface centre point", c)?;
        state(w, "sheet centroid", SHEET_CENTROID, item)?;
    }
    Ok(())
}

/// The name of each corner of a bounding box.
const BOX_CORNER: &str = "bounding box corner point";

/// The name of the representation of a sheet's centroid.
const SHEET_CENTROID: &str = "independent surface centroid";

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    /// What rounding alone takes is in the error, those of the integrals being zero: a third of a
    /// centroid at 1e16 and a third.
    #[test]
    fn what_rounding_takes_is_in_a_centroids_error() {
        let mut third = Moment::default();
        third.add(1.0, [3.0, 0.0], [Vec3::new(1.0, 0.0, 0.0), Vec3::ZERO]);
        let (at, error) = third.centroid(Point3::new(1e16, 0.0, 0.0)).unwrap();
        let off = (at[0] - 1e16 - 1.0 / 3.0).abs();
        assert!(off > 0.1 && off <= error, "{off} {error}");
    }
}
