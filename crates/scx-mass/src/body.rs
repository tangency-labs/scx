// Written for solidcorex. Apache-2.0.
//! The body's sums: each face integrated about its own reference, moved to the body's
//! reference by the exact binomial shift, and added in face id order.

use scx_brep::op::Scratch;
use scx_brep::{Brep, Entity, Face, FaceSide};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::vector3d::{Point3, Vec3};

use crate::axial::Axial;
use crate::error::{MassError, MassRefusal, MassUnsupported};
use crate::face::{FaceIntegral, debt, fail, meets, reference, rim};
use crate::guard::Shells;
use crate::integrand::{FIRST_MONOMIAL, Set, monomial, shift};
use crate::kronrod::{MAX_COMPONENTS, Meter};
use crate::memo;
use crate::rounding::{Sum, gamma};
use crate::spec::{AreaMoment, Estimate, Mass, MassErrors, MassSpec, RelAccuracy, Sym3};

/// Whether the region on `side` of `face` is solid.
fn solid(face: Face<'_>, side: FaceSide) -> bool {
    face.shell(side).region().is_solid()
}

/// The sign a face's flux counts with in the volume: `+1` with the solid behind it (the
/// natural normal points out of the solid), `-1` with it in front, `0` between two solids or
/// two voids.
pub(crate) fn volume_sign(face: Face<'_>) -> f64 {
    f64::from(i8::from(solid(face, FaceSide::Back)) - i8::from(solid(face, FaceSide::Front)))
}

/// Whether a face counts in the area: every face but one between two solid regions.
pub(crate) fn counts_in_area(face: Face<'_>) -> bool {
    !(solid(face, FaceSide::Back) && solid(face, FaceSide::Front))
}

/// The body's reference: its box's middle on the grid, or `about`.
fn body_reference(body: &Brep, about: Option<Point3>) -> Result<Point3, MassError> {
    if let Some(p) = about {
        return if p.x.is_finite() && p.y.is_finite() && p.z.is_finite() {
            Ok(p)
        } else {
            Err(MassError::Refused(MassRefusal::BadReference))
        };
    }
    if let Some(b) = body.bounding_box() {
        return Ok(reference(b.mid(), b.max_length()));
    }
    // No box: name the face that has none (the first face when the body's box fails
    // otherwise); a body with no face is measured about the origin.
    let mut faces = body.faces();
    let first = faces.clone().next();
    match faces.find(|f| f.bounding_box().is_none()).or(first) {
        Some(f) => Err(MassError::Unsupported(MassUnsupported::NoBox {
            at: Entity::from(f.id()),
        })),
        None => Ok(Point3::new(0.0, 0.0, 0.0)),
    }
}

/// [`Axial::of`], each record it reads charged.
fn axial(body: &Brep, meter: &mut Meter<'_>) -> Result<Option<Axial>, MassError> {
    let Some(first) = body.faces().next() else {
        return Ok(None);
    };
    Axial::of(body, || meter.charge_aside(1)).map_err(|f| fail(Entity::from(first.id()), f))
}

/// [`Axial::restore`] of `f`'s integral `r` in a body with the axial patch `a`. Where the body's
/// uses record gaps, the patch's edges are read where they stand, in the world: its area, how far
/// the edges are off its surface, and what the strips between can carry of the volume.
fn on_axis(
    a: &Axial,
    f: Face<'_>,
    (set, accuracy): (Set, f64),
    about: Point3,
    r: &mut FaceIntegral,
    scratch: &mut Scratch,
    meter: &mut Meter<'_>,
) -> Result<Vec3, MassError> {
    if !a.open(f) {
        return Ok(a.restore(f, set, about, r.strips, r));
    }
    let world = memo::integrate_on(f, Set::Area, accuracy, scratch, meter, None)?;
    let to = a.restore(f, set, about, world.strips, r);
    Axial::close(set, &world, r);
    Ok(to)
}

/// The distance from `about` to the farthest corner of the body's box, rounded up.
fn reach(body: &Brep, about: Point3) -> f64 {
    body.bounding_box().map_or(f64::INFINITY, |b| {
        let (lo, hi) = (b.min() - about, b.max() - about);
        let far = Vec3::new(
            lo.x.abs().max(hi.x.abs()),
            lo.y.abs().max(hi.y.abs()),
            lo.z.abs().max(hi.z.abs()),
        );
        far.length() * (1.0 + gamma(8))
    })
}

/// [`Estimate::reached`]: where the error holds what a trim may pass by an estimate alone it is never
/// said to be reached, however small that is beside the body.
fn reached(accuracy: RelAccuracy, value: f64, error: f64, owed: Option<Owed>) -> bool {
    owed != Some(Owed::MissedRun) && accuracy.holds(value, error)
}

/// The volume enclosed by the solid regions, with its error estimate: the integration's own.
/// What the operations that made the body left out of it is [`Mass::removed`] and
/// [`Mass::removed_owed`], or the body's own `Brep::removed` and `Brep::noted`.
///
/// `scratch` holds the memo of face integrals (the `memo` module): a face integrated
/// before with the same bits is read from it, its recorded work charged, with the same
/// bits as a recompute.
///
/// # Errors
///
/// [`MassError`]: a face with no box or a winding this method does not close
/// (`Unsupported`), the budget, the stop flag, and the integrator's defects. A shell
/// whose estimate contradicts its region calls the certified sign ([`crate::outward`]):
/// [`MassRefusal::NotOutward`] for a body set inside out, its errors, or
/// [`MassDefect::EstimateMissed`](crate::MassDefect::EstimateMissed) when it is outward.
pub fn volume(
    body: &Brep,
    accuracy: RelAccuracy,
    scratch: &mut Scratch,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Estimate, MassError> {
    let about = body_reference(body, None)?;
    let mut meter = Meter::new(budget, stop);
    let axial = axial(body, &mut meter)?;
    let (mut value, mut error, mut owed) = (Sum::default(), 0.0, None);
    let (mut gaps_proved, mut rounding_estimated) = (true, false);
    let mut shells = Shells::default();
    for f in body.faces() {
        let sign = volume_sign(f);
        if sign == 0.0 {
            shells.skip(f);
            continue;
        }
        let native = axial.as_ref().and_then(|a| a.native(f));
        let acc = accuracy.get();
        let mut r = memo::integrate_on(f, Set::Volume, acc, scratch, &mut meter, native)?;
        let to = match &axial {
            Some(a) => on_axis(a, f, (Set::Volume, acc), about, &mut r, scratch, &mut meter)?,
            None => r.reference - about,
        };
        shift(Set::Volume, to, &mut r.value, &mut r.error);
        value.add(sign * r.value[1]);
        error += r.error[1];
        owed = debt(owed, r.owed.or_else(|| f.surface().rests_on()));
        gaps_proved &= r.gaps_proved;
        rounding_estimated |= meets(f);
        shells.add(f, r.value[1], r.error[1]);
    }
    shells.check(body, scratch, budget, stop)?;
    let (value, error) = (value.value(), error + value.bound());
    Ok(Estimate {
        value,
        error,
        reached: reached(accuracy, value, error, owed),
        edges: 0.0,
        gaps_proved,
        rounding_estimated,
        area_owed: None,
        owed,
    })
}

/// An estimate of the volume `shell` bounds, by its faces' integrals about the body's
/// reference (no bound comes with it), and the sum of its faces' |flux|: the pin's
/// `shell_volume_estimate` (`solidcore_step::kernel`), whose caller may keep the sides a shell
/// is read with on it when the volume is that side's by a share of the flux, never turn one
/// (`scx_step`'s orientation under Sample, row PF4357). A face the shell lies on both sides
/// of counts nothing.
///
/// # Errors
///
/// As [`volume`]; [`MassRefusal::NoShell`] for a shell the body does not hold.
pub fn shell_estimate(
    body: &Brep,
    shell: scx_brep::ShellId,
    accuracy: RelAccuracy,
    scratch: &mut Scratch,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(f64, f64), MassError> {
    let about = body_reference(body, None)?;
    let mut meter = Meter::new(budget, stop);
    let (mut value, mut flux) = (Sum::default(), Sum::default());
    for (f, w) in crate::enclose::shell_weights(body, shell)? {
        let mut r = memo::integrate(f, Set::Volume, accuracy.get(), scratch, &mut meter)?;
        shift(Set::Volume, r.reference - about, &mut r.value, &mut r.error);
        let v = w * r.value[1];
        value.add(v);
        flux.add(v.abs());
    }
    Ok((value.value(), flux.value()))
}

/// The boundary's area: every face but those between two solid regions, sheets included.
/// Each face's is its surface's up to its edges, wherever its trims run beside them; how far the
/// edges stand off the surfaces is beside the error ([`Estimate::edges`]).
///
/// # Errors
///
/// As [`volume`].
pub fn area(
    body: &Brep,
    accuracy: RelAccuracy,
    scratch: &mut Scratch,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Estimate, MassError> {
    let mut meter = Meter::new(budget, stop);
    let (mut value, mut error, mut edges, mut owed) = (Sum::default(), 0.0, 0.0, None);
    let (mut gaps_proved, mut area_owed) = (true, None);
    for f in body.faces().filter(|&f| counts_in_area(f)) {
        let r = memo::integrate(f, Set::Area, accuracy.get(), scratch, &mut meter)?;
        value.add(r.value[0]);
        error += r.error[0];
        edges += r.edges;
        owed = debt(owed, r.owed.or_else(|| f.surface().rests_on()));
        gaps_proved &= r.gaps_proved;
        area_owed = area_owed.or(r.area_owed);
    }
    let (value, error) = (value.value(), error + value.bound());
    Ok(Estimate {
        value,
        error,
        reached: reached(accuracy, value, error, owed),
        edges,
        gaps_proved,
        rounding_estimated: false,
        area_owed,
        owed,
    })
}

/// One face's area.
///
/// # Errors
///
/// As [`volume`], for the face.
pub fn face_area(
    face: Face<'_>,
    accuracy: RelAccuracy,
    scratch: &mut Scratch,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Estimate, MassError> {
    let mut meter = Meter::new(budget, stop);
    let r = memo::integrate(face, Set::Area, accuracy.get(), scratch, &mut meter)?;
    Ok(Estimate {
        value: r.value[0],
        error: r.error[0],
        reached: reached(accuracy, r.value[0], r.error[0], r.owed),
        edges: r.edges,
        gaps_proved: r.gaps_proved,
        rounding_estimated: false,
        area_owed: r.area_owed,
        owed: r.owed.or_else(|| face.surface().rests_on()),
    })
}

/// One face's area and that area's first moment about `about`: what the face adds to
/// [`Mass::area`] and [`Mass::area_first`], whatever is on its sides. A face [`mass`] measured at
/// `accuracy` is read from the memo.
///
/// # Errors
///
/// As [`volume`], for the face; [`MassRefusal::BadReference`] for `about`.
pub fn face_area_moment(
    face: Face<'_>,
    about: Point3,
    accuracy: RelAccuracy,
    scratch: &mut Scratch,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<AreaMoment, MassError> {
    if !(about.x.is_finite() && about.y.is_finite() && about.z.is_finite()) {
        return Err(MassError::Refused(MassRefusal::BadReference));
    }
    let mut meter = Meter::new(budget, stop);
    let mut r = memo::integrate(face, Set::Full, accuracy.get(), scratch, &mut meter)?;
    shift(Set::Full, r.reference - about, &mut r.value, &mut r.error);
    let area = Estimate {
        value: r.value[0],
        error: r.error[0],
        reached: reached(accuracy, r.value[0], r.error[0], r.owed),
        edges: r.edges,
        gaps_proved: r.gaps_proved,
        rounding_estimated: false,
        area_owed: r.area_owed,
        owed: r.owed,
    };
    Ok(AreaMoment {
        area,
        first: Vec3::new(r.value[1], r.value[2], r.value[3]),
        first_error: Vec3::new(r.error[1], r.error[2], r.error[3]),
    })
}

/// `(size + away)^p - size^p`, as a sum of terms at least zero: the difference of the powers
/// themselves would lose an `away` far below `size`.
fn farther(size: f64, away: f64, p: u32) -> f64 {
    let far = size + away;
    let (mut more, mut power) = (0.0, 1.0);
    for _ in 0..p {
        more = more * far + power * away;
        power *= size;
    }
    more
}

/// The body's mass properties ([`Mass`]) as `spec` asks.
///
/// The body's own middle, the default, is the accurate point. A volume is a flux, and about a
/// point given ([`MassSpec::with_about`]) `h` outside the body's box it moves by what the faces
/// fail to meet by, times the edges' length, times `h`; the moments by further powers of `h`.
/// The value is left to show that, and what `h` adds is in the stated errors.
///
/// The stated error covers the integration, the evaluation's rounding, each face's stored place
/// and the recorded gaps. Of what the stored faces fail to meet by from rounding alone it holds
/// an estimate of the part `h` adds and nothing of the part that is there about any point, the
/// box's included: [`Mass::rounding_estimated`]. So a volume that moves with the point by more
/// than is stated does not show by itself that a gap is unrecorded.
///
/// # Errors
///
/// [`MassRefusal::BadDensity`] and [`MassRefusal::BadReference`] for the spec; otherwise
/// as [`volume`], the guard included.
pub fn mass(
    body: &Brep,
    spec: &MassSpec,
    scratch: &mut Scratch,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Mass, MassError> {
    let density = spec.density;
    if !(density.is_finite() && density > 0.0) {
        return Err(MassError::Refused(MassRefusal::BadDensity {
            value: density,
        }));
    }
    let about = body_reference(body, spec.about)?;
    // About a point outside the body, what is open between the faces counts by its distance.
    let lever = match (spec.about, body.bounding_box()) {
        (Some(p), Some(b)) => Some((b.min_distance_to_point(p), b.max_length())),
        _ => None,
    };
    let mut meter = Meter::new(budget, stop);
    let axial = axial(body, &mut meter)?;
    let mut sums = [Sum::default(); MAX_COMPONENTS];
    let mut sum_err = [0.0; MAX_COMPONENTS];
    let mut shells = Shells::default();
    let (mut owed, mut area_edges, mut gaps_proved) = (None, 0.0, true);
    let (mut area_owed, mut rounding_estimated) = (None, false);
    let vi = monomial([0, 0, 1]);
    for f in body.faces() {
        let sign = volume_sign(f);
        let in_area = counts_in_area(f);
        if sign == 0.0 {
            shells.skip(f);
        }
        if sign == 0.0 && !in_area {
            continue;
        }
        let native = axial.as_ref().and_then(|a| a.native(f));
        let acc = spec.accuracy.get();
        let mut r = memo::integrate_on(f, Set::Full, acc, scratch, &mut meter, native)?;
        let to = match &axial {
            Some(a) => on_axis(a, f, (Set::Full, acc), about, &mut r, scratch, &mut meter)?,
            None => r.reference - about,
        };
        shift(Set::Full, to, &mut r.value, &mut r.error);
        rounding_estimated |= sign != 0.0 && meets(f);
        if let Some((away, size)) = lever.filter(|&(away, _)| sign != 0.0 && away > 0.0) {
            // On a memo hit as well: the entry holds the integral alone.
            let open = rim(f, &mut meter)?;
            let powers = Set::Full.powers();
            for (e, &p) in r.error.iter_mut().zip(&powers).skip(FIRST_MONOMIAL) {
                *e += open * farther(size, away, p);
            }
        }
        owed = debt(owed, r.owed.or_else(|| f.surface().rests_on()));
        gaps_proved &= r.gaps_proved;
        if in_area {
            area_edges += r.edges;
            area_owed = area_owed.or(r.area_owed);
        }
        if sign != 0.0 {
            let at = |a: &[f64; MAX_COMPONENTS]| a.get(vi).copied().unwrap_or(0.0);
            shells.add(f, at(&r.value), at(&r.error));
        }
        for (i, ((s, e), (v, ve))) in sums
            .iter_mut()
            .zip(sum_err.iter_mut())
            .zip(r.value.iter().zip(&r.error))
            .enumerate()
        {
            let w = if i < FIRST_MONOMIAL {
                f64::from(u8::from(in_area))
            } else {
                sign
            };
            s.add(w * v);
            *e += w.abs() * ve;
        }
    }
    shells.check(body, scratch, budget, stop)?;
    let guard = shells.margin(body);
    let mut sum = [0.0; MAX_COMPONENTS];
    for ((v, e), s) in sum.iter_mut().zip(sum_err.iter_mut()).zip(&sums) {
        *v = s.value();
        *e += s.bound();
    }
    // A division by 3 rounds: one more rounding of the quotient.
    let m = |a: [u8; 3], c: f64| {
        let i = monomial(a);
        let at = |a: &[f64; MAX_COMPONENTS]| a.get(i).copied().unwrap_or(0.0);
        let q = at(&sum) / c;
        (q, at(&sum_err) / c + gamma(1) * q.abs())
    };
    let (volume, e_volume) = m([0, 0, 1], 1.0);
    let (fx, efx) = m([1, 0, 1], 1.0);
    let (fy, efy) = m([0, 1, 1], 1.0);
    let (fz, efz) = m([0, 0, 2], 2.0);
    let (xx, exx) = m([2, 0, 1], 1.0);
    let (yy, eyy) = m([0, 2, 1], 1.0);
    let (zz, ezz) = m([0, 0, 3], 3.0);
    let (xy, exy) = m([1, 1, 1], 1.0);
    let (yz, eyz) = m([0, 1, 2], 2.0);
    let (zx, ezx) = m([1, 0, 2], 2.0);
    Ok(Mass {
        about,
        density,
        volume,
        first: Vec3::new(fx, fy, fz),
        second: Sym3 {
            xx,
            yy,
            zz,
            yz,
            zx,
            xy,
        },
        area: sum[0],
        area_edges,
        gaps_proved,
        rounding_estimated,
        area_owed,
        area_first: Vec3::new(sum[1], sum[2], sum[3]),
        error: MassErrors {
            volume: e_volume,
            first: Vec3::new(efx, efy, efz),
            second: Sym3 {
                xx: exx,
                yy: eyy,
                zz: ezz,
                yz: eyz,
                zx: ezx,
                xy: exy,
            },
            area: sum_err[0],
            area_first: Vec3::new(sum_err[1], sum_err[2], sum_err[3]),
        },
        reach: reach(body, about),
        guard,
        removed: removed_bound(body),
        removed_owed: removed_owed(body),
        owed,
    })
}

/// Why [`removed_bound`]'s sum is no bound, if it is none: what it may hold no figure for first (a
/// lens, or a film between two nets, whichever the body notes first), then the first record whose
/// figure is an estimate.
fn removed_owed(body: &Brep) -> Option<Owed> {
    let missing = body
        .noted()
        .iter()
        .filter_map(Basis::owed)
        .find(|o| matches!(o, Owed::LensBound | Owed::FilmReadApart));
    missing.or_else(|| body.removed().iter().find_map(|r| r.owed))
}

/// The most the operations that made `body` may have moved its volume by leaving out
/// features thinner than the resolution: the sum of the recorded bounds (PF2791). A flat a
/// round took whole (`Removal::Rounded`) records bound 0, so it adds nothing. An estimate among
/// them is summed as it stands, and [`removed_owed`] says so.
fn removed_bound(body: &Brep) -> f64 {
    let mut sum = Sum::default();
    for r in body.removed() {
        sum.add(r.bound);
    }
    sum.value() + sum.bound()
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic, clippy::float_cmp)]

    use super::{farther, mass, reached};
    use crate::error::MassError;
    use crate::face::rim;
    use crate::kronrod::Meter;
    use crate::{MassSpec, RelAccuracy};
    use scx_brep::Document;
    use scx_brep::op::Scratch;
    use scx_num::budget::{Budget, Stop};
    use scx_num::cert::Owed;
    use scx_testkit::bodies::{Kind, generate};

    /// A point a hair outside the box adds its hair (PF10375): the powers' difference loses one
    /// below half a last place of the size, and all of it.
    #[test]
    fn a_hair_outside_the_box_is_not_lost() {
        let (size, hair) = (4096.0_f64, 1.0 / 4_398_046_511_104.0);
        assert_eq!((size + hair) * (size + hair) - size * size, 0.0);
        let square = size * size;
        for (p, want) in [
            (0, 0.0),
            (1, hair),
            (2, 2.0 * size * hair),
            (3, 3.0 * square * hair),
        ] {
            assert_eq!(farther(size, hair, p), want, "power {p}");
        }
        // far out it is the plain difference
        assert_eq!(farther(2.0, 6.0, 3), 512.0 - 8.0);
    }

    /// PF12234: a missed run beside a body it is nothing to, by its estimate, is no accuracy reached.
    /// A retry's debt says nothing of that.
    #[test]
    fn what_owes_a_missed_run_is_never_reached() {
        let asked = RelAccuracy::new(1e-6).unwrap();
        for (owed, want) in [
            (None, true),
            (Some(Owed::ScxRetry), true),
            (Some(Owed::MissedRun), false),
        ] {
            assert_eq!(reached(asked, 1.0, 1e-9, owed), want);
            assert!(!reached(asked, 1.0, 1e-3, owed));
            let made = generate(Kind::Block, 0, 1).unwrap().draft;
            let (body, _) = made
                .finish(&Document::default())
                .map_err(|u| u.cause)
                .unwrap();
            let (spec, stop) = (MassSpec::new(asked), Stop::new());
            let mut budget = Budget::unlimited();
            let whole = mass(&body, &spec, &mut Scratch::new(), &mut budget, &stop);
            let whole = crate::Mass {
                owed,
                ..whole.unwrap()
            };
            assert_eq!(whole.reached(asked), want);
        }
    }

    /// What a far point costs is charged before it is spent, and asks the stop flag.
    #[test]
    fn the_rim_is_charged_and_stops() {
        let made = generate(Kind::Block, 0, 1).unwrap().draft;
        let (body, _) = made
            .finish(&Document::default())
            .map_err(|u| u.cause)
            .unwrap();
        let face = body.faces().next().unwrap();
        let stop = Stop::new();
        // four edges, 17 points each
        let mut enough = Budget::new(68);
        assert!(rim(face, &mut Meter::new(&mut enough, &stop)).unwrap() > 0.0);
        assert_eq!(enough.used(), 68);
        let mut short = Budget::new(67);
        let e = rim(face, &mut Meter::new(&mut short, &stop));
        assert!(matches!(e, Err(MassError::Exhausted { .. })), "{e:?}");
        stop.set();
        let e = rim(face, &mut Meter::new(&mut Budget::new(68), &stop));
        assert!(matches!(e, Err(MassError::Cancelled)), "{e:?}");
    }
}
