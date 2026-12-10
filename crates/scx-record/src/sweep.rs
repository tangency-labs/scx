// Written for solidcorex. Apache-2.0.
//! A screw sweep's record (pin #23522, #23561): a thread's or coil's wall stored as its
//! definition, so it reads back as the same procedural surface, to the bit, and not as a
//! bare net.
//!
//! The record is the generator (its kind's tag and data), its range in the surface's `v`,
//! then the motion's tag and the screw: origin, unit axis, pitch, the radial law if any
//! (unit direction, angles, offsets) and the stations. Nothing derived is stored: the net,
//! its bound and the screw's gap are built again by [`Screw::stationed`],
//! [`Sweep::from_generator`] and [`Procedural::new`], each through its own checks, so none
//! can disagree with the definition. The pin also stores each span's half angle, the
//! parameter map and the bound, because its kernel keeps the net as the face's geometry and
//! the definition as a label beside it; here the definition is the surface and those follow
//! from it.
//!
//! A path sweep (row `PF1461`: a profile carried along lines, arcs and helices, as an
//! oblique sweep's walls are) writes the motion's tag, then the carry (its tag, and the
//! parallel normal or upright direction), the twist, the end scale, the aim the net is
//! fitted within (half the resolution's zone, so the resolution is twice it), the path's G1
//! rule and its pieces (each one's tag and data). The path, the motion and the net are built
//! again by [`Path::with_smooth`], [`PathMotion::carried`] and [`Procedural::new`].
//!
//! A path sweep a transform has placed (a moved or patterned body's face, row `PF1484`) is
//! the same record under its own motion tag, then the placement (the map's three axes and
//! translation) and the placed net and its bound. Its net is the unplaced net mapped, once
//! or by each move in turn, which a rebuild by one map need not give to the bit, so it is
//! kept; the reader fits the unplaced sweep again and takes the net given only where it is
//! as near that one's image as the bound allows ([`Procedural::placed_path`]). A placed face
//! whose bound is less than that proof needs, as any face whose definition, built again,
//! does not give the same bits, is
//! [`WriteCause::NoRecord`](crate::WriteCause::NoRecord).

use std::sync::Arc;

use scx_num::extent1d::Extent1d;
use scx_num::math::Affine;
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::NurbsCurve;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::frames::{Path, Piece};
use scx_surface::{
    Carry, Definition, Generator, Motion, PathMotion, Procedural, ProceduralError, RadialLaw,
    Screw, Surface, SurfaceError, Sweep,
};

use crate::error::{ReadCause, ReadError, WriteCause, WriteError};
use crate::geom::{Record, put_all, surface_at, take_n};
use crate::offset::{put_place, take_place};
use crate::tag::Tag;
use crate::tags;
use crate::wire::{Sink, Source};

tags! {
    /// A sweep's generator kind ([`Generator`]).
    pub(crate) enum GeneratorTag: "sweep_generator" {
        Line = 0, "line";
        Conic = 1, "conic";
        Nurbs = 2, "nurbs";
        Meridian = 3, "meridian";
    }
}

tags! {
    /// A sweep's motion kind ([`Motion`]).
    pub(crate) enum MotionTag: "sweep_motion" {
        Screw = 0, "screw";
        Path = 1, "path";
        PlacedPath = 2, "placed_path";
    }
}

tags! {
    /// How a path sweep carries its profile ([`Carry`]).
    pub(crate) enum CarryTag: "sweep_carry" {
        Minimising = 0, "minimising";
        Parallel = 1, "parallel";
        Upright = 2, "upright";
    }
}

tags! {
    /// A path piece's kind ([`Piece`]).
    pub(crate) enum PieceTag: "path_piece" {
        Line = 0, "line";
        Arc = 1, "arc";
        Helix = 2, "helix";
    }
}

fn put_vec<S: Sink>(w: &mut S, v: Vec3) -> Result<(), WriteError> {
    put_all(w, &[v.x, v.y, v.z])
}

fn take_vec<R: Source>(r: &mut R) -> Result<Vec3, ReadError> {
    let [x, y, z] = take_n::<3, R>(r)?;
    Ok(Vec3::new(x, y, z))
}

fn put_point<S: Sink>(w: &mut S, p: Point3) -> Result<(), WriteError> {
    put_all(w, &[p.x, p.y, p.z])
}

fn take_point<R: Source>(r: &mut R) -> Result<Point3, ReadError> {
    let [x, y, z] = take_n::<3, R>(r)?;
    Ok(Point3::new(x, y, z))
}

fn put_f64s<S: Sink>(w: &mut S, xs: &[f64]) -> Result<(), WriteError> {
    w.count(xs.len())?;
    put_all(w, xs)
}

fn take_f64s<R: Source>(r: &mut R) -> Result<Vec<f64>, ReadError> {
    let n = r.count()?;
    let mut out = Vec::with_capacity(n);
    for _ in 0..n {
        out.push(r.f64()?);
    }
    Ok(out)
}

/// Which reversals of a sweep its record states, in the order a writer tries them: none, `u`,
/// `v`, both.
pub(crate) const FLIPS: [[bool; 2]; 4] =
    [[false, false], [true, false], [false, true], [true, true]];

/// `p` reversed by `flips` (`u` first): an exact involution, its own inverse in the other
/// order.
pub(crate) fn flipped(p: &Procedural, [fu, fv]: [bool; 2], undo: bool) -> Procedural {
    let mut q = p.clone();
    let order = if undo {
        [(fv, ParamAxis::V), (fu, ParamAxis::U)]
    } else {
        [(fu, ParamAxis::U), (fv, ParamAxis::V)]
    };
    for (flip, axis) in order {
        if flip {
            q = q.reversed(axis).0;
        }
    }
    q
}

/// Whether `q` is the surface its definition builds, to the bit.
pub(crate) fn built(q: &Procedural) -> bool {
    let placed = match q.definition() {
        Definition::Sweep(s) => s.unplaced().filter(|(_, place)| *place != Affine::IDENTITY),
        _ => None,
    };
    match placed {
        Some((s, place)) => {
            Procedural::placed_path(s, place, q.net().clone(), q.bound()).is_ok_and(|b| b == *q)
        }
        None => Procedural::new(q.definition().clone()).is_ok_and(|b| b == *q),
    }
}

/// A screw sweep's face: the reversals that take it back to the surface its definition
/// builds (a reversed sweep's net is the net reversed, which can differ from the reversed
/// definition's own net in the last bit), then that definition, as described in the
/// [module](self) docs. A face no reversal takes back is [`WriteCause::NoRecord`]: nothing
/// is written that would not read back to the bit.
pub(crate) fn put_face<S: Sink>(w: &mut S, p: &Procedural) -> Result<(), WriteError> {
    let base = FLIPS
        .iter()
        .find_map(|&f| Some((f, flipped(p, f, false))).filter(|(_, q)| built(q)));
    let (Some(([fu, fv], q)), Definition::Sweep(_)) = (base, p.definition()) else {
        return Err(no_record(w, "sweep"));
    };
    let Definition::Sweep(s) = q.definition() else {
        return Err(no_record(w, "sweep"));
    };
    w.bool(fu);
    w.bool(fv);
    put_sweep(w, s, &q)
}

fn no_record<S: Sink>(w: &S, record: &'static str) -> WriteError {
    WriteError::new(w.at(), WriteCause::NoRecord { record })
}

/// The face [`put_face`] wrote: its definition built, then reversed as the record says. A
/// record that states reversals an earlier choice of [`FLIPS`] would also have reached is
/// not the writer's ([`ReadCause::NonCanonical`]).
pub(crate) fn take_face<R: Source>(r: &mut R, at: usize) -> Result<Surface, ReadError> {
    let flips = [r.bool()?, r.bool()?];
    let base = take_sweep(r, at)?;
    let p = flipped(&base, flips, true);
    for &f in FLIPS.iter().take_while(|&&f| f != flips) {
        if built(&flipped(&p, f, false)) {
            return Err(ReadError::new(
                at,
                ReadCause::NonCanonical { record: "sweep" },
            ));
        }
    }
    Ok(Surface::Procedural(Arc::new(p)))
}

/// A screw or path sweep's definition, as described in the [module](self) docs; `q` is the
/// surface, whose net a placed path sweep keeps.
fn put_sweep<S: Sink>(w: &mut S, s: &Sweep, q: &Procedural) -> Result<(), WriteError> {
    let screw = match s.motion() {
        Motion::Screw(screw) => screw,
        Motion::Path(m) if !m.flipped() => {
            put_generator(w, s)?;
            if *m.place() == Affine::IDENTITY {
                return put_path(w, m, MotionTag::Path);
            }
            put_path(w, m, MotionTag::PlacedPath)?;
            put_place(w, m.place())?;
            w.line();
            q.net().put(w)?;
            w.f64(q.bound())?;
            w.line();
            return Ok(());
        }
        _ => return Err(no_record(w, MotionTag::RECORD)),
    };
    put_generator(w, s)?;
    w.tag(MotionTag::Screw);
    put_screw(w, screw)
}

/// A sweep's generator and its range.
fn put_generator<S: Sink>(w: &mut S, s: &Sweep) -> Result<(), WriteError> {
    match s.generator() {
        Generator::Line { origin, direction } => {
            w.tag(GeneratorTag::Line);
            put_point(w, origin)?;
            put_vec(w, direction)?;
        }
        Generator::Conic { origin, a, b } => {
            w.tag(GeneratorTag::Conic);
            put_point(w, origin)?;
            put_vec(w, a)?;
            put_vec(w, b)?;
        }
        Generator::Nurbs(n) => {
            w.tag(GeneratorTag::Nurbs);
            w.line();
            n.put(w)?;
        }
        // the section's profile, its radial direction, the aim and the fit, whose distance
        // the reader certifies again
        Generator::Meridian {
            source,
            radial,
            fit,
            aim,
        } => {
            w.tag(GeneratorTag::Meridian);
            put_vec(w, radial.as_vec())?;
            w.f64(aim)?;
            w.line();
            source.put(w)?;
            w.line();
            fit.put(w)?;
        }
        _ => {
            return Err(WriteError::new(
                w.at(),
                WriteCause::NoRecord {
                    record: GeneratorTag::RECORD,
                },
            ));
        }
    }
    let range = s.range();
    w.f64(range.min())?;
    w.f64(range.max())?;
    w.line();
    Ok(())
}

/// A path motion, as described in the [module](self) docs, under `tag`.
fn put_path<S: Sink>(w: &mut S, m: &PathMotion, tag: MotionTag) -> Result<(), WriteError> {
    w.tag(tag);
    match m.carry() {
        Carry::Minimising => w.tag(CarryTag::Minimising),
        Carry::Parallel { normal } => {
            w.tag(CarryTag::Parallel);
            put_vec(w, normal.as_vec())?;
        }
        Carry::Upright { along } => {
            w.tag(CarryTag::Upright);
            put_vec(w, along.as_vec())?;
        }
    }
    put_all(w, &[m.twist(), m.end_scale(), m.aim(), m.path().smooth()])?;
    w.line();
    let pieces: Vec<&Piece> = m.path().joints().map(|(p, _, _)| p).collect();
    w.count(pieces.len())?;
    for p in pieces {
        match *p {
            Piece::Line { from, to } => {
                w.tag(PieceTag::Line);
                put_point(w, from)?;
                put_point(w, to)?;
            }
            Piece::Arc {
                centre,
                axis,
                start,
                angle,
            } => {
                w.tag(PieceTag::Arc);
                put_point(w, centre)?;
                put_vec(w, axis.as_vec())?;
                put_point(w, start)?;
                w.f64(angle)?;
            }
            Piece::Helix {
                centre,
                axis,
                start,
                angle,
                rise,
            } => {
                w.tag(PieceTag::Helix);
                put_point(w, centre)?;
                put_vec(w, axis.as_vec())?;
                put_point(w, start)?;
                w.f64(angle)?;
                w.f64(rise)?;
            }
        }
        w.line();
    }
    Ok(())
}

/// A screw motion's data, after its tag.
fn put_screw<S: Sink>(w: &mut S, screw: &Screw) -> Result<(), WriteError> {
    put_point(w, screw.origin())?;
    put_vec(w, screw.axis().as_vec())?;
    w.f64(screw.pitch())?;
    match screw.law() {
        None => w.bool(false),
        Some(l) => {
            w.bool(true);
            put_vec(w, l.direction().as_vec())?;
            put_f64s(w, l.angles())?;
            put_f64s(w, l.offsets())?;
        }
    }
    w.line();
    put_f64s(w, screw.stations())
}

/// The surface of the definition [`put_sweep`] wrote, its screw, sweep and net built and
/// checked again.
fn take_sweep<R: Source>(r: &mut R, at: usize) -> Result<Procedural, ReadError> {
    let refused = |e: ProceduralError| surface_at(at)(SurfaceError::Procedural(e));
    let generator = match r.tag()? {
        GeneratorTag::Line => Generator::Line {
            origin: take_point(r)?,
            direction: take_vec(r)?,
        },
        GeneratorTag::Conic => Generator::Conic {
            origin: take_point(r)?,
            a: take_vec(r)?,
            b: take_vec(r)?,
        },
        GeneratorTag::Nurbs => {
            r.line();
            Generator::Nurbs(Arc::new(NurbsCurve::take(r)?))
        }
        GeneratorTag::Meridian => {
            // a unit vector kept to the bit, as the screw's axis is
            let radial = UnitVec3::checked(take_vec(r)?).ok_or_else(|| {
                ReadError::new(
                    at,
                    ReadCause::NonCanonical {
                        record: GeneratorTag::RECORD,
                    },
                )
            })?;
            let aim = r.f64()?;
            r.line();
            let source = Arc::new(NurbsCurve::take(r)?);
            r.line();
            let fit = Arc::new(NurbsCurve::take(r)?);
            Generator::Meridian {
                source,
                radial,
                fit,
                aim,
            }
        }
    };
    let (lo, hi) = (r.f64()?, r.f64()?);
    r.line();
    let range = Extent1d::new(lo, hi)
        .ok_or_else(|| refused(ProceduralError::Range { min: lo, max: hi }))?;
    let at_motion = r.at();
    let mut placed = None;
    let motion: Motion = match r.tag()? {
        MotionTag::Screw => take_screw(r, at_motion, at)?.into(),
        MotionTag::Path => Motion::Path(take_path(r, at_motion, at)?),
        MotionTag::PlacedPath => {
            let m = take_path(r, at_motion, at)?;
            let place = take_place(r)?;
            // the writer puts a path with no placement under the other tag
            if place == Affine::IDENTITY {
                return Err(ReadError::new(
                    at_motion,
                    ReadCause::NonCanonical {
                        record: MotionTag::RECORD,
                    },
                ));
            }
            r.line();
            let net = NurbsSurface::take(r)?;
            let bound = r.f64()?;
            r.line();
            placed = Some((place, net, bound));
            Motion::Path(m)
        }
    };
    let sweep = Sweep::from_generator(&generator, range, motion).map_err(refused)?;
    match placed {
        None => Procedural::new(sweep),
        Some((place, net, bound)) => Procedural::placed_path(sweep, place, net, bound),
    }
    .map_err(refused)
}

/// A unit vector kept to the bit ([`UnitVec3::checked`]); one a constructor would
/// normalize again would write back as another record, so it is refused.
fn unit<R: Source>(r: &mut R, at: usize) -> Result<UnitVec3, ReadError> {
    let v = take_vec(r)?;
    UnitVec3::checked(v).ok_or_else(|| {
        ReadError::new(
            at,
            ReadCause::NonCanonical {
                record: MotionTag::RECORD,
            },
        )
    })
}

/// The path motion [`put_path`] wrote, its path and motion built again.
fn take_path<R: Source>(r: &mut R, at_motion: usize, at: usize) -> Result<PathMotion, ReadError> {
    let refused = |e: ProceduralError| surface_at(at)(SurfaceError::Procedural(e));
    let carry = match r.tag()? {
        CarryTag::Minimising => Carry::Minimising,
        CarryTag::Parallel => Carry::Parallel {
            normal: unit(r, at_motion)?,
        },
        CarryTag::Upright => Carry::Upright {
            along: unit(r, at_motion)?,
        },
    };
    let [twist, end_scale, aim, smooth] = take_n::<4, R>(r)?;
    r.line();
    // the aim is half the zone, so twice it is the resolution, both exact
    let res = Resolution::new(Length::from_mm(aim * 2.0))
        .filter(|res| res.approx().mm().to_bits() == aim.to_bits())
        .ok_or_else(|| {
            ReadError::new(
                at_motion,
                ReadCause::NonCanonical {
                    record: MotionTag::RECORD,
                },
            )
        })?;
    let n = r.count()?;
    let mut pieces = Vec::with_capacity(n.min(1024));
    for _ in 0..n {
        let piece = match r.tag()? {
            PieceTag::Line => Piece::Line {
                from: take_point(r)?,
                to: take_point(r)?,
            },
            PieceTag::Arc => Piece::Arc {
                centre: take_point(r)?,
                axis: unit(r, at_motion)?,
                start: take_point(r)?,
                angle: r.f64()?,
            },
            PieceTag::Helix => Piece::Helix {
                centre: take_point(r)?,
                axis: unit(r, at_motion)?,
                start: take_point(r)?,
                angle: r.f64()?,
                rise: r.f64()?,
            },
        };
        r.line();
        pieces.push(piece);
    }
    let path = Path::with_smooth(&pieces, res, smooth)
        .map_err(|e| ReadError::new(at_motion, ReadCause::Path(Box::new(e))))?;
    PathMotion::carried(path, carry, twist, end_scale, res).map_err(refused)
}

/// The screw [`put_screw`] wrote.
fn take_screw<R: Source>(r: &mut R, at_screw: usize, at: usize) -> Result<Screw, ReadError> {
    let refused = |e: ProceduralError| surface_at(at)(SurfaceError::Procedural(e));
    let origin = take_point(r)?;
    let axis = take_vec(r)?;
    let pitch = r.f64()?;
    // A unit vector is kept to the bit ([`UnitVec3::checked`]); one a constructor would
    // normalize again would write back as another record, so it is refused.
    let not_canonical = || {
        ReadError::new(
            at_screw,
            ReadCause::NonCanonical {
                record: MotionTag::RECORD,
            },
        )
    };
    let axis = UnitVec3::checked(axis).ok_or_else(not_canonical)?;
    let law = if r.bool()? {
        let direction = take_vec(r)?;
        let direction = UnitVec3::checked(direction).ok_or_else(not_canonical)?;
        let angles = take_f64s(r)?;
        let offsets = take_f64s(r)?;
        Some(RadialLaw::along(direction, angles, offsets).map_err(refused)?)
    } else {
        None
    };
    r.line();
    let stations = take_f64s(r)?;
    Screw::stationed(origin, axis, pitch, law, stations).map_err(refused)
}
