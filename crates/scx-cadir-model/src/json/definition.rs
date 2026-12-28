// Written for solidcorex. Apache-2.0.
//! The JSON form of a [`Defined`] surface, a [`CurveForm`] and a [`Source`] (the parent module's
//! doc, "Definitions").
//!
//! Each type states its fields or variants once ([`record`], [`choice`]), and is written and read
//! from that one list. A key the list does not hold is found by the parent module, as anywhere in
//! a text of the second form.

use super::{
    Member, R, ReadCause, Value, W, Writer, bool_of, child, degree_of, f64_of, fail, get, list_of,
    obj, pcurve_of, placement_of, sense_of, string_of, unknown, variant_of,
};
use crate::definition::{
    Against, Asked, AskedSize, BallPatch, Blend, Claim, ClaimBasis, ClassInputs, CurveForm,
    Defined, ExactClass, Form, Fullness, Offset, RadialLaw, RadiusLaw, ScrewWall, Section, Size,
    SmoothOrder, Source, SpineMap, StandsFor, Stations, Support, SurfaceDefinition, UvMap,
};
use crate::geometry::{Curve, NurbsCurve, NurbsSurface, Pcurve, Placement, Surface};
use crate::model::{LengthUnit, Sense};

/// A value written and read by one statement of its form.
pub(super) trait Codec: Sized {
    fn put(&self, w: &mut Writer) -> W;
    fn take(v: &Value, at: &str) -> R<Self>;
    /// The value of a field that is not there; `None` where the field is required.
    fn absent() -> Option<Self> {
        None
    }
}

macro_rules! by {
    ($($t:ty: |$w:ident, $x:ident| $put:expr, $take:path;)*) => {$(
        impl Codec for $t {
            fn put(&self, $w: &mut Writer) -> W {
                let $x = self;
                $put
            }
            fn take(v: &Value, at: &str) -> R<Self> {
                $take(v, at)
            }
        }
    )*};
}

by! {
    f64: |w, x| w.num(*x), f64_of;
    u32: |w, x| w.uint(*x), degree_of;
    bool: |w, x| w.bool(*x), bool_of;
    String: |w, x| w.str(x), string_of;
    Sense: |w, x| w.sense(*x), sense_of;
    Placement: |w, x| w.placement(x), placement_of;
    Pcurve: |w, x| w.pcurve(x), pcurve_of;
    NurbsSurface: |w, x| w.nurbs_surface(x), super::nurbs_surface_of;
    NurbsCurve: |w, x| w.nurbs_curve(x), super::nurbs_curve_of;
    LengthUnit: |w, x| w.units(x), super::units_of;
    Surface: |w, x| w.surface(x), super::surface_of;
    Curve: |w, x| w.curve(x), super::curve_of;
}

impl<T: Codec> Codec for Box<T> {
    fn put(&self, w: &mut Writer) -> W {
        (**self).put(w)
    }
    fn take(v: &Value, at: &str) -> R<Self> {
        T::take(v, at).map(Self::new)
    }
}

impl<T: Codec> Codec for Vec<T> {
    fn put(&self, w: &mut Writer) -> W {
        w.array(self, |w, x| x.put(w))
    }
    fn take(v: &Value, at: &str) -> R<Self> {
        list_of(v, at, T::take)
    }
}

impl<T: Codec, const N: usize> Codec for [T; N] {
    fn put(&self, w: &mut Writer) -> W {
        w.array(self, |w, x| x.put(w))
    }
    fn take(v: &Value, at: &str) -> R<Self> {
        let items = Vec::<T>::take(v, at)?;
        let found = items.len();
        items
            .try_into()
            .or_else(|_| fail(at, ReadCause::Length { expected: N, found }))
    }
}

impl<T: Codec> Codec for Option<T> {
    fn put(&self, w: &mut Writer) -> W {
        match self {
            Some(x) => x.put(w),
            None => w.null(),
        }
    }
    fn take(v: &Value, at: &str) -> R<Self> {
        match v {
            Value::Null => Ok(None),
            v => T::take(v, at).map(Some),
        }
    }
    fn absent() -> Option<Self> {
        Some(None)
    }
}

fn take_field<T: Codec>(o: &[Member], key: &'static str, at: &str) -> R<T> {
    match (get(o, key), T::absent()) {
        (Some(v), _) => T::take(v, &child(at, key)),
        (None, Some(x)) => Ok(x),
        (None, None) => fail(at, ReadCause::Missing(key)),
    }
}

/// A struct: an object of its fields.
macro_rules! record {
    ($($t:ident { $($f:ident),* $(,)? })*) => {$(
        impl Codec for $t {
            fn put(&self, w: &mut Writer) -> W {
                w.object(|w| {
                    $(w.field(stringify!($f), |w| self.$f.put(w))?;)*
                    Ok(())
                })
            }
            fn take(v: &Value, at: &str) -> R<Self> {
                let o = obj(v, at)?;
                Ok(Self { $($f: take_field(o, stringify!($f), at)?),* })
            }
        }
    )*};
}

/// An enum: variants with no data by name alone, then those holding one value, then those with
/// fields.
macro_rules! choice {
    ($($t:ident {
        $($unit:ident = $ut:literal,)*
        ; $($one:ident(_) = $ot:literal,)*
        ; $($many:ident { $($f:ident),* } = $mt:literal,)*
    })*) => {$(
        impl Codec for $t {
            fn put(&self, w: &mut Writer) -> W {
                match self {
                    $(Self::$unit => w.str($ut),)*
                    $(Self::$one(x) => w.variant($ot, |w| x.put(w)),)*
                    $(Self::$many { $($f),* } => w.variant($mt, |w| w.object(|w| {
                        $(w.field(stringify!($f), |w| $f.put(w))?;)*
                        Ok(())
                    })),)*
                }
            }
            fn take(v: &Value, at: &str) -> R<Self> {
                let (tag, inner, inner_at) = variant_of(v, at)?;
                match tag {
                    $($ut => match inner {
                        Value::Null => Ok(Self::$unit),
                        _ => fail(&inner_at, ReadCause::Expected("no data")),
                    },)*
                    $($ot => Codec::take(inner, &inner_at).map(Self::$one),)*
                    $($mt => {
                        let o = obj(inner, &inner_at)?;
                        Ok(Self::$many { $($f: take_field(o, stringify!($f), &inner_at)?),* })
                    })*
                    t => unknown(at, t),
                }
            }
        }
    )*};
}

record! {
    Defined { net, weighted, definition, source, placement, map, claim }
    CurveForm { exact, net, weighted, within }
    Source { id, units, surfaces, curves }
    UvMap { offset, scale, swapped }
    Claim { bound, basis, against, aim }
    Blend { supports, spine, size, section, asked, exact }
    ExactClass { class, net_kind, along, inputs }
    SpineMap { offset, scale, along_v }
    ClassInputs { uv, offsets, centre, within, ball_on_collapsed, radii_can_change }
    Form { surface, start }
    Asked { size, wedge }
    Support { surface, side, foot, stated_kind, stands_for }
    StandsFor { surface, over, within, map }
    RadiusLaw { stations, degree, knots, values, weights, weighted }
    Offset { base, distance }
    ScrewWall { profile, range, origin, axis, pitch, radial, stations }
    RadialLaw { direction, angles, offsets }
    BallPatch { centre, radius }
}

choice! {
    SurfaceDefinition {
        ;
        Blend(_) = "blend",
        Offset(_) = "offset",
        ScrewWall(_) = "screw_wall",
        BallPatch(_) = "ball_patch",
        Form(_) = "form",
        ;
    }
    ClaimBasis { Proved = "proved", Estimated = "estimated", ; ; }
    Against { Definition = "definition", BaseNet = "base_net", ; ; }
    Size {
        ;
        Constant(_) = "constant",
        Offsets(_) = "offsets",
        Setbacks(_) = "setbacks",
        Law(_) = "law",
        ;
    }
    AskedSize {
        ;
        Setbacks(_) = "setbacks",
        Chord(_) = "chord",
        ;
        DistanceAngle { distance, angle } = "distance_angle",
    }
    Stations { CrossSection = "cross_section", RollingBall = "rolling_ball", ; ; }
    Section {
        Chord = "chord", Circle = "circle",
        ; ;
        Smooth { order, fullness } = "smooth",
    }
    SmoothOrder { G2 = "g2", G3 = "g3", G4 = "g4", ; ; }
    Fullness {
        EqualArea = "equal_area", Unimodal = "unimodal",
        ;
        MiddleRadius(_) = "middle_radius",
        Weight(_) = "weight",
        ;
    }
}

/// Writes a [`Defined`], a [`CurveForm`] or a [`Source`].
pub(super) fn put<T: Codec>(w: &mut Writer, x: &T) -> W {
    x.put(w)
}

/// Reads one.
pub(super) fn take<T: Codec>(v: &Value, at: &str) -> R<T> {
    T::take(v, at)
}
