// Written for solidcorex. Apache-2.0.
//! STL, binary and ASCII (research 78 task ME8).
//!
//! [`read`] gives the facets of a file as triangles of exact `f64` points; [`write`] gives
//! the bytes of a [`Format`]. Neither drops, repairs or replaces anything: a facet that is
//! not a facet, a count the bytes do not hold, and more facets than the format counts are
//! each an [`StlError`] naming the facet by its index.
//!
//! - **Which format.** A file whose length is exactly `84 + 50 n` for the count `n` in its
//!   bytes 80..84 is binary, even if its header begins `solid` (many exporters do). Otherwise
//!   it is ASCII when its first word is `solid` and the next word is `facet` or `endsolid`.
//!   Otherwise it is binary with a wrong count (or too short), refused as such. The one file
//!   that can be misread is an ASCII file whose length happens to be `84 + 50 n` for the
//!   number its bytes 80..84 spell; the length rule decides it.
//! - **Widening is exact.** A binary coordinate is an `f32` and `f64::from` is exact. An
//!   ASCII coordinate is parsed straight to the nearest `f64` (not through `f32`).
//! - **The rounding read is carried.** [`read`] gives [`Facets`]: the triangles and the
//!   accuracy their coordinates were stored to. A binary file's writer rounded each
//!   coordinate to an `f32`, so each lies within half an `f32` ulp of the value it stands
//!   for, at most [`f32_accuracy`] of the largest one read; an ASCII file's text is the
//!   writer's own value, accuracy 0.
//! - **Normals are ignored on read**: the winding gives the orientation, and exporters write
//!   garbage there. On write they are the unit normal of the triangle (zero for a triangle
//!   of no area), computed in `f64` and narrowed for binary.
//! - **Binary narrows.** Writing binary rounds each coordinate to the nearest `f32`, the
//!   format's own precision; a coordinate that does not fit is [`StlError::OutOfRange`].
//!   Write then read is bit-equal for points that are `f32`s. ASCII writes each coordinate
//!   in the shortest text that reads back as the same `f64`, so it is bit-equal for every
//!   finite point (`-0` included).
//! - **Memory follows the bytes.** A binary count is checked against the bytes present
//!   before anything is reserved, so a hostile count allocates nothing.

use core::fmt;

use scx_brep::Document;
use scx_num::error::ErrorKind;
use scx_num::units::Length;
use scx_num::vector3d::Point3;

use crate::error::MeshError;
use crate::mesh::TriMesh;
use crate::weld::{Weld, weld_at};

/// Bytes before the first binary facet: the 80-byte header and the `u32` count.
const HEAD: usize = 84;
/// Bytes of one binary facet: the normal, three vertices (twelve `f32`s) and the attribute.
const FACET: usize = 50;

/// A format [`write`] produces.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Format {
    /// Binary STL: coordinates rounded to `f32`.
    Binary,
    /// ASCII STL: coordinates in the shortest text that reads back bit-equal.
    Ascii,
}

/// A word of the ASCII format a facet was missing.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Word {
    /// `solid`.
    Solid,
    /// `facet`.
    Facet,
    /// `normal`.
    Normal,
    /// `outer`.
    Outer,
    /// `loop`.
    Loop,
    /// `vertex`.
    Vertex,
    /// `endloop`.
    EndLoop,
    /// `endfacet`.
    EndFacet,
    /// `endsolid`.
    EndSolid,
    /// A number (a normal or vertex coordinate).
    Number,
}

impl Word {
    const fn text(self) -> &'static str {
        match self {
            Self::Solid => "solid",
            Self::Facet => "facet",
            Self::Normal => "normal",
            Self::Outer => "outer",
            Self::Loop => "loop",
            Self::Vertex => "vertex",
            Self::EndLoop => "endloop",
            Self::EndFacet => "endfacet",
            Self::EndSolid => "endsolid",
            Self::Number => "a number",
        }
    }
}

/// Why a read or write was refused.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum StlError {
    /// Neither an ASCII STL nor a binary one: under 84 bytes.
    TooShort {
        /// The bytes given.
        len: usize,
    },
    /// A binary file whose bytes are not `84 + 50 n` for the `n` its header declares.
    Count {
        /// The count in the header.
        declared: u32,
        /// The whole facets the bytes hold after the header.
        present: usize,
        /// The bytes after those facets: a partial facet's.
        extra: usize,
    },
    /// A vertex coordinate that is not finite (read or write), in this facet.
    NotFinite {
        /// The facet's index, from 0.
        facet: usize,
    },
    /// ASCII: the facet (or, at the end, the file) did not have this word where it belongs.
    /// A number that does not parse is `Number`. `facet` is the index of the facet being
    /// read; for a missing `endsolid` it is the number of facets read.
    Expected {
        /// The facet's index, from 0.
        facet: usize,
        /// What was expected.
        word: Word,
    },
    /// ASCII: a facet with more than three vertices.
    ExtraVertex {
        /// The facet's index, from 0.
        facet: usize,
    },
    /// More facets than a binary STL can count (`u32::MAX`), or than a mesh indexes.
    TooMany {
        /// The facets.
        facets: usize,
    },
    /// Write binary: a coordinate too large for an `f32`.
    OutOfRange {
        /// The facet's index, from 0.
        facet: usize,
    },
}

impl StlError {
    /// The kind: every STL error refuses the input.
    #[must_use]
    pub const fn kind(&self) -> ErrorKind {
        ErrorKind::Refused
    }

    /// A stable name.
    #[must_use]
    pub const fn name(&self) -> &'static str {
        match self {
            Self::TooShort { .. } => "stl_too_short",
            Self::Count { .. } => "stl_count",
            Self::NotFinite { .. } => "stl_not_finite",
            Self::Expected { .. } => "stl_expected",
            Self::ExtraVertex { .. } => "stl_extra_vertex",
            Self::TooMany { .. } => "stl_too_many",
            Self::OutOfRange { .. } => "stl_out_of_range",
        }
    }
}

impl fmt::Display for StlError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match *self {
            Self::TooShort { len } => write!(f, "{len} bytes: not an STL"),
            Self::Count {
                declared,
                present,
                extra,
            } => write!(
                f,
                "the header counts {declared} facets; the bytes hold {present} and {extra} more"
            ),
            Self::NotFinite { facet } => write!(f, "facet {facet}: a coordinate is not finite"),
            Self::Expected { facet, word } => {
                write!(f, "facet {facet}: expected {}", word.text())
            }
            Self::ExtraVertex { facet } => write!(f, "facet {facet}: more than three vertices"),
            Self::TooMany { facets } => write!(f, "{facets} facets: more than STL counts"),
            Self::OutOfRange { facet } => {
                write!(f, "facet {facet}: a coordinate is too large for an f32")
            }
        }
    }
}

impl std::error::Error for StlError {}

/// The facets of an STL file and the accuracy their coordinates were stored to.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Facets {
    /// The triangles in file order, as exact `f64` points.
    pub facets: Vec<[Point3; 3]>,
    /// How far each coordinate may lie from the value it stands for: the format's own
    /// rounding, at least 0 and finite. Binary: [`f32_accuracy`] of the coordinates read
    /// (0 for a file with no facets); ASCII: 0.
    pub accuracy: Length,
}

impl Facets {
    /// The mesh of the facets, welded as [`weld`](crate::weld) welds a soup, carrying
    /// their accuracy ([`TriMesh::accuracy`]): each vertex is one of its corners' points.
    ///
    /// # Errors
    ///
    /// Those of [`weld`](crate::weld).
    pub fn weld(&self, how: Weld, doc: &Document) -> Result<TriMesh, MeshError> {
        weld_at(&self.facets, self.accuracy, how, *doc)
    }
}

/// The rounding bound of coordinates stored as `f32`s: half the `f32` ulp of the largest
/// magnitude among them, 0 when all are 0. A value rounded to the nearest `f32` lies
/// within half an ulp of the binade it fell in, which is at most half the stored value's
/// own ulp, and the ulp grows with the magnitude, so the largest bounds them all.
#[must_use]
pub fn f32_accuracy(coords: impl IntoIterator<Item = f32>) -> Length {
    let largest = coords.into_iter().map(f32::abs).fold(0.0_f32, f32::max);
    if largest == 0.0 || !largest.is_finite() {
        return Length::ZERO;
    }
    // The biased exponent; 0 for a subnormal, whose ulp is the smallest subnormal's.
    let biased = (largest.to_bits() >> 23) & 0xff;
    // Half the ulp, 2^(e - 24), built exactly as an f64 (e - 24 >= -150, far inside f64).
    let half = i64::from(biased.max(1)) - 127 - 24;
    Length::from_mm(f64::from_bits(
        u64::try_from(half + 1023).unwrap_or(0) << 52,
    ))
}

/// The facets of an STL file, binary or ASCII, in file order, as exact `f64` points, with
/// the accuracy the format stored them to (see [`Facets`]).
///
/// Every vertex must be finite; the normals are ignored. An ASCII file may hold several
/// solids, whose facets follow each other. A file with no facets gives an empty list.
///
/// # Errors
/// [`StlError`], naming the facet by its index: [`StlError::NotFinite`], the ASCII
/// [`StlError::Expected`] and [`StlError::ExtraVertex`], a binary count the bytes do not
/// hold ([`StlError::Count`], checked before any memory is reserved), a file under 84 bytes
/// that is not ASCII ([`StlError::TooShort`]).
pub fn read(bytes: &[u8]) -> Result<Facets, StlError> {
    if let Some((head, body)) = bytes.split_at_checked(HEAD)
        && let Some(count) = head.last_chunk::<4>()
    {
        let declared = u32::from_le_bytes(*count);
        let (records, tail) = body.as_chunks::<FACET>();
        if records.len() == declared as usize && tail.is_empty() {
            return read_binary(records);
        }
        if looks_ascii(bytes) {
            return read_ascii(bytes).map(exact);
        }
        return Err(StlError::Count {
            declared,
            present: records.len(),
            extra: tail.len(),
        });
    }
    if looks_ascii(bytes) {
        return read_ascii(bytes).map(exact);
    }
    Err(StlError::TooShort { len: bytes.len() })
}

/// ASCII facets: the text is the writer's value, read to the nearest `f64`.
fn exact(facets: Vec<[Point3; 3]>) -> Facets {
    Facets {
        facets,
        accuracy: Length::ZERO,
    }
}

fn read_binary(records: &[[u8; FACET]]) -> Result<Facets, StlError> {
    // The caller checked the count against the bytes, so the reservation is their own size
    // over 50, never a header's claim.
    let mut out = Vec::with_capacity(records.len());
    let mut largest = 0.0_f32;
    for (i, rec) in records.iter().enumerate() {
        let (_normal, rest) = rec.split_at(12);
        let (floats, _attribute) = rest.as_chunks::<4>();
        let [x0, y0, z0, x1, y1, z1, x2, y2, z2, ..] = floats else {
            return Err(StlError::TooShort { len: rec.len() });
        };
        let v = [x0, y0, z0, x1, y1, z1, x2, y2, z2].map(|c| f32::from_le_bytes(*c));
        if !v.iter().all(|x| x.is_finite()) {
            return Err(StlError::NotFinite { facet: i });
        }
        largest = v.iter().copied().fold(largest, |m, x| m.max(x.abs()));
        let [x0, y0, z0, x1, y1, z1, x2, y2, z2] = v.map(f64::from);
        out.push([
            Point3 {
                x: x0,
                y: y0,
                z: z0,
            },
            Point3 {
                x: x1,
                y: y1,
                z: z1,
            },
            Point3 {
                x: x2,
                y: y2,
                z: z2,
            },
        ]);
    }
    Ok(Facets {
        facets: out,
        accuracy: f32_accuracy([largest]),
    })
}

/// A cursor over whitespace-separated words, over bytes: names may be in any encoding.
struct Words<'a> {
    rest: &'a [u8],
}

impl<'a> Words<'a> {
    fn new(bytes: &'a [u8]) -> Self {
        Self { rest: bytes }
    }

    fn next(&mut self) -> Option<&'a [u8]> {
        let start = self.rest.iter().position(|b| !b.is_ascii_whitespace())?;
        let rest = self.rest.get(start..)?;
        let end = rest
            .iter()
            .position(u8::is_ascii_whitespace)
            .unwrap_or(rest.len());
        let (word, after) = rest.split_at_checked(end)?;
        self.rest = after;
        Some(word)
    }

    /// Past the end of the current line (a solid's name).
    fn skip_line(&mut self) {
        match self.rest.iter().position(|&b| b == b'\n') {
            Some(i) => self.rest = self.rest.get(i + 1..).unwrap_or_default(),
            None => self.rest = &[],
        }
    }

    fn peek(&self) -> Option<&'a [u8]> {
        Self { rest: self.rest }.next()
    }
}

fn is(w: &[u8], s: &str) -> bool {
    w.eq_ignore_ascii_case(s.as_bytes())
}

fn looks_ascii(bytes: &[u8]) -> bool {
    let mut w = Words::new(bytes);
    if !w.next().is_some_and(|x| is(x, "solid")) {
        return false;
    }
    w.skip_line();
    w.next()
        .is_some_and(|x| is(x, "facet") || is(x, "endsolid"))
}

fn read_ascii(bytes: &[u8]) -> Result<Vec<[Point3; 3]>, StlError> {
    let mut w = Words::new(bytes);
    let mut out: Vec<[Point3; 3]> = Vec::new();
    // Each solid: `solid <name line>`, facets, `endsolid <name line>`.
    loop {
        if !w.next().is_some_and(|x| is(x, "solid")) {
            return Err(StlError::Expected {
                facet: out.len(),
                word: Word::Solid,
            });
        }
        w.skip_line();
        loop {
            match w.peek() {
                Some(x) if is(x, "facet") => {
                    let i = out.len();
                    w.next();
                    out.push(facet(&mut w, i)?);
                    if u32::try_from(out.len()).is_err() {
                        return Err(StlError::TooMany { facets: out.len() });
                    }
                }
                Some(x) if is(x, "endsolid") => {
                    w.next();
                    w.skip_line();
                    break;
                }
                _ => {
                    return Err(StlError::Expected {
                        facet: out.len(),
                        word: Word::EndSolid,
                    });
                }
            }
        }
        if w.peek().is_none() {
            return Ok(out);
        }
    }
}

fn facet(w: &mut Words<'_>, i: usize) -> Result<[Point3; 3], StlError> {
    let expect = |w: &mut Words<'_>, s: &str, which: Word| -> Result<(), StlError> {
        if w.next().is_some_and(|x| is(x, s)) {
            Ok(())
        } else {
            Err(StlError::Expected {
                facet: i,
                word: which,
            })
        }
    };
    let number = |w: &mut Words<'_>| -> Result<f64, StlError> {
        w.next()
            .and_then(|x| core::str::from_utf8(x).ok())
            .and_then(|s| s.parse::<f64>().ok())
            .ok_or(StlError::Expected {
                facet: i,
                word: Word::Number,
            })
    };
    expect(w, "normal", Word::Normal)?;
    for _ in 0..3 {
        number(w)?;
    }
    expect(w, "outer", Word::Outer)?;
    expect(w, "loop", Word::Loop)?;
    let mut p = [Point3 {
        x: 0.0,
        y: 0.0,
        z: 0.0,
    }; 3];
    for q in &mut p {
        expect(w, "vertex", Word::Vertex)?;
        let (x, y, z) = (number(w)?, number(w)?, number(w)?);
        if !(x.is_finite() && y.is_finite() && z.is_finite()) {
            return Err(StlError::NotFinite { facet: i });
        }
        *q = Point3 { x, y, z };
    }
    if w.peek().is_some_and(|x| is(x, "vertex")) {
        return Err(StlError::ExtraVertex { facet: i });
    }
    expect(w, "endloop", Word::EndLoop)?;
    expect(w, "endfacet", Word::EndFacet)?;
    Ok(p)
}

/// The bytes of an STL file of `facets` in `format`, in order.
///
/// Binary rounds coordinates to `f32`; ASCII is exact (see the module notes). The normal of
/// each facet is its unit normal, zero for a triangle with no area.
///
/// # Errors
/// [`StlError::NotFinite`] for a vertex with a coordinate that is not finite;
/// [`StlError::TooMany`] for more than `u32::MAX` facets in binary;
/// [`StlError::OutOfRange`] for a binary coordinate beyond `f32`'s range.
pub fn write(facets: &[[Point3; 3]], format: Format) -> Result<Vec<u8>, StlError> {
    match format {
        Format::Binary => write_binary(facets),
        Format::Ascii => write_ascii(facets),
    }
}

fn unit_normal(t: &[Point3; 3]) -> [f64; 3] {
    let u = [t[1].x - t[0].x, t[1].y - t[0].y, t[1].z - t[0].z];
    let v = [t[2].x - t[0].x, t[2].y - t[0].y, t[2].z - t[0].z];
    let n = [
        u[1] * v[2] - u[2] * v[1],
        u[2] * v[0] - u[0] * v[2],
        u[0] * v[1] - u[1] * v[0],
    ];
    let len = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
    if len.is_finite() && len > 0.0 {
        [n[0] / len, n[1] / len, n[2] / len]
    } else {
        [0.0; 3]
    }
}

fn check_count(n: usize) -> Result<u32, StlError> {
    u32::try_from(n).map_err(|_| StlError::TooMany { facets: n })
}

fn write_binary(facets: &[[Point3; 3]]) -> Result<Vec<u8>, StlError> {
    let count = check_count(facets.len())?;
    let mut out = Vec::with_capacity(HEAD + FACET * facets.len());
    out.extend_from_slice(b"scx binary STL");
    out.resize(80, b' ');
    out.extend_from_slice(&count.to_le_bytes());
    for (i, t) in facets.iter().enumerate() {
        if !t
            .iter()
            .all(|p| p.x.is_finite() && p.y.is_finite() && p.z.is_finite())
        {
            return Err(StlError::NotFinite { facet: i });
        }
        let mut put = |x: f64| -> Result<(), StlError> {
            #[allow(clippy::cast_possible_truncation)]
            let s = x as f32;
            if s.is_finite() {
                out.extend_from_slice(&s.to_le_bytes());
                Ok(())
            } else {
                Err(StlError::OutOfRange { facet: i })
            }
        };
        for x in unit_normal(t) {
            put(x)?;
        }
        for p in t {
            put(p.x)?;
            put(p.y)?;
            put(p.z)?;
        }
        out.extend_from_slice(&[0, 0]);
    }
    Ok(out)
}

fn write_ascii(facets: &[[Point3; 3]]) -> Result<Vec<u8>, StlError> {
    use fmt::Write as _;
    let mut s = String::with_capacity(16 + 250 * facets.len());
    s.push_str("solid scx\n");
    for (i, t) in facets.iter().enumerate() {
        if !t
            .iter()
            .all(|p| p.x.is_finite() && p.y.is_finite() && p.z.is_finite())
        {
            return Err(StlError::NotFinite { facet: i });
        }
        let n = unit_normal(t);
        let _ = write!(
            s,
            "  facet normal {:e} {:e} {:e}\n    outer loop\n",
            n[0], n[1], n[2]
        );
        for p in t {
            let _ = writeln!(s, "      vertex {:e} {:e} {:e}", p.x, p.y, p.z);
        }
        s.push_str("    endloop\n  endfacet\n");
    }
    s.push_str("endsolid scx\n");
    Ok(s.into_bytes())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn count_limit_is_u32() {
        assert_eq!(check_count(u32::MAX as usize), Ok(u32::MAX));
        assert_eq!(
            check_count(u32::MAX as usize + 1),
            Err(StlError::TooMany {
                facets: u32::MAX as usize + 1
            })
        );
    }
}
