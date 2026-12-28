// Written for solidcorex.
//! Field graph v1 and scalar extensions v2. All lengths are in millimetres. Negative values denote the interior.
//! Node IDs are indices. Appending nodes preserves earlier IDs. Edges always point
//! backwards, allowing validation before evaluation without following recursion.
//! A signed field only promises sign and zero-set semantics unless stated otherwise.
#![forbid(unsafe_code)]
#![cfg_attr(not(test), deny(clippy::let_underscore_must_use))]

use scx_num::{
    budget::{Budget, Stop},
    vector3d::Point3,
};
pub mod branch;
mod work;
pub use work::{BatchError, SampleWork, charge};
mod builder;
pub use builder::GraphBuilder;
mod codec;
mod fixtures;
pub use fixtures::{BoxField, Sphere};

/// Cartesian components in X,Y,Z order.
pub type Vec3 = [f64; 3];
/// Local index in a single graph version.
pub type Id = u32;
/// Maximum number of nodes accepted by the v1 reader and writer.
pub const NODE_LIMIT: usize = 65_536;

/// Expected failure modes for graph and field operations.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Error {
    /// Malformed input, transform or parameter.
    Invalid,
    /// Valid feature outside the supported subset.
    Unsupported,
    /// Insufficient numerical evidence or ambiguous result.
    Unknown,
    /// Resource budget exhausted.
    Limit,
    /// Missing external asset or revision.
    Missing,
    /// Caller requested cancellation.
    Cancelled,
    /// The kernel detected an internal defect.
    Defect,
    /// Geometry cannot satisfy the requested operation.
    Refused,
}

/// Numeric meaning of field samples. Range bounds are a separate capability.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Metric {
    /// Only sign and boundary membership have a geometric interpretation.
    General,
    /// Absolute value is a lower bound on distance.
    LowerBound,
    /// The mathematical definition is signed Euclidean distance.
    SignedDistance,
}

/// Axis-aligned closed query region, including possibly degenerate boxes.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Aabb {
    /// Minimum coordinates.
    pub min: Vec3,
    /// Maximum coordinates.
    pub max: Vec3,
}

impl Aabb {
    /// Construct a closed query box from ordered kernel corners in millimetres.
    pub fn from_points(min: Point3, max: Point3) -> Result<Self, Error> {
        let bounds = Self {
            min: min.to_array(),
            max: max.to_array(),
        };
        bounds.validate()?;
        Ok(bounds)
    }
    /// Return the lower and upper corners as SCX points.
    #[must_use]
    pub fn corners(self) -> [Point3; 2] {
        [self.min, self.max].map(Point3::from)
    }

    /// Require finite, ordered endpoints on every axis.
    pub fn validate(&self) -> Result<(), Error> {
        check(
            self.min
                .into_iter()
                .zip(self.max)
                .all(|(a, b)| a.is_finite() && b.is_finite() && a <= b),
        )
    }
}

/// Closed interval of scalar values.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Interval {
    /// Inclusive lower endpoint.
    pub lo: f64,
    /// Inclusive upper endpoint.
    pub hi: f64,
}

/// Spatial queries. Unknown bounds must never be used to discard a cell.
pub trait Field {
    /// Compatibility query without caller-managed work. A provider may
    /// refuse it or start a separate search. Use [`Self::sample_with`] for
    /// shared work and cancellation across a larger operation.
    fn sample(&self, p: Vec3) -> Result<f64, Error>;
    /// Return the scalar semantics guaranteed by the definition.
    fn metric(&self) -> Metric {
        Metric::General
    }
    /// Spatial gradient. At a nonsmooth point return Unknown.
    fn gradient(&self, _p: Vec3) -> Result<Vec3, Error> {
        Err(Error::Unsupported)
    }
    /// Enclose all field values in the closed box or signal uncertainty.
    fn bounds(&self, _b: Aabb) -> Result<Interval, Error> {
        Err(Error::Unsupported)
    }
    /// Metered sample. Providers must explicitly support shared accounting.
    fn sample_with(&self, _p: Vec3, _budget: &mut Budget, stop: &Stop) -> Result<f64, Error> {
        stop.check().map_err(|_| Error::Cancelled)?;
        Err(Error::Unsupported)
    }
    /// Metered gradient. Providers must explicitly support shared accounting.
    fn gradient_with(&self, _p: Vec3, _budget: &mut Budget, stop: &Stop) -> Result<Vec3, Error> {
        stop.check().map_err(|_| Error::Cancelled)?;
        Err(Error::Unsupported)
    }
    /// Metered bounds. Providers must explicitly support shared accounting.
    fn bounds_with(&self, _b: Aabb, _budget: &mut Budget, stop: &Stop) -> Result<Interval, Error> {
        stop.check().map_err(|_| Error::Cancelled)?;
        Err(Error::Unsupported)
    }
    /// Sufficient local evidence for checking a mixed meshing cell. True
    /// promises the same sign (including zero) as a continuous function
    /// on the entire closed box which, for each axis, is either independent
    /// of that coordinate or strictly monotone with one fixed direction on
    /// every parallel segment. A corner or gradient sample is insufficient.
    /// False means no proof. This does not bound distance or certify a mesh.
    fn axis_regular_with(
        &self,
        _b: Aabb,
        _budget: &mut Budget,
        stop: &Stop,
    ) -> Result<bool, Error> {
        stop.check().map_err(|_| Error::Cancelled)?;
        Ok(false)
    }
    /// Samples in input order. Any error aborts the batch.
    fn batch(&self, ps: &[Vec3]) -> Result<Vec<f64>, Error> {
        ps.iter().map(|&p| self.sample(p)).collect()
    }
}

/// Host-supplied access to external geometry. Resolution must check the revision.
pub trait Provider {
    /// Return Missing if the requested revision is unavailable.
    fn resolve(&self, id: u64, revision: u64) -> Result<&dyn Field, Error>;
}

/// A single expression. CSG combines signs and does not in general preserve distance.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Node {
    /// Local X coordinate in mm.
    X,
    /// Local Y coordinate in mm.
    Y,
    /// Local Z coordinate in mm.
    Z,
    /// Finite scalar.
    Constant(f64),
    /// Sum.
    Add(Id, Id),
    /// Subtraction.
    Sub(Id, Id),
    /// Product.
    Mul(Id, Id),
    /// Quotient, undefined at zero denominator.
    Div(Id, Id),
    /// Negation.
    Neg(Id),
    /// Absolute value.
    Abs(Id),
    /// Nonnegative square root, undefined for negative inputs.
    Sqrt(Id),
    /// Sine of a scalar in radians.
    Sin(Id),
    /// Cosine of a scalar in radians.
    Cos(Id),

    /// Ball with positive radius.
    Sphere {
        /// World or parent-local centre.
        center: Vec3,
        /// Radius in mm.
        radius: f64,
    },
    /// Axis-aligned box with positive half lengths.
    Box {
        /// Centre.
        center: Vec3,
        /// Half lengths in mm.
        half: Vec3,
    },
    /// Pointwise minimum.
    Union(Id, Id),
    /// Pointwise maximum.
    Intersection(Id, Id),
    /// Maximum of first field and negative second field.
    Difference(Id, Id),
    /// Field at a parent point `p` is `child(Rᵀ(p − t))`. The stored coefficients
    /// define this pullback, including any rounding in the rotation. Only an
    /// exactly orthogonal matrix makes its transpose an exact inverse.
    Rigid {
        /// Earlier node.
        child: Id,
        /// Row-major R. Its columns are the local axes in parent coordinates,
        /// checked with [`scx_num::frame::AXIS_TOLERANCE`].
        rotation: [Vec3; 3],
        /// Parent-space displacement in mm.
        translation: Vec3,
    },
    /// Reference resolved by a Provider. No executable code is stored.
    External {
        /// Host-defined geometry key.
        id: u64,
        /// Exact version of the geometry to use.
        revision: u64,
    },
}

/// Topologically ordered graph, encoded by [`Graph::to_bytes`].
#[derive(Debug, Clone, PartialEq)]
pub struct Graph {
    /// Node IDs are local to this list.
    pub nodes: Vec<Node>,
    /// Node representing the requested shape.
    pub root: Id,
}

fn check(ok: bool) -> Result<(), Error> {
    if ok { Ok(()) } else { Err(Error::Invalid) }
}
fn finite(v: Vec3) -> bool {
    v.into_iter().all(f64::is_finite)
}
fn rotation_ok([[a, b, c], [d, e, f], [g, h, i]]: [Vec3; 3]) -> bool {
    use scx_num::{affine_fit::proper_axes, frame::AXIS_TOLERANCE, vector3d::Vec3 as Axis};
    proper_axes(
        [Axis::new(a, d, g), Axis::new(b, e, h), Axis::new(c, f, i)],
        AXIS_TOLERANCE,
    )
}

fn validate_node(node: &Node, i: usize) -> Result<(), Error> {
    let prior = |id: Id| (id as usize) < i;
    check(match *node {
        Node::Sphere { center, radius } => finite(center) && radius.is_finite() && radius > 0.,
        Node::Box { center, half } => {
            finite(center) && finite(half) && half.into_iter().all(|x| x > 0.)
        }

        Node::Rigid {
            child,
            rotation,
            translation,
        } => prior(child) && finite(translation) && rotation_ok(rotation),
        Node::External { .. } | Node::X | Node::Y | Node::Z => true,
        Node::Constant(x) => x.is_finite(),
        Node::Union(a, b)
        | Node::Intersection(a, b)
        | Node::Difference(a, b)
        | Node::Add(a, b)
        | Node::Sub(a, b)
        | Node::Mul(a, b)
        | Node::Div(a, b) => prior(a) && prior(b),
        Node::Neg(a) | Node::Abs(a) | Node::Sqrt(a) | Node::Sin(a) | Node::Cos(a) => prior(a),
    })
}
impl Graph {
    /// Validate storage and parameters. External keys resolve only at query time.
    pub fn validate(&self) -> Result<(), Error> {
        if self.nodes.len() > NODE_LIMIT {
            return Err(Error::Limit);
        }
        check((self.root as usize) < self.nodes.len())?;
        for (i, node) in self.nodes.iter().enumerate() {
            validate_node(node, i)?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn round_trip_all_tags_and_reject_partial_data() -> Result<(), Error> {
        let g = Graph {
            root: 6,
            nodes: vec![
                Node::Sphere {
                    center: [0.; 3],
                    radius: 1.,
                },
                Node::Box {
                    center: [1.; 3],
                    half: [1.; 3],
                },
                Node::Union(0, 1),
                Node::Intersection(1, 2),
                Node::Difference(2, 3),
                Node::Rigid {
                    child: 4,
                    rotation: [[0., 1., 0.], [-1., 0., 0.], [0., 0., 1.]],
                    translation: [1., 2., 3.],
                },
                Node::External {
                    id: 37,
                    revision: 42,
                },
            ],
        };
        let mut bytes = g.to_bytes()?;
        let restored = Graph::from_bytes(&bytes)?;
        assert_eq!(restored, g);
        assert_eq!(restored.to_bytes()?, bytes);
        for n in 0..bytes.len() {
            assert!(Graph::from_bytes(bytes.get(..n).ok_or(Error::Invalid)?).is_err());
        }
        bytes.push(0);
        assert_eq!(Graph::from_bytes(&bytes), Err(Error::Invalid));
        assert_eq!(Graph::from_bytes(b"SCFG\x03"), Err(Error::Unsupported));
        assert_eq!(
            Graph::from_bytes(b"SCFG\x01\xff\xff\xff\xff"),
            Err(Error::Limit)
        );
        Ok(())
    }
    #[test]
    fn ordered_kernel_corners() -> Result<(), Error> {
        let a = Point3::new(0., -1., 0.);
        let b = Point3::new(1., 2., 0.);
        assert_eq!(Aabb::from_points(a, b)?.corners(), [a, b]);
        assert_eq!(Aabb::from_points(b, a), Err(Error::Invalid));
        Ok(())
    }
    #[test]
    fn rigid_rejects_scale_and_shear_beyond_kernel_axis_tolerance() {
        for rotation in [
            [[1. + 4e-13, 0., 0.], [0., 1., 0.], [0., 0., 1.]],
            [[1., 4e-13, 0.], [0., 1., 0.], [0., 0., 1.]],
        ] {
            let g = Graph {
                root: 1,
                nodes: vec![
                    Node::X,
                    Node::Rigid {
                        child: 0,
                        rotation,
                        translation: [0.; 3],
                    },
                ],
            };
            assert_eq!(g.validate(), Err(Error::Invalid));
            assert_eq!(g.to_bytes(), Err(Error::Invalid));
        }
    }

    #[test]
    fn invalid_definitions_are_rejected() {
        let sphere = Node::Sphere {
            center: [0.; 3],
            radius: 1.,
        };
        for n in [
            Node::Box {
                center: [0.; 3],
                half: [0.; 3],
            },
            Node::Sphere {
                center: [0.; 3],
                radius: f64::NAN,
            },
            Node::Difference(0, 1),
            Node::Union(0, 10),
            Node::Rigid {
                child: 0,
                rotation: [[1., 0., 0.], [0., 1., 0.], [0., 0., -1.]],
                translation: [0.; 3],
            },
        ] {
            assert_eq!(
                Graph {
                    root: 1,
                    nodes: vec![sphere, n]
                }
                .validate(),
                Err(Error::Invalid)
            );
        }
        assert_eq!(
            Graph {
                root: 1,
                nodes: vec![sphere]
            }
            .validate(),
            Err(Error::Invalid)
        );
    }

    #[test]
    fn analytic_fixture_contract() -> Result<(), Error> {
        let sphere = Sphere {
            center: [0.; 3],
            radius: 1.,
        };
        let cuboid = BoxField {
            center: [0.; 3],
            half: [1.; 3],
        };
        for f in [&sphere as &dyn Field, &cuboid as &dyn Field] {
            assert_eq!(f.metric(), Metric::SignedDistance);
            assert_eq!(
                f.batch(&[[0.; 3], [1., 0., 0.], [2., 0., 0.]])?,
                vec![-1., 0., 1.]
            );
            assert_eq!(f.gradient([0.; 3]), Err(Error::Unknown));
            assert_eq!(f.gradient([1., 0., 0.])?, [1., 0., 0.]);
            let r = f.bounds(Aabb {
                min: [-2.; 3],
                max: [2.; 3],
            })?;
            assert!(r.lo <= -1. && r.hi >= f.sample([2.; 3])?);
            assert!(
                f.bounds(Aabb {
                    min: [2.; 3],
                    max: [3.; 3]
                })?
                .lo > 0.
            );
            assert!(
                f.bounds(Aabb {
                    min: [-0.1; 3],
                    max: [0.1; 3]
                })?
                .hi < 0.
            );
            assert_eq!(f.sample([f64::NAN; 3]), Err(Error::Invalid));
            assert_eq!(
                f.bounds(Aabb {
                    min: [2.; 3],
                    max: [1.; 3]
                }),
                Err(Error::Invalid)
            );
        }
        assert_eq!(cuboid.gradient([1., 1., 1.]), Err(Error::Unknown));
        Ok(())
    }
}
