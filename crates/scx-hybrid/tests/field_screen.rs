// Written for solidcorex. Apache-2.0.
//! Exercise the shared field, evaluator and mesh contracts.
use scx_field::{Aabb, Error, Field, Graph, Node};
use scx_field_eval::{EdgeRoots, Evaluator, isolate_axis_edge};
use scx_field_mesh::{MeshError, Settings, embedding::Contact, mesh, mesh_screened_with_budget};
use scx_num::budget::{Budget, Stop};

#[test]
fn a_clean_triangle_audit_can_hide_a_void_in_a_mixed_cell() -> Result<(), MeshError> {
    let domain = Aabb {
        min: [-1.5; 3],
        max: [1.5; 3],
    };
    let settings = Settings {
        tolerance: 0.36,
        max_cells: 20_000,
    };
    let outer = Node::Sphere {
        center: [0.; 3],
        radius: 1.,
    };
    let plain = Evaluator::new(
        &Graph {
            nodes: vec![outer],
            root: 0,
        },
        None,
    )
    .map_err(MeshError::Field)?;
    let stop = Stop::new();
    let original =
        mesh_screened_with_budget(&plain, domain, settings, &mut Budget::unlimited(), &stop)?;
    assert!(original.is_closed_preview());
    // First void gives three roots on x in [15/16, 9/8]. Second void
    // misses every grid edge. Both are fully inside the unit sphere.
    for y in [0., 1. / 16.] {
        let center = [61. / 64., y, y];
        let graph = Graph {
            nodes: vec![
                outer,
                Node::Sphere {
                    center,
                    radius: 1. / 128.,
                },
                Node::Difference(0, 1),
            ],
            root: 2,
        };
        let f = Evaluator::new(&graph, None).map_err(MeshError::Field)?;
        assert!(f.sample(center).map_err(MeshError::Field)? > 0.);
        let edge = Aabb {
            min: [15. / 16., 0., 0.],
            max: [9. / 8., 0., 0.],
        };
        let EdgeRoots::Isolated(brackets) =
            isolate_axis_edge(&f, edge, &mut Budget::unlimited(), &stop)
                .map_err(MeshError::Field)?
        else {
            return Err(MeshError::Field(Error::Unknown));
        };
        let expected = if y == 0. {
            vec![121. / 128., 123. / 128., 1.]
        } else {
            vec![1.]
        };
        assert_eq!(brackets.len(), expected.len());
        for (r, x) in brackets.iter().zip(expected) {
            assert!(r.min[0] < x && r.max[0] > x);
        }
        let preview = mesh(&f, domain, settings)?;
        assert_eq!(preview.vertices, original.vertices);
        assert_eq!(preview.triangles, original.triangles);
        assert_eq!(preview.self_contact(1_000_000)?, Contact::Clear);
        assert!(preview.is_closed_preview());
        let mut budget = Budget::unlimited();
        let checked = mesh_screened_with_budget(&f, domain, settings, &mut budget, &stop)?;
        assert_eq!(checked.triangles, preview.triangles);
        assert_eq!(checked.vertices, preview.vertices);
        assert_eq!(checked.unresolved.len(), if y == 0. { 4 } else { 1 });
        assert!(!checked.is_closed_preview());
        assert_eq!(checked.self_contact(1_000_000)?, Contact::Unresolved);
        let mut short = Budget::new(budget.used() - 1);
        assert!(matches!(
            mesh_screened_with_budget(&f, domain, settings, &mut short, &stop),
            Err(MeshError::Field(Error::Limit))
        ));
    }
    Ok(())
}
