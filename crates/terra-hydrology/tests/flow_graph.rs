use terra_mesh::triangulate;
use terra_hydrology::{FlowGraph, FlowRouting, NODE_EXTERNAL, NODE_LAKE};
use terra_types::{Rect, Vec2};

/// Build a regular 5x5 grid mesh over `[0, 4] x [0, 4]` with perimeter external boundary nodes
/// and two nested interior lake depressions separated by known saddle passes.
#[test]
fn lake_overflow_connects_nested_basins_via_minimax_passes_and_conserves_area() {
    let mut points = Vec::with_capacity(25);
    let mut is_external = Vec::with_capacity(25);

    for gy in 0..5 {
        for gx in 0..5 {
            points.push(Vec2::new(gx as f64, gy as f64));
            is_external.push(gx == 0 || gx == 4 || gy == 0 || gy == 4);
        }
    }

    let idx = |gx: usize, gy: usize| -> usize { gy * 5 + gx };

    // Default rim height 10.0 on interior, 0.0 on perimeter boundary
    let mut heights = vec![0.0; 25];
    for gy in 1..4 {
        for gx in 1..4 {
            heights[idx(gx, gy)] = 10.0;
        }
    }

    // Lake A bottom at (1, 2) with h = 1.0, completely surrounded by high rim (10.0)
    // except a pass through (2, 2) of height 4.5 leading toward Lake B at (3, 2) with h = 2.0.
    // To prevent Lake A from draining directly to the left boundary (0, 2) at h = 0.0,
    // wait: (1, 2) is adjacent to external node (0, 2)! So let's use a 7x5 mesh so Lake A and Lake B
    // are insulated from the boundary by an interior mountain rim!
    let _ = (points, is_external, heights);

    let nx = 7usize;
    let ny = 5usize;
    let mut pts = Vec::with_capacity(nx * ny);
    let mut ext = Vec::with_capacity(nx * ny);
    for gy in 0..ny {
        for gx in 0..nx {
            pts.push(Vec2::new(gx as f64 * 100.0, gy as f64 * 100.0));
            ext.push(gx == 0 || gx == nx - 1 || gy == 0 || gy == ny - 1);
        }
    }
    let at = |gx: usize, gy: usize| -> usize { gy * nx + gx };

    let mut h = vec![0.0; nx * ny];
    // Interior mountain rim of 100 m everywhere inside (1..6, 1..4)
    for gy in 1..(ny - 1) {
        for gx in 1..(nx - 1) {
            h[at(gx, gy)] = 100.0;
        }
    }

    // Lake A at (2, 2): elevation 10 m (surrounded by 100 m rim on W/N/S)
    h[at(2, 2)] = 10.0;
    // Saddle pass between Lake A and Lake B at (3, 2): elevation 45 m
    h[at(3, 2)] = 45.0;
    // Lake B at (4, 2): elevation 20 m
    h[at(4, 2)] = 20.0;
    // Outlet saddle pass from Lake B toward eastern boundary at (5, 2): elevation 35 m
    h[at(5, 2)] = 35.0;

    let tris = triangulate(&pts);
    let bounds = Rect::new(0.0, 0.0, (nx - 1) as f64 * 100.0, (ny - 1) as f64 * 100.0);

    // 1. Without lake overflow: both Lake A and Lake B remain disconnected NODE_LAKE roots
    let mut fg_no_overflow =
        FlowGraph::from_mesh(&pts, &tris, h.clone(), bounds, Some(ext.clone()));
    fg_no_overflow.enable_lake_overflow = false;
    fg_no_overflow.update();

    assert!(fg_no_overflow.lakes.contains(&at(2, 2)));
    assert!(fg_no_overflow.lakes.contains(&at(4, 2)));
    assert_eq!(fg_no_overflow.flow[at(2, 2)], NODE_LAKE);
    assert_eq!(fg_no_overflow.flow[at(4, 2)], NODE_LAKE);

    // 2. With O(N + M log M) lake overflow: zero interior sinks remain, acyclic spanning forest,
    //    exact minimax water levels (Lake B = 35 m, Lake A = max(45 m, 35 m) = 45 m),
    //    and 100% of domain rainfall reaches external river mouths!
    let mut fg = FlowGraph::from_mesh(&pts, &tris, h, bounds, Some(ext));
    fg.enable_lake_overflow = true;
    fg.update();

    assert_eq!(
        fg.root_to_leaf_order.len(),
        nx * ny,
        "Modified stream forest T_tilde must be acyclic and include every node"
    );
    for i in 0..(nx * ny) {
        assert_ne!(
            fg.flow[i], NODE_LAKE,
            "Node {i} must not remain an unrouted sink when lake overflow is active"
        );
        if fg.is_external[i] {
            assert_eq!(fg.flow[i], NODE_EXTERNAL);
        }
    }

    assert!(
        (fg.lake_water_level[at(4, 2)] - 35.0).abs() < 1e-9,
        "Lake B water level should equal its 35 m outlet sill, got {}",
        fg.lake_water_level[at(4, 2)]
    );
    assert!(
        (fg.lake_water_level[at(2, 2)] - 45.0).abs() < 1e-9,
        "Lake A water level should equal its 45 m pass into Lake B, got {}",
        fg.lake_water_level[at(2, 2)]
    );

    let total_domain_area = ((nx - 1) * 100) as f64 * ((ny - 1) * 100) as f64;
    let mouth_drainage_sum: f64 = (0..(nx * ny))
        .filter(|&i| fg.is_external[i])
        .map(|i| fg.drainage_areas[i])
        .sum();
    let rel_err = (mouth_drainage_sum - total_domain_area).abs() / total_domain_area;
    assert!(
        rel_err < 1e-9,
        "100% of domain rainfall must exit through external river mouths: got {mouth_drainage_sum} vs {total_domain_area}"
    );
}

#[test]
fn lowest_neighbor_and_steepest_descent_routing_both_produce_acyclic_trees() {
    let nx = 6usize;
    let ny = 6usize;
    let mut pts = Vec::new();
    let mut ext = Vec::new();
    let mut heights = Vec::new();

    for gy in 0..ny {
        for gx in 0..nx {
            pts.push(Vec2::new(gx as f64 * 80.0, gy as f64 * 110.0));
            let is_border = gx == 0 || gx == nx - 1 || gy == 0 || gy == ny - 1;
            ext.push(is_border);
            heights.push(if is_border {
                0.0
            } else {
                ((gx * 17 + gy * 31) % 23) as f64 + 1.0
            });
        }
    }

    let tris = triangulate(&pts);
    let bounds = Rect::new(0.0, 0.0, (nx - 1) as f64 * 80.0, (ny - 1) as f64 * 110.0);

    for routing in [FlowRouting::SteepestDescent, FlowRouting::LowestNeighbor] {
        let mut fg =
            FlowGraph::from_mesh(&pts, &tris, heights.clone(), bounds, Some(ext.clone()));
        fg.routing = routing;
        fg.update();

        assert_eq!(fg.root_to_leaf_order.len(), nx * ny);
        for (i, &target) in fg.base_flow.iter().enumerate() {
            if target != NODE_EXTERNAL && target != NODE_LAKE {
                assert!(
                    heights[target] < heights[i],
                    "Base stream tree T must strictly decrease in elevation"
                );
            }
        }
    }
}
