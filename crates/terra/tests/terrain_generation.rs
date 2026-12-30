use terra::{TerrainGenerator, FlowGraph, Vec2};
use terra::delaunay::triangulate;

#[test]
fn test_terrain_generator_produces_valid_output() {
    let generator = TerrainGenerator::new(42);
    let (points, triangles, heights) = generator.generate(100, 100, 5.0, 0.05, 3);

    // Check that we got points
    assert!(!points.is_empty(), "Generator should produce points");
    
    // Check that we got triangles
    assert!(!triangles.is_empty(), "Generator should produce triangles");
    
    // Check that heights match point count
    assert_eq!(heights.len(), points.len(), "Heights should match point count");
    
    // Check that heights are not all the same (erosion happened)
    let min_h = heights.iter().cloned().fold(f64::INFINITY, |a, b| a.min(b));
    let max_h = heights.iter().cloned().fold(f64::NEG_INFINITY, |a, b| a.max(b));
    println!("Height range: {} to {} (diff: {})", min_h, max_h, max_h - min_h);
    assert!(max_h - min_h > 0.0, "Heights should vary after erosion");
}

#[test]
fn test_flow_routing_produces_valid_drainage_areas() {
    // Create a simple terrain with a clear slope
    let points = vec![
        Vec2::new(0.0, 0.0),
        Vec2::new(1.0, 0.0),
        Vec2::new(2.0, 0.0),
        Vec2::new(0.0, 1.0),
        Vec2::new(1.0, 1.0),
        Vec2::new(2.0, 1.0),
    ];
    
    let heights = vec![3.0, 2.0, 1.0, 3.0, 2.0, 1.0];
    
    let triangles = triangulate(&points);
    let mut graph = terra::types::UndirectedGraph::new_undirected();
    for _ in 0..points.len() {
        graph.add_node(());
    }
    for t in &triangles {
        use petgraph::graph::NodeIndex;
        let a = NodeIndex::new(t.v0);
        let b = NodeIndex::new(t.v1);
        let c = NodeIndex::new(t.v2);
        graph.add_edge(a, b, ());
        graph.add_edge(b, c, ());
        graph.add_edge(c, a, ());
    }
    
    let mut flow = FlowGraph::new(points.len(), graph, flatten_points(&points), heights);
    flow.update();
    
    // All drainage areas should be positive
    for &area in &flow.drainage_areas {
        assert!(area > 0.0, "Drainage area should be positive: {}", area);
    }
}

fn flatten_points(points: &[Vec2]) -> Vec<f64> {
    let mut flat = Vec::with_capacity(points.len() * 2);
    for p in points {
        flat.push(p[0]);
        flat.push(p[1]);
    }
    flat
}
