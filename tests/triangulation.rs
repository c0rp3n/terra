use terra::delaunay::triangulate;
use terra::voronoi::Voronoi;
use terra::Vec2;

#[test]
fn triangulate_empty() {
    let points: Vec<Vec2> = Vec::new();
    let tris = triangulate(&points);
    assert!(tris.is_empty());
}

#[test]
fn triangulate_two_points() {
    let points = vec![
        Vec2::new(0.0, 0.0),
        Vec2::new(1.0, 1.0),
    ];
    let tris = triangulate(&points);
    assert!(tris.is_empty());
}

#[test]
fn triangulate_three_points() {
    let points = vec![
        Vec2::new(0.0, 0.0),
        Vec2::new(1.0, 0.0),
        Vec2::new(0.5, 1.0),
    ];
    let tris = triangulate(&points);
    assert!(!tris.is_empty());
}

#[test]
fn triangulate_square() {
    let points = vec![
        Vec2::new(0.0, 0.0),
        Vec2::new(1.0, 0.0),
        Vec2::new(1.0, 1.0),
        Vec2::new(0.0, 1.0),
    ];
    let tris = triangulate(&points);
    assert_eq!(tris.len(), 2);
}

#[test]
fn voronoi_basic() {
    // Need at least 4 points to create 2 triangles and 1 Voronoi edge
    let points = vec![
        Vec2::new(0.0, 0.0),
        Vec2::new(2.0, 0.0),
        Vec2::new(0.0, 2.0),
        Vec2::new(2.0, 2.0),
    ];
    let tris = triangulate(&points);
    
    let mut voronoi = Voronoi::new();
    voronoi.generate(&points, &tris);
    
    // Two triangles sharing an edge produce one Voronoi edge
    assert_eq!(voronoi.edges.len(), 1);
}

#[test]
fn voronoi_pentagon() {
    // 5 points in a pentagon create 3 triangles
    let points = vec![
        Vec2::new(1.0, 0.0),
        Vec2::new(0.309, 0.951),
        Vec2::new(-0.809, 0.588),
        Vec2::new(-0.809, -0.588),
        Vec2::new(0.309, -0.951),
    ];
    let tris = triangulate(&points);
    
    let mut voronoi = Voronoi::new();
    voronoi.generate(&points, &tris);
    
    // Should have some Voronoi edges
    assert!(!voronoi.edges.is_empty());
}
