use terra::delaunay::triangulate;
use terra::poisson_disc_sampler::PoissonDiscSampler;
use terra::voronoi::{compute_clipped_voronoi_areas, Voronoi};
use terra::{FlowGraph, Rect, Triangle, Vec2, Vec3};

#[test]
fn triangulate_empty() {
    let points: Vec<Vec2> = Vec::new();
    let tris = triangulate(&points);
    assert!(tris.is_empty());
}

#[test]
fn triangulate_two_points() {
    let points = vec![Vec2::new(0.0, 0.0), Vec2::new(1.0, 1.0)];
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
    let points = vec![
        Vec2::new(0.0, 0.0),
        Vec2::new(2.0, 0.0),
        Vec2::new(0.0, 2.0),
        Vec2::new(2.0, 2.0),
    ];
    let tris = triangulate(&points);

    let mut voronoi = Voronoi::new();
    voronoi.generate(&points, &tris);

    assert_eq!(voronoi.edges.len(), 1);
}

#[test]
fn voronoi_pentagon() {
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

    assert!(!voronoi.edges.is_empty());
}

#[test]
fn triangle_barycentric_spatial_interp_exact_on_vertices_and_linear_plane() {
    let plane = |x: f64, y: f64| 2.5 * x - 1.3 * y + 7.0;
    let p0 = Vec3::new(10.0, 20.0, plane(10.0, 20.0));
    let p1 = Vec3::new(80.0, 35.0, plane(80.0, 35.0));
    let p2 = Vec3::new(30.0, 95.0, plane(30.0, 95.0));

    // Exact vertex values (regression test for old direct-distance bug)
    assert!((Triangle::spatial_interp(&p0, &p1, &p2, &Vec2::new(10.0, 20.0)) - p0[2]).abs() < 1e-11);
    assert!((Triangle::spatial_interp(&p0, &p1, &p2, &Vec2::new(80.0, 35.0)) - p1[2]).abs() < 1e-11);
    assert!((Triangle::spatial_interp(&p0, &p1, &p2, &Vec2::new(30.0, 95.0)) - p2[2]).abs() < 1e-11);

    // Exact linear reproduction at interior points
    for &(u, v) in &[(0.2, 0.3), (0.5, 0.25), (1.0 / 3.0, 1.0 / 3.0), (0.05, 0.9)] {
        let w = 1.0 - u - v;
        let x = u * p0[0] + v * p1[0] + w * p2[0];
        let y = u * p0[1] + v * p1[1] + w * p2[1];
        let interp = Triangle::spatial_interp(&p0, &p1, &p2, &Vec2::new(x, y));
        let expected = plane(x, y);
        assert!(
            (interp - expected).abs() < 1e-10,
            "Linear plane mismatch: got {interp}, expected {expected}"
        );
    }
}

#[test]
fn clipped_voronoi_areas_partition_domain_exactly() {
    let domain_w = 50_000.0;
    let domain_h = 50_000.0;
    let mut sampler = PoissonDiscSampler::with_seed(2016);
    let sampled = sampler.sample_domain(domain_w, domain_h, 2_500.0, 30, true);
    let tris = triangulate(&sampled.points);
    let (graph, _boundary) = FlowGraph::build_graph_and_boundary(sampled.points.len(), &tris);

    let bounds = Rect::new(0.0, 0.0, domain_w, domain_h);
    let areas = compute_clipped_voronoi_areas(&sampled.points, &graph, bounds);

    assert_eq!(areas.len(), sampled.points.len());
    for (i, &a) in areas.iter().enumerate() {
        assert!(a > 0.0, "Voronoi cell {i} must have strictly positive area, got {a}");
    }

    let total_area: f64 = areas.iter().sum();
    let expected_area = domain_w * domain_h;
    let rel_err = (total_area - expected_area).abs() / expected_area;
    assert!(
        rel_err < 1e-9,
        "Clipped Voronoi areas must partition Omega exactly: sum={total_area}, expected={expected_area}, rel_err={rel_err}"
    );
}
