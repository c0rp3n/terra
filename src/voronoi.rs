use crate::types::{MeshTopology, Rect, Triangle, UndirectedGraph, Vec2};
use petgraph::graph::NodeIndex;
use rayon::prelude::*;
use std::collections::HashMap;

const PAR_VORONOI_THRESHOLD: usize = 512;

#[derive(Debug, Clone, Copy)]
pub struct VoronoiEdge {
    pub p0: Vec2,
    pub p1: Vec2,
}

pub struct Voronoi {
    pub edges: Vec<VoronoiEdge>,
    pub cells: Vec<Vec<Vec2>>,
    pub cell_areas: Vec<f64>,
}

impl Voronoi {
    pub fn new() -> Self {
        Self {
            edges: Vec::new(),
            cells: Vec::new(),
            cell_areas: Vec::new(),
        }
    }

    /// Generate dual Voronoi edges between circumcenters of adjacent Delaunay triangles in `O(T)`.
    pub fn generate(&mut self, points: &[Vec2], triangles: &[Triangle]) {
        self.edges.clear();

        let circumcenters: Vec<Vec2> = if triangles.len() >= PAR_VORONOI_THRESHOLD {
            triangles
                .par_iter()
                .map(|tri| {
                    circumcenter(&points[tri.v0], &points[tri.v1], &points[tri.v2])
                        .unwrap_or_default()
                })
                .collect()
        } else {
            triangles
                .iter()
                .map(|tri| {
                    circumcenter(&points[tri.v0], &points[tri.v1], &points[tri.v2])
                        .unwrap_or_default()
                })
                .collect()
        };

        // Map canonical undirected triangle edges (min_v, max_v) -> first triangle index
        let mut edge_to_tri: HashMap<(usize, usize), usize> =
            HashMap::with_capacity(triangles.len() * 2);

        for (tri_idx, tri) in triangles.iter().enumerate() {
            let tri_edges = [(tri.v0, tri.v1), (tri.v1, tri.v2), (tri.v2, tri.v0)];
            for (a, b) in tri_edges {
                let key = if a < b { (a, b) } else { (b, a) };
                if let Some(&other_tri) = edge_to_tri.get(&key) {
                    self.edges.push(VoronoiEdge {
                        p0: circumcenters[other_tri],
                        p1: circumcenters[tri_idx],
                    });
                } else {
                    edge_to_tri.insert(key, tri_idx);
                }
            }
        }
    }

    /// Generate exact clipped Voronoi cells and cell areas over `bounds` in `O(N)`.
    pub fn generate_clipped(
        &mut self,
        points: &[Vec2],
        triangles: &[Triangle],
        graph: &UndirectedGraph,
        bounds: Rect<f64>,
    ) {
        self.generate(points, triangles);
        let (cells, areas) = compute_clipped_voronoi_cells(points, graph, bounds);
        self.cells = cells;
        self.cell_areas = areas;
    }
}

impl Default for Voronoi {
    fn default() -> Self {
        Self::new()
    }
}

/// Compute exact clipped Voronoi polygons and areas `a_k = Area(V(p_k) ∩ bounds)` in `O(N)`.
///
/// For any Delaunay triangulation of `points`, the Euclidean Voronoi cell of `p_i` is the
/// intersection of half-planes closer to `p_i` than each of its Delaunay neighbors `p_j`.
/// Intersecting those half-planes with the convex rectangle `bounds` yields exact clipped
/// cells whose areas sum to `(bounds.x1 - bounds.x0) * (bounds.y1 - bounds.y0)`.
pub fn compute_clipped_voronoi_cells(
    points: &[Vec2],
    graph: &UndirectedGraph,
    bounds: Rect<f64>,
) -> (Vec<Vec<Vec2>>, Vec<f64>) {
    let n = points.len();
    let domain_poly = [
        Vec2::new(bounds.x0, bounds.y0),
        Vec2::new(bounds.x1, bounds.y0),
        Vec2::new(bounds.x1, bounds.y1),
        Vec2::new(bounds.x0, bounds.y1),
    ];

    let clip_one = |i: usize, pi: &Vec2| -> (Vec<Vec2>, f64) {
        let mut poly = domain_poly.to_vec();
        let node = NodeIndex::new(i);
        if node.index() < graph.node_count() {
            for nb in graph.neighbors(node) {
                let j = nb.index();
                if j == i {
                    continue;
                }
                poly = clip_polygon_bisector(&poly, pi, &points[j]);
                if poly.len() < 3 {
                    break;
                }
            }
        }
        let area = polygon_area(&poly);
        (poly, area)
    };

    if n >= PAR_VORONOI_THRESHOLD {
        points
            .par_iter()
            .enumerate()
            .map(|(i, pi)| clip_one(i, pi))
            .unzip()
    } else {
        points
            .iter()
            .enumerate()
            .map(|(i, pi)| clip_one(i, pi))
            .unzip()
    }
}

/// Compute only the clipped Voronoi cell areas `a_k` in `O(N)` without allocating result polygons.
pub fn compute_clipped_voronoi_areas(
    points: &[Vec2],
    graph: &UndirectedGraph,
    bounds: Rect<f64>,
) -> Vec<f64> {
    let n = points.len();
    let domain_poly = [
        Vec2::new(bounds.x0, bounds.y0),
        Vec2::new(bounds.x1, bounds.y0),
        Vec2::new(bounds.x1, bounds.y1),
        Vec2::new(bounds.x0, bounds.y1),
    ];

    let clip_area = |i: usize, pi: &Vec2, poly: &mut Vec<Vec2>, next_poly: &mut Vec<Vec2>| -> f64 {
        poly.clear();
        poly.extend_from_slice(&domain_poly);

        let node = NodeIndex::new(i);
        if node.index() < graph.node_count() {
            for nb in graph.neighbors(node) {
                let j = nb.index();
                if j == i {
                    continue;
                }
                clip_polygon_bisector_into(poly, pi, &points[j], next_poly);
                std::mem::swap(poly, next_poly);
                if poly.len() < 3 {
                    break;
                }
            }
        }
        polygon_area(poly)
    };

    if n >= PAR_VORONOI_THRESHOLD {
        points
            .par_iter()
            .enumerate()
            .map_init(
                || (Vec::with_capacity(16), Vec::with_capacity(16)),
                |(poly, next_poly), (i, pi)| clip_area(i, pi, poly, next_poly),
            )
            .collect()
    } else {
        let mut poly = Vec::with_capacity(16);
        let mut next_poly = Vec::with_capacity(16);
        points
            .iter()
            .enumerate()
            .map(|(i, pi)| clip_area(i, pi, &mut poly, &mut next_poly))
            .collect()
    }
}

/// CSR-accelerated clipped Voronoi cell area computation over `MeshTopology`.
pub(crate) fn compute_clipped_voronoi_areas_csr(
    points: &[Vec2],
    topology: &MeshTopology,
    bounds: Rect<f64>,
) -> Vec<f64> {
    let n = points.len();
    let domain_poly = [
        Vec2::new(bounds.x0, bounds.y0),
        Vec2::new(bounds.x1, bounds.y0),
        Vec2::new(bounds.x1, bounds.y1),
        Vec2::new(bounds.x0, bounds.y1),
    ];

    let clip_area = |i: usize, pi: &Vec2, poly: &mut Vec<Vec2>, next_poly: &mut Vec<Vec2>| -> f64 {
        poly.clear();
        poly.extend_from_slice(&domain_poly);

        if i < topology.node_count() {
            for &j in topology.neighbors(i) {
                clip_polygon_bisector_into(poly, pi, &points[j], next_poly);
                std::mem::swap(poly, next_poly);
                if poly.len() < 3 {
                    break;
                }
            }
        }
        polygon_area(poly)
    };

    if n >= PAR_VORONOI_THRESHOLD {
        points
            .par_iter()
            .enumerate()
            .map_init(
                || (Vec::with_capacity(16), Vec::with_capacity(16)),
                |(poly, next_poly), (i, pi)| clip_area(i, pi, poly, next_poly),
            )
            .collect()
    } else {
        let mut poly = Vec::with_capacity(16);
        let mut next_poly = Vec::with_capacity(16);
        points
            .iter()
            .enumerate()
            .map(|(i, pi)| clip_area(i, pi, &mut poly, &mut next_poly))
            .collect()
    }
}

fn clip_polygon_bisector(poly: &[Vec2], pi: &Vec2, pj: &Vec2) -> Vec<Vec2> {
    let mut out = Vec::with_capacity(poly.len() + 1);
    clip_polygon_bisector_into(poly, pi, pj, &mut out);
    out
}

/// Sutherland-Hodgman clip of `poly` against `{ x : (x - 0.5*(pi + pj)) · (pj - pi) <= 0 }`.
fn clip_polygon_bisector_into(poly: &[Vec2], pi: &Vec2, pj: &Vec2, out: &mut Vec<Vec2>) {
    out.clear();
    if poly.is_empty() {
        return;
    }

    let mx = 0.5 * (pi[0] + pj[0]);
    let my = 0.5 * (pi[1] + pj[1]);
    let nx = pj[0] - pi[0];
    let ny = pj[1] - pi[1];

    if nx * nx + ny * ny < 1e-24 {
        out.extend_from_slice(poly);
        return;
    }

    let eval = |p: &Vec2| (p[0] - mx) * nx + (p[1] - my) * ny;

    let m = poly.len();
    for k in 0..m {
        let a = &poly[k];
        let b = &poly[(k + 1) % m];
        let fa = eval(a);
        let fb = eval(b);

        if fa <= 0.0 {
            out.push(*a);
        }

        if (fa < 0.0 && fb > 0.0) || (fa > 0.0 && fb < 0.0) {
            let t = fa / (fa - fb);
            out.push(Vec2::new(a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])));
        }
    }
}

#[inline]
pub fn polygon_area(poly: &[Vec2]) -> f64 {
    if poly.len() < 3 {
        return 0.0;
    }
    let mut sum = 0.0;
    for i in 0..poly.len() {
        let a = &poly[i];
        let b = &poly[(i + 1) % poly.len()];
        sum += a[0] * b[1] - b[0] * a[1];
    }
    0.5 * sum.abs()
}

fn circumcenter(a: &Vec2, b: &Vec2, c: &Vec2) -> Option<Vec2> {
    let ax = a[0];
    let ay = a[1];
    let bx = b[0];
    let by = b[1];
    let cx = c[0];
    let cy = c[1];

    let d = 2.0 * (ax * (by - cy) + bx * (cy - ay) + cx * (ay - by));
    if d.abs() < 1e-18 {
        return None;
    }

    let a2 = ax * ax + ay * ay;
    let b2 = bx * bx + by * by;
    let c2 = cx * cx + cy * cy;

    let ux = (a2 * (by - cy) + b2 * (cy - ay) + c2 * (ay - by)) / d;
    let uy = (a2 * (cx - bx) + b2 * (ax - cx) + c2 * (bx - ax)) / d;

    Some(Vec2::new(ux, uy))
}
