use super::{UndirectedGraph, Vec2};
use petgraph::graph::NodeIndex;
use rayon::prelude::*;

const PAR_NODE_THRESHOLD: usize = 1024;

/// Cache-contiguous Compressed Sparse Row (CSR) representation of a static planar mesh graph
/// with precomputed Euclidean edge lengths and canonical undirected edges `(u < v)`.
#[derive(Clone, Debug)]
pub struct MeshTopology {
    node_count: usize,
    adj_offsets: Vec<usize>,
    adj_neighbors: Vec<usize>,
    adj_distances: Vec<f64>,
    edges: Vec<(usize, usize)>,
}

impl MeshTopology {
    pub fn from_graph_points(points: &[Vec2], graph: &UndirectedGraph) -> Self {
        let n = points.len();
        if n == 0 {
            return Self::empty();
        }
        let adj_lists = Self::extract_sorted_neighbors(n, graph);
        Self::build_from_adj_lists(n, adj_lists, |u, v| {
            let dx = points[u][0] - points[v][0];
            let dy = points[u][1] - points[v][1];
            (dx * dx + dy * dy).sqrt()
        })
    }

    pub fn from_graph_flat_points(
        node_count: usize,
        graph: &UndirectedGraph,
        flat_points: &[f64],
    ) -> Self {
        assert_eq!(flat_points.len(), node_count * 2);
        if node_count == 0 {
            return Self::empty();
        }
        let adj_lists = Self::extract_sorted_neighbors(node_count, graph);
        Self::build_from_adj_lists(node_count, adj_lists, |u, v| {
            let dx = flat_points[u * 2] - flat_points[v * 2];
            let dy = flat_points[u * 2 + 1] - flat_points[v * 2 + 1];
            (dx * dx + dy * dy).sqrt()
        })
    }

    fn empty() -> Self {
        Self {
            node_count: 0,
            adj_offsets: vec![0],
            adj_neighbors: Vec::new(),
            adj_distances: Vec::new(),
            edges: Vec::new(),
        }
    }

    fn extract_sorted_neighbors(node_count: usize, graph: &UndirectedGraph) -> Vec<Vec<usize>> {
        let graph_nodes = graph.node_count();
        let build_one = |u: usize| -> Vec<usize> {
            if u >= graph_nodes {
                return Vec::new();
            }
            let mut nbs: Vec<usize> = graph
                .neighbors(NodeIndex::new(u))
                .map(|nb| nb.index())
                .filter(|&v| v != u && v < node_count)
                .collect();
            nbs.sort_unstable();
            nbs.dedup();
            nbs
        };

        if node_count >= PAR_NODE_THRESHOLD {
            (0..node_count).into_par_iter().map(build_one).collect()
        } else {
            (0..node_count).map(build_one).collect()
        }
    }

    fn build_from_adj_lists<F>(
        node_count: usize,
        adj_lists: Vec<Vec<usize>>,
        dist_fn: F,
    ) -> Self
    where
        F: Fn(usize, usize) -> f64 + Sync,
    {
        let mut adj_offsets = Vec::with_capacity(node_count + 1);
        adj_offsets.push(0);
        let mut total_directed = 0usize;
        let mut total_undirected = 0usize;

        for (u, nbs) in adj_lists.iter().enumerate() {
            total_directed += nbs.len();
            adj_offsets.push(total_directed);
            total_undirected += nbs.iter().filter(|&&v| u < v).count();
        }

        let mut adj_neighbors = Vec::with_capacity(total_directed);
        let mut edges = Vec::with_capacity(total_undirected);

        for (u, nbs) in adj_lists.into_iter().enumerate() {
            for v in nbs {
                if u < v {
                    edges.push((u, v));
                }
                adj_neighbors.push(v);
            }
        }

        let mut adj_distances = vec![0.0; total_directed];
        if node_count >= PAR_NODE_THRESHOLD {
            // Compute distances per node in parallel over disjoint CSR slices
            adj_distances
                .par_iter_mut()
                .enumerate()
                .for_each(|(edge_idx, out)| {
                    // Binary search node u owning edge_idx in adj_offsets
                    let u = adj_offsets.partition_point(|&off| off <= edge_idx) - 1;
                    let v = adj_neighbors[edge_idx];
                    *out = dist_fn(u, v);
                });
        } else {
            for u in 0..node_count {
                for idx in adj_offsets[u]..adj_offsets[u + 1] {
                    adj_distances[idx] = dist_fn(u, adj_neighbors[idx]);
                }
            }
        }

        Self {
            node_count,
            adj_offsets,
            adj_neighbors,
            adj_distances,
            edges,
        }
    }

    #[inline]
    pub fn node_count(&self) -> usize {
        self.node_count
    }

    #[inline]
    pub fn edges(&self) -> &[(usize, usize)] {
        &self.edges
    }

    #[inline]
    pub fn neighbors(&self, u: usize) -> &[usize] {
        &self.adj_neighbors[self.adj_offsets[u]..self.adj_offsets[u + 1]]
    }

    #[inline]
    pub fn neighbor_distances(&self, u: usize) -> &[f64] {
        &self.adj_distances[self.adj_offsets[u]..self.adj_offsets[u + 1]]
    }

    #[inline]
    pub fn neighbors_with_distances(&self, u: usize) -> impl Iterator<Item = (usize, f64)> + '_ {
        self.neighbors(u)
            .iter()
            .copied()
            .zip(self.neighbor_distances(u).iter().copied())
    }
}
