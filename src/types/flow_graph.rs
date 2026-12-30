use super::{MeshTopology, Rect, Triangle, UndirectedGraph, Vec2};
use crate::voronoi::compute_clipped_voronoi_areas_csr;
use petgraph::graph::NodeIndex;
use rayon::prelude::*;
use std::cmp::Ordering;
use std::collections::{BinaryHeap, HashMap};
use std::sync::atomic::{AtomicUsize, Ordering as AtomicOrdering};

pub const NODE_LAKE: usize = usize::MAX - 1;
pub const NODE_EXTERNAL: usize = usize::MAX;

const PAR_NODE_THRESHOLD: usize = 1024;
const PAR_EDGE_CHUNK: usize = 4096;
pub(crate) const PAR_TREE_THRESHOLD: usize = 512;

/// Local stream routing rule when constructing the initial stream tree `T` (Sec. 4.2).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FlowRouting {
    /// Route to the strictly lower neighbor maximizing `(h_i - h_j) / ||p_i - p_j||`.
    SteepestDescent,
    /// Route to the neighbor with the strictly lowest elevation `h_j < h_i` (Sec. 4.2 text).
    LowestNeighbor,
}

#[derive(Clone, Copy, Debug)]
struct PassInfo {
    node_in_b0: usize,
    node_in_b1: usize,
    pass_height: f64,
}

#[derive(Clone, Copy, Debug)]
struct LakeArc {
    from_basin: usize,
    target_pass_node: usize,
    pass_height: f64,
}

#[derive(Clone, Copy, Debug)]
struct CandidatePass {
    pass_height: f64,
    from_basin: usize,
    to_basin: usize,
    target_pass_node: usize,
}

impl PartialEq for CandidatePass {
    fn eq(&self, other: &Self) -> bool {
        self.pass_height.to_bits() == other.pass_height.to_bits()
            && self.from_basin == other.from_basin
            && self.to_basin == other.to_basin
            && self.target_pass_node == other.target_pass_node
    }
}

impl Eq for CandidatePass {}

impl PartialOrd for CandidatePass {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for CandidatePass {
    fn cmp(&self, other: &Self) -> Ordering {
        // Reverse order for min-heap behavior in std::collections::BinaryHeap
        other
            .pass_height
            .total_cmp(&self.pass_height)
            .then_with(|| other.from_basin.cmp(&self.from_basin))
            .then_with(|| other.to_basin.cmp(&self.to_basin))
            .then_with(|| other.target_pass_node.cmp(&self.target_pass_node))
    }
}

/// Borrowed view of the modified stream forest `T_tilde` laid out in contiguous DFS pre-order,
/// enabling lock-free parallel divide-and-conquer bottom-up and top-down tree solvers.
pub(crate) struct TreeLayoutRef<'a> {
    pub preorder: &'a [usize],
    pub pos_in_order: &'a [usize],
    pub subtree_len: &'a [usize],
    pub child_offsets: &'a [usize],
    pub children: &'a [usize],
    pub roots: &'a [usize],
}

struct FlowWorkspace {
    prev_flow: Vec<usize>,
    basin_roots: Vec<usize>,
    basin_is_external: Vec<bool>,
    atomic_basin_id: Vec<AtomicUsize>,
    child_counts: Vec<usize>,
    child_offsets: Vec<usize>,
    children: Vec<usize>,
    write_cursor: Vec<usize>,
    roots: Vec<usize>,
    pos_in_order: Vec<usize>,
    subtree_len: Vec<usize>,
    dfs_stack: Vec<(usize, usize)>,
    drainage_preorder: Vec<f64>,
}

impl FlowWorkspace {
    fn new(n: usize) -> Self {
        let mut atomic_basin_id = Vec::with_capacity(n);
        for _ in 0..n {
            atomic_basin_id.push(AtomicUsize::new(usize::MAX));
        }
        Self {
            prev_flow: vec![NODE_LAKE; n],
            basin_roots: Vec::new(),
            basin_is_external: Vec::new(),
            atomic_basin_id,
            child_counts: vec![0; n],
            child_offsets: vec![0; n + 1],
            children: Vec::with_capacity(n),
            write_cursor: vec![0; n],
            roots: Vec::new(),
            pos_in_order: vec![0; n],
            subtree_len: vec![1; n],
            dfs_stack: Vec::with_capacity(256),
            drainage_preorder: vec![0.0; n],
        }
    }
}

pub struct FlowGraph {
    /// Modified stream tree `T_tilde` receiver per node (`NODE_EXTERNAL` at river mouths).
    pub flow: Vec<usize>,
    /// Unmodified steepest/lowest neighbor stream tree `T` before lake overflow connection.
    pub base_flow: Vec<usize>,
    /// Internal local-minimum root node indices prior to lake overflow connection.
    pub lakes: Vec<usize>,
    /// Direct Voronoi rainfall area `a_k` per node (`m^2`).
    pub cell_areas: Vec<f64>,
    /// Accumulated upstream drainage area `A_k` per node (`m^2`).
    pub drainage_areas: Vec<f64>,
    /// Leaves-to-roots topological order over `T_tilde`.
    pub sorted_nodes: Vec<usize>,
    /// Roots-to-leaves topological (DFS pre-order) order `P` over `T_tilde`.
    pub root_to_leaf_order: Vec<usize>,
    /// Boundary / river-mouth marker (`true` => fixed sea-level outflow).
    pub is_external: Vec<bool>,
    /// Basin index `L(N_k)` of each node in the initial stream forest `T`.
    pub basin_id: Vec<usize>,
    /// Minimax overflow sill water elevation for nodes belonging to internal lake basins (`0.0` for external basins).
    pub lake_water_level: Vec<f64>,
    /// Number of nodes whose receiver in `flow` changed during the most recent `update()`.
    pub receiver_changes: usize,
    /// Enable the Cordonnier `O(N + M log M)` lake overflow connection (`T -> T_tilde`).
    pub enable_lake_overflow: bool,
    /// Routing strategy for building `T`.
    pub routing: FlowRouting,
    graph: UndirectedGraph,
    topology: MeshTopology,
    heights: Vec<f64>,
    points: Vec<f64>,
    ws: FlowWorkspace,
}

impl FlowGraph {
    pub fn new(
        node_count: usize,
        graph: UndirectedGraph,
        points: Vec<f64>,
        heights: Vec<f64>,
    ) -> Self {
        Self::with_metadata(
            node_count,
            graph,
            points,
            heights,
            vec![1.0; node_count],
            vec![false; node_count],
            true,
            FlowRouting::SteepestDescent,
        )
    }

    #[allow(clippy::too_many_arguments)]
    pub fn with_metadata(
        node_count: usize,
        graph: UndirectedGraph,
        points: Vec<f64>,
        heights: Vec<f64>,
        cell_areas: Vec<f64>,
        is_external: Vec<bool>,
        enable_lake_overflow: bool,
        routing: FlowRouting,
    ) -> Self {
        assert_eq!(points.len(), node_count * 2);
        let topology = MeshTopology::from_graph_flat_points(node_count, &graph, &points);
        Self::with_topology_and_metadata(
            node_count,
            graph,
            topology,
            points,
            heights,
            cell_areas,
            is_external,
            enable_lake_overflow,
            routing,
        )
    }

    #[allow(clippy::too_many_arguments)]
    pub(crate) fn with_topology_and_metadata(
        node_count: usize,
        graph: UndirectedGraph,
        topology: MeshTopology,
        points: Vec<f64>,
        heights: Vec<f64>,
        cell_areas: Vec<f64>,
        is_external: Vec<bool>,
        enable_lake_overflow: bool,
        routing: FlowRouting,
    ) -> Self {
        assert_eq!(points.len(), node_count * 2);
        assert_eq!(heights.len(), node_count);
        assert_eq!(cell_areas.len(), node_count);
        assert_eq!(is_external.len(), node_count);

        let initial_flow: Vec<usize> = is_external
            .iter()
            .map(|&ext| if ext { NODE_EXTERNAL } else { NODE_LAKE })
            .collect();

        Self {
            flow: initial_flow.clone(),
            base_flow: initial_flow,
            lakes: Vec::new(),
            drainage_areas: cell_areas.clone(),
            cell_areas,
            sorted_nodes: (0..node_count).collect(),
            root_to_leaf_order: (0..node_count).collect(),
            is_external,
            basin_id: vec![0; node_count],
            lake_water_level: vec![0.0; node_count],
            receiver_changes: 0,
            enable_lake_overflow,
            routing,
            graph,
            topology,
            heights,
            points,
            ws: FlowWorkspace::new(node_count),
        }
    }

    /// Build a deduplicated undirected Delaunay graph and detect hull boundary vertices
    /// (edges incident to only a single triangle).
    pub fn build_graph_and_boundary(
        node_count: usize,
        triangles: &[Triangle],
    ) -> (UndirectedGraph, Vec<bool>) {
        let mut graph = UndirectedGraph::with_capacity(node_count, triangles.len() * 2);
        for _ in 0..node_count {
            graph.add_node(());
        }

        let mut raw_edges: Vec<(usize, usize)> = Vec::with_capacity(triangles.len() * 3);
        for t in triangles {
            for (a, b) in [(t.v0, t.v1), (t.v1, t.v2), (t.v2, t.v0)] {
                if a != b {
                    raw_edges.push(if a < b { (a, b) } else { (b, a) });
                }
            }
        }

        if raw_edges.len() >= PAR_EDGE_CHUNK {
            raw_edges.par_sort_unstable();
        } else {
            raw_edges.sort_unstable();
        }

        let mut hull_boundary = vec![false; node_count];
        let mut idx = 0;
        while idx < raw_edges.len() {
            let edge = raw_edges[idx];
            let mut count = 1usize;
            while idx + count < raw_edges.len() && raw_edges[idx + count] == edge {
                count += 1;
            }
            graph.add_edge(NodeIndex::new(edge.0), NodeIndex::new(edge.1), ());
            if count < 2 {
                hull_boundary[edge.0] = true;
                hull_boundary[edge.1] = true;
            }
            idx += count;
        }

        (graph, hull_boundary)
    }

    /// Construct a physical `FlowGraph` from a triangulated point cloud over `bounds`,
    /// automatically computing clipped Voronoi areas `a_k` and hull boundary river mouths.
    pub fn from_mesh(
        points: &[Vec2],
        triangles: &[Triangle],
        heights: Vec<f64>,
        bounds: Rect<f64>,
        is_external_override: Option<Vec<bool>>,
    ) -> Self {
        let n = points.len();
        let (graph, detected_boundary) = Self::build_graph_and_boundary(n, triangles);
        let is_external = match is_external_override {
            Some(ext) => {
                assert_eq!(ext.len(), n);
                if ext.iter().any(|&b| b) {
                    ext
                } else {
                    detected_boundary
                }
            }
            None => detected_boundary,
        };

        let mut flat_points = Vec::with_capacity(n * 2);
        for p in points {
            flat_points.push(p[0]);
            flat_points.push(p[1]);
        }
        let topology = MeshTopology::from_graph_flat_points(n, &graph, &flat_points);
        let cell_areas = compute_clipped_voronoi_areas_csr(points, &topology, bounds);

        Self::with_topology_and_metadata(
            n,
            graph,
            topology,
            flat_points,
            heights,
            cell_areas,
            is_external,
            true,
            FlowRouting::SteepestDescent,
        )
    }

    /// Recompute stream trees `T`, lake overflow `T_tilde` (`O(N + M log M)`), and drainage areas `A_k` (`O(N)`).
    pub fn update(&mut self) {
        self.ws.prev_flow.copy_from_slice(&self.flow);

        // Step 1 (Sec. 4.2): Extract initial stream tree forest T
        self.compute_stream_trees();

        // Step 2 (Sec. 4.3): Connect internal lakes to river mouths in O(N + M log M)
        self.flow.copy_from_slice(&self.base_flow);
        self.resolve_lake_overflow();

        // Track topological changes in T_tilde (Sec. 5 convergence metric)
        self.receiver_changes = if self.flow.len() >= PAR_NODE_THRESHOLD {
            self.flow
                .par_iter()
                .zip(self.ws.prev_flow.par_iter())
                .filter(|(&a, &b)| a != b)
                .count()
        } else {
            self.flow
                .iter()
                .zip(self.ws.prev_flow.iter())
                .filter(|(&a, &b)| a != b)
                .count()
        };

        // Step 3 (Sec. 5): DFS pre-order tree layout P and parallel subtree drainage area sum
        self.compute_drainage_areas();
    }

    fn compute_stream_trees(&mut self) {
        self.lakes.clear();
        let n = self.base_flow.len();
        let is_external = &self.is_external;
        let heights = &self.heights;
        let topology = &self.topology;
        let routing = self.routing;

        let pick_receiver = |i: usize| -> usize {
            if is_external[i] {
                return NODE_EXTERNAL;
            }

            let h_i = heights[i];
            let mut best = NODE_LAKE;
            let mut best_primary = f64::NEG_INFINITY;
            let mut best_secondary = f64::NEG_INFINITY;

            for (j, dist) in topology.neighbors_with_distances(i) {
                let dh = h_i - heights[j];
                if dh <= 0.0 || dist < 1e-12 {
                    continue;
                }
                let slope = dh / dist;

                let (primary, secondary) = match routing {
                    FlowRouting::SteepestDescent => (slope, -heights[j]),
                    FlowRouting::LowestNeighbor => (-heights[j], slope),
                };

                let is_better = match primary.total_cmp(&best_primary) {
                    Ordering::Greater => true,
                    Ordering::Less => false,
                    Ordering::Equal => match secondary.total_cmp(&best_secondary) {
                        Ordering::Greater => true,
                        Ordering::Less => false,
                        Ordering::Equal => j < best,
                    },
                };

                if is_better {
                    best = j;
                    best_primary = primary;
                    best_secondary = secondary;
                }
            }

            best
        };

        if n >= PAR_NODE_THRESHOLD {
            self.base_flow
                .par_iter_mut()
                .enumerate()
                .for_each(|(i, out)| *out = pick_receiver(i));
        } else {
            for (i, out) in self.base_flow.iter_mut().enumerate() {
                *out = pick_receiver(i);
            }
        }

        for (i, &target) in self.base_flow.iter().enumerate() {
            if target == NODE_LAKE {
                self.lakes.push(i);
            }
        }
    }

    fn resolve_lake_overflow(&mut self) {
        let n = self.base_flow.len();
        self.lake_water_level.fill(0.0);

        if n == 0 {
            return;
        }

        // Assign unique basin IDs from roots of T in deterministic node order
        self.ws.basin_roots.clear();
        self.ws.basin_is_external.clear();
        let mut num_external = 0usize;

        for i in 0..n {
            let bf = self.base_flow[i];
            if bf == NODE_EXTERNAL || bf == NODE_LAKE {
                let b = self.ws.basin_roots.len();
                self.basin_id[i] = b;
                self.ws.atomic_basin_id[i].store(b, AtomicOrdering::Relaxed);
                self.ws.basin_roots.push(i);
                let is_ext = bf == NODE_EXTERNAL;
                if is_ext {
                    num_external += 1;
                }
                self.ws.basin_is_external.push(is_ext);
            } else {
                self.basin_id[i] = usize::MAX;
                self.ws.atomic_basin_id[i].store(usize::MAX, AtomicOrdering::Relaxed);
            }
        }

        if n >= PAR_NODE_THRESHOLD {
            let base_flow = &self.base_flow;
            let atomic_basin = &self.ws.atomic_basin_id;

            (0..n).into_par_iter().chunks(512).for_each(|chunk| {
                let mut path = Vec::with_capacity(64);
                for start in chunk {
                    if atomic_basin[start].load(AtomicOrdering::Relaxed) != usize::MAX {
                        continue;
                    }
                    path.clear();
                    let mut curr = start;
                    let b = loop {
                        let id = atomic_basin[curr].load(AtomicOrdering::Relaxed);
                        if id != usize::MAX {
                            break id;
                        }
                        path.push(curr);
                        let next = base_flow[curr];
                        debug_assert!(next < n, "Non-root node must point to valid node index");
                        curr = next;
                    };
                    for &node in &path {
                        atomic_basin[node].store(b, AtomicOrdering::Relaxed);
                    }
                }
            });

            self.basin_id
                .par_iter_mut()
                .enumerate()
                .for_each(|(i, out)| *out = atomic_basin[i].load(AtomicOrdering::Relaxed));
        } else {
            let mut path = Vec::with_capacity(64);
            for start in 0..n {
                if self.basin_id[start] != usize::MAX {
                    continue;
                }
                path.clear();
                let mut curr = start;
                while self.basin_id[curr] == usize::MAX {
                    path.push(curr);
                    let next = self.base_flow[curr];
                    debug_assert!(next < n, "Non-root node must point to valid node index");
                    curr = next;
                }
                let b = self.basin_id[curr];
                for &node in &path {
                    self.basin_id[node] = b;
                }
            }
        }

        let num_basins = self.ws.basin_roots.len();
        let num_internal = num_basins - num_external;

        if !self.enable_lake_overflow || num_internal == 0 || num_external == 0 {
            return;
        }

        // Build lowest pass map between adjacent basins via parallel edge-chunk map-reduce
        let edges = self.topology.edges();
        let basin_id = &self.basin_id;
        let heights = &self.heights;

        let scan_edge_chunk = |chunk: &[(usize, usize)]| -> HashMap<(usize, usize), PassInfo> {
            let mut local_passes: HashMap<(usize, usize), PassInfo> = HashMap::new();
            for &(u, v) in chunk {
                let bu = basin_id[u];
                let bv = basin_id[v];
                if bu == bv {
                    continue;
                }
                let (b0, b1, n0, n1) = if bu < bv {
                    (bu, bv, u, v)
                } else {
                    (bv, bu, v, u)
                };
                let pass_height = heights[u].max(heights[v]);
                merge_pass_entry(
                    &mut local_passes,
                    (b0, b1),
                    PassInfo {
                        node_in_b0: n0,
                        node_in_b1: n1,
                        pass_height,
                    },
                );
            }
            local_passes
        };

        let best_passes = if edges.len() >= PAR_EDGE_CHUNK {
            edges
                .par_chunks(PAR_EDGE_CHUNK)
                .map(scan_edge_chunk)
                .reduce(HashMap::new, |mut acc, mut other| {
                    if acc.len() < other.len() {
                        std::mem::swap(&mut acc, &mut other);
                    }
                    for (key, cand) in other {
                        merge_pass_entry(&mut acc, key, cand);
                    }
                    acc
                })
        } else {
            scan_edge_chunk(edges)
        };

        // Adjacency list in G_L: lake_adj[j] holds candidate arcs flowing FROM neighbor basin i INTO j
        let mut lake_adj: Vec<Vec<LakeArc>> = vec![Vec::new(); num_basins];
        for ((b0, b1), info) in best_passes {
            lake_adj[b1].push(LakeArc {
                from_basin: b0,
                target_pass_node: info.node_in_b1,
                pass_height: info.pass_height,
            });
            lake_adj[b0].push(LakeArc {
                from_basin: b1,
                target_pass_node: info.node_in_b0,
                pass_height: info.pass_height,
            });
        }

        // Grow lake forest T_L inward from external river-mouth basins in O(M log M)
        let mut in_tree = vec![false; num_basins];
        let mut basin_water_level = vec![0.0; num_basins];
        let mut heap: BinaryHeap<CandidatePass> = BinaryHeap::new();

        for (b, &is_ext) in self.ws.basin_is_external.iter().enumerate() {
            if is_ext {
                in_tree[b] = true;
            }
        }

        for (b, &is_ext) in self.ws.basin_is_external.iter().enumerate() {
            if is_ext {
                for &arc in &lake_adj[b] {
                    if !in_tree[arc.from_basin] {
                        heap.push(CandidatePass {
                            pass_height: arc.pass_height,
                            from_basin: arc.from_basin,
                            to_basin: b,
                            target_pass_node: arc.target_pass_node,
                        });
                    }
                }
            }
        }

        while let Some(cand) = heap.pop() {
            let i = cand.from_basin;
            if in_tree[i] {
                continue;
            }
            in_tree[i] = true;

            // Connect bottom of lake i (N_i) to pass node belonging to basin j (X_j) (Fig. 7)
            let lake_bottom = self.ws.basin_roots[i];
            self.flow[lake_bottom] = cand.target_pass_node;
            basin_water_level[i] = cand.pass_height.max(basin_water_level[cand.to_basin]);

            for &arc in &lake_adj[i] {
                if !in_tree[arc.from_basin] {
                    heap.push(CandidatePass {
                        pass_height: arc.pass_height,
                        from_basin: arc.from_basin,
                        to_basin: i,
                        target_pass_node: arc.target_pass_node,
                    });
                }
            }
        }

        let basin_is_external = &self.ws.basin_is_external;
        if n >= PAR_NODE_THRESHOLD {
            self.lake_water_level
                .par_iter_mut()
                .enumerate()
                .for_each(|(k, wl)| {
                    let b = basin_id[k];
                    if !basin_is_external[b] && in_tree[b] {
                        *wl = basin_water_level[b];
                    }
                });
        } else {
            for k in 0..n {
                let b = basin_id[k];
                if !basin_is_external[b] && in_tree[b] {
                    self.lake_water_level[k] = basin_water_level[b];
                }
            }
        }
    }

    #[inline]
    pub fn distance(&self, i: usize, j: usize) -> f64 {
        let dx = self.points[i * 2] - self.points[j * 2];
        let dy = self.points[i * 2 + 1] - self.points[j * 2 + 1];
        (dx * dx + dy * dy).sqrt()
    }

    /// Build contiguous DFS pre-order layout of `T_tilde` (`root_to_leaf_order`) and accumulate
    /// `A_k = a_k + sum_{l in C(k)} A_l` in `O(N)` via parallel subtree divide-and-conquer (Sec. 5 & [BW13]).
    pub fn compute_drainage_areas(&mut self) {
        let n = self.flow.len();
        self.root_to_leaf_order.clear();
        self.sorted_nodes.clear();

        if n == 0 {
            return;
        }

        // Build CSR children table for `self.flow` in O(N) reusing workspace buffers
        self.ws.child_counts.fill(0);
        self.ws.roots.clear();

        for &target in &self.flow {
            if target != NODE_LAKE && target != NODE_EXTERNAL {
                self.ws.child_counts[target] += 1;
            }
        }

        self.ws.child_offsets[0] = 0;
        for i in 0..n {
            self.ws.child_offsets[i + 1] = self.ws.child_offsets[i] + self.ws.child_counts[i];
        }

        let total_children = self.ws.child_offsets[n];
        self.ws.children.resize(total_children, 0);
        self.ws
            .write_cursor
            .copy_from_slice(&self.ws.child_offsets[..n]);

        for (node, &target) in self.flow.iter().enumerate() {
            if target == NODE_LAKE || target == NODE_EXTERNAL {
                self.ws.roots.push(node);
            } else {
                let pos = self.ws.write_cursor[target];
                self.ws.children[pos] = node;
                self.ws.write_cursor[target] = pos + 1;
            }
        }

        // Iterative DFS pre-order traversal from roots so every tree and tributary subtree
        // occupies a contiguous slice `[pos_in_order[u] .. pos_in_order[u] + subtree_len[u]]`.
        self.ws.dfs_stack.clear();
        for &root in &self.ws.roots {
            let root_pos = self.root_to_leaf_order.len();
            self.ws.pos_in_order[root] = root_pos;
            self.root_to_leaf_order.push(root);
            self.ws
                .dfs_stack
                .push((root, self.ws.child_offsets[root]));

            while let Some((u, next_edge)) = self.ws.dfs_stack.last_mut() {
                let u_val = *u;
                let end_edge = self.ws.child_offsets[u_val + 1];
                if *next_edge < end_edge {
                    let child = self.ws.children[*next_edge];
                    *next_edge += 1;
                    let c_pos = self.root_to_leaf_order.len();
                    self.ws.pos_in_order[child] = c_pos;
                    self.root_to_leaf_order.push(child);
                    self.ws
                        .dfs_stack
                        .push((child, self.ws.child_offsets[child]));
                } else {
                    self.ws.subtree_len[u_val] =
                        self.root_to_leaf_order.len() - self.ws.pos_in_order[u_val];
                    self.ws.dfs_stack.pop();
                }
            }
        }

        debug_assert_eq!(
            self.root_to_leaf_order.len(),
            n,
            "Modified stream forest T_tilde must be acyclic and cover all N nodes"
        );

        // Reverse topological order (leaves to roots)
        self.sorted_nodes.reserve(n);
        self.sorted_nodes
            .extend(self.root_to_leaf_order.iter().rev().copied());

        // Initialize pre-order drainage buffer with direct Voronoi cell areas `a_k`
        let preorder = &self.root_to_leaf_order;
        let cell_areas = &self.cell_areas;
        if n >= PAR_NODE_THRESHOLD {
            self.ws
                .drainage_preorder
                .par_iter_mut()
                .enumerate()
                .for_each(|(pos, out)| *out = cell_areas[preorder[pos]]);
        } else {
            for (pos, out) in self.ws.drainage_preorder.iter_mut().enumerate() {
                *out = cell_areas[preorder[pos]];
            }
        }

        let layout = TreeLayoutRef {
            preorder: &self.root_to_leaf_order,
            pos_in_order: &self.ws.pos_in_order,
            subtree_len: &self.ws.subtree_len,
            child_offsets: &self.ws.child_offsets,
            children: &self.ws.children,
            roots: &self.ws.roots,
        };

        accumulate_sibling_subtrees(
            0,
            &mut self.ws.drainage_preorder,
            layout.roots,
            &layout,
            &self.flow,
        );

        // Gather pre-order drainage totals back into node-indexed `self.drainage_areas`
        let pos_in_order = &self.ws.pos_in_order;
        let drainage_preorder = &self.ws.drainage_preorder;
        if n >= PAR_NODE_THRESHOLD {
            self.drainage_areas
                .par_iter_mut()
                .enumerate()
                .for_each(|(node, out)| *out = drainage_preorder[pos_in_order[node]]);
        } else {
            for (node, out) in self.drainage_areas.iter_mut().enumerate() {
                *out = drainage_preorder[pos_in_order[node]];
            }
        }
    }

    pub(crate) fn topology(&self) -> &MeshTopology {
        &self.topology
    }

    pub(crate) fn tree_layout(&self) -> TreeLayoutRef<'_> {
        TreeLayoutRef {
            preorder: &self.root_to_leaf_order,
            pos_in_order: &self.ws.pos_in_order,
            subtree_len: &self.ws.subtree_len,
            child_offsets: &self.ws.child_offsets,
            children: &self.ws.children,
            roots: &self.ws.roots,
        }
    }

    pub fn get_graph(&self) -> &UndirectedGraph {
        &self.graph
    }

    pub fn set_heights(&mut self, heights: Vec<f64>) {
        assert_eq!(heights.len(), self.heights.len());
        self.heights = heights;
    }

    pub fn set_heights_from_slice(&mut self, heights: &[f64]) {
        assert_eq!(heights.len(), self.heights.len());
        self.heights.copy_from_slice(heights);
    }

    pub fn heights(&self) -> &[f64] {
        &self.heights
    }
}

#[inline]
fn merge_pass_entry(
    map: &mut HashMap<(usize, usize), PassInfo>,
    key: (usize, usize),
    cand: PassInfo,
) {
    map.entry(key)
        .and_modify(|existing| {
            let replace = match cand.pass_height.total_cmp(&existing.pass_height) {
                Ordering::Less => true,
                Ordering::Greater => false,
                Ordering::Equal => {
                    (cand.node_in_b0, cand.node_in_b1)
                        < (existing.node_in_b0, existing.node_in_b1)
                }
            };
            if replace {
                *existing = cand;
            }
        })
        .or_insert(cand);
}

/// Partition `siblings` (with total node count `total_len`) into `(left_count, left_nodes)`
/// balanced around `total_len / 2`. Requires `siblings.len() >= 2`.
#[inline]
pub(crate) fn find_balanced_sibling_split(
    siblings: &[usize],
    subtree_len: &[usize],
    total_len: usize,
) -> (usize, usize) {
    debug_assert!(siblings.len() >= 2);
    let half = total_len / 2;
    let mut best_mid = 1usize;
    let mut prefix = subtree_len[siblings[0]];
    let mut best_prefix = prefix;
    let mut best_diff = prefix.abs_diff(half);

    for (idx, &sib) in siblings
        .iter()
        .enumerate()
        .take(siblings.len() - 1)
        .skip(1)
    {
        prefix += subtree_len[sib];
        let diff = prefix.abs_diff(half);
        if diff < best_diff {
            best_diff = diff;
            best_mid = idx + 1;
            best_prefix = prefix;
        }
        if prefix >= half {
            break;
        }
    }

    (best_mid, best_prefix)
}

fn accumulate_sibling_subtrees(
    start_pos: usize,
    slice: &mut [f64],
    siblings: &[usize],
    layout: &TreeLayoutRef<'_>,
    flow: &[usize],
) {
    if siblings.is_empty() || slice.len() <= 1 {
        return;
    }

    if slice.len() <= PAR_TREE_THRESHOLD {
        for &s in siblings {
            let s_offset = layout.pos_in_order[s] - start_pos;
            let s_len = layout.subtree_len[s];
            let sub = &mut slice[s_offset..s_offset + s_len];
            let sub_global_start = start_pos + s_offset;
            for local_idx in (1..s_len).rev() {
                let node = layout.preorder[sub_global_start + local_idx];
                let parent = flow[node];
                let parent_local = layout.pos_in_order[parent] - sub_global_start;
                sub[parent_local] += sub[local_idx];
            }
        }
        return;
    }

    if siblings.len() == 1 {
        let mut curr = siblings[0];
        let mut chain_len = 0usize;
        loop {
            let c_start = layout.child_offsets[curr];
            let c_end = layout.child_offsets[curr + 1];
            if c_end - c_start == 1 && (slice.len() - (chain_len + 1)) > PAR_TREE_THRESHOLD {
                chain_len += 1;
                curr = layout.children[c_start];
            } else {
                break;
            }
        }

        let c_start = layout.child_offsets[curr];
        let c_end = layout.child_offsets[curr + 1];
        let curr_children = &layout.children[c_start..c_end];

        if !curr_children.is_empty() {
            accumulate_sibling_subtrees(
                start_pos + chain_len + 1,
                &mut slice[chain_len + 1..],
                curr_children,
                layout,
                flow,
            );
            let mut acc = slice[chain_len];
            for &c in curr_children.iter().rev() {
                acc += slice[layout.pos_in_order[c] - start_pos];
            }
            slice[chain_len] = acc;
        }

        for idx in (0..chain_len).rev() {
            slice[idx] += slice[idx + 1];
        }
        return;
    }

    let (mid, left_nodes) =
        find_balanced_sibling_split(siblings, layout.subtree_len, slice.len());
    let (left_slice, right_slice) = slice.split_at_mut(left_nodes);
    let (left_sibs, right_sibs) = siblings.split_at(mid);

    rayon::join(
        || accumulate_sibling_subtrees(start_pos, left_slice, left_sibs, layout, flow),
        || {
            accumulate_sibling_subtrees(
                start_pos + left_nodes,
                right_slice,
                right_sibs,
                layout,
                flow,
            )
        },
    );
}
