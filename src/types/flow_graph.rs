use super::{Rect, Triangle, UndirectedGraph, Vec2};
use crate::voronoi::compute_clipped_voronoi_areas;
use petgraph::graph::NodeIndex;
use petgraph::visit::EdgeRef;
use std::cmp::Ordering;
use std::collections::{BinaryHeap, HashMap};

pub const NODE_LAKE: usize = usize::MAX - 1;
pub const NODE_EXTERNAL: usize = usize::MAX;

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
    /// Roots-to-leaves BFS order `P` over `T_tilde` (used by the `O(N)` implicit solver).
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
    heights: Vec<f64>,
    points: Vec<f64>,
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
            heights,
            points,
        }
    }

    /// Build a deduplicated undirected Delaunay graph and detect hull boundary vertices
    /// (edges incident to only a single triangle).
    pub fn build_graph_and_boundary(
        node_count: usize,
        triangles: &[Triangle],
    ) -> (UndirectedGraph, Vec<bool>) {
        let mut graph = UndirectedGraph::new_undirected();
        for _ in 0..node_count {
            graph.add_node(());
        }

        let mut edge_counts: HashMap<(usize, usize), u8> =
            HashMap::with_capacity(triangles.len() * 2);

        for t in triangles {
            for (a, b) in [(t.v0, t.v1), (t.v1, t.v2), (t.v2, t.v0)] {
                if a == b {
                    continue;
                }
                let key = if a < b { (a, b) } else { (b, a) };
                let count = edge_counts.entry(key).or_insert(0);
                *count = count.saturating_add(1);
            }
        }

        let mut sorted_edges: Vec<((usize, usize), u8)> = edge_counts.into_iter().collect();
        sorted_edges.sort_unstable_by_key(|&(k, _)| k);

        let mut hull_boundary = vec![false; node_count];
        for ((a, b), count) in sorted_edges {
            graph.add_edge(NodeIndex::new(a), NodeIndex::new(b), ());
            if count < 2 {
                hull_boundary[a] = true;
                hull_boundary[b] = true;
            }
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

        let cell_areas = compute_clipped_voronoi_areas(points, &graph, bounds);
        let mut flat_points = Vec::with_capacity(n * 2);
        for p in points {
            flat_points.push(p[0]);
            flat_points.push(p[1]);
        }

        Self::with_metadata(
            n,
            graph,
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
        let prev_flow = self.flow.clone();

        // Step 1 (Sec. 4.2): Extract initial stream tree forest T
        self.compute_stream_trees();

        // Step 2 (Sec. 4.3): Connect internal lakes to river mouths in O(N + M log M)
        self.flow.copy_from_slice(&self.base_flow);
        self.resolve_lake_overflow();

        // Track topological changes in T_tilde (Sec. 5 convergence metric)
        self.receiver_changes = self
            .flow
            .iter()
            .zip(prev_flow.iter())
            .filter(|(&a, &b)| a != b)
            .count();

        // Step 3 (Sec. 5): BFS root-to-leaf order P and reverse drainage area sum
        self.compute_drainage_areas();
    }

    fn compute_stream_trees(&mut self) {
        self.lakes.clear();
        let n = self.base_flow.len();

        for i in 0..n {
            if self.is_external[i] {
                self.base_flow[i] = NODE_EXTERNAL;
                continue;
            }

            let node = NodeIndex::new(i);
            let mut best = NODE_LAKE;
            let mut best_primary = f64::NEG_INFINITY;
            let mut best_secondary = f64::NEG_INFINITY;

            for nb in self.graph.neighbors(node) {
                let j = nb.index();
                if j == i {
                    continue;
                }

                let dh = self.heights[i] - self.heights[j];
                if dh <= 0.0 {
                    continue;
                }
                let dist = self.distance(i, j);
                if dist < 1e-12 {
                    continue;
                }
                let slope = dh / dist;

                let (primary, secondary) = match self.routing {
                    FlowRouting::SteepestDescent => (slope, -self.heights[j]),
                    FlowRouting::LowestNeighbor => (-self.heights[j], slope),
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

            self.base_flow[i] = best;
            if best == NODE_LAKE {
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

        // Assign unique basin IDs from roots of T
        self.basin_id.fill(usize::MAX);
        let mut basin_roots: Vec<usize> = Vec::new();
        let mut basin_is_external: Vec<bool> = Vec::new();

        for i in 0..n {
            if self.base_flow[i] == NODE_EXTERNAL || self.base_flow[i] == NODE_LAKE {
                let b = basin_roots.len();
                self.basin_id[i] = b;
                basin_roots.push(i);
                basin_is_external.push(self.base_flow[i] == NODE_EXTERNAL);
            }
        }

        let mut path: Vec<usize> = Vec::new();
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

        let num_basins = basin_roots.len();
        let num_external = basin_is_external.iter().filter(|&&e| e).count();
        let num_internal = num_basins - num_external;

        if !self.enable_lake_overflow || num_internal == 0 || num_external == 0 {
            return;
        }

        // Build lowest pass map between adjacent basins in O(N)
        let mut best_passes: HashMap<(usize, usize), PassInfo> = HashMap::new();
        for edge in self.graph.edge_references() {
            let u = edge.source().index();
            let v = edge.target().index();
            let bu = self.basin_id[u];
            let bv = self.basin_id[v];
            if bu == bv {
                continue;
            }

            let (b0, b1, n0, n1) = if bu < bv {
                (bu, bv, u, v)
            } else {
                (bv, bu, v, u)
            };
            let pass_height = self.heights[u].max(self.heights[v]);

            best_passes
                .entry((b0, b1))
                .and_modify(|existing| {
                    let replace = match pass_height.total_cmp(&existing.pass_height) {
                        Ordering::Less => true,
                        Ordering::Greater => false,
                        Ordering::Equal => (n0, n1) < (existing.node_in_b0, existing.node_in_b1),
                    };
                    if replace {
                        *existing = PassInfo {
                            node_in_b0: n0,
                            node_in_b1: n1,
                            pass_height,
                        };
                    }
                })
                .or_insert(PassInfo {
                    node_in_b0: n0,
                    node_in_b1: n1,
                    pass_height,
                });
        }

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

        for (b, &is_ext) in basin_is_external.iter().enumerate() {
            if is_ext {
                in_tree[b] = true;
            }
        }

        for (b, &is_ext) in basin_is_external.iter().enumerate() {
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
            let lake_bottom = basin_roots[i];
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

        for k in 0..n {
            let b = self.basin_id[k];
            if !basin_is_external[b] && in_tree[b] {
                self.lake_water_level[k] = basin_water_level[b];
            }
        }
    }

    #[inline]
    pub fn distance(&self, i: usize, j: usize) -> f64 {
        let dx = self.points[i * 2] - self.points[j * 2];
        let dy = self.points[i * 2 + 1] - self.points[j * 2 + 1];
        (dx * dx + dy * dy).sqrt()
    }

    /// Perform `O(N)` BFS from roots to leaves over `T_tilde` to build `root_to_leaf_order`,
    /// then accumulate `A_k = a_k + sum_{l in C(k)} A_l` in reverse order (Sec. 5).
    pub fn compute_drainage_areas(&mut self) {
        let n = self.flow.len();
        self.drainage_areas.copy_from_slice(&self.cell_areas);
        self.root_to_leaf_order.clear();
        self.sorted_nodes.clear();

        if n == 0 {
            return;
        }

        // Build CSR children table for `self.flow` in O(N)
        let mut child_counts = vec![0usize; n];
        for &target in &self.flow {
            if target != NODE_LAKE && target != NODE_EXTERNAL {
                child_counts[target] += 1;
            }
        }

        let mut offsets = vec![0usize; n + 1];
        for i in 0..n {
            offsets[i + 1] = offsets[i] + child_counts[i];
        }

        let total_children = offsets[n];
        let mut children = vec![0usize; total_children];
        let mut write_cursor = offsets[..n].to_vec();

        for (node, &target) in self.flow.iter().enumerate() {
            if target == NODE_LAKE || target == NODE_EXTERNAL {
                self.root_to_leaf_order.push(node);
            } else {
                let pos = write_cursor[target];
                children[pos] = node;
                write_cursor[target] = pos + 1;
            }
        }

        // Breadth-first traversal from roots to leaves
        let mut head = 0;
        while head < self.root_to_leaf_order.len() {
            let parent = self.root_to_leaf_order[head];
            head += 1;
            for &child in &children[offsets[parent]..offsets[parent + 1]] {
                self.root_to_leaf_order.push(child);
            }
        }

        debug_assert_eq!(
            self.root_to_leaf_order.len(),
            n,
            "Modified stream forest T_tilde must be acyclic and cover all N nodes"
        );

        // Reverse order (leaves to roots) for O(N) drainage area summation
        self.sorted_nodes.reserve(n);
        for &node in self.root_to_leaf_order.iter().rev() {
            self.sorted_nodes.push(node);
            let target = self.flow[node];
            if target != NODE_LAKE && target != NODE_EXTERNAL {
                self.drainage_areas[target] += self.drainage_areas[node];
            }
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
