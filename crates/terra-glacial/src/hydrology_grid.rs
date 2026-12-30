use std::cmp::Ordering;
use std::collections::{BinaryHeap, VecDeque};

/// D8 neighbor offsets `(dx, dy, dist_scale)` where `dist_scale` is `1.0` for cardinal and `sqrt(2)` for diagonal.
const D8_OFFSETS: [(isize, isize, f64); 8] = [
    (-1, 0, 1.0),
    (1, 0, 1.0),
    (0, -1, 1.0),
    (0, 1, 1.0),
    (-1, -1, std::f64::consts::SQRT_2),
    (1, -1, std::f64::consts::SQRT_2),
    (-1, 1, std::f64::consts::SQRT_2),
    (1, 1, std::f64::consts::SQRT_2),
];

#[derive(Clone, Copy, Debug)]
struct PriorityCell {
    elevation: f64,
    idx: usize,
}

impl PartialEq for PriorityCell {
    fn eq(&self, other: &Self) -> bool {
        self.elevation.to_bits() == other.elevation.to_bits() && self.idx == other.idx
    }
}

impl Eq for PriorityCell {}

impl PartialOrd for PriorityCell {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for PriorityCell {
    fn cmp(&self, other: &Self) -> Ordering {
        // Min-heap by elevation, tie-broken deterministically by cell index
        other
            .elevation
            .total_cmp(&self.elevation)
            .then_with(|| other.idx.cmp(&self.idx))
    }
}

/// Priority-Flood depression-filling and monotonic steepest-descent drainage accumulator
/// on a regular 2D grid (Barnes et al. 2014; Cordonnier et al. 2023 Sec. 6.2).
pub struct GridDrainage {
    nx: usize,
    ny: usize,
    /// Depression-filled virtual surface `z_tilde >= z` (also reveals overdeepened lake water levels!).
    pub filled_elevation: Vec<f64>,
    /// Downstream D8 receiver index for each cell (`usize::MAX` at domain boundary outlets).
    pub receiver: Vec<usize>,
    /// Accumulated upstream drainage area `A` in `m^2` (`>= dx^2`).
    pub drainage_area: Vec<f64>,
    /// Strict topological ordering from lowest outlet to highest peak (`reverse` is highest-to-lowest).
    low_to_high_order: Vec<usize>,
    visited: Vec<bool>,
    heap: BinaryHeap<PriorityCell>,
    pit_queue: VecDeque<usize>,
}

impl GridDrainage {
    pub fn new(nx: usize, ny: usize) -> Self {
        let n = nx * ny;
        Self {
            nx,
            ny,
            filled_elevation: vec![0.0; n],
            receiver: vec![usize::MAX; n],
            drainage_area: vec![0.0; n],
            low_to_high_order: Vec::with_capacity(n),
            visited: vec![false; n],
            heap: BinaryHeap::with_capacity(2 * (nx + ny)),
            pit_queue: VecDeque::with_capacity(256),
        }
    }

    /// Run Priority-Flood + Epsilon on `surface` (bedrock `z` or ice-free terrain) and accumulate
    /// upstream drainage area `A` in `dx^2` increments from highest to lowest elevation.
    pub fn update(&mut self, surface: &[f64], dx: f64) {
        let nx = self.nx;
        let ny = self.ny;
        let n = nx * ny;
        assert_eq!(surface.len(), n);

        let cell_area = dx * dx;
        if nx < 2 || ny < 2 {
            self.filled_elevation.copy_from_slice(surface);
            self.receiver.fill(usize::MAX);
            self.drainage_area.fill(cell_area);
            return;
        }

        self.visited.fill(false);
        self.receiver.fill(usize::MAX);
        self.low_to_high_order.clear();
        self.heap.clear();
        self.pit_queue.clear();

        // Seed all perimeter cells as open outlets
        for iy in 0..ny {
            for ix in 0..nx {
                if ix == 0 || iy == 0 || ix == nx - 1 || iy == ny - 1 {
                    let idx = iy * nx + ix;
                    self.visited[idx] = true;
                    self.filled_elevation[idx] = surface[idx];
                    self.heap.push(PriorityCell {
                        elevation: surface[idx],
                        idx,
                    });
                }
            }
        }

        // Barnes et al. (2014) Priority-Flood + FIFO pit queue (`O(N)` for pits, `O(N log N)` overall)
        let eps_step = 1.0e-5;
        loop {
            let current = if let Some(pit_idx) = self.pit_queue.pop_front() {
                PriorityCell {
                    elevation: self.filled_elevation[pit_idx],
                    idx: pit_idx,
                }
            } else if let Some(heap_cell) = self.heap.pop() {
                heap_cell
            } else {
                break;
            };

            let c_idx = current.idx;
            self.low_to_high_order.push(c_idx);
            let cx = (c_idx % nx) as isize;
            let cy = (c_idx / nx) as isize;
            let c_elev = current.elevation;

            for &(ox, oy, _) in &D8_OFFSETS {
                let nx_i = cx + ox;
                let ny_i = cy + oy;
                if nx_i < 0 || ny_i < 0 || nx_i >= nx as isize || ny_i >= ny as isize {
                    continue;
                }
                let n_idx = (ny_i as usize) * nx + (nx_i as usize);
                if self.visited[n_idx] {
                    continue;
                }
                self.visited[n_idx] = true;

                let raw_h = surface[n_idx];
                if raw_h <= c_elev {
                    let raised = c_elev + eps_step;
                    self.filled_elevation[n_idx] = raised;
                    self.receiver[n_idx] = c_idx;
                    self.pit_queue.push_back(n_idx);
                } else {
                    self.filled_elevation[n_idx] = raw_h;
                    self.heap.push(PriorityCell {
                        elevation: raw_h,
                        idx: n_idx,
                    });
                }
            }
        }

        // Assign steepest downward D8 receiver on `filled_elevation` for non-pit interior cells
        for iy in 1..(ny - 1) {
            for ix in 1..(nx - 1) {
                let idx = iy * nx + ix;
                if self.receiver[idx] != usize::MAX {
                    continue;
                }
                let h_i = self.filled_elevation[idx];
                let mut best_rec = usize::MAX;
                let mut best_slope = 0.0_f64;

                for &(ox, oy, dist_scale) in &D8_OFFSETS {
                    let n_idx = ((iy as isize + oy) as usize) * nx + ((ix as isize + ox) as usize);
                    let dh = h_i - self.filled_elevation[n_idx];
                    if dh > 0.0 {
                        let slope = dh / (dist_scale * dx);
                        if slope > best_slope {
                            best_slope = slope;
                            best_rec = n_idx;
                        }
                    }
                }
                self.receiver[idx] = best_rec;
            }
        }

        // Accumulate cell area `dx^2` strictly from highest elevation to lowest outlet
        self.drainage_area.fill(cell_area);
        for &idx in self.low_to_high_order.iter().rev() {
            let rec = self.receiver[idx];
            if rec != usize::MAX {
                self.drainage_area[rec] += self.drainage_area[idx];
            }
        }
    }
}
