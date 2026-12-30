use super::Vec2;
use std::f64::consts::FRAC_1_SQRT_2;

const SQRT1_2: f64 = FRAC_1_SQRT_2;

pub struct HashGrid {
    cell_size: f64,
    grid_width: usize,
    grid_height: usize,
    cells: Vec<Vec<usize>>,
}

impl HashGrid {
    pub const SQRT1_2: f64 = SQRT1_2;
    pub const CELL_EMPTY: usize = usize::MAX;

    pub fn new(width: usize, height: usize, radius: f64) -> Self {
        Self::from_domain(width as f64, height as f64, radius)
    }

    pub fn from_domain(width: f64, height: f64, radius: f64) -> Self {
        let cell_size = (radius * SQRT1_2).max(1e-9);
        let grid_width = (width / cell_size).ceil().max(1.0) as usize + 1;
        let grid_height = (height / cell_size).ceil().max(1.0) as usize + 1;
        let cells = vec![Vec::new(); grid_width * grid_height];

        Self {
            cell_size,
            grid_width,
            grid_height,
            cells,
        }
    }

    pub fn cell_size(&self) -> f64 {
        self.cell_size
    }

    pub fn grid_width(&self) -> usize {
        self.grid_width
    }

    pub fn grid_height(&self) -> usize {
        self.grid_height
    }

    #[inline]
    fn cell_coords(&self, p: &Vec2) -> Option<(usize, usize)> {
        if p[0] < 0.0 || p[1] < 0.0 {
            return None;
        }
        let cx = (p[0] / self.cell_size).floor() as usize;
        let cy = (p[1] / self.cell_size).floor() as usize;
        if cx < self.grid_width && cy < self.grid_height {
            Some((cx, cy))
        } else {
            None
        }
    }

    #[inline]
    fn flat_index(&self, cx: usize, cy: usize) -> usize {
        cy * self.grid_width + cx
    }

    pub fn set(&mut self, p: &Vec2, index: usize) {
        if let Some((cx, cy)) = self.cell_coords(p) {
            let idx = self.flat_index(cx, cy);
            self.cells[idx].push(index);
        }
    }

    pub fn at(&self, p: &Vec2) -> usize {
        if let Some((cx, cy)) = self.cell_coords(p) {
            let idx = self.flat_index(cx, cy);
            return self.cells[idx].last().copied().unwrap_or(Self::CELL_EMPTY);
        }
        Self::CELL_EMPTY
    }

    pub fn is_cell_empty(&self, p: &Vec2) -> bool {
        if let Some((cx, cy)) = self.cell_coords(p) {
            let idx = self.flat_index(cx, cy);
            return self.cells[idx].is_empty();
        }
        true
    }

    #[inline]
    fn window_bounds(&self, p: &Vec2, n: usize) -> Option<(usize, usize, usize, usize)> {
        let cx_isize = (p[0] / self.cell_size).floor() as isize;
        let cy_isize = (p[1] / self.cell_size).floor() as isize;
        let n_isize = n as isize;

        let min_x = (cx_isize - n_isize).max(0) as usize;
        let max_x = ((cx_isize + n_isize).max(0) as usize).min(self.grid_width.saturating_sub(1));
        let min_y = (cy_isize - n_isize).max(0) as usize;
        let max_y = ((cy_isize + n_isize).max(0) as usize).min(self.grid_height.saturating_sub(1));

        if min_x > max_x || min_y > max_y {
            None
        } else {
            Some((min_x, max_x, min_y, max_y))
        }
    }

    /// Invoke `f` for every point index stored in the `(2n + 1) x (2n + 1)` cell neighborhood
    /// around `p` without allocating an intermediate `Vec`.
    #[inline]
    pub fn for_each_neighbour(&self, p: &Vec2, n: usize, mut f: impl FnMut(usize)) {
        let Some((min_x, max_x, min_y, max_y)) = self.window_bounds(p, n) else {
            return;
        };

        for ny in min_y..=max_y {
            let row_offset = ny * self.grid_width;
            for nx in min_x..=max_x {
                for &idx in &self.cells[row_offset + nx] {
                    f(idx);
                }
            }
        }
    }

    /// Short-circuiting check over the `(2n + 1) x (2n + 1)` cell neighborhood around `p`.
    #[inline]
    pub fn any_neighbour(&self, p: &Vec2, n: usize, mut pred: impl FnMut(usize) -> bool) -> bool {
        let Some((min_x, max_x, min_y, max_y)) = self.window_bounds(p, n) else {
            return false;
        };

        for ny in min_y..=max_y {
            let row_offset = ny * self.grid_width;
            for nx in min_x..=max_x {
                for &idx in &self.cells[row_offset + nx] {
                    if pred(idx) {
                        return true;
                    }
                }
            }
        }

        false
    }

    pub fn get_neighbours(&self, p: &Vec2, n: usize) -> Vec<usize> {
        let mut result = Vec::new();
        self.for_each_neighbour(p, n, |idx| result.push(idx));
        result
    }
}
