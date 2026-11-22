use super::Vec2;
use std::f64::consts::FRAC_1_SQRT_2;

const SQRT1_2: f64 = FRAC_1_SQRT_2;

pub struct HashGrid {
    cell_size: f64,
    grid_width: usize,
    grid_height: usize,
    grid: Vec<Vec<Option<usize>>>,
}

impl HashGrid {
    pub const SQRT1_2: f64 = SQRT1_2;
    pub const CELL_EMPTY: usize = usize::MAX;

    pub fn new(width: usize, height: usize, radius: f64) -> Self {
        let cell_size = radius * SQRT1_2;
        let grid_width = ((width as f64) / cell_size).ceil() as usize + 1;
        let grid_height = ((height as f64) / cell_size).ceil() as usize + 1;
        
        let mut grid = Vec::with_capacity(grid_width * grid_height);
        for _ in 0..grid_width {
            let row = vec![None; grid_height];
            grid.push(row);
        }
        
        Self {
            cell_size,
            grid_width,
            grid_height,
            grid,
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

    fn cell_index(&self, p: &Vec2) -> (usize, usize) {
        let x = (p[0] / self.cell_size) as i32;
        let y = (p[1] / self.cell_size) as i32;
        (x as usize, y as usize)
    }

    pub fn set(&mut self, p: &Vec2, index: usize) {
        let (cx, cy) = self.cell_index(p);
        if cx < self.grid_width && cy < self.grid_height {
            self.grid[cx][cy] = Some(index);
        }
    }

    pub fn at(&self, p: &Vec2) -> usize {
        let (cx, cy) = self.cell_index(p);
        if cx < self.grid_width && cy < self.grid_height {
            return self.grid[cx][cy].unwrap_or(Self::CELL_EMPTY);
        }
        Self::CELL_EMPTY
    }

    pub fn is_cell_empty(&self, p: &Vec2) -> bool {
        let (cx, cy) = self.cell_index(p);
        if cx < self.grid_width && cy < self.grid_height {
            return self.grid[cx][cy].is_none();
        }
        true
    }

    pub fn get_neighbours(&self, p: &Vec2, n: usize) -> Vec<usize> {
        let mut result = Vec::new();
        let (cx, cy) = self.cell_index(p);
        let n_isize = n as isize;
        let cx_isize = cx as isize;
        let cy_isize = cy as isize;
        
        for dx in -n_isize..=n_isize {
            for dy in -n_isize..=n_isize {
                let nx = cx_isize + dx;
                let ny = cy_isize + dy;
                if nx >= 0 && ny >= 0 && (nx as usize) < self.grid_width && (ny as usize) < self.grid_height {
                    if let Some(idx) = self.grid[nx as usize][ny as usize] {
                        result.push(idx);
                    }
                }
            }
        }
        
        result
    }
}
