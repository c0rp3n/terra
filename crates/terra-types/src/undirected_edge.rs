pub struct UndirectedEdge {
    pub v0: usize,
    pub v1: usize,
}

impl UndirectedEdge {
    pub fn new(v0: usize, v1: usize) -> Self {
        Self { v0, v1 }
    }
}
