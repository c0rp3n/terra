pub struct Bitmap {
    width: usize,
    height: usize,
    bits_per_sample: usize,
    samples_per_pixel: usize,
    num_pixels: usize,
    raster: Vec<u8>,
}

impl Bitmap {
    pub fn new(
        width: usize,
        height: usize,
        bits_per_sample: usize,
        samples_per_pixel: usize,
        raster: Vec<u8>,
    ) -> Self {
        Self {
            width,
            height,
            bits_per_sample,
            samples_per_pixel,
            num_pixels: width * height,
            raster,
        }
    }

    pub fn width(&self) -> usize {
        self.width
    }

    pub fn height(&self) -> usize {
        self.height
    }

    pub fn bits_per_sample(&self) -> usize {
        self.bits_per_sample
    }

    pub fn samples_per_pixel(&self) -> usize {
        self.samples_per_pixel
    }

    pub fn num_pixels(&self) -> usize {
        self.num_pixels
    }

    pub fn size(&self) -> usize {
        self.num_pixels * self.samples_per_pixel
    }

    pub fn raster(&self) -> &[u8] {
        &self.raster
    }

    pub fn raster_mut(&mut self) -> &mut Vec<u8> {
        &mut self.raster
    }

    pub fn get_pixel(&self, x: usize, y: usize) -> &[u8] {
        let idx = (y * self.width + x) * self.samples_per_pixel;
        &self.raster[idx..idx + self.samples_per_pixel]
    }
}
