use crate::Bitmap;
use std::fs::File;

pub fn load_tiff(filepath: &str) -> Bitmap {
    let file = File::open(filepath).unwrap();
    let mut decoder = tiff::decoder::Decoder::new(file).unwrap();
    
    let (w, h) = decoder.dimensions().unwrap();
    let w = w as usize;
    let h = h as usize;
    
    let result = decoder.read_image().unwrap();
    
    let data = match result {
        tiff::decoder::DecodingResult::U8(data) => data,
        _ => panic!("Unsupported TIFF format"),
    };
    
    Bitmap::new(w, h, 8, 1, data)
}
