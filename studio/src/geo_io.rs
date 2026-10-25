use anyhow::{Context, Result, ensure};
use connectivity_core::ndarray::{Array2, Array3};
use std::fs;
use std::path::{Path, PathBuf};
use terrio::raster::{CrsInfo, RasterData};
use terrio::{
    DataType, GeoTiffWriter, LazyRaster, Raster, RasterDataset, RasterWriteOptions, Window,
    WindowOptions, open_raster_lazy,
};

#[derive(Clone)]
pub(crate) struct Grid {
    pub width: usize,
    pub height: usize,
    pub transform: [f64; 6],
    pub is_geo: bool,
    pub crs: CrsInfo,
}

pub(crate) fn open_single_band(path: &Path) -> Result<(LazyRaster, Grid)> {
    let (reader, grid) = open_raster(path)?;
    ensure!(
        reader.band_count() == 1,
        "{} must have one band",
        path.display()
    );
    Ok((reader, grid))
}

pub(crate) fn cell_size_km_at_center(path: &Path) -> Result<(f64, f64)> {
    let (_, grid) = open_single_band(path)?;
    let (x_size, y_size) = (grid.transform[1].abs(), grid.transform[5].abs());
    if grid.is_geo {
        let center_latitude = grid.transform[3] + grid.transform[5] * grid.height as f64 / 2.0;
        ensure!(
            (-90.0..=90.0).contains(&center_latitude),
            "Habitat raster centre is outside geographic latitude bounds"
        );
        let km_per_degree = 6_371.0 * std::f64::consts::PI / 180.0;
        Ok((
            x_size * km_per_degree * center_latitude.to_radians().cos(),
            y_size * km_per_degree,
        ))
    } else {
        Ok((x_size / 1_000.0, y_size / 1_000.0))
    }
}

pub(crate) fn open_raster(path: &Path) -> Result<(LazyRaster, Grid)> {
    let display = path.display();
    let mut reader =
        open_raster_lazy(&path.to_string_lossy()).with_context(|| format!("Opening {display}"))?;
    ensure!(
        reader.is_lazy(),
        "{display} must be a GeoTIFF readable by windows"
    );
    ensure!(
        reader.width() > 0 && reader.height() > 0,
        "{display} has empty dimensions"
    );
    ensure!(reader.band_count() > 0, "{display} has no bands");
    let crs = reader.crs();
    ensure!(!crs.is_unknown(), "{display} has no recognized CRS");
    let code = crs
        .epsg
        .ok_or_else(|| anyhow::anyhow!("{display} needs a recognized EPSG CRS in this version"))?;
    let info = wbprojection::epsg::epsg_info(code)
        .ok_or_else(|| anyhow::anyhow!("{display} has an unsupported EPSG CRS"))?;
    if crs.is_geographic() {
        ensure!(
            info.unit == "degree",
            "{display} geographic coordinates must use degrees"
        );
    } else {
        ensure!(
            info.unit == "metre",
            "{display} projected coordinates must use metres, not {}",
            info.unit
        );
    }
    let transform = reader.geo_transform();
    ensure!(
        transform.iter().all(|v| v.is_finite()),
        "{display} has an invalid transform"
    );
    ensure!(
        transform[1] > 0.0 && transform[5] < 0.0 && transform[2] == 0.0 && transform[4] == 0.0,
        "{display} must be north-up without rotation"
    );
    let one = reader.read_window(
        Window::new(0, 0, 1, 1),
        &WindowOptions {
            bands: vec![1],
            overview: None,
        },
    )?;
    let grid = Grid {
        width: reader.width(),
        height: reader.height(),
        transform,
        is_geo: crs.is_geographic(),
        crs: one.raster.crs.clone(),
    };
    Ok((reader, grid))
}

pub(crate) fn read_multiband_f32(reader: &mut LazyRaster, window: Window) -> Result<Array3<f32>> {
    let (width, height, bands) = (window.width, window.height, reader.band_count());
    let cells = width
        .checked_mul(height)
        .ok_or_else(|| anyhow::anyhow!("Raster dimensions overflow"))?;
    let mask = reader.read_mask(window, None)?;
    let dataset = reader.read_window(window, &WindowOptions::default())?;
    let nodata = dataset.nodata();
    let data = &dataset.raster.data;
    ensure!(
        data.len() == cells * bands,
        "Decoded climate raster has the wrong cell count"
    );
    let values = (0..cells * bands)
        .map(|i| {
            let band = i % bands;
            let cell = i / bands;
            let value = data.get_f64(band * cells + cell);
            let invalid = !value.is_finite()
                || nodata.is_some_and(|n| value == n)
                || mask.as_ref().is_some_and(|m| m[cell] == 0);
            if invalid { f32::NAN } else { value as f32 }
        })
        .collect();
    Ok(Array3::from_shape_vec((height, width, bands), values)?)
}

pub(crate) fn matching_grid(name: &str, expected: &Grid, actual: &Grid) -> Result<()> {
    ensure!(
        actual.width == expected.width && actual.height == expected.height,
        "{name} dimensions do not match habitat"
    );
    ensure!(
        actual.is_geo == expected.is_geo && actual.crs == expected.crs,
        "{name} CRS does not match habitat"
    );
    for (a, b) in actual.transform.iter().zip(expected.transform.iter()) {
        ensure!(
            (a - b).abs() <= 1e-9 * b.abs().max(1.0),
            "{name} grid transform does not match habitat"
        );
    }
    Ok(())
}

pub(crate) fn read_f32(reader: &mut LazyRaster, window: Window, scale: f32) -> Result<Array2<f32>> {
    let (width, height) = (window.width, window.height);
    let mask = reader.read_mask(window, None)?;
    let dataset = reader.read_window(
        window,
        &WindowOptions {
            bands: vec![1],
            overview: None,
        },
    )?;
    let nodata = dataset.nodata();
    let data = &dataset.raster.data;
    ensure!(
        data.len() == width * height,
        "Decoded raster has the wrong cell count"
    );
    let values = (0..data.len())
        .map(|i| {
            let value = data.get_f64(i);
            let invalid = !value.is_finite()
                || nodata.is_some_and(|n| (n.is_nan() && value.is_nan()) || value == n)
                || mask.as_ref().is_some_and(|m| m[i] == 0);
            if invalid {
                f32::NAN
            } else {
                (value as f32) / scale
            }
        })
        .collect();
    Ok(Array2::from_shape_vec((height, width), values)?)
}

fn output_header(grid: &Grid) -> RasterDataset {
    let raster = Raster {
        cols: grid.width,
        rows: grid.height,
        bands: 1,
        x_min: grid.transform[0],
        y_min: grid.transform[3] + grid.transform[5] * grid.height as f64,
        cell_size_x: grid.transform[1],
        cell_size_y: -grid.transform[5],
        nodata: f64::NAN,
        data_type: DataType::F32,
        crs: grid.crs.clone(),
        metadata: Vec::new(),
        data: RasterData::F32(Vec::new()),
    };
    RasterDataset::new(raster, true)
}

/// Rows given to the GeoTIFF writer at once, matching its 256-pixel tiles.
const WRITE_ROWS: usize = 256;

/// A float32 GeoTIFF written top to bottom into a partial file, which `finish` links to the
/// output path without replacing an existing file. Dropping it unfinished removes the partial.
pub(crate) struct OutputWriter {
    writer: Option<GeoTiffWriter>,
    partial: PathBuf,
    path: PathBuf,
    width: usize,
}

impl OutputWriter {
    pub fn create(path: &Path, grid: &Grid) -> Result<Self> {
        let partial = path.with_extension("partial.tif");
        ensure!(
            !partial.exists(),
            "Temporary output already exists: {}",
            partial.display()
        );
        let header = output_header(grid);
        let options = RasterWriteOptions {
            compression: Some("DEFLATE".into()),
            tile_size: Some(WRITE_ROWS as u32),
            ..Default::default()
        };
        let writer = GeoTiffWriter::create(&partial.to_string_lossy(), &header, &options)
            .with_context(|| format!("Creating {}", partial.display()))?;
        Ok(Self {
            writer: Some(writer),
            partial,
            path: path.to_owned(),
            width: grid.width,
        })
    }

    /// Appends whole rows, given row after row.
    pub fn write(&mut self, values: &[f32]) -> Result<()> {
        ensure!(values.len() % self.width == 0, "Output rows must be whole");
        let writer = self.writer.as_mut().expect("an unfinished output");
        // Small chunks keep the writer's copies of pending rows small
        for chunk in values.chunks(WRITE_ROWS * self.width) {
            writer.write_rows(
                &RasterData::F32(chunk.to_vec()),
                chunk.len() / self.width,
                None,
            )?;
        }
        Ok(())
    }

    pub fn finish(mut self) -> Result<()> {
        let writer = self.writer.take().expect("an unfinished output");
        if let Err(error) = writer.finish() {
            let _ = fs::remove_file(&self.partial);
            return Err(error.into());
        }
        // Keep a file that appeared after validation intact. Both paths are in the same directory.
        fs::hard_link(&self.partial, &self.path).with_context(|| {
            format!(
                "Finalizing {} without replacing an existing file",
                self.path.display()
            )
        })?;
        if let Err(error) = fs::remove_file(&self.partial) {
            eprintln!(
                "Warning: output was saved, but could not remove {}: {error}",
                self.partial.display()
            );
        }
        Ok(())
    }
}

impl Drop for OutputWriter {
    fn drop(&mut self) {
        // Close the file before removing it
        if self.writer.take().is_some() {
            let _ = fs::remove_file(&self.partial);
        }
    }
}
