use anyhow::{Context, Result, ensure};
use connectivity_core::ndarray::{Array2, Array3};
use std::fs;
use std::path::{Path, PathBuf};
use terrio::raster::{CrsInfo, RasterData};
use terrio::{
    BandLayout, DataType, FloatReadOptions, GeoTiffWriter, LazyRaster, Raster, RasterDataset,
    RasterWriteOptions, Window, WindowOptions, open_raster_lazy,
};

#[derive(Clone)]
pub(crate) struct Grid {
    pub width: usize,
    pub height: usize,
    pub transform: [f64; 6],
    pub is_geo: bool,
    pub crs: CrsInfo,
}

/// One band of a raster: the one a run reads.
pub(crate) struct BandReader {
    pub reader: LazyRaster,
    /// Numbered from 1, as in GDAL.
    pub band: usize,
}

impl BandReader {
    pub fn read(&mut self, window: Window, scale: f32) -> Result<Array2<f32>> {
        read_f32(&mut self.reader, window, self.band, scale)
    }

    /// Keep both signs of infinity for resistance validation. terrio has already
    /// applied the validity mask or declared NoData, including an infinite sentinel.
    pub fn read_resistance(&mut self, window: Window) -> Result<Array2<f32>> {
        read_masked_f32(&mut self.reader, window, self.band)
    }
}

/// Opens the habitat raster at `path` to read `band`, which a multi-band raster needs; without
/// one, the raster must have one band.
pub(crate) fn open_band(path: &Path, band: Option<usize>) -> Result<(BandReader, Grid)> {
    let (reader, grid) = open_raster(path)?;
    let band = select_band(path, reader.band_count(), band)?;
    Ok((BandReader { reader, band }, grid))
}

/// Opens another single-band input at `path`, such as protected areas or resistance, which are
/// read at their one band whichever habitat band is chosen.
pub(crate) fn open_single_band(path: &Path) -> Result<(BandReader, Grid)> {
    let (reader, grid) = open_raster(path)?;
    let count = reader.band_count();
    ensure!(
        count == 1,
        "{} must have one band, not {count}",
        path.display()
    );
    Ok((BandReader { reader, band: 1 }, grid))
}

fn select_band(path: &Path, count: usize, band: Option<usize>) -> Result<usize> {
    let display = path.display();
    let Some(band) = band else {
        ensure!(
            count == 1,
            "{display} has {count} bands; choose the band to analyse"
        );
        return Ok(1);
    };
    ensure!(band >= 1, "Bands are numbered from 1");
    ensure!(
        band <= count,
        "{display} has no band {band}; it has {}",
        bands(count)
    );
    Ok(band)
}

/// "1 band" or "`count` bands".
pub(crate) fn bands(count: usize) -> String {
    if count == 1 {
        "1 band".to_owned()
    } else {
        format!("{count} bands")
    }
}

pub(crate) fn cell_size_km_at_center(path: &Path) -> Result<(f64, f64)> {
    let (_, grid) = open_raster(path)?;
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
    // The core expects contiguous (rows, columns, bands); terrio converts directly into it.
    let mut values = reader.read_window_array3::<f32>(
        window,
        &FloatReadOptions::default(),
        BandLayout::BandsLast,
    )?;
    values.mapv_inplace(|v| if v.is_finite() { v } else { f32::NAN });
    Ok(values)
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

fn read_masked_f32(reader: &mut LazyRaster, window: Window, band: usize) -> Result<Array2<f32>> {
    Ok(reader.read_window_array2::<f32>(
        window,
        &FloatReadOptions {
            bands: vec![band],
            ..Default::default()
        },
    )?)
}

/// Habitat or protected-area band divided by `scale`, NaN where invalid.
pub(crate) fn read_f32(
    reader: &mut LazyRaster,
    window: Window,
    band: usize,
    scale: f32,
) -> Result<Array2<f32>> {
    let mut values = read_masked_f32(reader, window, band)?;
    values.mapv_inplace(|v| if v.is_finite() { v / scale } else { f32::NAN });
    Ok(values)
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

#[cfg(test)]
mod tests {
    use super::*;
    use terrio::{BandMetadata, RasterConfig};

    fn dataset(cols: usize, rows: usize, bands: usize, data: RasterData) -> RasterDataset {
        let config = RasterConfig {
            cols,
            rows,
            bands,
            data_type: data.data_type(),
            nodata: -9999.0,
            crs: CrsInfo::from_epsg(4326),
            ..Default::default()
        };
        RasterDataset::new(Raster::from_data_native(config, data).unwrap(), true)
    }

    fn tiff(dataset: &RasterDataset, mask: Option<Vec<u8>>) -> LazyRaster {
        let options = RasterWriteOptions {
            mask,
            band_metadata: dataset.band_metadata.clone(),
            ..Default::default()
        };
        let bytes = terrio::memory::write_raster_bytes(dataset, "input.tif", &options).unwrap();
        LazyRaster::from_tiff_bytes(bytes).unwrap().unwrap()
    }

    fn assert_values(actual: &[f32], expected: &[f32]) {
        assert_eq!(actual.len(), expected.len());
        for (index, (actual, expected)) in actual.iter().zip(expected).enumerate() {
            assert!(
                actual.to_bits() == expected.to_bits() || (actual.is_nan() && expected.is_nan()),
                "cell {index}: {actual} != {expected}"
            );
        }
    }

    #[test]
    fn climate_tiff_windows_are_contiguous_rows_columns_bands() {
        let dataset = dataset(
            3,
            2,
            2,
            RasterData::I16(vec![10, 11, -9999, 13, 14, 15, 20, -9999, 22, 23, 24, 25]),
        );
        let mut reader = tiff(&dataset, None);
        let values = read_multiband_f32(&mut reader, Window::new(1, 0, 2, 2)).unwrap();
        assert_eq!(values.dim(), (2, 2, 2));
        assert_values(
            values.as_slice().expect("contiguous core input"),
            &[11.0, f32::NAN, f32::NAN, 22.0, 14.0, 24.0, 15.0, 25.0],
        );
    }

    #[test]
    fn single_band_tiff_applies_input_scaling_and_normalizes_invalid_values() {
        let mut dataset = dataset(
            4,
            2,
            1,
            RasterData::F32(vec![
                0.0,
                25.0,
                -9999.0,
                50.0,
                f32::INFINITY,
                f32::NEG_INFINITY,
                f32::NAN,
                100.0,
            ]),
        );
        // Input scaling uses values as stored, even when the TIFF declares scale/offset.
        dataset.band_metadata = vec![BandMetadata {
            scale: Some(2.0),
            offset: Some(10.0),
            ..Default::default()
        }];
        let mut reader = tiff(&dataset, None);
        let values = read_f32(&mut reader, Window::full(4, 2), 1, 100.0).unwrap();
        assert_eq!(values.dim(), (2, 4));
        assert_values(
            values.as_slice().unwrap(),
            &[0.0, 0.25, f32::NAN, 0.5, f32::NAN, f32::NAN, f32::NAN, 1.0],
        );
    }

    #[test]
    fn tiff_validity_mask_overrides_nodata_for_every_band() {
        let dataset = dataset(3, 1, 2, RasterData::I16(vec![-9999, 12, 13, 21, 22, -9999]));
        let mut reader = tiff(&dataset, Some(vec![255, 0, 255]));
        let window = Window::full(3, 1);
        let values = read_multiband_f32(&mut reader, window).unwrap();
        assert_values(
            values.as_slice().unwrap(),
            &[-9999.0, 21.0, f32::NAN, f32::NAN, 13.0, -9999.0],
        );
        let values = read_f32(&mut reader, window, 1, 1.0).unwrap();
        assert_values(values.as_slice().unwrap(), &[-9999.0, f32::NAN, 13.0]);
        let values = read_f32(&mut reader, window, 2, 1.0).unwrap();
        assert_values(values.as_slice().unwrap(), &[21.0, f32::NAN, -9999.0]);
    }

    #[test]
    fn climate_reads_respect_each_bands_nodata() {
        let mut dataset = dataset(
            4,
            1,
            2,
            RasterData::F32(vec![
                -1.0,
                -2.0,
                3.0,
                f32::INFINITY,
                -1.0,
                -2.0,
                6.0,
                f32::NAN,
            ]),
        );
        dataset.band_nodata = vec![Some(-1.0), Some(-2.0)];
        let values =
            read_multiband_f32(&mut LazyRaster::from(dataset), Window::full(4, 1)).unwrap();
        assert_values(
            values.as_slice().unwrap(),
            &[f32::NAN, -1.0, -2.0, f32::NAN, 3.0, 6.0, f32::NAN, f32::NAN],
        );
    }
}
