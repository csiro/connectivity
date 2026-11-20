//! Balanced tiles aligned to the coarsest level and the buffered windows read around them,
//! ported from `make_tiles(balanced=True)` and `read_raster` of the eco-connectivity Python
//! package.

use crate::geo_io::{BandReader, Grid};
use anyhow::{Result, bail, ensure};
use connectivity_core::Crossing;
use connectivity_core::ndarray::{Array2, Axis, s};
use std::ops::Range;
use terrio::Window;

/// Python's default `io_weight`: a read cost per pixel, so mostly empty blocks still count.
const IO_WEIGHT: f64 = 0.1;
/// Habitat cells decoded at once while counting valid cells.
const STRIP_CELLS: usize = 1 << 24;

/// The base-pixel rows and columns of the full raster whose values a tile computes.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Tile {
    pub rows: Range<usize>,
    pub cols: Range<usize>,
}

impl Tile {
    pub fn core(&self) -> Window {
        Window::new(
            self.cols.start,
            self.rows.start,
            self.cols.len(),
            self.rows.len(),
        )
    }

    /// The core buffered as `read_raster` buffers a tile polygon for an open border: by
    /// `(context + 3) * max_level` pixels of the coarser axis plus half a pixel, rounded out
    /// to whole pixels, snapped out to the `max_level` grid and clipped to the raster. For square
    /// pixels this adds `(context + 4) * max_level` pixels to each inner side. `context` is in
    /// coarsest-level cells: the outer window, plus [`crossing_pad`] under a NoData crossing.
    pub fn read_window(&self, grid: &Grid, max_level: usize, context: i32) -> Window {
        let (x_size, y_size) = (grid.transform[1].abs(), grid.transform[5].abs());
        let pixel = x_size.max(y_size);
        let pad = (context as f64 + 3.0) * max_level as f64 * pixel + 0.5 * pixel;
        let span = |range: &Range<usize>, size: usize, cell: f64| {
            let start = (range.start as f64 - pad / cell).floor().max(0.0) as usize;
            let stop = ((range.end as f64 + pad / cell).ceil() as usize).min(size);
            let start = start / max_level * max_level;
            let stop = stop.div_ceil(max_level).saturating_mul(max_level).min(size);
            start..stop
        };
        let rows = span(&self.rows, grid.height, y_size);
        let cols = span(&self.cols, grid.width, x_size);
        Window::new(cols.start, rows.start, cols.len(), rows.len())
    }
}

/// Coarsest-level cells a tile reads beyond its windows' reach under `crossing`, so that NoData
/// gaps up to its width near the tile's cells are judged as in the whole raster: the width in the
/// raster's narrowest cells, plus one cell, as `_crossing_pad` of the Python package adds to an
/// open-border read. 0 without a crossing mode or for a width of 0.
pub(crate) fn crossing_pad(grid: &Grid, crossing: Option<Crossing>, max_level: usize) -> i32 {
    let Some(crossing) = crossing.filter(|c| c.width > 0.0) else {
        return 0;
    };
    let cells = (f64::from(crossing.width) / narrowest_cell_km(grid)).ceil() + 1.0;
    // Saturates for absurd widths or degenerate cells, which the core then refuses
    (cells / max_level as f64).ceil().min(f64::from(i32::MAX)) as i32
}

/// The tile context in coarsest-level cells: the outer window, plus [`crossing_pad`].
pub(crate) fn context(
    grid: &Grid,
    max_level: usize,
    outer_window: i32,
    crossing: Option<Crossing>,
) -> i32 {
    outer_window.saturating_add(crossing_pad(grid, crossing, max_level))
}

/// The shorter side of the raster's cells in kilometres, measured along rows and columns so that
/// rotated grids keep their cell size. On geographic grids cells are narrowest at the latitude
/// farthest from the equator, capped at 89°, on the core's 6371 km sphere.
pub(crate) fn narrowest_cell_km(grid: &Grid) -> f64 {
    let t = grid.transform;
    let (width, height) = (t[1].hypot(t[4]), t[2].hypot(t[5]));
    if grid.is_geo {
        let km = 6371.0 * std::f64::consts::PI / 180.0;
        let (top, bottom) = (t[3], t[3] + t[5] * grid.height as f64);
        let latitude = top.abs().max(bottom.abs()).min(89.0);
        (height * km).min(width * km * latitude.to_radians().cos())
    } else {
        width.min(height) / 1000.0
    }
}

/// Fails unless the raster has at least `rows` by `cols` blocks of `align` pixels.
pub(crate) fn check_layout(grid: &Grid, rows: usize, cols: usize, align: usize) -> Result<()> {
    let blocks = (grid.height.div_ceil(align), grid.width.div_ceil(align));
    ensure!(
        rows <= blocks.0 && cols <= blocks.1,
        "{rows} × {cols} tiles need at least as many blocks of {align} pixels, the coarsest \
         level; the habitat raster has {} × {}",
        blocks.0,
        blocks.1
    );
    Ok(())
}

/// Equal tiles, as `make_tiles(balanced=False)` builds them.
pub(crate) fn uniform(grid: &Grid, rows: usize, cols: usize, align: usize) -> Result<Vec<Tile>> {
    check_layout(grid, rows, cols, align)?;
    let row_breaks = aligned_breaks(grid.height, rows, align)?;
    let col_breaks = aligned_breaks(grid.width, cols, align)?;
    Ok(row_breaks
        .windows(2)
        .flat_map(|band| {
            col_breaks.windows(2).map(move |span| Tile {
                rows: band[0]..band[1],
                cols: span[0]..span[1],
            })
        })
        .collect())
}

/// Balanced tiles in row-major order, as `make_tiles(balanced=True)` builds them, from exact
/// counts of valid habitat cells where Python averages a GDAL mask. Tile rows split the
/// raster by cost, then each tile row is split into `cols` tiles by its own costs, so each
/// tile row spans the full width. Inner edges fall on multiples of `align`.
///
/// Reading the habitat raster also checks its range, so a bad value fails before any tile runs.
pub(crate) fn balanced(
    habitat: &mut BandReader,
    grid: &Grid,
    rows: usize,
    cols: usize,
    align: usize,
    scale: f32,
) -> Result<Vec<Tile>> {
    check_layout(grid, rows, cols, align)?;
    let costs = block_costs(habitat, grid, align, scale)?;
    balanced_tiles(&costs, rows, cols, align, (grid.height, grid.width))
}

/// Python's block costs, `area * (valid fraction + IO_WEIGHT)` for each block of `align`
/// pixels, from the valid cells of one pass over the habitat raster.
fn block_costs(
    habitat: &mut BandReader,
    grid: &Grid,
    align: usize,
    scale: f32,
) -> Result<Array2<f64>> {
    let (height, width) = (grid.height, grid.width);
    let mut costs = Array2::<f64>::zeros((height.div_ceil(align), width.div_ceil(align)));
    let strip = align * (STRIP_CELLS / (width * align)).max(1);
    let mut valid = false;
    for top in (0..height).step_by(strip) {
        let window = Window::new(0, top, width, strip.min(height - top));
        let values = habitat.read(window, scale)?;
        for ((row, col), &value) in values.indexed_iter() {
            if value.is_finite() {
                ensure!(
                    (0.0..=1.0).contains(&value),
                    "Habitat values must be in [0,1] after scaling"
                );
                costs[[(top + row) / align, col / align]] += 1.0;
                valid = true;
            }
        }
    }
    if !valid {
        bail!("Habitat raster has no valid cells");
    }
    for ((row, col), cost) in costs.indexed_iter_mut() {
        let area = align.min(height - row * align) * align.min(width - col * align);
        *cost += IO_WEIGHT * area as f64;
    }
    Ok(costs)
}

fn balanced_tiles(
    costs: &Array2<f64>,
    rows: usize,
    cols: usize,
    align: usize,
    (height, width): (usize, usize),
) -> Result<Vec<Tile>> {
    let row_costs = costs.sum_axis(Axis(1)).to_vec();
    let row_breaks = balanced_breaks(&row_costs, rows, align, height)?;
    let mut tiles = Vec::with_capacity(rows * cols);
    for band in row_breaks.windows(2) {
        let blocks = band[0] / align..band[1].div_ceil(align);
        let col_costs = costs.slice(s![blocks, ..]).sum_axis(Axis(0)).to_vec();
        let col_breaks = balanced_breaks(&col_costs, cols, align, width)?;
        tiles.extend(col_breaks.windows(2).map(|span| Tile {
            rows: band[0]..band[1],
            cols: span[0]..span[1],
        }));
    }
    Ok(tiles)
}

/// Python's `_aligned_breaks`: `parts` near-equal spans of `size` pixels whose inner breaks
/// are multiples of `align`.
fn aligned_breaks(size: usize, parts: usize, align: usize) -> Result<Vec<usize>> {
    if parts == 1 {
        return Ok(vec![0, size]);
    }
    let internal = (size - 1) / align;
    ensure!(
        internal + 1 >= parts,
        "Cannot split {size} pixels into {parts} non-empty aligned parts of {align} pixels"
    );
    let mut breaks = vec![0];
    for k in 1..parts {
        let min_block = breaks[k - 1] / align + 1;
        let max_block = internal - (parts - k - 1);
        let target = ((k * size) as f64 / (parts * align) as f64 + 0.5).floor() as usize;
        breaks.push(target.max(min_block).min(max_block) * align);
    }
    breaks.push(size);
    Ok(breaks)
}

/// Python's `_balanced_breaks`: `parts` spans of the blocks with `costs` whose cumulative
/// costs are nearest equal shares, as breaks in pixels of `size`.
fn balanced_breaks(costs: &[f64], parts: usize, align: usize, size: usize) -> Result<Vec<usize>> {
    let blocks = costs.len();
    ensure!(
        blocks >= parts,
        "Cannot split {blocks} aligned blocks into {parts} non-empty parts"
    );
    let total: f64 = costs.iter().filter(|c| !c.is_nan()).sum();
    if total <= 0.0 {
        return aligned_breaks(size, parts, align);
    }
    let cumsum: Vec<f64> = costs
        .iter()
        .scan(0.0, |sum, &cost| {
            *sum += if cost.is_finite() { cost } else { 0.0 };
            Some(*sum)
        })
        .collect();
    let mut breaks = vec![0];
    let mut previous = 0;
    for k in 1..parts {
        let (min_block, max_block) = (previous + 1, blocks - (parts - k));
        let target = total * k as f64 / parts as f64;
        let error = |block: usize| (cumsum[block - 1] - target).abs();
        let candidate = cumsum.partition_point(|&sum| sum < target) + 1;
        let mut block = candidate.max(min_block).min(max_block);
        let mut best = error(block);
        for item in [candidate, candidate - 1] {
            if item == 0 {
                continue;
            }
            let item = item.max(min_block).min(max_block);
            if error(item) < best {
                (block, best) = (item, error(item));
            }
        }
        breaks.push((block * align).min(size));
        previous = block;
    }
    breaks.push(size);
    Ok(breaks)
}

#[cfg(test)]
mod tests {
    use super::*;
    use terrio::raster::CrsInfo;

    /// The grid of the Connectivity project's Tasmania example rasters.
    fn tasmania() -> Grid {
        Grid {
            width: 588,
            height: 516,
            transform: [
                143.69999999999985,
                0.008333333333333295,
                0.0,
                -39.40000000000006,
                0.0,
                -0.0083333333333333,
            ],
            is_geo: true,
            crs: CrsInfo::default(),
        }
    }

    fn spans(breaks: &[usize]) -> Vec<Range<usize>> {
        breaks.windows(2).map(|pair| pair[0]..pair[1]).collect()
    }

    #[test]
    fn aligned_breaks_match_python() {
        assert_eq!(aligned_breaks(100, 3, 8).unwrap(), [0, 32, 64, 100]);
        assert_eq!(aligned_breaks(588, 4, 32).unwrap(), [0, 160, 288, 448, 588]);
        assert_eq!(aligned_breaks(516, 3, 32).unwrap(), [0, 160, 352, 516]);
        assert_eq!(aligned_breaks(10, 1, 4).unwrap(), [0, 10]);
        assert_eq!(aligned_breaks(17, 3, 8).unwrap(), [0, 8, 16, 17]);
        assert!(aligned_breaks(16, 3, 8).is_err());
    }

    #[test]
    fn balanced_breaks_match_python() {
        let costs = [5.0, 0.0, 0.0, 1.0, 1.0, 1.0, 0.0, 3.0];
        assert_eq!(balanced_breaks(&costs, 3, 4, 30).unwrap(), [0, 4, 20, 30]);
        assert_eq!(balanced_breaks(&[0.0; 4], 2, 8, 30).unwrap(), [0, 16, 30]);
        assert_eq!(
            balanced_breaks(&[1.0; 10], 4, 2, 19).unwrap(),
            [0, 6, 10, 16, 19]
        );
        let costs = [9.0, 1.0, 1.0, 1.0];
        assert_eq!(balanced_breaks(&costs, 3, 16, 60).unwrap(), [0, 16, 32, 60]);
        assert!(balanced_breaks(&[1.0, 1.0], 3, 8, 16).is_err());
    }

    #[test]
    fn balanced_tiles_cover_the_raster_once() {
        // Cheap on the left of the top half, dear on the right of the bottom half
        let costs = Array2::from_shape_fn((6, 8), |(row, col)| {
            if row < 3 {
                (col < 2) as u8 as f64
            } else {
                (col >= 5) as u8 as f64 * 4.0
            }
        });
        let tiles = balanced_tiles(&costs, 2, 3, 4, (22, 30)).unwrap();
        assert_eq!(tiles.len(), 6);
        let mut covered = Array2::<u8>::zeros((22, 30));
        for tile in &tiles {
            covered
                .slice_mut(s![tile.rows.clone(), tile.cols.clone()])
                .mapv_inplace(|n| n + 1);
            for edge in [tile.rows.start, tile.cols.start] {
                assert_eq!(edge % 4, 0, "{tile:?}");
            }
        }
        assert!(covered.iter().all(|&n| n == 1));
        // Each tile row is split by its own costs
        assert_ne!(tiles[0].cols, tiles[3].cols);
        assert_eq!(tiles[0].rows, tiles[2].rows);
    }

    #[test]
    fn layouts_need_enough_blocks() {
        let grid = tasmania();
        assert!(check_layout(&grid, 17, 19, 32).is_ok());
        assert!(check_layout(&grid, 18, 1, 32).is_err());
        assert!(check_layout(&grid, 1, 20, 32).is_err());
    }

    #[test]
    fn read_windows_match_python() {
        // Python's tile cores and `read_raster` windows on the Tasmania grid, as
        // (row start, row stop, col start, col stop) for the core and the read window
        let grid = tasmania();
        let cases: [(usize, i32, &[[usize; 8]]); 2] = [
            (
                8,
                5,
                &[
                    [0, 128, 0, 144, 0, 200, 0, 216],
                    [0, 128, 144, 296, 0, 200, 72, 368],
                    [128, 256, 296, 440, 56, 328, 224, 512],
                    [384, 516, 440, 588, 312, 516, 368, 588],
                    [216, 296, 232, 344, 144, 368, 160, 416],
                    [296, 384, 0, 256, 224, 456, 0, 328],
                ],
            ),
            (
                32,
                9,
                &[
                    [0, 160, 0, 160, 0, 516, 0, 576],
                    [0, 160, 448, 588, 0, 516, 32, 588],
                    [0, 224, 512, 588, 0, 516, 96, 588],
                    [352, 516, 480, 588, 0, 516, 64, 588],
                ],
            ),
        ];
        for (level, outer, expected) in cases {
            for &[r0, r1, c0, c1, rr0, rr1, rc0, rc1] in expected {
                let tile = Tile {
                    rows: r0..r1,
                    cols: c0..c1,
                };
                let read = tile.read_window(&grid, level, outer);
                assert_eq!(
                    read,
                    Window::new(rc0, rr0, rc1 - rc0, rr1 - rr0),
                    "{tile:?} at level {level}"
                );
            }
        }
    }

    #[test]
    fn crossing_pads_match_python() {
        use connectivity_core::CrossingMode;
        // `_crossing_pad` of the Python package 3.0 on the Tasmania raster, by width in km for
        // coarsest levels 1, 8 and 32
        let grid = tasmania();
        let cases = [
            (0.5, [2, 1, 1]),
            (1.0, [3, 1, 1]),
            (2.5, [5, 1, 1]),
            (10.0, [16, 2, 1]),
        ];
        for (width, pads) in cases {
            for (level, pad) in [1, 8, 32].into_iter().zip(pads) {
                for mode in [CrossingMode::Strict, CrossingMode::Landmass] {
                    let crossing = Crossing {
                        mode,
                        width,
                        cost: 4.0,
                    };
                    assert_eq!(
                        crossing_pad(&grid, Some(crossing), level),
                        pad,
                        "{width} km at level {level}"
                    );
                }
            }
        }
        let none = Crossing {
            mode: CrossingMode::Strict,
            width: 0.0,
            cost: 4.0,
        };
        assert_eq!(crossing_pad(&grid, Some(none), 1), 0);
        assert_eq!(crossing_pad(&grid, None, 1), 0);
        assert_eq!(context(&grid, 8, 5, None), 5);
        assert_eq!(
            context(&grid, 8, i32::MAX, Some(Crossing { width: 1.0, ..none })),
            i32::MAX
        );
        // Projected 250 m cells: 1 km is 4 cells, plus one
        let projected = Grid {
            transform: [0.0, 250.0, 0.0, 0.0, 0.0, -250.0],
            is_geo: false,
            ..grid
        };
        assert_eq!(
            crossing_pad(&projected, Some(Crossing { width: 1.0, ..none }), 1),
            5
        );
        assert_eq!(
            crossing_pad(&projected, Some(Crossing { width: 1.0, ..none }), 4),
            2
        );
    }

    #[test]
    fn balanced_tiles_match_python_on_tasmania() {
        // Python's `_balanced_breaks` fed exact valid-cell costs; `make_tiles` itself averages a
        // GDAL mask, which overstates valid fractions on this raster and moves some breaks
        let Ok(data_dir) = std::env::var("CONNECTIVITY_DATA_DIR") else {
            eprintln!("Set CONNECTIVITY_DATA_DIR to compare tiles on the Tasmania raster");
            return;
        };
        let path = std::path::Path::new(&data_dir).join("site_condition.tif");
        let (mut habitat, grid) = crate::geo_io::open_band(&path, None).unwrap();
        let cases: [(usize, usize, usize, &[usize], &[&[usize]]); 5] = [
            (32, 2, 2, &[0, 288, 516], &[&[0, 320, 588], &[0, 352, 588]]),
            (
                32,
                3,
                4,
                &[0, 256, 352, 516],
                &[
                    &[0, 192, 320, 480, 588],
                    &[0, 256, 352, 448, 588],
                    &[0, 256, 352, 416, 588],
                ],
            ),
            (
                32,
                4,
                4,
                &[0, 224, 288, 384, 516],
                &[
                    &[0, 160, 320, 480, 588],
                    &[0, 224, 352, 448, 588],
                    &[0, 256, 352, 448, 588],
                    &[0, 288, 352, 416, 588],
                ],
            ),
            (
                8,
                3,
                4,
                &[0, 248, 352, 516],
                &[
                    &[0, 176, 320, 472, 588],
                    &[0, 248, 352, 448, 588],
                    &[0, 272, 344, 416, 588],
                ],
            ),
            (
                8,
                4,
                4,
                &[0, 224, 296, 376, 516],
                &[
                    &[0, 160, 312, 488, 588],
                    &[0, 232, 344, 448, 588],
                    &[0, 256, 352, 448, 588],
                    &[0, 272, 344, 416, 588],
                ],
            ),
        ];
        for (align, rows, cols, row_breaks, col_breaks) in cases {
            let tiles = balanced(&mut habitat, &grid, rows, cols, align, 1.0).unwrap();
            let expected: Vec<Tile> = spans(row_breaks)
                .into_iter()
                .zip(col_breaks)
                .flat_map(|(r, breaks)| {
                    spans(breaks).into_iter().map(move |c| Tile {
                        rows: r.clone(),
                        cols: c,
                    })
                })
                .collect();
            assert_eq!(tiles, expected, "{rows} × {cols} tiles of {align} pixels");
        }
    }

    #[test]
    fn uniform_tiles_match_python() {
        let tiles = uniform(&tasmania(), 4, 4, 8).unwrap();
        let rows = spans(&[0, 128, 256, 384, 516]);
        let cols = spans(&[0, 144, 296, 440, 588]);
        let expected: Vec<Tile> = rows
            .iter()
            .flat_map(|r| {
                cols.iter().map(|c| Tile {
                    rows: r.clone(),
                    cols: c.clone(),
                })
            })
            .collect();
        assert_eq!(tiles, expected);
    }
}
