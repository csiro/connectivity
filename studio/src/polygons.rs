//! Protected areas given as polygons rather than a raster of proportions. The polygons are read
//! in the habitat grid's CRS and unioned, so overlapping areas count once, and each window a run
//! reads gets the fraction of every cell they cover. A cell's fraction is computed exactly as
//! `connectivity_core::pixel_coverage`, which the R and Python packages' `pixel_coverage` call,
//! computes it over the whole grid, so windows and tiles agree with it and with each other.

use crate::geo_io::Grid;
use anyhow::{Context, Result, bail, ensure};
use connectivity_core::Affine;
use connectivity_core::ndarray::parallel::prelude::*;
use connectivity_core::ndarray::{Array2, Axis};
use geo::algorithm::bool_ops::FillRule;
use geo::{BooleanOps, BoundingRect, Coord, LineString, MultiPolygon, Polygon};
use std::ops::Range;
use std::path::Path;
use terrio::crs::{SpatialRef, Transformer};
use terrio::vector::{BBox, Ring};
use terrio::{Geometry, VectorOpenOptions, Window};

/// Extensions of the polygon files read for protected areas, in lower case. Other files are
/// read as rasters.
pub const POLYGON_EXTENSIONS: [&str; 4] = ["shp", "gpkg", "geojson", "json"];

/// Whether `path` names a polygon file, by its extension.
pub fn is_polygon_file(path: &Path) -> bool {
    path.extension()
        .and_then(|extension| extension.to_str())
        .is_some_and(|extension| {
            POLYGON_EXTENSIONS
                .iter()
                .any(|known| extension.eq_ignore_ascii_case(known))
        })
}

/// A world-coordinate polygon as `connectivity_core::pixel_coverage` takes it.
type WorldPolygon = connectivity_core::Polygon;

/// Unioned polygons in the habitat grid's pixel coordinates, ready to cover any window of it.
pub(crate) struct Coverage {
    rings: Vec<PixelRing>,
    width: usize,
    /// Features whose polygons reach the habitat raster.
    pub features: usize,
    /// Layers in the file, of which the first was read.
    pub layers: usize,
}

/// A ring in the grid's continuous (column, row) coordinates.
struct PixelRing {
    points: Vec<(f64, f64)>,
    /// 1 for an exterior, which adds its area, and −1 for a hole, which takes it away.
    sign: f32,
    /// The rows and columns of the ring's bounding box, clipped to the grid.
    rows: Range<usize>,
    cols: Range<usize>,
}

impl Coverage {
    /// Reads the first layer of the polygon file at `path` onto `grid`: the polygons that reach
    /// the grid, reprojected to its CRS when the layer's differs, unioned and cut a cell beyond
    /// the grid's edges.
    pub fn load(path: &Path, grid: &Grid) -> Result<Self> {
        let display = path.display();
        let text = path.to_string_lossy();
        let names = terrio::list_layers(&text).with_context(|| format!("Opening {display}"))?;
        let Some(name) = names.first() else {
            bail!("{display} has no layers");
        };
        let target = grid
            .crs
            .epsg
            .and_then(|code| SpatialRef::from_epsg(code).ok())
            .context("The habitat raster's CRS cannot be used to place polygons")?;
        let options = |spatial_filter, max_features| VectorOpenOptions {
            layers: if names.len() > 1 {
                vec![name.clone()]
            } else {
                Vec::new()
            },
            spatial_filter,
            max_features,
            ..Default::default()
        };
        let open = |options| {
            terrio::open_vector(&text, &options)
                .with_context(|| format!("Opening {display}"))?
                .layers
                .into_iter()
                .next()
                .with_context(|| format!("{display} has no layers"))
        };

        // A GeoPackage's index skips features outside the grid's extent, given in the layer's
        // CRS, so its header is read first; other formats are read whole once
        let indexed = path
            .extension()
            .is_some_and(|extension| extension.eq_ignore_ascii_case("gpkg"));
        let whole = open(options(None, indexed.then_some(0)))?;
        let crs = SpatialRef::from_layer(&whole);
        ensure!(
            !crs.is_unknown(),
            "{display} has no CRS, which protected-area polygons need to be placed on the habitat grid"
        );
        let same_crs = crs.same_as(&target);
        let extent = extent(grid);
        let reach = if same_crs {
            Some(extent)
        } else {
            Transformer::new(&target, &crs)
                .and_then(|transformer| transformer.transform_bounds(extent))
                .ok()
                .filter(|(a, b, c, d)| [a, b, c, d].iter().all(|v| v.is_finite()))
                .map(|bounds| widen(bounds, 0.01))
        };
        let mut layer = if indexed {
            open(options(reach, None))?
        } else {
            whole
        };
        // A layer of points or lines is a mistake of its own, told apart from polygons elsewhere
        let only_others = !layer.features.is_empty()
            && !layer
                .features
                .iter()
                .any(|feature| has_polygon(feature.geometry.as_ref()));
        ensure!(!only_others, "{display} has no polygons");
        if let Some(reach) = reach {
            layer.features.retain(|feature| {
                feature
                    .geometry
                    .as_ref()
                    .and_then(Geometry::bbox)
                    .is_some_and(|bbox| overlaps(&bbox, reach))
            });
        }
        if !same_crs {
            layer = terrio::vector::reproject_layer_with_options(
                layer,
                &target,
                &Default::default(),
            )
            .with_context(|| format!("Reprojecting {display} to the habitat raster's CRS"))?;
        }

        // Cells at the grid's edges keep their exact coverage from polygons cut a cell beyond it
        let (min_x, min_y, max_x, max_y) = extent;
        let (x_cell, y_cell) = (grid.transform[1], -grid.transform[5]);
        let cut = (
            min_x - x_cell,
            min_y - y_cell,
            max_x + x_cell,
            max_y + y_cell,
        );
        let mut polygons = Vec::new();
        let mut features = 0;
        for geometry in layer.features.iter().filter_map(|f| f.geometry.as_ref()) {
            let mut parts = Vec::new();
            collect(geometry, &mut parts);
            parts.retain(|part| {
                part.bounding_rect().is_some_and(|rect| {
                    rect.min().x <= cut.2
                        && rect.max().x >= cut.0
                        && rect.min().y <= cut.3
                        && rect.max().y >= cut.1
                })
            });
            features += usize::from(!parts.is_empty());
            polygons.append(&mut parts);
        }
        let unreached = format!(
            "No polygons in {display} reach the habitat raster; check that its CRS is declared \
             correctly"
        );
        ensure!(!polygons.is_empty(), "{unreached}");

        // One overlay unions the polygons, as the fill rule counts overlaps once, and cuts them
        // to the grid
        let union = MultiPolygon::new(polygons)
            .intersection_with_fill_rule(&rectangle(cut), FillRule::Positive);
        let world: Vec<WorldPolygon> = union
            .iter()
            .map(|polygon| {
                let ring = |ring: &LineString| ring.0.iter().map(|c| (c.x, c.y)).collect();
                (
                    ring(polygon.exterior()),
                    polygon.interiors().iter().map(ring).collect(),
                )
            })
            .collect();
        ensure!(!world.is_empty(), "{unreached}");
        Ok(Self {
            features,
            layers: names.len(),
            ..Self::from_world(&world, grid)
        })
    }

    /// Polygons already unioned, in world coordinates of `grid`'s CRS.
    fn from_world(polygons: &[WorldPolygon], grid: &Grid) -> Self {
        let gt = grid.transform;
        let affine = Affine::from((gt[1], gt[2], gt[0], gt[4], gt[5], gt[3]));
        let (width, height) = (grid.width, grid.height);
        let mut rings = Vec::new();
        for (exterior, holes) in polygons {
            rings.extend(PixelRing::new(exterior, 1.0, &affine, width, height));
            for hole in holes {
                rings.extend(PixelRing::new(hole, -1.0, &affine, width, height));
            }
        }
        Self {
            rings,
            width,
            features: polygons.len(),
            layers: 1,
        }
    }

    /// The fraction of each cell of `window` the polygons cover, in [0, 1]. Rows are computed
    /// in parallel on the current Rayon pool.
    pub fn read(&self, window: Window) -> Array2<f32> {
        let rows = window.y..window.y + window.height;
        let cols = window.x..window.x + window.width;
        let rings: Vec<&PixelRing> = self
            .rings
            .iter()
            .filter(|ring| overlap(&ring.rows, &rows) && overlap(&ring.cols, &cols))
            .collect();
        let mut out = Array2::<f32>::zeros((window.height, window.width));
        out.axis_iter_mut(Axis(0))
            .into_par_iter()
            .enumerate()
            .for_each(|(offset, mut values)| {
                let row = window.y + offset;
                let top = row as f64;
                let bottom = top + 1.0;
                // Rings in order, so each cell sums its contributions as the core's does
                for ring in rings.iter().filter(|ring| ring.rows.contains(&row)) {
                    let strip = clip_half(&ring.points, 1, top, true);
                    let strip = clip_half(&strip, 1, bottom, false);
                    if strip.len() < 3 {
                        continue;
                    }
                    let mut min_x = f64::INFINITY;
                    let mut max_x = f64::NEG_INFINITY;
                    for &(x, _) in &strip {
                        if x < min_x {
                            min_x = x;
                        }
                        if x > max_x {
                            max_x = x;
                        }
                    }
                    let start = clamp_to_usize(min_x.floor(), self.width)
                        .max(ring.cols.start)
                        .max(cols.start);
                    let end = clamp_to_usize(max_x.ceil(), self.width)
                        .min(ring.cols.end)
                        .min(cols.end);
                    for col in start..end {
                        let left = col as f64;
                        let cell = clip_half(&strip, 0, left, true);
                        let cell = clip_half(&cell, 0, left + 1.0, false);
                        let area = shoelace_abs(&cell) as f32;
                        if area > 0.0 {
                            values[col - cols.start] += ring.sign * area;
                        }
                    }
                }
            });
        out.mapv_inplace(|v| v.clamp(0.0, 1.0));
        out
    }
}

impl PixelRing {
    /// The ring in pixel coordinates; `None` when it is degenerate or misses the grid.
    fn new(
        ring: &[(f64, f64)],
        sign: f32,
        affine: &Affine,
        width: usize,
        height: usize,
    ) -> Option<Self> {
        if ring.len() < 3 {
            return None;
        }
        let points: Vec<_> = ring.iter().map(|&(x, y)| affine.col_row(x, y)).collect();
        let (mut min_x, mut min_y) = (f64::INFINITY, f64::INFINITY);
        let (mut max_x, mut max_y) = (f64::NEG_INFINITY, f64::NEG_INFINITY);
        for &(x, y) in &points {
            if x < min_x {
                min_x = x;
            }
            if x > max_x {
                max_x = x;
            }
            if y < min_y {
                min_y = y;
            }
            if y > max_y {
                max_y = y;
            }
        }
        let cols = clamp_to_usize(min_x.floor(), width)..clamp_to_usize(max_x.ceil(), width);
        let rows = clamp_to_usize(min_y.floor(), height)..clamp_to_usize(max_y.ceil(), height);
        (!cols.is_empty() && !rows.is_empty()).then_some(Self {
            points,
            sign,
            rows,
            cols,
        })
    }
}

/// The grid's extent `(min_x, min_y, max_x, max_y)` in its CRS; grids are north-up.
fn extent(grid: &Grid) -> (f64, f64, f64, f64) {
    let gt = grid.transform;
    (
        gt[0],
        gt[3] + gt[5] * grid.height as f64,
        gt[0] + gt[1] * grid.width as f64,
        gt[3],
    )
}

/// `bounds` grown by `share` of its width and height on each side.
fn widen((min_x, min_y, max_x, max_y): (f64, f64, f64, f64), share: f64) -> (f64, f64, f64, f64) {
    let (dx, dy) = ((max_x - min_x) * share, (max_y - min_y) * share);
    (min_x - dx, min_y - dy, max_x + dx, max_y + dy)
}

fn overlaps(bbox: &BBox, (min_x, min_y, max_x, max_y): (f64, f64, f64, f64)) -> bool {
    bbox.min_x <= max_x && bbox.max_x >= min_x && bbox.min_y <= max_y && bbox.max_y >= min_y
}

fn overlap(a: &Range<usize>, b: &Range<usize>) -> bool {
    a.start < b.end && b.start < a.end
}

/// Adds the polygons of `geometry` to `out`, exteriors counter-clockwise and holes clockwise,
/// leaving out rings without area.
fn collect(geometry: &Geometry, out: &mut Vec<Polygon>) {
    let mut push = |exterior: &Ring, interiors: &[Ring]| {
        if let Some(exterior) = oriented(exterior, true) {
            let holes = interiors.iter().filter_map(|hole| oriented(hole, false));
            out.push(Polygon::new(exterior, holes.collect()));
        }
    };
    match geometry {
        Geometry::Polygon {
            exterior,
            interiors,
        } => push(exterior, interiors),
        Geometry::MultiPolygon(parts) => {
            for (exterior, interiors) in parts {
                push(exterior, interiors);
            }
        }
        Geometry::GeometryCollection(items) => {
            for item in items {
                collect(item, out);
            }
        }
        _ => {}
    }
}

fn has_polygon(geometry: Option<&Geometry>) -> bool {
    match geometry {
        Some(Geometry::Polygon { .. } | Geometry::MultiPolygon(_)) => true,
        Some(Geometry::GeometryCollection(items)) => items.iter().any(|g| has_polygon(Some(g))),
        _ => false,
    }
}

/// The ring wound counter-clockwise when `ccw`, clockwise otherwise, by its signed area, which
/// also orients a self-intersecting ring by its larger part; `None` without area.
fn oriented(ring: &Ring, ccw: bool) -> Option<LineString> {
    let mut coords: Vec<Coord> = ring
        .coords()
        .iter()
        .map(|c| Coord { x: c.x, y: c.y })
        .collect();
    let n = coords.len();
    let twice_area: f64 = (0..n)
        .map(|i| {
            let (a, b) = (coords[i], coords[(i + 1) % n]);
            a.x * b.y - b.x * a.y
        })
        .sum();
    if !twice_area.is_finite() || twice_area == 0.0 {
        return None;
    }
    if (twice_area > 0.0) != ccw {
        coords.reverse();
    }
    Some(LineString::new(coords))
}

/// A counter-clockwise rectangle.
fn rectangle((min_x, min_y, max_x, max_y): (f64, f64, f64, f64)) -> Polygon {
    let corners = [
        (min_x, min_y),
        (max_x, min_y),
        (max_x, max_y),
        (min_x, max_y),
    ];
    Polygon::new(LineString::from(corners.to_vec()), Vec::new())
}

// The rest follows `connectivity_core::pixel_coverage` (connectivity-core 0.2.0) operation for
// operation, so that each cell's fraction is the same float32 value.

/// Sutherland–Hodgman clip against an axis-aligned half-plane: `axis` 0 for x and 1 for y,
/// keeping coordinates at least `threshold` when `keep_geq`, at most it otherwise.
fn clip_half(poly: &[(f64, f64)], axis: usize, threshold: f64, keep_geq: bool) -> Vec<(f64, f64)> {
    let n = poly.len();
    if n == 0 {
        return Vec::new();
    }
    let coord = |p: (f64, f64)| if axis == 0 { p.0 } else { p.1 };
    let inside = |p: (f64, f64)| {
        let v = coord(p);
        if keep_geq {
            v >= threshold
        } else {
            v <= threshold
        }
    };
    let intersect = |s: (f64, f64), p: (f64, f64)| -> (f64, f64) {
        let cs = coord(s);
        let cp = coord(p);
        let t = (threshold - cs) / (cp - cs);
        (s.0 + t * (p.0 - s.0), s.1 + t * (p.1 - s.1))
    };
    let mut out = Vec::with_capacity(n + 2);
    let mut s = poly[n - 1];
    let mut s_in = inside(s);
    for &p in poly {
        let p_in = inside(p);
        if p_in {
            if !s_in {
                out.push(intersect(s, p));
            }
            out.push(p);
        } else if s_in {
            out.push(intersect(s, p));
        }
        s = p;
        s_in = p_in;
    }
    out
}

/// The shoelace area, whatever the orientation.
fn shoelace_abs(poly: &[(f64, f64)]) -> f64 {
    if poly.len() < 3 {
        return 0.0;
    }
    let n = poly.len();
    let mut sum = 0.0;
    for i in 0..n {
        let (x1, y1) = poly[i];
        let (x2, y2) = poly[(i + 1) % n];
        sum += x1 * y2 - x2 * y1;
    }
    (sum * 0.5).abs()
}

/// `v` cast to a whole number in [0, max], saturating.
fn clamp_to_usize(v: f64, max: usize) -> usize {
    if !v.is_finite() || v <= 0.0 {
        0
    } else if v >= max as f64 {
        max
    } else {
        v as usize
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geo_io::open_single_band;
    use crate::spec::{Indicator, RunSpec, Tiling};
    use connectivity_core::ndarray::{ArrayView2, s};
    use std::path::PathBuf;
    use terrio::raster::{CrsInfo, RasterData};
    use terrio::vector::Coord as VectorCoord;
    use terrio::{
        DataType, Feature, Layer, Raster, RasterConfig, RasterDataset, RasterWriteOptions,
        WindowOptions,
    };

    /// A directory of test files, removed when dropped.
    struct Scratch(PathBuf);

    impl Scratch {
        fn new(name: &str) -> Self {
            let directory = std::env::temp_dir()
                .join(format!("eco-connectivity-{name}-{}", std::process::id()));
            let _ = std::fs::remove_dir_all(&directory);
            std::fs::create_dir_all(&directory).unwrap();
            Self(directory)
        }

        fn path(&self, name: &str) -> PathBuf {
            self.0.join(name)
        }
    }

    impl Drop for Scratch {
        fn drop(&mut self) {
            let _ = std::fs::remove_dir_all(&self.0);
        }
    }

    fn grid(width: usize, height: usize, transform: [f64; 6], epsg: u32) -> Grid {
        Grid {
            width,
            height,
            transform,
            is_geo: false,
            crs: CrsInfo::from_epsg(epsg),
        }
    }

    /// The rectangle's corners, counter-clockwise.
    fn rect(min_x: f64, min_y: f64, max_x: f64, max_y: f64) -> Vec<(f64, f64)> {
        vec![
            (min_x, min_y),
            (max_x, min_y),
            (max_x, max_y),
            (min_x, max_y),
        ]
    }

    /// A FeatureCollection of `polygons`, each a list of rings with the exterior first, with a
    /// GeoJSON 2008 `crs` member for `epsg`, or none for WGS 84.
    fn geojson(path: &Path, epsg: Option<u32>, polygons: &[Vec<Vec<(f64, f64)>>]) {
        let ring = |ring: &Vec<(f64, f64)>| {
            let mut points: Vec<_> = ring.iter().map(|(x, y)| format!("[{x},{y}]")).collect();
            points.push(points[0].clone());
            format!("[{}]", points.join(","))
        };
        let features: Vec<_> = polygons
            .iter()
            .map(|rings| {
                let rings: Vec<_> = rings.iter().map(ring).collect();
                format!(
                    r#"{{"type":"Feature","properties":{{}},"geometry":{{"type":"Polygon","coordinates":[{}]}}}}"#,
                    rings.join(",")
                )
            })
            .collect();
        let crs = epsg.map_or(String::new(), |code| {
            format!(
                r#""crs":{{"type":"name","properties":{{"name":"urn:ogc:def:crs:EPSG::{code}"}}}},"#
            )
        });
        let text = format!(
            r#"{{"type":"FeatureCollection",{crs}"features":[{}]}}"#,
            features.join(",")
        );
        std::fs::write(path, text).unwrap();
    }

    fn layer(name: &str, epsg: Option<u32>, polygons: &[Vec<(f64, f64)>]) -> Layer {
        let mut layer = Layer::new(name).with_geom_type(terrio::GeometryType::Polygon);
        layer.set_crs_epsg(epsg);
        for (fid, polygon) in polygons.iter().enumerate() {
            let coords = polygon
                .iter()
                .map(|&(x, y)| VectorCoord::xy(x, y))
                .collect();
            let geometry = Geometry::Polygon {
                exterior: Ring::new(coords),
                interiors: Vec::new(),
            };
            layer.push(Feature::with_geometry(fid as u64 + 1, geometry, 0));
        }
        layer
    }

    fn assert_bits(name: &str, actual: ArrayView2<f32>, expected: ArrayView2<f32>) {
        assert_eq!(actual.dim(), expected.dim(), "{name}: shapes differ");
        for ((index, a), b) in actual.indexed_iter().zip(expected.iter()) {
            assert_eq!(
                a.to_bits(),
                b.to_bits(),
                "{name}: cell {index:?} is {a}, not {b}"
            );
        }
    }

    fn assert_close(
        name: &str,
        actual: ArrayView2<f32>,
        expected: ArrayView2<f32>,
        tolerance: f32,
    ) {
        assert_eq!(actual.dim(), expected.dim(), "{name}: shapes differ");
        for ((index, a), b) in actual.indexed_iter().zip(expected.iter()) {
            assert!(
                (a - b).abs() <= tolerance,
                "{name}: cell {index:?} is {a}, not {b}"
            );
        }
    }

    #[test]
    fn polygon_files_are_known_by_extension() {
        assert!(is_polygon_file(Path::new("maps/capad.SHP")));
        assert!(is_polygon_file(Path::new("pa.gpkg")));
        assert!(is_polygon_file(Path::new("pa.geojson")));
        assert!(!is_polygon_file(Path::new("pa.tif")));
        assert!(!is_polygon_file(Path::new("pa")));
    }

    #[test]
    fn coverage_matches_core_pixel_coverage_in_every_window() {
        let transform = [1000.3, 30.0, 0.0, 5000.7, 0.0, -25.0];
        let grid = grid(23, 17, transform, 3857);
        let at = |col: f64, row: f64| (1000.3 + 30.0 * col, 5000.7 - 25.0 * row);
        let cells = |c0, r0, c1, r1| vec![at(c0, r0), at(c1, r0), at(c1, r1), at(c0, r1)];
        let polygons: Vec<WorldPolygon> = vec![
            (vec![at(0.2, 0.3), at(9.7, 1.1), at(4.4, 8.9)], Vec::new()),
            (
                cells(10.5, 2.25, 21.75, 14.6),
                vec![cells(13.1, 5.5, 17.9, 9.3)],
            ),
            (
                vec![at(-3.0, 12.0), at(6.5, 18.5), at(25.0, 16.2), at(2.0, 10.4)],
                Vec::new(),
            ),
            (cells(5.3, 5.3, 5.6, 5.45), Vec::new()),
            (cells(40.0, 3.0, 45.0, 4.0), Vec::new()),
        ];
        let affine = Affine::from((30.0, 0.0, 1000.3, 0.0, -25.0, 5000.7));
        let expected = connectivity_core::pixel_coverage(&polygons, &affine, 17, 23);
        assert!(expected.iter().any(|v| *v > 0.0 && *v < 1.0));
        let coverage = Coverage::from_world(&polygons, &grid);
        assert_bits(
            "whole grid",
            coverage.read(Window::full(23, 17)).view(),
            expected.view(),
        );
        for (x, y, width, height) in [(3, 2, 10, 7), (0, 0, 1, 1), (20, 15, 3, 2), (5, 0, 7, 17)] {
            let window = Window::new(x, y, width, height);
            let part = expected.slice(s![y..y + height, x..x + width]);
            assert_bits(&format!("{window:?}"), coverage.read(window).view(), part);
        }
    }

    #[test]
    fn overlaps_count_once_and_holes_filled_by_other_polygons_are_covered() {
        let files = Scratch::new("pa-union");
        let path = files.path("pa.geojson");
        let mut clockwise = rect(30.0, 20.0, 40.0, 30.0);
        clockwise.reverse();
        geojson(
            &path,
            Some(3857),
            &[
                // The same half cell twice
                vec![rect(0.0, 20.0, 5.0, 30.0)],
                vec![rect(0.0, 20.0, 5.0, 30.0)],
                // Six cells with a hole that another polygon fills
                vec![rect(10.0, 0.0, 40.0, 20.0), rect(20.0, 0.0, 30.0, 10.0)],
                vec![rect(20.0, 0.0, 30.0, 10.0)],
                // A shapefile's clockwise exterior
                vec![clockwise],
            ],
        );
        let coverage =
            Coverage::load(&path, &grid(4, 3, [0.0, 10.0, 0.0, 30.0, 0.0, -10.0], 3857)).unwrap();
        assert_eq!((coverage.features, coverage.layers), (5, 1));
        let expected = Array2::from_shape_vec(
            (3, 4),
            vec![0.5, 0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 1.0, 0.0, 1.0, 1.0, 1.0],
        )
        .unwrap();
        assert_close(
            "union",
            coverage.read(Window::full(4, 3)).view(),
            expected.view(),
            1e-6,
        );
    }

    #[test]
    fn polygons_are_reprojected_to_the_grid() {
        let files = Scratch::new("pa-reproject");
        let path = files.path("pa.geojson");
        // A longitude–latitude rectangle is a rectangle in Web Mercator too
        let (west, south, east, north) = (147.0, -42.0, 147.5, -41.6);
        geojson(&path, None, &[vec![rect(west, south, east, north)]]);
        let to_grid = Transformer::new(
            &SpatialRef::from_epsg(4326).unwrap(),
            &SpatialRef::from_epsg(3857).unwrap(),
        )
        .unwrap();
        let project = |(lon, lat)| to_grid.transform(lon, lat).unwrap();
        let (origin_x, origin_y) = project((146.8, -41.4));
        assert!((origin_x - 16_342_700.0).abs() < 1_000.0, "x is longitude");
        let grid = grid(
            20,
            20,
            [origin_x, 5000.0, 0.0, origin_y, 0.0, -5000.0],
            3857,
        );
        let coverage = Coverage::load(&path, &grid).unwrap();
        assert_eq!(coverage.features, 1);
        let projected: Vec<_> = rect(west, south, east, north)
            .into_iter()
            .map(project)
            .collect();
        let affine = Affine::from((5000.0, 0.0, origin_x, 0.0, -5000.0, origin_y));
        let expected =
            connectivity_core::pixel_coverage(&[(projected, Vec::new())], &affine, 20, 20);
        assert!(expected.iter().any(|v| *v > 0.0 && *v < 1.0));
        assert_close(
            "reprojected",
            coverage.read(Window::full(20, 20)).view(),
            expected.view(),
            1e-5,
        );
    }

    #[test]
    fn the_first_layer_of_a_geopackage_is_read() {
        let files = Scratch::new("pa-layers");
        let path = files.path("pa.gpkg");
        let first = layer("reserves", Some(3857), &[rect(0.0, 20.0, 10.0, 30.0)]);
        let second = layer("everything", Some(3857), &[rect(-5.0, -5.0, 50.0, 50.0)]);
        terrio::write_vector(
            &[first, second],
            &path.to_string_lossy(),
            &Default::default(),
        )
        .unwrap();
        let coverage =
            Coverage::load(&path, &grid(4, 3, [0.0, 10.0, 0.0, 30.0, 0.0, -10.0], 3857)).unwrap();
        assert_eq!((coverage.features, coverage.layers), (1, 2));
        let values = coverage.read(Window::full(4, 3));
        assert_eq!(values[[0, 0]], 1.0);
        assert_eq!(values.sum(), 1.0);
    }

    #[test]
    fn polygons_need_a_crs_and_to_reach_the_grid() {
        let files = Scratch::new("pa-errors");
        let grid = grid(4, 3, [0.0, 10.0, 0.0, 30.0, 0.0, -10.0], 3857);
        let unplaced = files.path("unplaced.shp");
        let polygons = [rect(0.0, 20.0, 10.0, 30.0)];
        terrio::write_vector(
            &[layer("unplaced", None, &polygons)],
            &unplaced.to_string_lossy(),
            &Default::default(),
        )
        .unwrap();
        let error = Coverage::load(&unplaced, &grid).err().unwrap().to_string();
        assert!(error.contains("has no CRS"), "{error}");

        let far = files.path("far.geojson");
        geojson(
            &far,
            Some(3857),
            &[vec![rect(1e6, 1e6, 1e6 + 10.0, 1e6 + 10.0)]],
        );
        let error = Coverage::load(&far, &grid).err().unwrap().to_string();
        assert!(error.contains("reach the habitat raster"), "{error}");

        let points = files.path("points.geojson");
        std::fs::write(
            &points,
            r#"{"type":"FeatureCollection","features":[{"type":"Feature","properties":{},"geometry":{"type":"Point","coordinates":[5,25]}}]}"#,
        )
        .unwrap();
        let error = Coverage::load(&points, &grid).err().unwrap().to_string();
        assert!(error.contains("has no polygons"), "{error}");
    }

    fn write_tiff(
        path: &Path,
        transform: [f64; 6],
        (rows, cols): (usize, usize),
        values: Vec<f32>,
    ) {
        let config = RasterConfig {
            cols,
            rows,
            bands: 1,
            x_min: transform[0],
            y_min: transform[3] + transform[5] * rows as f64,
            cell_size: transform[1],
            cell_size_y: Some(-transform[5]),
            nodata: f64::NAN,
            data_type: DataType::F32,
            crs: CrsInfo::from_epsg(3857),
            ..Default::default()
        };
        let raster = Raster::from_data_native(config, RasterData::F32(values)).unwrap();
        terrio::write_raster_dataset(
            &RasterDataset::new(raster, true),
            &path.to_string_lossy(),
            &RasterWriteOptions::default(),
        )
        .unwrap();
    }

    fn values(path: &Path) -> Array2<f32> {
        let (mut reader, grid) = open_single_band(path).unwrap();
        let raster = reader
            .read_window(
                Window::full(grid.width, grid.height),
                &WindowOptions::default(),
            )
            .unwrap();
        let data = &raster.raster.data;
        Array2::from_shape_fn((grid.height, grid.width), |(row, col)| {
            data.get_f64(row * grid.width + col) as f32
        })
    }

    #[test]
    fn parc_from_polygons_matches_parc_from_their_coverage_raster_whole_and_tiled() {
        let files = Scratch::new("pa-parc");
        let (rows, cols) = (48, 64);
        let transform = [500_000.0, 100.0, 0.0, 6_000_000.0, 0.0, -100.0];
        let habitat = files.path("habitat.tif");
        let condition = (0..rows * cols)
            .map(|i| {
                let (row, col) = (i / cols, i % cols);
                if (row + 2 * col) % 29 == 0 {
                    f32::NAN
                } else {
                    ((row * 7 + col * 13) % 23) as f32 / 22.0
                }
            })
            .collect();
        write_tiff(&habitat, transform, (rows, cols), condition);
        let polygons = files.path("pa.geojson");
        let at = |col: f64, row: f64| (500_000.0 + 100.0 * col, 6_000_000.0 - 100.0 * row);
        let cells = |c0, r0, c1, r1| vec![at(c0, r0), at(c1, r0), at(c1, r1), at(c0, r1)];
        geojson(
            &polygons,
            Some(3857),
            &[
                vec![cells(3.4, 2.2, 20.6, 15.7), cells(8.1, 6.3, 12.9, 10.5)],
                vec![cells(15.2, 12.8, 30.4, 22.1)],
                vec![vec![at(40.3, 5.5), at(62.7, 30.2), at(44.9, 46.6)]],
                vec![cells(-4.0, 40.0, 6.5, 52.0)],
            ],
        );
        let (_, grid) = open_single_band(&habitat).unwrap();
        let coverage = Coverage::load(&polygons, &grid).unwrap();
        let raster = files.path("pa.tif");
        let proportions = coverage.read(Window::full(cols, rows));
        write_tiff(
            &raster,
            transform,
            (rows, cols),
            proportions.iter().copied().collect(),
        );

        for pa_to_pa in [false, true] {
            let base = RunSpec {
                indicator: Indicator::Parc,
                habitat: habitat.clone(),
                protected_areas: Some(polygons.clone()),
                // Ignored for polygons
                protected_areas_scale: 100.0,
                pa_to_pa,
                levels: vec![1, 2, 4],
                lambdas_km: vec![0.5, 2.0],
                window_size: 3,
                outer_window: 5,
                threads: Some(2),
                ..RunSpec::default()
            };
            let output = |name: &str| files.path(&format!("{name}-{pa_to_pa}.tif"));
            let whole = RunSpec {
                output: output("whole"),
                ..base.clone()
            };
            crate::run(&whole).unwrap();
            let from_raster = RunSpec {
                protected_areas: Some(raster.clone()),
                protected_areas_scale: 1.0,
                output: output("raster"),
                ..base.clone()
            };
            crate::run(&from_raster).unwrap();
            let tiled = RunSpec {
                output: output("tiled"),
                tiling: Some(Tiling { rows: 2, cols: 2 }),
                ..base
            };
            crate::run(&tiled).unwrap();

            let whole = values(&whole.output);
            assert!(whole.iter().any(|v| v.is_finite() && *v > 0.0));
            let finite = |a: &Array2<f32>| a.mapv(|v| if v.is_nan() { -1.0 } else { v });
            assert_bits(
                "polygons against their coverage raster",
                finite(&whole).view(),
                finite(&values(&from_raster.output)).view(),
            );
            assert_bits(
                "tiled against whole",
                finite(&values(&tiled.output)).view(),
                finite(&whole).view(),
            );
        }
    }
}
