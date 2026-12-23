//! A short manual for the indicators, inputs, settings and tiled processing, after the method
//! of Valavi et al. (2026).

use super::*;

const PAPER_URL: &str = "https://doi.org/10.32942/X2S68V";
const REPOSITORY_URL: &str = "https://github.com/csiro/connectivity";
const ENTRY_GAP: f32 = 12.0;

fn paragraph(ui: &mut egui::Ui, text: &str) {
    let p = theme::palette(ui.ctx());
    ui.add(egui::Label::new(RichText::new(text).size(13.5).color(p.secondary)).wrap());
}

/// A formula set apart on an inset background; `legend` names its symbols.
fn formula(ui: &mut egui::Ui, text: &str, legend: &str) {
    let p = theme::palette(ui.ctx());
    egui::Frame::new()
        .fill(p.inset)
        .stroke(Stroke::new(1.0_f32, p.border))
        .corner_radius(6)
        .inner_margin(Margin::symmetric(10, 6))
        .show(ui, |ui| {
            ui.add(egui::Label::new(RichText::new(text).size(13.5).color(p.text)).wrap());
        });
    if !legend.is_empty() {
        ui.add(egui::Label::new(RichText::new(legend).size(12.5).color(p.muted)).wrap());
    }
}

/// A term in the label column, its explanation wrapping beside it.
fn entry(ui: &mut egui::Ui, term: &str, body: impl FnOnce(&mut egui::Ui)) {
    let p = theme::palette(ui.ctx());
    ui.with_layout(Layout::left_to_right(Align::Min), |ui| {
        ui.vertical(|ui| {
            ui.set_width(theme::LABEL_WIDTH);
            let term = RichText::new(term)
                .font(theme::medium_font(13.5))
                .color(p.text);
            ui.add(egui::Label::new(term).wrap().selectable(false));
        });
        ui.vertical(|ui| {
            ui.spacing_mut().item_spacing.y = 6.0;
            body(ui);
        });
    });
}

fn method(ui: &mut egui::Ui) {
    card(
        ui,
        None,
        "How it works",
        "Multi-resolution least-cost connectivity.",
        |ui| {
            ui.spacing_mut().item_spacing.y = ENTRY_GAP;
            paragraph(
                ui,
                "For every cell, the analysis measures how much habitat can be reached from it, \
                 relative to the same landscape fully intact. Movement follows least-cost paths: \
                 crossing habitat in poor condition costs more than crossing intact habitat.",
            );
            paragraph(
                ui,
                "To reach far without visiting every cell, the landscape is represented at \
                 several resolutions. Cells near the focal cell keep full detail, and more \
                 distant areas are averaged into progressively coarser cells, in nested rings. \
                 These cells form one graph, and Dijkstra's algorithm finds the cheapest path to \
                 each of them twice: with condition-adjusted costs, and through an intact \
                 landscape as the reference.",
            );
            paragraph(
                ui,
                "Each reachable cell then contributes its habitat, discounted by a dispersal \
                 kernel that declines with path distance. The indicators differ in how they \
                 weight those destinations.",
            );
        },
    );
}

fn indicators(ui: &mut egui::Ui) {
    card(
        ui,
        None,
        "Indicators",
        "What each output map shows.",
        |ui| {
            ui.spacing_mut().item_spacing.y = ENTRY_GAP;
            entry(ui, "Connected habitat", |ui| {
                paragraph(
                    ui,
                    "Connectedness C is the share of potential connected habitat that remains \
                     around a cell: near 1 when it is as connected as an intact landscape, and \
                     lower with degradation, isolation or fragmentation. Habitat output combines \
                     it with the cell's own condition; the default geometric mean √(h × C) is low \
                     when either is low.",
                );
                formula(
                    ui,
                    "C = Σ exp(−D/λ) · h · A  /  Σ exp(−D′/λ) · A",
                    "D: least-cost distance · D′: distance through an intact landscape · \
                     h: condition · A: cell area · λ: dispersal scale",
                );
            });
            entry(ui, "PARC-connectedness", |ui| {
                paragraph(
                    ui,
                    "How well protected areas connect to each other and to surrounding intact \
                     habitat. Habitat becomes φ = max(h, p), where p is the protected proportion \
                     of a cell, and values are reported only where p > 0. Unprotected cells still \
                     carry paths and add habitat where their condition is high.",
                );
                paragraph(
                    ui,
                    "Count only protected destinations counts protected cells alone as reached \
                     habitat, while paths still cross unprotected land; a protected cell with no \
                     other protected cell in reach scores 0.",
                );
                formula(ui, "PARC = Σ exp(−D/λ) · φ · A  /  Σ exp(−D′/λ) · A", "");
            });
            entry(ui, "BERI", |ui| {
                paragraph(
                    ui,
                    "The Bioclimatic Ecosystem Resilience Index: the capacity of a cell to retain \
                     its biodiversity under climate change. Reachable habitat is also weighted by \
                     its predicted compositional similarity to the focal cell, under the current \
                     climate and each future scenario. Scenarios are combined as the mean of \
                     their average and minimum, which penalises poor worst cases. A Gaussian \
                     kernel represents dispersal over about 50 generations.",
                );
                formula(
                    ui,
                    "B = Σ exp(−(D/λ)² / 283.5) · h · A · s        BERI = ½ (mean B + min B) / B′",
                    "s: compositional similarity · mean and min over all climates, current \
                     included · B′: intact landscape under the current climate",
                );
            });
        },
    );
}

fn inputs(ui: &mut egui::Ui) {
    card(
        ui,
        None,
        "Inputs",
        "GeoTIFF rasters on the same grid; NoData cells hold no habitat.",
        |ui| {
            ui.spacing_mut().item_spacing.y = ENTRY_GAP;
            entry(ui, "Habitat condition raster", |ui| {
                paragraph(
                    ui,
                    "Required. Values from 0 (degraded or not habitat) to 1 (intact). Condition \
                     sets the habitat value of each cell and, without a resistance raster, the \
                     cost of moving through it.",
                );
                paragraph(
                    ui,
                    "A raster with several bands, such as a condition time series, is analysed \
                     one band at a time, chosen under its path. Protected-area and resistance \
                     rasters must have one band, used with whichever band is chosen.",
                );
            });
            entry(ui, "Resistance raster", |ui| {
                paragraph(
                    ui,
                    "Optional. Resistance affects movement only. Zero costs as much as intact \
                     land. Both 1 and positive infinity allow passage at the maximum traversal \
                     cost. Finite values above 1 are capped with a warning. Negative values \
                     stop the run. NaN and declared NoData use habitat condition with a warning.",
                );
            });
            entry(ui, "Protected areas", |ui| {
                paragraph(
                    ui,
                    "PARC only. The proportion, 0 to 1, of each cell covered by protected areas \
                     or OECMs, as a GeoTIFF on the habitat grid or as polygons in a Shapefile, \
                     GeoPackage or GeoJSON file. Fractions are more accurate than a 0/1 mask \
                     where cells are large relative to protected-area boundaries.",
                );
                paragraph(
                    ui,
                    "Polygons are reprojected to the habitat raster's CRS when theirs differs and \
                     unioned, so overlapping areas count once. Each cell then gets the exact \
                     share of its area they cover, measured in the raster's coordinates, as \
                     pixel_coverage gives it in the R and Python packages. From a file with \
                     several layers, the first is read.",
                );
            });
            entry(ui, "Climate transgrids", |ui| {
                paragraph(
                    ui,
                    "BERI only. Multi-band GDM-transformed environmental layers: the current \
                     climate, and optional future scenarios with the same bands in the same \
                     order. Similarity between two cells is exp(−Σ |difference|) across bands.",
                );
            });
            note(
                ui,
                "Rasters must share dimensions, transform and EPSG CRS, in degrees when \
                 geographic and metres when projected. They are not reprojected or resampled.",
                theme::palette(ui.ctx()).muted,
            );
            note(
                ui,
                "Rasters stored on another range, such as percentages, can be divided into \
                 [0, 1] under Input scaling in the Advanced tab.",
                theme::palette(ui.ctx()).muted,
            );
        },
    );
}

fn settings(ui: &mut egui::Ui) {
    card(
        ui,
        None,
        "Settings",
        "Dispersal, movement cost and the multi-resolution window.",
        |ui| {
            ui.spacing_mut().item_spacing.y = ENTRY_GAP;
            entry(ui, "Dispersal scales (λ)", |ui| {
                paragraph(
                    ui,
                    "Distance-decay scales in kilometres. Habitat at a least-cost distance of λ \
                     counts 37% as much as adjacent habitat, so larger values give distant \
                     habitat more weight. Several values represent short and long dispersers; \
                     the output is their mean.",
                );
            });
            entry(ui, "Maximum traversal cost (μ)", |ui| {
                paragraph(
                    ui,
                    "The cost of crossing fully degraded habitat relative to intact habitat, at \
                     least 1. The default of 2 doubles the cost of degraded cells; 1 lets \
                     condition affect only the habitat value, not movement.",
                );
                formula(ui, "cost = distance × ((1 − μ) · h + μ)", "");
            });
            entry(ui, "Habitat output", |ui| {
                paragraph(
                    ui,
                    "Connected habitat only: connectedness C, condition × connectedness h × C, \
                     or the default √(h × C).",
                );
            });
            entry(ui, "Multi-resolution levels", |ui| {
                paragraph(
                    ui,
                    "Level f averages f × f base cells, so 6 levels use factors 1, 2, 4, 8, 16 \
                     and 32. More levels reach further with coarser distant cells; avoid levels \
                     that leave only a few cells across the study area.",
                );
            });
            entry(ui, "Spatial windows", |ui| {
                paragraph(
                    ui,
                    "The local window w sets each ring: level f covers radii from f·w/2 to f·w \
                     base cells, and the base level is a full disc of radius w. A larger local \
                     window keeps more detail but runs slower. The outer window replaces w in \
                     the coarsest ring, extending reach cheaply. Both are odd cell counts.",
                );
                paragraph(
                    ui,
                    "Circular rings are the default; square rings measure distance by the \
                     larger of the row and column offsets. Compare only maps made with the same \
                     shape.",
                );
            });
            entry(ui, "Reach", |ui| {
                paragraph(
                    ui,
                    "The approximate one-sided search distance: outer window × largest level × \
                     cell size. An outer window of 9 with levels up to 32 on 1 km cells reaches \
                     288 km; habitat further away is not counted.",
                );
            });
            entry(ui, "CPU threads", |ui| {
                paragraph(
                    ui,
                    "Leave empty to use all cores. Results are identical for any thread count.",
                );
            });
        },
    );
}

fn crossing(ui: &mut egui::Ui) {
    card(
        ui,
        None,
        "NoData crossing",
        "How paths cross sea, lakes and rivers, in the Advanced tab.",
        |ui| {
            ui.spacing_mut().item_spacing.y = ENTRY_GAP;
            paragraph(
                ui,
                "NoData cells of the habitat raster are never habitat, but paths may cross them \
                 in gaps up to the widest gap: the straight distance between two shores, \
                 measured once at the base resolution. Land on both sides of such a gap is \
                 linked, also through islands in between, and wider gaps are never crossed. \
                 Crossed NoData costs the crossing cost per unit distance and adds no habitat, \
                 protected area or climate.",
            );
            entry(ui, "Modes", |ui| {
                paragraph(
                    ui,
                    "Strict, the default, crosses no wider gap anywhere, at any level, including \
                     rivers and inlets inside one landmass; routes around them within the search \
                     window are kept. Landmass links separate landmasses only across such gaps, \
                     while within one landmass coarse levels still link land across wider water. \
                     None (legacy) is the handling of Eco-Connectivity 0.1 and the Python package \
                     2.x: coarser levels link land across NoData gaps narrower than about twice \
                     their cell size, at no cost. Without NoData every mode gives the same \
                     results.",
                );
            });
            entry(ui, "Widest gap and cost", |ui| {
                paragraph(
                    ui,
                    "The width, in kilometres, is a hard limit; 0 crosses no gap, for NoData that \
                     marks areas that should not be traversed. The cost is relative to intact \
                     land: 1 costs as much, 4 four times as much. It is independent of the \
                     maximum traversal cost and resistance, and may exceed them. The intact \
                     landscape a score is measured against pays the same cost, so water never \
                     lowers the score of intact land by itself; habitat across water still \
                     counts for less.",
                );
                paragraph(
                    ui,
                    "The defaults, strict with 1 km and a cost of 4, are those of the \
                     eco-connectivity Python package 3.0: pragmatic choices, not calibrated \
                     ecological thresholds. Suitable values depend on the species, resolution, \
                     timescale and assessment, such as longer-term climate assessments with BERI.",
                );
            });
        },
    );
}

fn tiles(ui: &mut egui::Ui) {
    card(
        ui,
        None,
        "Large rasters",
        "Tiled processing, in the Advanced tab.",
        |ui| {
            ui.spacing_mut().item_spacing.y = ENTRY_GAP;
            paragraph(
                ui,
                "By default the whole raster is analysed at once, which needs memory for every \
                 input and its coarser levels together. Validate inputs estimates that peak; when \
                 it is more than the free memory, the status suggests a tile layout that would \
                 fit.",
            );
            entry(ui, "Tiles", |ui| {
                paragraph(
                    ui,
                    "Tiled processing computes one tile at a time, as the eco-connectivity Python \
                     package does. Rows of tiles are balanced by their valid habitat cells, then \
                     each row is split into tiles the same way, so tiles over mostly empty areas \
                     are larger. Tile edges fall on the grid of the coarsest level.",
                );
            });
            entry(ui, "Context", |ui| {
                paragraph(
                    ui,
                    "Each tile also reads the raster around it, (outer window + 4) × largest \
                     level cells beyond each edge, plus the NoData crossing width, so its cells \
                     see the same neighbourhood as in a whole-raster run, and the results match \
                     it to float32 precision. Many small tiles therefore read the same cells many \
                     times: use the fewest tiles that fit.",
                );
            });
            entry(ui, "Progress and output", |ui| {
                paragraph(
                    ui,
                    "A bar at the bottom counts finished tiles. Each finished row of tiles is \
                     written straight to the output, so only one row of results waits in memory.",
                );
            });
        },
    );
}

fn run_logs(ui: &mut egui::Ui) {
    card(
        ui,
        None,
        "Run logs",
        "A record of the settings behind each output.",
        |ui| {
            ui.spacing_mut().item_spacing.y = ENTRY_GAP;
            paragraph(
                ui,
                "After each run, a .toml file named after the output records the indicator, \
                 settings, inputs and output. It can be turned off in the Advanced tab.",
            );
            entry(ui, "Restoring", |ui| {
                paragraph(
                    ui,
                    "Drop a run log anywhere on the window to restore its settings and the \
                     inputs whose files still exist. The output path, threads and tiles are left \
                     as they are. Logs written by the connectivity R and Python packages restore \
                     the same way.",
                );
            });
        },
    );
}

fn reference(ui: &mut egui::Ui) {
    card(ui, None, "Reference", "Cite the method as:", |ui| {
        paragraph(
            ui,
            "Valavi, R., Mokany, K., Ware, C., Vickers, M., Giljohann, K. M., & Ferrier, S. \
             (2026). A scalable multi-resolution framework for connectivity-based biodiversity \
             indicators. EcoEvoRxiv.",
        );
        ui.horizontal(|ui| {
            ui.spacing_mut().item_spacing.x = 16.0;
            ui.hyperlink_to("Paper · doi.org/10.32942/X2S68V", PAPER_URL);
            ui.hyperlink_to("Code · github.com/csiro/connectivity", REPOSITORY_URL);
        });
    });
}

pub(super) fn show(ui: &mut egui::Ui) {
    method(ui);
    indicators(ui);
    inputs(ui);
    settings(ui);
    crossing(ui);
    tiles(ui);
    run_logs(ui);
    reference(ui);
}
