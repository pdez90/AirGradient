# =============================================================================
# What a global network of consumer air monitors reveals about indoor air
# Summary results from the AirGradient network (2019-2026)
#
# Shiny app for Posit Connect Cloud. It shows only aggregated results written by
# R/28_export_app_data.R (data/*.csv): no raw data, no monitor locations, IDs or names.
# Run locally:  shiny::runApp("app")
# =============================================================================

library(shiny)
library(bslib)
library(ggplot2)
library(DT)

# ---- data ---------------------------------------------------------------------------------------
rd <- function(f) read.csv(file.path("data", paste0(f, ".csv")), stringsAsFactors = FALSE, check.names = FALSE, encoding = "UTF-8")
D <- lapply(setNames(nm = sub("\\.csv$", "", list.files("data", pattern = "\\.csv$"))), rd)
info <- if (file.exists("data/export_info.txt")) readLines("data/export_info.txt") else character(0)

# ---- look ---------------------------------------------------------------------------------------
pal <- c(blue = "#257de0", orange = "#f47230", aqua = "#00b894", yellow = "#f2a600",
         magenta = "#ee7fac", green = "#008a17", violet = "#6a4ce2", gray = "#8a8a8a")
ink <- "#191919"; ink2 <- "#666666"; grid <- "#e6e6e6"
theme_ag <- function(base = 14) {
  theme_minimal(base_size = base) +
    theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(color = grid, linewidth = 0.4),
          axis.text = element_text(color = ink2), axis.title = element_text(color = ink2, size = base - 2),
          plot.title = element_text(color = ink, face = "bold", size = base + 1),
          plot.subtitle = element_text(color = ink2, size = base - 2),
          plot.caption = element_text(color = ink2, size = base - 4, hjust = 0),
          legend.position = "top", legend.justification = "left", legend.title = element_blank(),
          strip.text = element_text(color = ink, face = "bold", hjust = 0))
}
two <- c(pal[["blue"]], pal[["orange"]])
dt <- function(x, digits = 2, ...) {
  num <- names(x)[vapply(x, is.numeric, TRUE)]
  int <- num[vapply(x[num], function(v) all(is.na(v) | v == round(v)), TRUE)]
  pcol <- intersect(num, "p")
  dec <- setdiff(num, c(int, pcol))
  d <- datatable(x, rownames = FALSE, options = list(dom = "tip", pageLength = 15, scrollX = TRUE), ...)
  if (length(int)) d <- formatRound(d, int, digits = 0)
  if (length(dec)) d <- formatRound(d, dec, digits = digits)
  if (length(pcol)) d <- formatSignif(d, pcol, digits = 2)
  d
}
fmt <- function(x, d = 2) formatC(x, format = "f", digits = d, big.mark = ",")
note <- function(...) div(class = "text-secondary small mt-2", ...)
card_plot <- function(title, id, ..., height = "420px") card(full_screen = TRUE, card_header(title), plotOutput(id, height = height), ...)
card_table <- function(title, id, ...) card(full_screen = TRUE, card_header(title), DTOutput(id), ...)

# headline numbers
net <- D$network_country
n_mon <- sum(net$total); n_in <- sum(net$Indoor)
n_ctry <- sum(net$country != "Other countries") + net$n_countries_pooled[net$country == "Other countries"]
us_eval <- D$pm_eval_region[D$pm_eval_region$region == "United States", ]
sm_mod <- D$smoke_region_models
eu_prot <- sm_mod[sm_mod$version == "EPA on ATM, raw RH" & grepl("protection", sm_mod$outcome) & sm_mod$region == "Europe", ]
hr <- D$heat_region

# ---- UI -----------------------------------------------------------------------------------------
ui <- page_navbar(
  title = "AirGradient network: what consumer monitors reveal about indoor air",
  theme = bs_theme(version = 5, bootswatch = "flatly", primary = pal[["blue"]], base_font = font_collection("system-ui", "-apple-system", "Segoe UI", "Roboto", "Helvetica Neue", "Arial", "sans-serif")),
  fillable = FALSE,
  nav_panel("Overview",
    layout_columns(fill = FALSE,
      value_box("Monitors analysed", fmt(n_mon, 0), paste0(fmt(n_in, 0), " indoor, in ", n_ctry, " countries"), theme = "primary"),
      value_box("U.S. PM2.5 accuracy (EPA-corrected)", paste0("R² ", fmt(us_eval$epa_r2)),
                paste0(us_eval$meet_epa, " of ", us_eval$sensors, " sensors meet all EPA targets"), theme = "secondary"),
      value_box("Smoke days: Europe vs North America", paste0("×", fmt(exp(eu_prot$estimate))),
                "indoor PM2.5 relative to each home’s own clear-day level", theme = "secondary"),
      value_box("Winter night-time CO2", paste0(fmt(hr$cold_co2_night[hr$level == "Europe"], 0), " vs ",
                                                fmt(hr$cold_co2_night[hr$level == "North America"], 0), " ppm"),
                "median home, Europe vs North America", theme = "secondary")),
    card(card_header("What this site shows"),
      p("AirGradient makes open-source air monitors that measure fine particles (PM2.5), carbon dioxide (CO2), temperature,",
        "humidity and NOx and VOC indices, and many owners share their data publicly. This site summarises a study of the whole",
        "public network from 2019 to October 2026. It asks two questions. How accurate are the monitors compared with",
        "government reference monitors? And what do the indoor monitors tell us about homes during wildfire smoke and in winter?"),
      p("The monitors measure PM2.5 well once they are corrected. With the U.S. EPA correction for PurpleAir sensors, applied",
        "with the sensor\u2019s own humidity reading as AirGradient does, PM2.5 agreed well with reference monitors in the United",
        "States, Canada and Europe. In Thailand the corrected values read about 6.5 \u00b5g/m\u00b3 too low at all concentrations, so",
        "data from Southeast Asia need a regional correction. We found no steady decline as sensors aged, but a few sensors",
        "failed outright, and readings across the network shifted after Plantower changed its factory calibration, which made",
        "some batches of sensors read too low in clean air."),
      p("CO2 readings are slightly low because the sensors reset their lowest reading to about 400 ppm every few days, so indoor",
        "CO2 levels should be read as lower bounds. The NOx index did not track outdoor NO2, and it cannot tell whether a home",
        "cooks with gas."),
      p("During wildfire smoke, homes in North America and Europe responded differently. Compared with what each home\u2019s own",
        "clear days would predict, European homes let in relatively more smoke than North American homes. North American homes",
        "also had more CO2 indoors on smoke days, which fits with closed windows or more time at home, although the typical",
        "North American home was only modestly protected. In winter, European homes had about 20% higher night-time CO2 than",
        "North American homes even though air was exchanged at similar rates, and on summer nights they let in far more outdoor",
        "particles."),
      note("The people who own these monitors chose to buy them and are mostly urban and higher-income. The results describe",
           "their homes, not the general population.")),
    card(card_header("Privacy"),
      p("Only aggregated results are shown. The site contains no raw measurements and no monitor locations, IDs or names.",
        "Groups with fewer than five homes or sensors are not shown, and countries with fewer than ten monitors are pooled."))
  ),

  nav_panel("Network",
    layout_columns(col_widths = c(7, 5),
      card_plot("The 20 countries with the most monitors", "p_net", height = "560px"),
      card_table("All countries", "t_net")),
    layout_columns(col_widths = c(6, 6),
      card_table("Hardware models", "t_hw"),
      card(card_header("U.S. indoor monitors vs U.S. households, by climate zone"), plotOutput("p_clim", height = "380px"),
           note("Households: 2020 Residential Energy Consumption Survey (RECS)."))))
  ,

  nav_panel("PM2.5 accuracy",
    layout_columns(col_widths = c(6, 6),
      card_plot("Error against reference monitors (24-hour means)", "p_eval"),
      card_plot("Sensors meeting all EPA performance targets", "p_meet")),
    card_table("Agreement by region", "t_eval",
      note("EPA = U.S. EPA extended PurpleAir correction applied to the Plantower ATM output with raw relative humidity.",
           "Regional fit = reference = a·raw + b·RH + c, fitted per region and evaluated leaving each sensor out.",
           "EPA targets: R² ≥ 0.70, slope 0.65–1.35, intercept within ±5 µg/m³, RMSE ≤ 7 µg/m³ or NRMSE ≤ 30%.")),
    layout_columns(col_widths = c(6, 6),
      card(card_header("Bias by reference concentration"),
           selectInput("bias_region", NULL, choices = unique(D$pm_bias_by_concentration$region), selected = "Thailand"),
           plotOutput("p_bias", height = "360px"),
           note("The main correction uses the sensor\u2019s raw humidity, as AirGradient does, and gave the smallest error in every region.",
                "\u201cCompensated RH\u201d uses AirGradient\u2019s adjusted humidity instead, and \u201cCF=1 approx.\u201d converts the",
                "sensor output to an approximate CF=1 value, because true CF=1 data are not available for past years.")),
      card(card_header("Calibration versions"),
           selectInput("ver_region", NULL, choices = unique(D$pm_eval_versions$region), selected = "United States"),
           DTOutput("t_ver"))),
    layout_columns(col_widths = c(7, 5),
      card_plot("Sensor ageing: change in raw/reference ratio per year", "p_age", height = "320px",
        note("Model E fits a steady trend and a one-time step at January 2025 together. The two pull against each other,",
             "so its “step” is not a real jump in the readings. Compared directly, 11 of 12 U.S. sensors read about",
             "15% lower against the reference after January 2025 than before, when exact-zero hours also became more common.")),
      card_plot("Share of hours with raw PM2.5 exactly zero", "p_zero", height = "320px",
        note("AirGradient attributes the rise to a Plantower factory calibration change (2022–23) that made some",
             "sensor batches read too low below about 5 µg/m³. Batches cannot be identified per device.")))
  ),

  nav_panel("CO2 & NOx",
    layout_columns(col_widths = c(6, 6),
      card_plot("Outdoor CO2: network offset against the global background", "p_co2", height = "360px",
        note("Offset = NOAA marine background minus the network’s outdoor baseline. AirGradient CO2 monitors use automatic",
             "baseline correction by default (owners can turn it off), which pins the lowest reading in a period to about",
             "400 ppm. Indoor CO2 levels are therefore lower bounds.")),
      card(card_header("CO2 against BEACO2N research nodes (California)"), uiOutput("co2_text"))),
    layout_columns(col_widths = c(5, 7),
      card_plot("NOx index as a detector of outdoor NO2 rises", "p_nox", height = "360px",
        note("Area under the ROC curve for detecting hourly NO2 rises of ≥ 10 ppb, median across sensors.",
             "0.5 = no better than chance.")),
      card(card_header("Daily cycle: NOx index vs NO2"),
           selectInput("nox_region", NULL, choices = unique(D$nox_diurnal$region), selected = "United States"),
           plotOutput("p_noxd", height = "380px"))),
    card_table("Indoor homes: how often the NOx index rises, by type of event", "t_noxin",
      note("The index rose almost as often when CO2 rose without any particle peak (people arriving) as at particle peaks,",
           "so indoor NOx-index rises cannot be read as gas cooking without indoor NO2 measurements."))
  ),

  nav_panel("Wildfire smoke",
    layout_columns(col_widths = c(6, 6),
      card_plot("Smoke days: indoor PM2.5 relative to each home’s clear-day level, vs North America", "p_prot",
        note("Ratio of smoke-day indoor PM2.5 to the level expected from each home’s own clear days, relative to",
             "North America, after adjusting for outdoor PM2.5, temperature, month and the home’s baseline. 95% intervals",
             "from a bootstrap over smoke episodes. Above 1 = less protection than North American homes.")),
      card(card_header("Indoor rise on smoke days, by smoke class"),
           selectInput("smoke_region", NULL, choices = unique(D$smoke_by_class$region), selected = "North America"),
           plotOutput("p_smoke", height = "340px"),
           note("Medians per sensor, then across sensors, relative to the same sensor’s smoke-free days in that month."))),
    layout_columns(col_widths = c(6, 6),
      card_plot("Homes with an outdoor monitor next door: indoor/outdoor ratio", "p_io", height = "340px",
        note("The ratio falls mechanically when outdoor PM2.5 rises while indoor sources stay the same, and in",
             "North America its drop depends on the calibration. The protection ratio above is the more reliable measure.")),
      card_plot("Southeast Asia through the year", "p_sea", height = "340px",
        note("Homes were already shut through the smoky dry season, so smoke days brought little further change."))),
    card_table("Smoke-day patterns: protection and CO2 change", "t_pat",
      note("Lower PM: smoke-day indoor PM2.5 at most 0.8 of expected. CO2 up: at least +20 ppm. Protection was",
           "unrelated to the CO2 change within homes."))
  ),

  nav_panel("Heating season",
    layout_columns(col_widths = c(4, 4, 4),
      card_plot("Night-time CO2 on cold days", "p_co2n", height = "330px"),
      card_plot("Air changes per hour (winter CO2 decays)", "p_aer", height = "330px"),
      card_plot("Particle infiltration, cold vs warm nights", "p_finf", height = "330px")),
    note("Each value is the median across at least five homes. Cold days are below 10 °C outdoors and warm days 20 °C or above.",
         "Air change rates fit each CO2 decay with its own baseline, so they do not depend on the CO2 baseline correction."),
    layout_columns(col_widths = c(5, 7),
      card_plot("Outdoor heating signature: evening minus afternoon PM2.5", "p_heatsig", height = "340px",
        note("A positive cold-day evening excess matches residential wood burning.")),
      card_table("Countries with at least 10 indoor homes", "t_country")),
    card_table("Regional differences relative to North America (linear models across homes)", "t_hmod")
  ),

  nav_panel("Comparisons",
    card_table("AirGradient homes compared with published PurpleAir indoor/outdoor studies", "t_pa",
      note("Liang et al. 2021 (1,400 California buildings), O’Dell et al. 2023 (western U.S.), Burke et al. 2022",
           "(1,520 U.S. homes). Study periods differ: 2020 for Liang and O’Dell, 2022–2026 here.")),
    card_table("Other published studies of homes", "t_lit",
      note("Studies differ in sensor correction, averaging time and method, so these comparisons are indicative only.",
           "Leaving out the 38 AirGradient homes with an air-cleaner pattern changes their infiltration values very little.")),
    layout_columns(col_widths = c(6, 6),
      card(card_header("U.S. homes by census-tract characteristics"),
           selectInput("tract_by", NULL, choices = c("Year built" = "year_built_group", "Income" = "income_group",
                                                   "Urbanicity" = "urbanicity", "Census region" = "region",
                                                   "Detached share" = "detached_group", "Gas heating" = "gas_group")),
           DTOutput("t_tract"),
           note("Tract statistics describe neighbourhoods, not the homes themselves.")),
      card(card_header("Canada: dissemination areas of AirGradient homes vs their provinces"), DTOutput("t_can"),
           note("These groups are small, so the numbers are descriptive only."))),
    card_table("Household behaviour indicators (U.S. and Canadian homes)", "t_beh",
      note("Infiltration is the share of outdoor PM2.5 that reaches indoors. The particle loss rate measures how fast",
           "indoor peaks clear. The air-cleaner and NOx-index groupings are exploratory."))
  ),

  nav_panel("About",
    card(card_header("Data and methods"),
      p("Hourly data from all public AirGradient locations, 2019 to 1 October 2026, were provided by AirGradient.",
        "Locations whose data came from other networks (a Thai government station, PurpleAir sensors and a weather",
        "station) were excluded. PM2.5 was corrected with the U.S. EPA extended PurpleAir equation using the Plantower",
        "ATM output and raw relative humidity. Reference data: U.S. EPA Air Quality System, OpenAQ, BEACO2N, NOAA.",
        "Smoke days: NOAA Hazard Mapping System plumes in North America and NASA FIRMS fire detections elsewhere,",
        "each confirmed by a rise in outdoor PM2.5."),
      p("Analysis code is available at ", tags$a(href = "https://github.com/pdez90/AirGradient", "github.com/pdez90/AirGradient"), "."),
      note(paste(info, collapse = " · "))),
    card(card_header("Limits"),
      tags$ul(
        tags$li("Owners chose to buy monitors and are mostly urban and higher-income. Few homes are outside North America and Europe."),
        tags$li("Placement, indoor/outdoor labels and locations are entered by owners."),
        tags$li("Air exchange, filtration, window opening and occupancy were never measured directly in any home."),
        tags$li("Sensor batch, firmware and calibration settings are not known for individual monitors.")))
  ),
  nav_spacer(),
  nav_item(tags$a(href = "https://github.com/pdez90/AirGradient", "Code"))
)

# ---- server -------------------------------------------------------------------------------------
server <- function(input, output, session) {
  # network
  output$p_net <- renderPlot({
    x <- net[net$country != "Other countries", ]; x <- head(x[order(-x$total), ], 20)
    l <- rbind(data.frame(country = x$country, type = "Indoor", n = x$Indoor), data.frame(country = x$country, type = "Outdoor", n = x$Outdoor))
    l$country <- factor(l$country, levels = rev(x$country)); l$type <- factor(l$type, levels = c("Outdoor", "Indoor"))
    ggplot(l, aes(n, country, fill = type)) + geom_col(width = 0.7, color = "white", linewidth = 0.5) +
      scale_fill_manual(values = c(Indoor = pal[["blue"]], Outdoor = pal[["orange"]]), breaks = c("Indoor", "Outdoor")) +
      labs(x = "Monitors", y = NULL) + theme_ag()
  })
  output$t_net <- renderDT(dt(net[, c("region", "country", "Indoor", "Outdoor", "total")], 0))
  output$t_hw <- renderDT(dt(D$network_hardware, 0))
  output$p_clim <- renderPlot({
    x <- D$network_us_climate
    l <- rbind(data.frame(z = x$ba_zone, who = "AirGradient indoor monitors", pct = x$pct_ag_indoor),
               data.frame(z = x$ba_zone, who = "U.S. households", pct = x$pct_us_households))
    l$z <- factor(l$z, levels = rev(x$ba_zone[order(x$pct_us_households)]))
    ggplot(l, aes(pct, z, color = who)) + geom_point(size = 3.5) + scale_color_manual(values = two) +
      labs(x = "% of total", y = NULL) + theme_ag()
  })

  # PM2.5
  ev <- D$pm_eval_region
  ev <- ev[order(match(ev$region, c("United States", "Canada", "Europe", "Thailand", "Other Asia"))), ]
  output$p_eval <- renderPlot({
    l <- rbind(data.frame(region = ev$region, data = "Raw", rmse = ev$raw_rmse, bias = ev$raw_bias),
               data.frame(region = ev$region, data = "EPA-corrected", rmse = ev$epa_rmse, bias = ev$epa_bias))
    l <- rbind(data.frame(region = l$region, data = l$data, m = "RMSE (µg/m³)", v = l$rmse),
               data.frame(region = l$region, data = l$data, m = "Mean bias (µg/m³)", v = l$bias))
    l$region <- factor(l$region, levels = rev(ev$region)); l$data <- factor(l$data, levels = c("Raw", "EPA-corrected"))
    ggplot(l, aes(v, region, color = data)) + geom_vline(xintercept = 0, color = ink2, linewidth = 0.4) +
      geom_point(size = 3.5) + facet_wrap(~m, scales = "free_x") +
      scale_color_manual(values = c(Raw = pal[["gray"]], `EPA-corrected` = pal[["blue"]])) + labs(x = NULL, y = NULL) + theme_ag()
  })
  output$p_meet <- renderPlot({
    l <- rbind(data.frame(region = ev$region, v = "Raw", pct = 100 * ev$meet_raw / ev$sensors),
               data.frame(region = ev$region, v = "EPA-corrected", pct = 100 * ev$meet_epa / ev$sensors),
               data.frame(region = ev$region, v = "Regional fit", pct = 100 * ev$meet_fit / ev$sensors))
    l$region <- factor(l$region, levels = rev(ev$region)); l$v <- factor(l$v, levels = c("Raw", "EPA-corrected", "Regional fit"))
    ggplot(l, aes(pct, region, fill = v)) + geom_col(position = position_dodge(width = 0.8), width = 0.75, color = "white", linewidth = 0.5) +
      scale_fill_manual(values = c(Raw = pal[["gray"]], `EPA-corrected` = pal[["blue"]], `Regional fit` = pal[["aqua"]])) +
      scale_x_continuous(limits = c(0, 100)) + labs(x = "% of sensors", y = NULL) + theme_ag()
  })
  output$t_eval <- renderDT({
    x <- ev; names(x) <- c("Region", "Sensors", "Reference monitors", "Sensor-days", "Reference mean", "Raw R²", "Raw slope",
                           "Raw RMSE", "Raw bias", "EPA R²", "EPA slope", "EPA RMSE", "EPA bias", "Fit RMSE", "Fit bias",
                           "Meeting targets: raw", "EPA", "Fit")
    dt(x)
  })
  output$p_bias <- renderPlot({
    x <- D$pm_bias_by_concentration; x <- x[x$region == input$bias_region, ]
    x$bin <- factor(x$bin, levels = unique(x$bin))
    l <- rbind(data.frame(bin = x$bin, v = "EPA, raw RH (main)", b = x$bias_raw_rh),
               data.frame(bin = x$bin, v = "EPA, compensated RH", b = x$bias_compensated_rh),
               data.frame(bin = x$bin, v = "EPA, CF=1 approx.", b = x$bias_cf1))
    ggplot(l, aes(bin, b, color = v, group = v)) + geom_hline(yintercept = 0, color = ink2, linewidth = 0.4) +
      geom_line(linewidth = 1) + geom_point(size = 3) +
      scale_color_manual(values = c(`EPA, raw RH (main)` = pal[["blue"]], `EPA, compensated RH` = pal[["orange"]], `EPA, CF=1 approx.` = pal[["aqua"]])) +
      labs(x = "Reference PM2.5 (µg/m³)", y = "Mean bias (µg/m³)") + theme_ag()
  })
  output$t_ver <- renderDT({
    x <- D$pm_eval_versions; x <- x[x$region == input$ver_region, -1]
    names(x) <- c("Version", "Sensors", "Sensor-days", "R²", "Slope", "Intercept", "RMSE", "Bias", "Meeting targets"); dt(x)
  })
  output$p_age <- renderPlot({
    x <- D$pm_ageing_models; x <- x[grepl("ratio", x$unit), ]
    x$lab <- factor(paste0(x$model, ". ", x$design), levels = rev(paste0(x$model, ". ", x$design)))
    ggplot(x, aes(estimate, lab)) + geom_vline(xintercept = 0, color = ink2, linewidth = 0.4) +
      geom_errorbarh(aes(xmin = lo95, xmax = hi95), height = 0, linewidth = 1, color = pal[["blue"]]) +
      geom_point(size = 3.5, color = pal[["blue"]]) + labs(x = "% per year (95% CI)", y = NULL) + theme_ag(13)
  })
  output$p_zero <- renderPlot({
    x <- D$pm_zero_hours; x <- x[x$hours >= 10000, ]
    ggplot(x, aes(factor(yr), pct_zero, color = location_type, group = location_type)) + geom_line(linewidth = 1) + geom_point(size = 3) +
      scale_color_manual(values = c(Indoor = pal[["blue"]], Outdoor = pal[["orange"]])) + labs(x = NULL, y = "% of hours") + theme_ag()
  })

  # CO2 & NOx
  output$p_co2 <- renderPlot({
    x <- D$co2_network_offset; x$d <- as.Date(paste0(x$month, "-15"))
    ggplot(x, aes(d, offset)) + geom_hline(yintercept = 0, color = ink2, linewidth = 0.4) +
      geom_line(color = pal[["blue"]], linewidth = 1) + labs(x = NULL, y = "Offset (ppm)") + theme_ag()
  })
  output$co2_text <- renderUI({
    b <- D$co2_beaco2n_summary
    tagList(p(sprintf("At %d outdoor AirGradient monitors within 2 km of a BEACO2N node, the median difference (node minus",
                      b$sensors), sprintf("AirGradient) was %s ppm before correction and %s ppm after a network-wide offset, and",
                      fmt(b$median_before, 1), fmt(b$median_network, 1)),
              sprintf("the median absolute error fell from %s to %s ppm.", fmt(b$mae_before, 1), fmt(b$mae_network, 1))),
            p("Outdoor daily minima stayed near 406–410 ppm from 2024 to 2026 while background CO2 rose past 425 ppm,",
              "the signature of a baseline reset to about 400 ppm."),
            note("Values are medians across monitors. Individual monitors are not shown."))
  })
  output$p_nox <- renderPlot({
    x <- D$nox_region; x$region <- factor(x$region, levels = rev(x$region[order(x$auc_sensor_median)]))
    ggplot(x, aes(auc_sensor_median, region)) + geom_vline(xintercept = 0.5, color = ink2, linetype = 2) +
      geom_point(size = 4, color = pal[["blue"]]) + scale_x_continuous(limits = c(0.3, 0.7)) +
      labs(x = "Median AUC across sensors", y = NULL) + theme_ag()
  })
  output$p_noxd <- renderPlot({
    x <- D$nox_diurnal; x <- x[x$region == input$nox_region, ]
    l <- rbind(data.frame(h = x$local_hour, m = "NOx index (mean)", v = x$nox),
               data.frame(h = x$local_hour, m = "NO2 rise vs previous 24 h (ppb)", v = x$no2_exc))
    ggplot(l, aes(h, v)) + geom_line(color = pal[["blue"]], linewidth = 1) + facet_wrap(~m, ncol = 1, scales = "free_y") +
      scale_x_continuous(breaks = seq(0, 23, 3)) + labs(x = "Local standard hour", y = NULL) + theme_ag()
  })
  output$t_noxin <- renderDT({ x <- D$nox_indoor_events; names(x) <- c("Event", "Hours", "% with NOx-index rise"); dt(x, 1) })

  # smoke
  output$p_prot <- renderPlot({
    x <- sm_mod[grepl("protection", sm_mod$outcome) & !grepl("^Raw", sm_mod$version), ]
    x$version <- factor(x$version, levels = c("EPA on ATM, raw RH", "EPA on ATM, compensated RH", "EPA on CF=1 approx., raw RH"))
    ggplot(x, aes(exp(estimate), region, color = version)) + geom_vline(xintercept = 1, color = ink2, linewidth = 0.4) +
      geom_errorbarh(aes(xmin = exp(lo), xmax = exp(hi)), height = 0, linewidth = 0.9, position = position_dodge(width = 0.6)) +
      geom_point(size = 3, position = position_dodge(width = 0.6)) +
      scale_color_manual(values = c(pal[["blue"]], pal[["orange"]], pal[["aqua"]]),
                         labels = c("Main (raw humidity)", "Compensated humidity", "CF=1 approx.")) +
      labs(x = "Ratio relative to North America (95% CI)", y = NULL) + theme_ag() + guides(color = guide_legend(nrow = 1))
  })
  output$p_smoke <- renderPlot({
    x <- D$smoke_by_class; x <- x[x$region == input$smoke_region & substr(x$class, 1, 1) %in% c("2", "3", "4"), ]
    x$lab <- c("2" = "+5 to 15", "3" = "+15 to 35", "4" = "≥ 35")[substr(x$class, 1, 1)]
    l <- rbind(data.frame(lab = x$lab, m = "Outdoor rise", v = x$outdoor_anom), data.frame(lab = x$lab, m = "Indoor rise", v = x$indoor_anom))
    l$lab <- factor(l$lab, levels = c("+5 to 15", "+15 to 35", "≥ 35")); l$m <- factor(l$m, levels = c("Outdoor rise", "Indoor rise"))
    ggplot(l, aes(lab, v, fill = m)) + geom_col(position = position_dodge(width = 0.8), width = 0.75, color = "white", linewidth = 0.5) +
      scale_fill_manual(values = c(`Outdoor rise` = pal[["orange"]], `Indoor rise` = pal[["blue"]])) +
      labs(x = "Smoke class (outdoor PM2.5 rise, µg/m³)", y = "Rise vs smoke-free days (µg/m³)",
           caption = paste0("Indoor CO2 change: ", paste(sprintf("%+.0f", x$co2_anom), collapse = ", "), " ppm across the classes shown")) + theme_ag()
  })
  output$p_io <- renderPlot({
    x <- D$smoke_paired_io
    l <- rbind(data.frame(region = x$region, d = "Clear days", v = x$io_clear), data.frame(region = x$region, d = "Smoke days", v = x$io_smoke))
    l$region <- factor(paste0(l$region, " (", x$homes[match(l$region, x$region)], ")"), levels = rev(paste0(x$region, " (", x$homes, ")")))
    ggplot(l, aes(v, region, color = d)) + geom_line(aes(group = region), color = grid, linewidth = 1.5) + geom_point(size = 3.5) +
      scale_color_manual(values = two) + labs(x = "Median indoor/outdoor ratio (homes)", y = NULL) + theme_ag()
  })
  output$p_sea <- renderPlot({
    x <- D$smoke_se_asia_month; mn <- month.abb
    l <- rbind(data.frame(m = x$month, k = "Indoor/outdoor ratio", v = x$io_ratio), data.frame(m = x$month, k = "% of days with surface smoke", v = x$pct_days_surface_smoke))
    ggplot(l, aes(m, v)) + geom_line(color = pal[["blue"]], linewidth = 1) + geom_point(color = pal[["blue"]], size = 2.5) +
      facet_wrap(~k, ncol = 1, scales = "free_y") + scale_x_continuous(breaks = 1:12, labels = mn) + labs(x = NULL, y = NULL) + theme_ag()
  })
  output$t_pat <- renderDT({
    x <- D$smoke_patterns; x$pattern <- substring(x$pattern, 3)
    names(x) <- c("Region", "Homes", "Pattern", "% of homes", "95% CI low", "95% CI high", "Median protection ratio", "Median CO2 change (ppm)", "Spearman, protection vs CO2")
    dt(x, 2)
  })

  # heating
  regs <- hr[hr$level != "All homes" & hr$level != "Other", ]
  dotplot <- function(col, xlab, ref = NULL) {
    x <- regs[!is.na(regs[[col]]), ]; x$level <- factor(x$level, levels = rev(x$level))
    g <- ggplot(x, aes(.data[[col]], level))
    if (!is.null(ref)) g <- g + geom_vline(xintercept = ref, color = ink2, linetype = 2)
    g + geom_point(size = 4, color = pal[["blue"]]) + labs(x = xlab, y = NULL) + theme_ag()
  }
  output$p_co2n <- renderPlot(dotplot("cold_co2_night", "ppm (median home)", 1000))
  output$p_aer <- renderPlot(dotplot("aer", "per hour (median home)"))
  output$p_finf <- renderPlot({
    x <- regs
    l <- rbind(data.frame(level = x$level, n = "Cold nights", v = x$finf_cold), data.frame(level = x$level, n = "Warm nights", v = x$finf_warm))
    l <- l[!is.na(l$v), ]; l$level <- factor(l$level, levels = rev(x$level))
    ggplot(l, aes(v, level, color = n)) + geom_point(size = 3.5) + scale_color_manual(values = two) +
      labs(x = "Indoor per unit outdoor PM2.5", y = NULL) + theme_ag()
  })
  output$p_heatsig <- renderPlot({
    x <- D$heat_outdoor_signature
    l <- rbind(data.frame(region = x$region, d = "Cold days", v = x$cold_eve_excess), data.frame(region = x$region, d = "Warm days", v = x$warm_eve_excess))
    l <- l[!is.na(l$v) & l$region != "Other", ]; l$region <- factor(l$region, levels = rev(unique(x$region)))
    ggplot(l, aes(v, region, color = d)) + geom_vline(xintercept = 0, color = ink2, linewidth = 0.4) + geom_point(size = 3.5) +
      scale_color_manual(values = two) + labs(x = "µg/m³ (median monitor)", y = NULL) + theme_ag()
  })
  output$t_country <- renderDT({
    x <- D$heat_country[, c("level", "homes", "cold_co2_night", "aer", "finf_cold", "finf_warm", "cold_in_pm", "warm_in_pm")]
    names(x) <- c("Country", "Homes", "Night CO2, cold days (ppm)", "Air changes per hour", "Finf cold", "Finf warm", "Indoor PM2.5 cold", "Indoor PM2.5 warm")
    dt(x)
  })
  output$t_hmod <- renderDT({ x <- D$heat_region_models; names(x) <- c("Outcome", "Region", "Estimate", "SE", "p", "Homes"); dt(x, 3) })

  # comparisons
  output$t_pa <- renderDT({
    x <- D$purpleair_comparison; x$metric <- gsub("ug/m3", "µg/m³", x$metric)
    names(x) <- c("Study", "Metric", "Published", "Sample", "AirGradient homes", "Homes", "Definition here"); dt(x)
  })
  output$t_lit <- renderDT({
    x <- D$literature_benchmarks
    names(x) <- c("Study", "Place and years", "Homes", "PM2.5 correction", "Published result", "AirGradient homes"); dt(x)
  })
  output$t_tract <- renderDT({
    x <- D$us_tract_groups; x <- x[x$by == input$tract_by, c("level", "homes", "cold_co2_night", "aer", "finf", "finf_cold", "finf_warm", "smoke_days_per_year")]
    names(x) <- c("Group", "Homes", "Night CO2, cold days", "Air changes per hour", "Finf", "Finf cold", "Finf warm", "Smoke days per year"); dt(x)
  })
  output$t_can <- renderDT({
    x <- D$canada_province[, c("province", "homes", "ag_da_median_income", "province_median_income", "ag_da_pct_detached",
                               "province_pct_detached", "ag_da_pct_renter", "province_pct_renter")]
    names(x) <- c("Province", "Homes", "Income: AG areas", "Income: province", "% detached: AG areas", "% detached: province",
                  "% renters: AG areas", "% renters: province"); dt(x, 0)
  })
  output$t_beh <- renderDT({
    x <- D$behaviour_groups
    x$by <- c(ac = "Air conditioning (indoor temperature on hot days)", purifier_like = "Air-cleaner pattern", income_group = "Tract income",
              region = "Census region", urbanicity = "Urbanicity")[x$by] |> (\(v) ifelse(is.na(v), x$by, v))()
    names(x) <- c("Grouping", "Level", "Homes", "Infiltration (distributed lag)", "on smoke days", "on other days", "Finf warm nights",
                  "Particle loss rate (/h)", "on smoke days", "% indoor peaks with NOx-index rise", "Indoor-generated PM2.5")
    dt(x)
  })
}

shinyApp(ui, server)
