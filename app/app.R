# =============================================================================
# How much outdoor air pollution gets indoors?
# Summary results from the AirGradient network (2019-2026)
#
# Shiny app for Posit Connect Cloud. It shows only aggregated results written by
# R/28_export_app_data.R and R/102_export_app_infiltration.R (data/*.csv): no raw data, no monitor
# locations, IDs or names.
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
fmt <- function(x, d = 2) formatC(floor(x * 10^d + 0.5) / 10^d, format = "f", digits = d, big.mark = ",")
note <- function(...) div(class = "text-secondary small mt-2", ...)
card_plot <- function(title, id, ..., height = "420px") card(full_screen = TRUE, card_header(title), plotOutput(id, height = height), ...)
card_table <- function(title, id, ...) card(full_screen = TRUE, card_header(title), DTOutput(id), ...)

# page building blocks: the question, the take-home messages, and how it was done
heading <- function(...) h2(class = "page-h", ...)
question <- function(...) p(class = "lead mt-3", ...)
takeaways <- function(...) card(class = "takeaways", card_header("Key takeaways"), tags$ul(lapply(list(...), tags$li)))
how <- function(...) accordion(open = FALSE, multiple = TRUE, class = "mb-3", ...)
step <- function(title, ...) accordion_panel(title, ...)
eq <- function(...) div(class = "eq", HTML(paste0(...)))
doi <- c(liang = "10.1073/pnas.2106478118", burke = "10.1038/s41562-022-01396-6", odell = "10.1088/2752-5309/ac7d69",
         wallace = "10.1111/ina.13105", bi = "10.1016/j.envpol.2021.116763", wallaceott = "10.3390/s23031160",
         vu = "10.1016/j.buildenv.2022.109359", nourani = "10.1016/j.atmosenv.2026.122070", lu = "10.1021/acsestair.5c00302",
         teigen = "10.1088/2515-7620/ae69a6", rosofsky = "10.1038/s41370-018-0068-3")
cite <- function(label, key) sprintf('<a href="https://doi.org/%s" target="_blank">%s</a>', doi[[key]], label)
htx <- function(...) HTML(paste0(...))
reads <- function(...) div(class = "reads", tags$b("What this shows: "), ...)

css <- "
.navbar-brand { white-space: nowrap; }
.lead { font-size: 1.12rem; max-width: 70rem; }
.page-h { font-size: 1.7rem; font-weight: 700; margin-top: 1.4rem; max-width: 60rem; }
.navbar-brand { font-weight: 600; }
.takeaways { border-left: 5px solid #257de0; }
.takeaways ul { margin-bottom: 0; }
.takeaways li { margin-bottom: .45rem; }
.eq { font-family: 'Cambria Math', 'STIX Two Math', Georgia, serif; font-size: 1.08rem; background: #f4f6f8;
      border-radius: 6px; padding: .6rem 1rem; margin: .5rem 0 .8rem 0; overflow-x: auto; }
.reads { font-size: .93rem; margin-top: .6rem; }
.accordion-button { font-weight: 600; }
"

# headline numbers
net <- D$network_country
n_mon <- sum(net$total); n_in <- sum(net$Indoor)
n_ctry <- sum(net$country != "Other countries") + net$n_countries_pooled[net$country == "Other countries"]
ev <- D$pm_eval_region
ev <- ev[order(match(ev$region, c("United States", "Canada", "Europe", "Thailand", "Other Asia"))), ]
E <- function(r, col) ev[[col]][ev$region == r]
us_eval <- ev[ev$region == "United States", ]
sm_mod <- D$smoke_region_models
eu_prot <- sm_mod[sm_mod$version == "EPA on ATM, raw RH" & grepl("protection", sm_mod$outcome) & sm_mod$region == "Europe", ]
hr <- D$heat_region
H <- function(r, col) hr[[col]][hr$level == r]
bc <- D$co2_beaco2n_summary
nx <- D$nox_region
sio <- D$smoke_paired_io
# numbers quoted in the text, read from the data so that they follow any rerun of R/28_export_app_data.R
pct <- function(x) paste0(round(x), "%")
rng <- function(x, d = 0, k = 1) paste0(fmt(k * min(x), d), "–", fmt(k * max(x), d))
th_bias <- fmt(-E("Thailand", "epa_bias"), 1)
sbc <- D$smoke_by_class; sbc_na <- sbc[sbc$region == "North America" & substr(sbc$class, 1, 1) %in% c("2", "3", "4"), ]
spt <- D$smoke_patterns
lowpm <- function(r) sum(spt$pct[spt$region == r & grepl("lower PM", spt$pattern)])
na_prot <- spt$median_ratio[spt$region == "North America"][1]
pr_raw <- sm_mod[sm_mod$version == "EPA on ATM, raw RH" & grepl("protection", sm_mod$outcome) & sm_mod$region != "Southeast Asia", ]
nie <- D$nox_indoor_events; nie_p <- function(pat) pct(nie$pct_nox_ge3[grepl(pat, nie$event)])
co2o <- D$co2_network_offset; off_at <- function(m) fmt(co2o$offset[co2o$month == m], 1)
n_purif <- D$behaviour_groups$homes[D$behaviour_groups$by == "purifier_like" & D$behaviour_groups$level %in% c("TRUE", "yes")]
pac <- D$purpleair_comparison
liang_hi <- pac[grepl("Liang", pac$study) & grepl("> 55", pac$metric) & pac$sample == "North America", ]
ohr <- D$overheat_region; OH <- function(r, col, hw = "local") ohr[[col]][ohr$rgroup == r & grepl(hw, ohr$heatwave)]
psp <- D$pa_same_period
PS <- function(net, pairing, metric, pm = "EPA-corrected") { v <- psp$value[psp$network == net & grepl(pairing, psp$pairing) &
                                                                psp$pm == pm & startsWith(psp$metric, metric)]; if (length(v)) sub(" .*", "", v[1]) else "?" }
PSn <- function(net, pairing, metric, pm = "EPA-corrected") psp$homes[psp$network == net & grepl(pairing, psp$pairing) & psp$pm == pm & startsWith(psp$metric, metric)][1]
voce <- D$voc_episode; VE <- function(r, day, col = "voc_max_rise") voce[[col]][voce$rgroup == r & voce$day == day]
vcl <- D$voc_class; vsurf <- vcl[vcl$rgroup %in% c("North America", "Europe") & grepl("^[234] surface", vcl$k), ]

shd <- D$smokeheat_daytype; shc <- D$smokeheat_contrasts; shm <- D$smokeheat_models
SC <- function(r, vs, v, col) shc[[col]][shc$region == r & shc$contrast == paste("smoke + heat minus", vs) & shc$outcome == v]
SM <- function(r, model, term, col = "estimate", ac = "all homes", hd = "heatwave") shm[[col]][shm$region == r & shm$model == model &
  shm$term == term & shm$ac == ac & startsWith(shm$heat_definition, hd)]
SD <- function(r, type, col) shd[[col]][shd$region == r & shd$type == type]
pv <- function(p) if (p < 0.001) "p < 0.001" else paste0("p = ", formatC(signif(p, 2), format = "fg"))
ci <- function(r, model, term, ...) { e <- SM(r, model, term, ...); se <- SM(r, model, term, "se", ...)
  paste0(fmt(e - 1.96 * se), " to ", fmt(e + 1.96 * se)) }
sgn <- function(x, d = 2) paste0(ifelse(x >= 0, "+", "−"), fmt(abs(x), d))

# ---- infiltration paper (files written by R/102_export_app_infiltration.R) -------------------------
has_paper <- all(c("paper_floor_reference", "paper_floor_homes", "paper_floor_treatments", "paper_floor_response",
                   "paper_model_air_exchange", "paper_temperature_change", "paper_within_month", "paper_simulation",
                   "paper_regulation", "paper_regulation_change", "paper_regulation_error", "paper_method_error") %in% names(D))
paper_missing <- card(card_header("Results not exported yet"),
  p("Run R/102_export_app_infiltration.R to write the summary tables for this page to app/data."))
est1 <- function(x) as.numeric(sub(" .*", "", sub("^\\+", "", x)))   # leading estimate of "+0.329 (0.294 to 0.364)"
share <- function(x) paste0(round(100 * x), "%")                       # an infiltration factor shown as a share
pts <- function(x) paste0(round(100 * x), " percentage points")
est_lab <- function(e) {                                              # plain-language names of the estimators
  m <- c("EPA-corrected, all homes" = "Corrected PM2.5, all homes", "EPA-corrected, common sample" = "Corrected PM2.5, homes with every measure",
         "raw" = "Uncorrected PM2.5", "raw, outdoor raw 10 or more" = "Uncorrected PM2.5, days with outdoor PM2.5 of 10 µg/m³ or more",
         "raw, homes under the floor on fewer than 25% of days" = "Uncorrected PM2.5, homes that rarely read near zero",
         "raw, outdoor levels matched across ranges" = "Uncorrected PM2.5, outdoor levels matched across temperatures",
         "censored (Tobit), per home" = "Near-zero readings treated as unobserved (Tobit)", "censored (Tobit)" = "Near-zero readings treated as unobserved (Tobit)",
         "PM0.3 counts (number infiltration)" = "Number of particles larger than 0.3 µm", "PM0.3 counts, common sample" = "Number of particles larger than 0.3 µm",
         "raw, common sample" = "Uncorrected PM2.5", "EPA-corrected" = "Corrected PM2.5")
  ifelse(e %in% names(m), m[e], e)
}
meth_lab <- function(m) c("A." = "Regional constant", "B." = "Building model", "C." = "Regional value by season",
                          "D." = "Regional value by temperature", "E." = "Home's own constant", "F." = "Home's own value by temperature")[substr(m, 1, 2)]
class_lab <- function(cl) ifelse(startsWith(cl, "held"), "Stable indoor temperature", ifelse(startsWith(cl, "partly"), "Partly follows outdoor temperature",
                          ifelse(startsWith(cl, "follows"), "Follows outdoor temperature", "All homes")))
if (has_paper) {
  pfr <- D$paper_floor_reference; pfh <- D$paper_floor_homes; pft <- D$paper_floor_treatments; pfs <- D$paper_floor_response
  pma <- D$paper_model_air_exchange; ptc <- D$paper_temperature_change; pwm <- D$paper_within_month
  psim <- D$paper_simulation; prg <- D$paper_regulation; prc <- D$paper_regulation_change
  pre <- D$paper_regulation_error; pme <- D$paper_method_error
  FH <- function(r, s, col) pfh[[col]][pfh$region == r & pfh$season == s]
  FR <- function(band, col) pfr[[col]][pfr$reference_ugm3 == band]
  ptc$change <- est1(ptc$change_below_10_to_20_or_more)
  ptc_eu <- ptc[ptc$area == "Europe", ]; ptc_us <- ptc[ptc$area == "United States", ]
  mass <- function(x) x[!grepl("PM0.3", x$estimator), ]   # near-zero readings and the simulation concern mass readings
  obs_eu <- range(ptc_eu$change); obs_us <- range(mass(ptc_us)$change)
  us_count <- ptc_us$change[grepl("PM0.3", ptc_us$estimator)]
  TC <- function(a, col, e = "EPA-corrected, common sample") ptc[[col]][ptc$area == a & ptc$estimator == e]
  sim_main <- psim[psim$estimator != "censored (Tobit)", ]
  MA <- function(r, col) pma[[col]][pma$region == r]
  ME <- function(a, rg, m, col = "mae") pme[[col]][pme$area == a & pme$range == rg & startsWith(pme$method, m)]
  red <- function(a, rg) round(100 * (1 - ME(a, rg, "D.") / ME(a, rg, "B.")))
  RG <- function(a, col) prg[[col]][prg$area == a]
  RC <- function(a, g, e = "EPA-corrected, all homes") est1(prc$change_below_10_to_20_or_more[prc$area == a & prc$group == g & prc$estimator == e])
  RE <- function(a, cl, col) pre[[col]][pre$area == a & pre$days == "20 or more" & startsWith(pre$class, cl)]
  WM <- function(a, m, mo = "all months") pwm$per_home_change_in_slope_per_10C[pwm$area == a & pwm$measure == m & pwm$months == mo]
  tr_cold <- range(pft$cold_median[pft$region == "North America" & !grepl("60% or more|25-60%", pft$approach)])
  s2 <- function(x) sgn(x, 2)
  spts <- function(x) paste0(ifelse(x >= 0, "+", "−"), round(100 * abs(x)))
  ALLH <- "EPA-corrected, all homes"                                  # headline estimate, as in the abstract of the manuscript
  eu_cold <- TC("Europe", "median_below_10", ALLH); eu_warm <- TC("Europe", "median_20_or_more", ALLH)
  us_cold <- TC("United States", "median_below_10", ALLH); us_warm <- TC("United States", "median_20_or_more", ALLH)
  eu_all <- as.numeric(regmatches(TC("Europe", "change_below_10_to_20_or_more", ALLH), gregexpr("-?[0-9.]+", TC("Europe", "change_below_10_to_20_or_more", ALLH)))[[1]])[1:3]
  eu_homes <- TC("Europe", "homes_both", ALLH)
}

# newest analyses: calibration groups (script 109), season against temperature (105), health-effect simulation (106, 107)
has_new <- has_paper && all(c("paper_calibration_groups", "paper_season_temperature", "paper_health_modification", "paper_health_sensitivity") %in% names(D))
# PurpleAir repeat of the temperature analysis (files written by R/121_export_app_purpleair.R)
has_pa <- has_paper && all(c("paper_pa_temperature", "paper_pa_within_month", "paper_pa_simulation") %in% names(D))
has_pa_design <- FALSE; has_pa_gen <- FALSE
if (has_pa) {
  pat <- D$paper_pa_temperature; pawm <- D$paper_pa_within_month
  num3 <- function(x) as.numeric(regmatches(x, gregexpr("-?[0-9.]+", x))[[1]])[1:3]
  PAT <- function(g, e, col) pat[[col]][pat$homes_group == g & pat$estimator == e][1]
  PAC <- function(g, e) num3(PAT(g, e, "change_below_10_to_20_or_more"))
  pa_pts <- function(x, sign = FALSE) { v <- round(100 * x); if (v == 0) v <- 0; paste0(if (v < 0) "−" else if (sign) "+" else "", abs(v)) }
  pa_all <- PAC("all homes", "EPA-corrected, common sample")
  pa_sim <- D$paper_pa_simulation; pa_sim <- pa_sim[pa_sim$indoor_sensor == "all sensors" & pa_sim$estimator %in% c("EPA-corrected", "raw", "censored (Tobit)"), ]
  WM <- function(col) num3(pawm[[col]][pawm$homes_group == "all homes" & pawm$measure == "EPA-corrected PM2.5" & pawm$months == "all months"][1])
  pa_wm_home <- WM("per_home_change_in_slope_per_10C"); pa_wm_pool <- WM("pooled_change_in_slope_per_10C")
  PA_ORIG <- "outdoor sensor original Plantower at every snapshot"; PA_UPD <- "outdoor sensor with a PMS-U channel"
  has_pa_design <- all(c(PA_ORIG, PA_UPD) %in% pat$homes_group)
  if (has_pa_design) { pa_orig <- PAC(PA_ORIG, "EPA-corrected, all homes"); pa_upd <- PAC(PA_UPD, "EPA-corrected, all homes") }
  has_pa_gen <- "paper_pa_generation" %in% names(D)
  if (has_pa_gen) {
    pag <- D$paper_pa_generation
    PAG <- function(g, col) pag[[col]][pag$table == "by generation" & pag$subset == "all sensors" & pag$gen == g][1]
    mix <- pag[pag$table == "mix by floor group" & pag$subset == "all classified sensors" & pag$floor_group == "often under 1", ]
    pa_upd_often <- round(mix$sensors * mix$pct_pms_u / 100); pa_orig_often <- mix$sensors - pa_upd_often
  }
}
if (has_new) {
  pcg <- D$paper_calibration_groups; pst <- D$paper_season_temperature; phm <- D$paper_health_modification; phs <- D$paper_health_sensitivity
  ci3 <- function(x) t(vapply(regmatches(x, gregexpr("-?[0-9.]+", x)), function(z) as.numeric(z)[1:3], numeric(3)))   # estimate and interval of "2.75 (2.25 to 3.58)"
  hlab <- function(m) unname(c("1." = "Outdoor PM2.5 alone", "2." = "Building model", "3." = "Regional value by season",
                               "4." = "Regional value by temperature", "5." = "Regional constant")[substr(m, 1, 2)])
  HM <- function(a, m) phm$apparent_ratio_warm_to_cold[phm$area == a & startsWith(phm$assigned_exposure, m)]
  hr1 <- function(a, m) fmt(ci3(HM(a, m))[1, 1], 2)
  hci <- function(a, m) { v <- ci3(HM(a, m)); paste0(fmt(v[1, 2], 2), "–", fmt(v[1, 3], 2)) }
  phs$ratio <- ci3(phs$apparent_ratio_warm_to_cold)[, 1]
  HS <- function(a, m, share = 1) phs$ratio[phs$area == a & startsWith(phs$assigned_exposure, m) & abs(phs$share_of_time_at_home - share) < 0.001]
  cg_raw <- pcg[pcg$version == "raw mass", ]; cg_ci <- ci3(cg_raw$change_below_10_to_20_or_more)
  cg_eu <- cg_ci[cg_raw$area == "Europe", 1]
  cg_us <- which(cg_raw$area == "United States" & cg_raw$indoor_sensor == "less affected" & cg_raw$outdoor_reference_built_from == "less affected")[1]
}

# ---- UI -----------------------------------------------------------------------------------------
ui <- page_navbar(
  title = "How much outdoor air pollution gets indoors?",
  window_title = "How much outdoor air pollution gets indoors?",
  theme = bs_theme(version = 5, bootswatch = "flatly", primary = pal[["blue"]], base_font = font_collection("system-ui", "-apple-system", "Segoe UI", "Roboto", "Helvetica Neue", "Arial", "sans-serif")),
  fillable = FALSE,
  header = tags$head(tags$style(HTML(css))),

  nav_panel("Overview",
    heading("How well do homes protect us from outdoor air pollution?"),
    p(class = "lead", "Separating real changes in how much outdoor pollution enters homes from sensor measurement error, using residential air monitors across Europe and North America."),
    if (has_paper) layout_columns(fill = FALSE,
      value_box("AirGradient monitors in the network", fmt(n_mon, 0), paste0(fmt(n_in, 0), " indoors, in ", n_ctry, " countries"), theme = "primary"),
      value_box("Outdoor particles remaining indoors, European homes", paste0(share(eu_cold), " → ", share(eu_warm)),
                "estimated share on cold days (below 10 °C) and on warm days (20 °C or more)", theme = "secondary"),
      value_box("Lower prediction error on warm European days", paste0(red("Europe", "20 or more"), "%"),
                "using regional estimates that vary with temperature or season in place of a building model", theme = "secondary"),
      value_box("Sensor readings near zero", pct(FR("3-5", "pct_raw_under_1")),
                "of hours read under 1 µg/m³ while regulatory monitors measured 3–5 µg/m³", theme = "secondary"))
    else layout_columns(fill = FALSE,
      value_box("AirGradient monitors in the network", fmt(n_mon, 0), paste0(fmt(n_in, 0), " indoors, in ", n_ctry, " countries"), theme = "primary")),
    card(card_header("How much outdoor air pollution gets indoors?"),
      p("People spend most of their time indoors, yet exposure to air pollution is usually estimated from outdoor measurements.",
        "How much outdoor pollution reaches us at home depends on the building, the weather and how the home is ventilated."),
      p("We analysed measurements from thousands of consumer air monitors to understand how well homes protect their occupants from",
        "outdoor pollution, how this protection changes during hot weather and wildfire smoke, and how accurately consumer sensors and",
        "building models capture these differences.")),
    card(class = "takeaways", card_header("What we found"),
      if (has_paper) tagList(
      p(tags$b("More outdoor pollution reaches indoor air on warmer days in Europe. "),
        "In the European homes we studied, the estimated share of outdoor fine particles that remained airborne indoors increased from about ",
        share(eu_cold), " on cold days to ", share(eu_warm), " on warm days. In U.S. AirGradient homes the relationship was much weaker and sensor limitations alone could account for it. A second network, PurpleAir, showed a modest increase in U.S. homes."),
      p(tags$b("Building models miss important differences between homes. "),
        "A conventional model used in studies of air pollution exposure predicted that less outdoor pollution would enter homes in warmer weather.",
        "Our European observations showed the opposite. The model also underestimated how quickly outdoor air replaces indoor air and poorly",
        "distinguished between homes."),
      p(tags$b("Consumer monitors can make indoor air appear cleaner than it is. "),
        "Some sensors frequently reported concentrations close to zero when nearby regulatory instruments still detected pollution.",
        "These limitations can substantially affect estimates of how well homes protect their occupants, so we are more confident in the",
        "direction of the differences we report than in their exact size.")),
      if (has_new) p(tags$b("Exposure estimates can make pollution appear more harmful in warm weather. "),
        "Because more outdoor pollution reached indoor air on warm days in Europe, a study relating health to outdoor PM2.5 alone would be expected to find an association ",
        hr1("Europe", "1."), " times stronger on warm days than on cold days, even if a given indoor exposure were equally harmful on every day. Adjusting exposure by season removed most of this difference."),
      p(tags$b("Smoke and heat can place competing demands on households. "),
        "Opening windows when outdoor air is cooler can lower indoor temperatures while letting outdoor pollution inside. Our measurements show",
        "substantial differences between regions in how indoor temperatures and particle concentrations change during these events.",
        "We did not observe windows or air conditioners directly. These analyses are secondary, and the European smoke results are exploratory."),
      p(tags$b("Who is represented? "),
        "People who buy consumer air monitors and share their data tend to live in more affluent neighbourhoods. Our findings describe the",
        "monitored homes and may differ from those of the wider population.")),
    card(card_header("What does “share of outdoor particle pollution remaining indoors” mean?"),
      p("Throughout this site, infiltration is the share of outdoor fine particles (PM2.5) that remains airborne indoors. If outdoor PM2.5 is 20 µg/m³:"),
      tags$table(class = "table table-sm", style = "max-width: 34rem;",
        tags$thead(tags$tr(tags$th("Home conditions"), tags$th("Infiltration"), tags$th("Indoor PM2.5 that came from outdoors"))),
        tags$tbody(tags$tr(tags$td("Lower infiltration"), tags$td("20%"), tags$td("4 µg/m³")),
                   tags$tr(tags$td("Moderate infiltration"), tags$td("40%"), tags$td("8 µg/m³")),
                   tags$tr(tags$td("Higher infiltration"), tags$td("60%"), tags$td("12 µg/m³")))),
      layout_columns(col_widths = c(4, 4, 4), fill = FALSE,
        sliderInput("ex_out", "Outdoor PM2.5 (µg/m³)", min = 0, max = 150, value = 20, step = 5),
        sliderInput("ex_inf", "Infiltration (%)", min = 0, max = 100, value = 40, step = 5),
        div(class = "mt-3", uiOutput("ex_result"))),
      note("Indoor sources such as cooking add to this amount. They are not included here.")),
    card(card_header("How to use this site"),
      p("Each page starts with the question it answers and a short list of key takeaways. Below that, a",
        "“How we did this” section explains the data and methods, with the equations, for readers who want the detail.",
        "The charts and tables follow, each with a sentence on what it shows. Technical terms are explained on the Methods and glossary page."),
      tags$ul(
        tags$li(tags$b("Data and sensor accuracy: "), "who owns the monitors, how well they measure particles and gases compared with regulatory and research instruments, and what happens when sensors read near zero."),
        tags$li(tags$b("How homes respond: "), "how ventilation and the entry of outdoor particles change with the seasons, with outdoor temperature, during wildfire smoke and when smoke and heat coincide."),
        tags$li(tags$b("Exposure assessment: "), "how well a building model performs, how studies can better estimate indoor exposure, and how these homes compare with other studies."))),
    card(card_header("Privacy"),
      p("Only aggregated results are shown. The site contains no raw measurements and no monitor locations, IDs or names.",
        "Groups of homes or sensors with fewer than five members are not shown in the results, and countries with fewer than ten monitors are pooled in the network table."))
  ),

  nav_menu("Data and sensor accuracy",
    nav_panel("Study population",
      heading("Where are the monitors, and whose homes do they represent?"),
      question("Where are the AirGradient monitors, and how do the people who own them compare with the wider population?"),
      takeaways(
        paste0("The study covers ", fmt(n_mon, 0), " monitors with coordinates in ", n_ctry, " countries, of which ", fmt(n_in, 0),
               " are indoors. The United States has the most, followed by Europe, other Asian countries and Canada."),
        "The results on particle infiltration use 1,671 of these homes, 1,280 in North America and 391 in Europe. These are the indoor monitors with an outdoor reference nearby and at least one day of paired indoor and outdoor data.",
        "Owners are not a random sample. U.S. indoor monitors are over-represented in the mild, damp Pacific Northwest (the Marine climate zone) and under-represented in the hot, humid South.",
        "U.S. homes with monitors are in census tracts with a median household income of about $110,000, against $79,000 for all tracts in the same states, and are more often in cities.",
        "So the indoor results on later pages describe engaged, mostly urban and higher-income households, not everyone."),
      how(
        step("How we did this",
          p("AirGradient provided hourly data for every public location from 2019 to 1 October 2026. The description of the network on this page uses the whole record,",
            "and the infiltration analyses use records from January 2022 onward (paired data from October 2022 in North America and from May 2023 in Europe, to September 2026). We removed virtual",
            "“average” locations and seven locations that relay data from other networks (a Thai government station,",
            "five PurpleAir sensors and a weather station). Each monitor was assigned a country, and U.S. monitors a climate zone.",
            "We compared U.S. indoor monitors with all U.S. households using the 2020 Residential Energy Consumption Survey (RECS),",
            "and linked U.S. homes to census-tract income and housing data from the American Community Survey."))),
      layout_columns(col_widths = c(7, 5),
        card_plot("The 20 countries with the most monitors", "p_net", height = "560px"),
        card_table("All countries", "t_net")),
      layout_columns(col_widths = c(6, 6),
        card_table("Hardware models", "t_hw",
          note("O- models are outdoor units (Open Air) and I- models are indoor units (ONE).")),
        card(card_header("U.S. indoor monitors vs U.S. households, by climate zone"), plotOutput("p_clim", height = "380px"),
             reads("if owners were typical, the blue and orange dots would sit on top of each other. Monitors are",
                   "concentrated in the Marine zone and scarce in the Hot-Humid zone."),
             note("Households: 2020 Residential Energy Consumption Survey (RECS).")))
    ),

    nav_panel("PM₂.₅ sensor accuracy",
      heading("How closely do consumer monitors agree with regulatory instruments?"),
      question("How close are AirGradient PM2.5 readings to government reference monitors, does the standard correction",
               "work in every region, and do the sensors get worse as they age?"),
      takeaways(
        paste0("Even before correction, raw readings went up and down on the same days as the reference monitors. In the",
               " United States the raw readings explain ", round(100 * E("United States", "raw_r2")), "% of the day-to-day variation in the reference (R² ",
               fmt(E("United States", "raw_r2")), "), and in Thailand ", round(100 * E("Thailand", "raw_r2")), "%. In other words, the",
               " sensors correctly show which days are cleaner or more polluted, but the concentrations they report are too high or",
               " too low. A correction adjusts those levels."),
        paste0("Uncorrected sensors read too high in the United States (slope ", fmt(E("United States", "raw_slope")),
               "). The EPA correction brought the slope to ", fmt(E("United States", "epa_slope")), ", cut the typical error (RMSE) from ",
               fmt(E("United States", "raw_rmse"), 1), " to ", fmt(E("United States", "epa_rmse"), 1), " µg/m³, and raised the number of",
               " sensors meeting all EPA targets from ", E("United States", "meet_raw"), " to ", E("United States", "meet_epa"), " of ",
               E("United States", "sensors"), "."),
        paste0("The same correction worked about as well in Canada and Europe. In Thailand it read about ", th_bias, " µg/m³ too low at every concentration, so Southeast Asia needs its own correction. A correction fitted to each region’s data removed this bias."),
        "The smoke and heating-season pages use EPA-corrected values indoors and outdoors. The correction does not repair readings near zero, so the main infiltration results are shown with both uncorrected and corrected readings and with particle numbers (see When sensors read zero).",
        "We found no steady decline as sensors aged. A few sensors failed outright, and readings across the network dropped after January 2025, when more sensors of the group that reads low in clean air were in use."),
      how(
        step("Which reference monitors?",
          p("In the United States we paired outdoor AirGradient monitors with regulatory PM2.5 monitors within 1 km from the",
            "EPA Air Quality System (40 sensors). Elsewhere we found government monitors through OpenAQ, an open database of",
            "official air quality data, and paired them with AirGradient monitors within 2 km (229 sensors in Canada, Europe,",
            "Thailand, other parts of Asia and elsewhere). We compared 24-hour averages.",
            "This 24-hour comparison in the United States was run with an earlier selection of sensors. The hour-by-hour comparison on the page When sensors read zero",
            "uses 39 sensors beside 28 regulatory monitors, after sensors registered as outdoor that carry indoor hardware were excluded."),
          p("Four pairs outside the United States were left out because the reference record had clearly failed or was a copy",
            "of the AirGradient record itself.")),
        step("The correction",
          p("Plantower sensors, used in both AirGradient and PurpleAir monitors, count particles with a laser and convert",
            "the count to a mass. They tend to read high, especially in humid air, when particles absorb water and look bigger.",
            "The U.S. EPA developed a correction for PurpleAir sensors, and AirGradient applies the same equation. For most",
            "readings (raw PM2.5 below 30 µg/m³) it is"),
          eq("PM<sub>2.5, corrected</sub> = 0.524 × PM<sub>raw</sub> − 0.0862 × RH + 5.75"),
          p("where RH is the relative humidity (%) measured by the monitor. Between 50 and 210 µg/m³ the slope becomes 0.786,",
            "and above 260 µg/m³ (heavy smoke) the equation becomes"),
          eq("PM<sub>2.5, corrected</sub> = 0.69 × PM<sub>raw</sub> + 8.84 × 10<sup>−4</sup> × PM<sub>raw</sub><sup>2</sup> + 2.97"),
          p("with smooth blends between the ranges. We used the monitor’s raw humidity, as AirGradient does. The equation was",
            "written for the PurpleAir “CF=1” output, while AirGradient exports the “ATM” output. The two are",
            "the same below about 30 µg/m³. We tested an approximate CF=1 version and a version using AirGradient’s adjusted",
            "humidity, and the main version gave the smallest error in every region (table below).")),
        step("How agreement is measured",
          p("For each region we compared sensor and reference 24-hour means with four measures:"),
          tags$ul(
            tags$li(tags$b("R²"), " tells how well the sensor follows the ups and downs of the reference (1 = perfectly)."),
            tags$li(tags$b("Slope"), " of sensor against reference tells whether the sensor exaggerates (above 1) or understates (below 1) changes."),
            tags$li(tags$b("Bias"), " is the average difference, sensor minus reference."),
            tags$li(tags$b("RMSE"), " (root mean square error) is the typical size of the daily error.")),
          eq("bias = mean(<i>S</i><sub>d</sub> − <i>R</i><sub>d</sub>)&emsp;&emsp;RMSE = √ mean((<i>S</i><sub>d</sub> − <i>R</i><sub>d</sub>)<sup>2</sup>)"),
          p("where S and R are the sensor and reference means on day d. The EPA targets for PM2.5 sensors are R² ≥ 0.70,",
            "slope 0.65–1.35, intercept within ±5 µg/m³ and RMSE ≤ 7 µg/m³ (or normalised RMSE ≤ 30%). We also fitted a",
            "correction to each region’s own data,"),
          eq("<i>R</i> = <i>a</i> × PM<sub>raw</sub> + <i>b</i> × RH + <i>c</i>"),
          p("and tested it fairly by leaving out one sensor at a time, fitting on the rest and predicting the one left out.")),
        step("The ageing models",
          p("To see whether sensors drift as they age, we took each sensor’s monthly ratio of raw to reference PM2.5 and asked",
            "whether it changes with the sensor’s age. The main model (A) compares each sensor with itself over time:"),
          eq("log(raw<sub><i>i,m</i></sub> / ref<sub><i>i,m</i></sub>) = <i>α</i><sub><i>i</i></sub> + <i>β</i> × age<sub><i>i,m</i></sub>",
             " + season<sub><i>m</i></sub> + <i>δ</i> × log ref<sub><i>i,m</i></sub> + <i>θ</i> × RH<sub><i>i,m</i></sub> + <i>ε</i><sub><i>i,m</i></sub>"),
          p("for sensor i in month m. The term α", tags$sub("i"), " gives each sensor its own starting level, so β only captures",
            "change within each sensor. The change per year is 100 × (e", tags$sup("β"), " − 1)% when age is in years."),
          tags$ul(
            tags$li(tags$b("Model B"), " replaces each sensor’s own level with a separate level for each calendar month, so it compares older and newer sensors running at the same time."),
            tags$li(tags$b("Model C"), " repeats model A without the sensors that ever failed."),
            tags$li(tags$b("Model E"), " adds a one-time step in January 2025 to model A:")),
          eq("… + <i>β</i> × age<sub><i>i,m</i></sub> + <i>γ</i> × 1[<i>m</i> ≥ January 2025] + …"),
          p("Model E is hard to interpret. Most sensors in this comparison started in 2023 or 2024, so for them getting older",
            "and moving past January 2025 happen at almost the same time. The model cannot cleanly tell a gradual trend from a",
            "one-time jump, and it can fit the same data with a steep downward trend plus an upward jump (−16.6% per year and",
            "+33%) about as well as with a milder trend and no jump. That is why its “step” does not mean readings went up.",
            "A simpler check gives the clearer answer. For each of the 12 sensors with data on both sides, we compared its",
            "typical monthly raw/reference ratio before and after January 2025. Eleven of the 12 read lower afterwards, by a",
            "median of 15%.")),
        step("Why so many zero readings?",
          p("The Plantower sensor reports whole µg/m³. AirGradient reports that Plantower changed its factory calibration around 2022–2023, after which some",
            "sensor batches read too low below about 5–10 µg/m³. In a clean room such a sensor reports exactly zero for hours at a",
            "time. AirGradient publishes corrections for individual production batches, but the batch of a device is not recorded in the data,",
            "so these corrections could not be applied. We kept the zero hours. We grouped sensors by how strongly low readings affect them and checked the main results",
            "with estimates that do not depend on near-zero readings, as described on the page When sensors read zero."))),
      layout_columns(col_widths = c(7, 5),
        card_plot("Agreement with reference monitors (24-hour means)", "p_eval", height = "440px",
          reads("R² shows that raw and corrected readings both track the reference closely, except in the small",
                "“Other” group. The correction mainly fixes the level: RMSE and bias move towards zero, except in Thailand,",
                "where the corrected values stay too low.")),
        card_plot("Sensors meeting all EPA performance targets", "p_meet", height = "440px",
          reads("very few sensors meet all targets before correction. The EPA correction fixes most of them in the",
                "United States, Canada and Europe, and a regional fit helps most in Thailand and Europe."))),
      card_table("Agreement by region", "t_eval",
        note("EPA = U.S. EPA extended PurpleAir correction applied to the Plantower ATM output with raw relative humidity.",
             "Fit = regional correction (reference = a·raw + b·RH + c) tested leaving each sensor out.",
             "EPA targets: R² ≥ 0.70, slope 0.65–1.35, intercept within ±5 µg/m³, RMSE ≤ 7 µg/m³ or NRMSE ≤ 30%.")),
      layout_columns(col_widths = c(6, 6),
        card(card_header("Bias by reference concentration"),
             selectInput("bias_region", NULL, choices = unique(D$pm_bias_by_concentration$region), selected = "Thailand"),
             plotOutput("p_bias", height = "360px"),
             reads("whether the corrected sensor reads too high or too low at different pollution levels. In Thailand all",
                   "versions read low across the whole range, so the problem is not limited to the most polluted days."),
             note("“Compensated RH” uses AirGradient’s adjusted humidity instead of raw humidity, and “CF=1 approx.”",
                  "converts the sensor output to an approximate CF=1 value, because true CF=1 data are not available for past years.")),
        card(card_header("Calibration versions"),
             selectInput("ver_region", NULL, choices = unique(D$pm_eval_versions$region), selected = "United States"),
             DTOutput("t_ver"),
             reads("the main version (EPA on ATM, raw RH) has the lowest RMSE among the EPA versions in every region."))),
      layout_columns(col_widths = c(7, 5),
        card_plot("Sensor ageing: change in raw/reference ratio per year", "p_age", height = "320px",
          reads("models A and C, which follow each sensor over time, show no significant trend (their intervals cross zero).",
                "Model E is not a reliable guide to the January 2025 shift, as explained under “The ageing models” above.")),
        card_plot("Share of hours with raw PM2.5 exactly zero", "p_zero", height = "320px",
          reads("zero readings became much more common from 2024, especially indoors, where air is often clean.",
                "This matches more sensors of the low-reading group entering the network.")))
    ),

    nav_panel("When sensors read zero",
      heading("When sensors read zero"),
      question("Does a reading of zero mean the air is free of pollution?"),
      p("Consumer air monitors sometimes report little or no particle pollution even when small amounts are present. This matters indoors,",
        "where particle concentrations are often low. If a monitor misses these particles, a home may appear to provide more protection from",
        "outdoor pollution than it actually does."),
      p("We compared consumer sensors with regulatory instruments to determine how often this happens, and we tested how it affects estimates",
        "of the share of outdoor particle pollution that remains airborne indoors."),
      if (!has_paper) paper_missing else tagList(
      takeaways(
        paste0("Uncorrected indoor readings were under 1 µg/m³ on ", pct(FH("North America", "cold", "pct_nights_indoor_under_1")),
               " of North American nights in the cold season and on ", pct(FH("Europe", "cold", "pct_nights_indoor_under_1")),
               " of European nights. Many of these nights had polluted outdoor air. When outdoor PM2.5 was 10 µg/m³ or more, the shares were ",
               pct(FH("North America", "cold", "pct_nights_under_1_when_outdoor_10_or_more")), " and ",
               pct(FH("Europe", "cold", "pct_nights_under_1_when_outdoor_10_or_more")), "."),
        paste0("Comparisons with regulatory monitors show that some near-zero readings reflect limitations of the sensors. Outdoor AirGradient sensors beside U.S. regulatory monitors (",
               max(pfr$sensors), " sensors, ", fmt(sum(pfr$hours), 0), " hours of paired measurements) read under 1 µg/m³ in ",
               pct(FR("3-5", "pct_raw_under_1")), " of hours when the monitor measured 3–5 µg/m³ and in ",
               pct(FR("5-7.5", "pct_raw_under_1")), " of hours at 5–7.5 µg/m³. A clean indoor night cannot be ruled out for any single reading."),
        "The near-zero readings are consistent with a change in the factory calibration of the Plantower sensor around 2022–2023 that AirGradient has reported. The EPA correction adds a fixed amount to every reading, so corrected values hide the zeros.",
        paste0("A sensor that cannot register low concentrations makes infiltration appear lower than it is. Depending on how near-zero readings were handled, the estimated share of outdoor particles remaining indoors on North American cold-season nights ranged from ",
               share(tr_cold[1]), " to ", share(tr_cold[2]), "."),
        "We are therefore more confident in the direction of differences between seasons, temperatures and regions than in the level of infiltration in any one home."),
      how(
        step("Comparison with regulatory monitors",
          p("Outdoor AirGradient sensors within 1 km of a U.S. regulatory PM2.5 monitor were compared hour by hour with that monitor.",
            "For each band of the regulatory concentration we report the share of hours in which the uncorrected sensor read exactly 0 or under 1 µg/m³.",
            "Sensors registered as outdoor that carry indoor hardware were excluded.")),
        step("Sensor groups",
          p("The data do not record which factory calibration a sensor carries. We therefore grouped sensors by the number of particles larger than 0.3 µm that they",
            "report for each µg/m³ of PM2.5, taken over hours with uncorrected PM2.5 of 10–30 µg/m³. Sensors below 70 particles per µg/m³ read too low in clean air and are called more affected.",
            "Sensors at 70 or more are called less affected, because they also show some near-zero readings. Of 4,314 sensors that could be grouped, 1,563 were less affected and 2,751 more affected."),
          p("Two checks indicate that the groups reflect the instruments. A sensor’s group did not change over time: none of 449 indoor sensors and fewer than 3% of 2,022 outdoor sensors had a calendar quarter in the other group.",
            "Among 425 pairs of outdoor sensors within 1 km of each other, sensors of the same group agreed within a median factor of 1.06, whereas sensors of different groups differed by a median factor of 2.65.",
            "These differences are consistent with the reported calibration change, but production batches are not recorded, so the cause cannot be confirmed.")),
        step("Ways of handling near-zero readings",
          p("Night-time infiltration is the slope of indoor on outdoor PM2.5 within a home and season. We recalculated it with uncorrected readings on all nights,",
            "on nights with higher outdoor concentrations, in homes that rarely read near zero, and with a censored (Tobit) regression that treats",
            "readings under 1 µg/m³ as unobserved low values. The censored regression assumes that every reading under 1 is a sensor limitation, so it is a",
            "sensitivity analysis and not a reference value."))),
      layout_columns(col_widths = c(6, 6),
        card_plot("How often do sensors miss low pollution concentrations?", "p_floor_ref", height = "380px",
          reads("when the regulatory monitor measured only a few µg/m³, the sensors often reported almost nothing. Above about 7.5 µg/m³ this nearly disappears.")),
        card_plot("Do different generations of sensors perform differently?", "p_floor_resp", height = "380px",
          reads("the more affected sensors reported close to zero until the regulatory monitor reached about 4 µg/m³. The less affected sensors followed the monitor more closely."))),
      card_table("Where are near-zero readings most common?", "t_floor_homes",
        note("Uncorrected indoor night-time readings. Cold season is November to March and warm season is May to September. Homes are counted in each season in which they have data.")),
      card_plot("How does accounting for low readings change our estimates?", "p_floor_treat", height = "430px",
        reads("the level of infiltration depends strongly on how near-zero readings are handled, most of all in North America. The warm season is higher than the cold season under every approach.")),
      card_table("Night-time infiltration under each approach", "t_floor_treat",
        note("Medians across homes, as the share of outdoor PM2.5 remaining indoors. The change is the mean difference within homes between the warm and cold seasons, with a 95% confidence interval.")),
      card(card_header("Could sensor errors explain the temperature relationship?"),
        p("Not in Europe. A simulation that held infiltration constant shows what the sensors alone could produce, and the result is on the Temperature and particle entry page.")))
    ),

    nav_panel("CO₂ accuracy",
      heading("How reliably do monitors measure carbon dioxide?"),
      question("How accurate are the AirGradient carbon dioxide (CO2) readings, and what does that mean for using them to",
               "study ventilation in homes?"),
      takeaways(
        paste0("Outdoors, AirGradient monitors read a median ", fmt(bc$absmed_before, 0), " ppm lower than the nearby research-grade",
               " BEACO2N nodes in California, but their hourly readings rose and fell together. The correlation (r) between",
               " hourly AirGradient and BEACO2N readings ranged from 0.48 to 0.94 across the 16 monitors (median 0.80)."),
        "The likely reason is the sensor’s automatic baseline correction (ABC). It assumes the sensor sees fresh outdoor air at about 400 ppm every few days, but outdoor air is now about 425 ppm, so readings come out roughly 10–15 ppm low.",
        paste0("A single network-wide correction removes the average offset, but individual monitors still differ by a typical ",
               fmt(bc$absmed_network, 0), " ppm. A correction for each monitor brings the difference down to about ",
               fmt(bc$absmed_sensor, 0), " ppm."),
        "The effect can be larger indoors. Even in a home where CO2 never falls to outdoor levels, the sensor resets its lowest reading to about 400 ppm. We therefore treat indoor CO2 readings as lower bounds and focus on changes in concentration, especially how quickly CO2 falls. These measures are unaffected by a constant baseline offset."),
      how(
        step("The sensor and its baseline correction",
          p("AirGradient monitors use a Senseair S8 sensor, which measures CO2 by how much infrared light it absorbs. Over",
            "time such sensors drift. To correct this, ABC looks at the lowest reading over the past 8 days and treats it as",
            "400 ppm. This works if the sensor regularly sees outdoor air and outdoor air really is 400 ppm. ABC is on by",
            "default. Owners can turn it off, but that setting is not included in the exported data.")),
        step("The comparison with BEACO2N",
          p("BEACO2N (the Berkeley Environmental Air-quality and CO2 Network) is a research network of carefully calibrated",
            "CO2 nodes in the San Francisco Bay Area and Los Angeles. We compared the 16 outdoor AirGradient monitors within",
            "2 km of a BEACO2N node and with enough overlapping data. We used afternoon and daily-minimum values, when air",
            "is well mixed and nearby sources matter least. Differences below are BEACO2N minus AirGradient, so a positive",
            "value means AirGradient reads low.")),
        step("The network-wide correction",
          p("For each month we compared the network’s outdoor baseline with the global background measured by NOAA over the",
            "oceans:"),
          eq("offset<sub><i>m</i></sub> = NOAA background<sub><i>m</i></sub> − 5th percentile of outdoor daily minima<sub><i>m</i></sub>"),
          eq("CO<sub>2, corrected</sub> = CO<sub>2, raw</sub> + offset<sub><i>m</i></sub>"),
          p(paste0("The offset grew from about +", off_at("2024-07"), " ppm in July 2024 to +", off_at("2026-07"), " ppm in July 2026,"), "as background CO2 kept rising",
            "while the sensors stayed pinned near 400 ppm."))),
      layout_columns(col_widths = c(6, 6),
        card_plot("Network offset against the global background", "p_co2", height = "360px",
          reads("how many ppm must be added to the network’s outdoor readings each month to match the global background.",
                "It grows over time because background CO2 rises by about 2–3 ppm a year while ABC keeps the sensors near 400 ppm.")),
        card(card_header("AirGradient vs BEACO2N research nodes (California)"), uiOutput("co2_text")))
    ),

    nav_panel("Gas sensor performance",
      heading("What can these sensors tell us about gaseous pollutants?"),
      question("AirGradient monitors report a “NOx index” and a “VOC index”. Can the NOx index detect rises in nitrogen",
               "dioxide (NO2), a traffic and combustion pollutant, outdoors, or gas cooking indoors? And does the VOC index",
               "respond to wildfire smoke, which carries volatile organic compounds?"),
      takeaways(
        "The NOx index is not a concentration. It is a relative signal that says whether oxidising gases are higher than the sensor’s own recent normal.",
        paste0("We compared it with official NO2 monitors within 2 km: ", nx$sensors[nx$region == "United States"],
               " AirGradient monitors in the United States and 191 elsewhere, mostly in Europe and Canada."),
        paste0("Outdoors the index did not detect NO2 rises. It did slightly worse than chance (median AUC ",
               fmt(nx$auc_sensor_median[nx$region == "United States"]), " in the United States and ",
               fmt(nx$auc_sensor_median[nx$region == "Europe"]), " in Europe, where 0.5 means chance)."),
        "The daily cycles show why. The index peaks around 4 am, while NO2 rises most with the morning commute at 6–8 am.",
        "Indoors the index rose about as often when people came home (a CO2 rise without any particle peak) as at cooking-time particle peaks, so it cannot identify gas cooking on its own.",
        paste0("The VOC index barely responded to wildfire smoke indoors. On surface-smoke days its daily maximum rose by only ",
               fmt(min(vsurf$rise_daily_max), 0), "–", fmt(max(vsurf$rise_daily_max), 0), " index points in North America and Europe, and about",
               " half of homes showed any rise, which is what chance would give. Like the NOx index, it keeps resetting to its own recent average.")),
      how(
        step("What is the NOx index?",
          p("The index comes from a Sensirion SGP41 metal-oxide gas sensor. The sensor responds to oxidising gases, mainly",
            "NO2 and ozone. An algorithm on the chip learns the sensor’s normal signal over roughly the past 12 hours and",
            "reports how far the current signal is above that normal. The index sits at 1 when conditions are normal and rises",
            "(up to 500) when oxidising gases increase faster than the algorithm can adapt. Because the baseline keeps",
            "adapting, a slow rise or a constantly polluted location can stay near 1. It is a different measure from the VOC",
            "index, which centres on 100.")),
        step("Which NO2 monitors?",
          p("Hourly NO2 came from the EPA Air Quality System in the United States and from government monitors via OpenAQ",
            "elsewhere, for outdoor AirGradient monitors within 2 km. Concentrations in µg/m³ were converted to parts per",
            "billion (ppb) by dividing by 1.88.")),
        step("How detection was tested",
          p("Because the index reacts to changes, we tested it against changes in NO2. For each hour t we computed the NO2 rise",
            "above the previous day:"),
          eq("rise<sub><i>t</i></sub> = NO<sub>2,<i>t</i></sub> − median(NO<sub>2</sub> over hours <i>t</i>−24 to <i>t</i>−1)"),
          p("An hour with a rise of at least 10 ppb is an “event”, and an hour with a rise below 2 ppb is “quiet”. Then"),
          eq("hit rate = share of event hours with NOx index ≥ 3&emsp;&emsp;false-alarm rate = share of quiet hours with NOx index ≥ 3"),
          p("The AUC (area under the ROC curve) summarises all thresholds at once. It is the chance that the index is higher in",
            "a randomly chosen event hour than in a randomly chosen quiet hour. An AUC of 1 is a perfect detector, 0.5 is",
            "no better than flipping a coin, and below 0.5 means the index tends to be higher when NO2 is not rising.")),
        step("The indoor check",
          p("Gas stoves release NO2, so an index rise at a cooking-time particle peak might signal gas cooking. To test this",
            "we also counted index rises at events with no particle peak: CO2 rising by 200 ppm or more (people arriving),",
            "humidity rising (showers), temperature rising (heating) and quiet hours. A gas-cooking signal should appear at",
            "particle peaks much more often than at these other events.")),
        step("The VOC index on smoke days",
          p("The VOC index comes from the same SGP41 sensor. It sits at 100 when conditions match the sensor’s own average",
            "over roughly the past day and rises when volatile organic compounds increase faster than that. Because a daily",
            "average stays close to 100 by design, we used each day’s maximum and the hours at or above 200, and compared",
            "each home’s smoke days with its smoke-free days in the same calendar month:"),
          eq("rise in daily maximum = max VOC index on a smoke day − median daily maximum on smoke-free days in that month"),
          p("We also followed homes from 2 days before to 4 days after the first day of a smoke episode, to see whether the",
            "index responds when smoke first arrives and then adapts."))),
      layout_columns(col_widths = c(5, 7),
        card_plot("NOx index as a detector of outdoor NO2 rises", "p_nox", height = "360px",
          reads("every region with enough sensors sits at or below the dashed line at 0.5, so the index did no better",
                paste0("than chance. Other Asia (", nx$sensors[nx$region == "Other Asia"], " sensors) is the only group above 0.5, and only slightly.")),
          note("Area under the ROC curve for detecting hourly NO2 rises of ≥ 10 ppb, median across sensors.")),
        card(card_header("Daily cycle: NOx index vs NO2"),
             selectInput("nox_region", NULL, choices = unique(D$nox_diurnal$region), selected = "United States"),
             plotOutput("p_noxd", height = "380px"),
             reads("the index peaks in the early morning, hours before NO2 rises with the morning traffic. The index is",
                   "following something else, perhaps temperature or the adjustment of its own baseline."))),
      card_table("Indoor homes: how often the NOx index rises, by type of event", "t_noxin",
        reads(paste0("the index rose at ", nie_p("PM peaks"), " of particle peaks but also at ", nie_p("people arriving"), " of CO2 rises without any particle peak, against"),
              paste(nie_p("quiet"), "of quiet hours. So indoor rises mostly mark activity and occupancy, not specifically gas cooking."))),
      layout_columns(col_widths = c(5, 7),
        card_plot("VOC index through the first days of a smoke episode", "p_voc", height = "360px",
          reads(paste0("indoor PM2.5 jumps on the first smoke day, but the VOC index barely moves (", fmt(VE("North America", 0), 1),
                       " points in North America) and then falls below normal as its baseline adapts."))),
        card_table("VOC index on smoke days compared with the same home’s smoke-free days", "t_voc",
          note("Index 100 = the sensor’s own recent average. Medians per home, then across homes.")))
    )
  ),

  nav_menu("How homes respond",
    nav_panel("Seasonal ventilation",
      heading("How do ventilation and indoor air quality change across seasons?"),
      question("What do the monitors show about how well homes are ventilated in winter, how much outdoor particle pollution",
               "gets in across the seasons, how hot homes get during heatwaves, and whether this differs between regions?"),
      takeaways(
        paste0("On cold nights the median European home reached ", fmt(H("Europe", "cold_co2_night"), 0),
               " ppm of CO2, compared with ", fmt(H("North America", "cold_co2_night"), 0), " ppm in North America (about 20% higher).",
               " In ", pct(H("Europe", "pct_over1000")), " of European homes the typical cold night was above 1,000 ppm, compared with ", pct(H("North America", "pct_over1000")), " in North America."),
        paste0("The air change rate is how many times per hour the air inside a home is replaced by outdoor air. A rate of 0.3",
               " per hour means about 30% of the indoor air is replaced each hour. Estimated from how fast CO2 fell after it",
               " peaked, air change rates were similar in the two regions (", fmt(H("Europe", "aer")), " per hour in Europe and ",
               fmt(H("North America", "aer")), " in North America), so the higher European CO2 does not come from slower air",
               " exchange. More people per room or longer closed periods at night could explain it."),
        paste0("In summer the pattern reverses. On warm nights European homes let in ", round(100 * H("Europe", "finf_warm")),
               "% of outdoor particle pollution, compared with ", round(100 * H("North America", "finf_warm")), "% in North America. These levels come from corrected",
               " readings and are lowered by near-zero sensor readings (see When sensors read zero), so the direction of the difference",
               " is more reliable than its size. With uncorrected readings and the rules of the manuscript the values were 47% and 14%, and Europe was higher under every way of handling near-zero readings.",
               " Differences in window use and cooling are a plausible explanation that we did not observe directly."),
        "Outdoors, European cities show an evening rise in PM2.5 on cold days that matches wood burning for heat. So opening windows to ventilate in winter may also let in smoke from neighbours’ stoves.",
        paste0("During heatwaves the indoor daily mean rose ", fmt(OH("Europe", "indoor_mean_rise"), 1), " °C in European homes but only ",
               fmt(OH("North America", "indoor_mean_rise"), 1), " °C in North American homes. On most heatwave nights ",
               round(OH("Europe", "pct_homes_night_over26")), "% of European homes stayed above 26 °C, the bedroom limit used in English",
               " overheating guidance, compared with ", round(OH("North America", "pct_homes_night_over26")), "% in North America."),
        "Indoor CO2 levels are lower bounds because of the sensors’ baseline correction (see the CO2 page)."),
      how(
        step("Cold and warm days",
          p("A day is cold when the outdoor daily mean is below 10 °C and warm when it is 20 °C or above. Outdoor",
            "temperature came from the nearest outdoor AirGradient. We used homes with at least 14 cold days of data.")),
        step("Night-time CO2",
          p("People breathe out CO2, so in a closed room it builds up until ventilation removes it as fast as it is added.",
            "Between midnight and 6 am people are usually at home and asleep, so night-time CO2 is a simple indicator of",
            "how well a bedroom or home is ventilated. 1,000 ppm is a common guideline level.")),
        step("Air changes per hour from falling CO2",
          p("When people leave a room or open a window, CO2 falls towards a lower level. If air is exchanged at a rate",
            tags$i("a"), " (air changes per hour), CO2 falls exponentially:"),
          eq("<i>C</i>(<i>t</i>) = <i>C</i><sub>b</sub> + (<i>C</i><sub>0</sub> − <i>C</i><sub>b</sub>) × e<sup>−<i>a t</i></sup>"),
          p("where C", tags$sub("0"), " is the starting level, C", tags$sub("b"), " the level the room is heading towards and",
            "t the time in hours. We found runs of at least four hourly declines on cold days that started at least 200 ppm",
            "above outdoor air, fitted a, C", tags$sub("0"), " and C", tags$sub("b"), " to each run, kept good fits (R² ≥ 0.95)",
            "and took each home’s median over at least three runs. Because C", tags$sub("b"), " is fitted for each run, the",
            "rate does not depend on the sensor’s baseline offset or on people still breathing in the room. An air change",
            "rate of 0.3 per hour means that about 30% of the indoor air is replaced with outdoor air each hour.")),
        step("Particle infiltration",
          p("At night there is usually little cooking or other indoor activity, so indoor PM2.5 mostly comes from outdoors.",
            "For homes with at least 30 nights of indoor and outdoor data we fitted"),
          eq("indoor PM<sub>2.5</sub> (night) = <i>F</i><sub>inf</sub> × outdoor PM<sub>2.5</sub> (night) + <i>c</i>"),
          p("The slope F", tags$sub("inf"), " is the share of outdoor particle pollution that ends up indoors, from 0 (none get in) to 1",
            "(all of them). We computed it separately for cold and warm nights. Slopes above 1 are not physically possible",
            "and were set to missing."),
          p("The infiltration values on this page come from an earlier version of the analysis than the manuscript. The manuscript fits each season separately,",
            "requires at least 20 nights in a season and discards slopes outside −0.2 to 1.5. The levels therefore differ somewhat between this page and the pages",
            "When sensors read zero and Temperature and particle entry, which follow the manuscript. The direction of every regional and seasonal difference is the same.")),
        step("The outdoor heating signal",
          p("Wood stoves and fireplaces are mostly lit in the evening. For each outdoor monitor we computed the median",
            "evening (6–11 pm) minus afternoon (noon–4 pm) PM2.5, on cold and on warm days. A positive evening excess on cold",
            "days but not on warm days is a sign of residential heating.")),
        step("Comparing regions",
          p("Regional differences were tested with linear models across homes, for example log(night-time CO2) or",
            "F", tags$sub("inf"), " on region, with North America as the reference (table at the bottom).")),
        step("Heatwaves and indoor overheating",
          p("We used the indoor monitors’ temperature in the warm season (May–September, or November–March south of the",
            "equator). The main heatwave definition was at least 2 consecutive days with an outdoor daily mean above that",
            "home’s own 95th percentile of warm-season days, which adapts to the local climate. As a check we also used a",
            "fixed threshold of an outdoor daily mean of 27 °C or more. Each home’s heatwave days were compared with its other",
            "warm-season days:"),
          eq("indoor rise = mean indoor temperature on heatwave days − mean on other warm-season days"),
          eq("indoor / outdoor rise = indoor rise ÷ outdoor rise"),
          p("A ratio of 0 means the home stayed at the same temperature however hot it got outside, and 1 means it warmed as",
            "much as the outdoor air. We also counted homes whose night-time (midnight–6 am) indoor temperature stayed above",
            "26 °C on most heatwave nights, the bedroom limit in the CIBSE TM59 overheating guidance. Monitor placement is not",
            "known and outdoor monitors may read warm in sun, so absolute temperatures are approximate."))),
      layout_columns(col_widths = c(4, 4, 4),
        card_plot("Night-time CO2 on cold days", "p_co2n", height = "330px",
          reads("European homes run higher than North American ones. The dashed line marks 1,000 ppm.")),
        card_plot("Air changes per hour (winter CO2 decays)", "p_aer", height = "330px",
          reads("North America and Europe exchange air at very similar rates in winter.")),
        card_plot("Particle infiltration, cold vs warm nights", "p_finf", height = "330px",
          reads("in both North America and Europe more outdoor particle pollution gets in on warm nights, and far more in Europe.",
                "Other regions have too few homes with cold nights to compare."))),
      note("Each value is the median across at least five homes."),
      layout_columns(col_widths = c(5, 7),
        card_plot("Outdoor heating signature: evening minus afternoon PM2.5", "p_heatsig", height = "340px",
          reads("only Europe and parts of Asia and Oceania have a clear evening PM2.5 rise on cold days, the pattern",
                "expected from wood burning for heat. North America shows none.")),
        card_table("Countries with at least 10 indoor homes", "t_country")),
      card_table("Regional differences relative to North America (linear models across homes)", "t_hmod",
        note("For log night CO2, an estimate of 0.18 means about 20% higher (e^0.18 = 1.20). Other estimates are differences",
             "in the units shown (per hour, or share of outdoor particle pollution).")),
      layout_columns(col_widths = c(6, 6),
        card_plot("Indoor temperature by outdoor temperature, warm season", "p_hwbin", height = "380px",
          reads("North American homes level off near 24 °C indoors once it is warmer than about 24 °C outside, so they",
                "maintained relatively stable indoor temperatures. European homes keep warming as the outdoor temperature rises.")),
        card_plot("During heatwaves", "p_hwreg", height = "380px",
          reads("how much each home warmed indoors on heatwave days, and the share of homes that stayed above 26 °C on",
                "most heatwave nights. Both heatwave definitions give the same picture."))),
      card_table("Heatwave days compared with other warm-season days in the same home (medians across homes)", "t_heatwave",
        note("Temperatures in °C. Regions with at least 10 homes."))
    ),

    nav_panel("Temperature and particle entry",
      heading("Does more outdoor pollution get indoors on hot days?"),
      p(class = "lead", "The amount of outdoor pollution entering a home depends partly on how air moves between indoors and outdoors. On warm days, residents may open",
        "windows for cooling or use air conditioning. These choices can affect how much outdoor pollution reaches indoor air."),
      p("We compared the same homes across different outdoor temperatures and tested whether a conventional building model could reproduce the changes we observed."),
      if (!has_paper) paper_missing else tagList(
      takeaways(
        paste0("In European homes, the share of outdoor particle pollution remaining indoors was higher on warmer days. In the median home it was ", share(eu_cold),
               " on days below 10 °C and ", share(eu_warm), " on days at 20 °C or more. Within homes the mean increase was ", round(100 * eu_all[1]),
               " percentage points (95% CI ", round(100 * eu_all[2]), " to ", round(100 * eu_all[3]), ", ", eu_homes, " homes, corrected PM2.5)."),
        paste0("The increase appeared under all ", nrow(ptc_eu), " ways of estimating it (", round(100 * obs_eu[1]), " to ", round(100 * obs_eu[2]),
               " percentage points), including one based on particle numbers that near-zero mass readings do not affect."),
        paste0("In the United States the increase was small (", round(100 * obs_us[1]), " to ", round(100 * obs_us[2]),
               " percentage points from PM2.5 readings) and no larger than sensor limitations alone could produce."),
        "A conventional building model predicted a decrease with temperature in both regions.",
        "Open windows in warm weather are a plausible explanation, but these data do not show it directly. The practical point is that ways of keeping homes cool should take outdoor air quality into account."),
      how(
        step("Infiltration per home and temperature range",
          p("For each home we fitted the relationship between daily indoor and daily outdoor PM2.5 separately on days below 10 °C, at 10–20 °C and at 20 °C or more,"),
          eq("C<sub>in</sub> = F<sub>inf</sub> · C<sub>out</sub> + S"),
          p("where F", tags$sub("inf"), " is the share of outdoor particles remaining indoors (the infiltration factor) and S is the contribution of indoor sources.",
            "Each home is compared with itself, and every home has equal weight. The estimates differ in the readings used (corrected PM2.5, uncorrected PM2.5,",
            "or the number of particles larger than 0.3 µm) and in how near-zero readings are handled.")),
        step("Simulation with constant infiltration",
          p("We measured how each group of sensors responds beside regulatory monitors. We then passed each home's observed outdoor concentrations through that response",
            "with a fixed true infiltration of 10% to 70%. Any change in the estimate between temperature ranges then comes from the sensors and the outdoor concentrations alone.")),
        step("How closely indoor temperature follows outdoor temperature",
          p("For each home we fitted the slope of daily indoor on daily outdoor temperature across days at 20 °C or more. Homes with a slope below 0.2 kept a stable",
            "indoor temperature, homes at 0.2–0.4 partly followed outdoor temperature, and homes at 0.4 or more followed it."))),
      h4(class = "mt-4", "Does particle infiltration increase on warmer days?"),
      layout_columns(col_widths = c(5, 7),
        card(full_screen = TRUE, card_header("Share of outdoor particles remaining indoors, by outdoor temperature"),
          selectInput("temp_est", NULL, choices = setNames(unique(ptc$estimator), est_lab(unique(ptc$estimator))), selected = "EPA-corrected, all homes", width = "100%"),
          plotOutput("p_temp", height = "360px"),
          reads("European homes retained much more outdoor PM2.5 on warm days than on cold days. U.S. homes changed little. Choose another way of estimating it to see that the pattern holds.")),
        card_table("Change between days below 10 °C and days at 20 °C or more", "t_temp",
          note("Medians across homes and the mean change within homes with a 95% confidence interval, as shares of outdoor particles (0.33 means 33 percentage points)."))),
      h4(class = "mt-4", "Are the results different in Europe and the United States?"),
      p("Yes. The increase with temperature was larger in Europe than in the United States under every way of estimating it, by ",
        round(100 * min(est1(ptc_eu$europe_minus_us_change), na.rm = TRUE)), " to ", round(100 * max(est1(ptc_eu$europe_minus_us_change), na.rm = TRUE)),
        " percentage points. In Europe the increase also appeared among days of the same home and calendar month, so it is not only a difference between seasons."),
      card_table("Change per 10 °C among days of the same home and calendar month", "t_wm",
        note("Mean of the estimates for individual homes with a 95% confidence interval, after accounting for humidity.")),
      h4(class = "mt-4", "Could sensor errors explain these differences?"),
      card_plot("Change produced by the sensors alone, against the observed change", "p_sim", height = "430px",
        reads("blue bars show the range that the sensors alone produced when infiltration was held constant, and orange bands show the range of observed changes across the ways of estimating it (all estimators in Europe, estimates from PM2.5 readings in the United States).",
              paste0("In Europe the sensors alone changed the estimate by ", spts(min(sim_main$europe_min)), " to ", spts(max(sim_main$europe_max)),
                     " percentage points, so they cannot produce the European increase. In the United States they produced up to ", spts(max(sim_main$us_max)),
                     " points, as large as the increase observed there, and the estimate from particle numbers barely changed (", spts(us_count),
                     "). The U.S. increase may therefore be partly or wholly an effect of the sensors."))),
      if (has_new) tagList(
        h4(class = "mt-4", "Does the result depend on which sensors were paired?"),
        p("The sensors fall into two groups that differ in how strongly readings near zero affect them. We repeated the comparison for every combination of indoor sensor group and outdoor reference group.",
          paste0(" In Europe the increase in uncorrected PM2.5 was ", fmt(100 * min(cg_eu), 0), " to ", fmt(100 * max(cg_eu), 0), " percentage points in all ", length(cg_eu), " combinations."),
          if (!is.na(cg_us)) paste0(" In U.S. homes where both the indoor sensor and the outdoor reference were less affected, the increase was ", spts(cg_ci[cg_us, 1]),
                 " points (95% CI ", spts(cg_ci[cg_us, 2]), " to ", spts(cg_ci[cg_us, 3]), ", ", cg_raw$homes_both[cg_us], " homes)",
                 if (cg_ci[cg_us, 2] < 0) ", which cannot be distinguished from zero." else ".")),
        card_table("Change between cold and warm days, by indoor sensor group and outdoor reference group", "t_calgroups",
          note("Mean change within homes with a 95% confidence interval, as shares of outdoor particles. The outdoor reference was built from sensors of a single group. Combinations with fewer than five homes are not shown."))),
      if (has_pa) tagList(
      h4(class = "mt-4", "Does the U.S. result hold in a second network?"),
      p("We repeated the analysis in U.S. PurpleAir homes, a separate network with many more homes and older sensors.",
        paste0("In ", fmt(PAT("all homes", "EPA-corrected, common sample", "homes_both"), 0), " homes the share of outdoor particles that remained indoors was ",
               pa_pts(pa_all[1]), " percentage points higher (95% CI ", pa_pts(pa_all[2]), " to ", pa_pts(pa_all[3]), ") on days at 20 °C or more than on days below 10 °C."),
        paste0("The increase was ", pa_pts(PAC("all homes", "raw")[1]), " points with uncorrected readings and ", pa_pts(PAC("all homes", "censored (Tobit), per home")[1]),
               " points with a method that allows for readings near zero, and it was larger (", pa_pts(PAC("under the floor on fewer than 25% of days", "EPA-corrected, all homes")[1]),
               " points) in homes that rarely read below 1 µg/m³.")),
      p(paste0("When infiltration was held constant, PurpleAir sensors alone produced a change of ", pa_pts(min(pa_sim$simulated_change_min)), " to ", pa_pts(max(pa_sim$simulated_change_max), TRUE),
               " points across the three estimators, which is less than the observed increase."),
        paste0("Among days of the same home and calendar month the evidence was weaker: the average across homes was ", fmt(100 * pa_wm_home[1], 1),
               " points per 10 °C, but a pooled model gave ", fmt(100 * pa_wm_pool[1], 1), " points (95% CI ", fmt(100 * pa_wm_pool[2], 1), " to ", fmt(100 * pa_wm_pool[3], 1), ")."),
        "Taken together, the two networks suggest a real but modest increase in U.S. homes, roughly half the European size. We regard it as likely but not established."),
      if (has_pa_design) p("The result did not depend on the design of the outdoor sensor. Plantower changed its sensor around 2021, and counts of particles let us tell the two designs apart for outdoor PurpleAir monitors.",
        paste0("The increase was ", pa_pts(pa_orig[1]), " points (95% CI ", pa_pts(pa_orig[2]), " to ", pa_pts(pa_orig[3]), ") in ", fmt(PAT(PA_ORIG, "EPA-corrected, all homes", "homes_both"), 0),
               " homes whose outdoor monitor had the original design and ", pa_pts(pa_upd[1]), " points (", pa_pts(pa_upd[2]), " to ", pa_pts(pa_upd[3]), ") in ",
               fmt(PAT(PA_UPD, "EPA-corrected, all homes", "homes_both"), 0), " homes with the updated design.")),
      if (has_pa_gen) p(paste0("Outdoor sensors of the updated design read below 1 µg/m³ far more often: ", fmt(pa_upd_often, 0), " of ", fmt(PAG("PMS-U", "sensors"), 0),
               " did so in at least a fifth of hours when nearby original sensors read 3 to 10 µg/m³, against ", fmt(pa_orig_often, 0), " of ", fmt(PAG("original", "sensors"), 0), " original sensors."),
        "The homes that rarely read near zero, where the increase was largest, are therefore probably mostly of the original design."),
      note("PurpleAir indoor sensors could not yet be classified by design, and the PurpleAir archive has no continuous particle counts, so the estimate from particle numbers could not be repeated. Outdoor temperature came from the monitors' own sensors, less 4.4 °C.")),
      h4(class = "mt-4", "Does indoor temperature regulation matter?"),
      p(pct(RG("United States", "pct_held")), " of U.S. homes and ", pct(RG("Europe", "pct_held")), " of European homes maintained relatively stable indoor temperatures on warm days.",
        " In U.S. homes the increase in infiltration was larger where indoor temperature followed outdoor temperature (", spts(RC("United States", "follows outdoor (0.4 or more)")),
        " percentage points, against ", spts(RC("United States", "held (below 0.2)")), " in homes with stable temperatures). European homes showed an increase in every group.",
        " Temperature regulation therefore explains part of the regional difference, but we cannot say that air conditioning is the cause."),
      card_table("Change between cold and warm days, by how closely indoor temperature follows outdoor temperature", "t_regchange",
        note("Mean change within homes with a 95% confidence interval, as shares of outdoor particles.")),
      h4(class = "mt-4", "Can we improve estimates of indoor exposure?"),
      p("Yes, in Europe. Regional estimates that vary with temperature, taken from other homes, reduced the error of the building model by ", red("Europe", "20 or more"),
        "% on warm European days. A regional value by season did almost as well. The Building model performance and Estimating indoor exposure pages give the details."),
      note("The owners of these monitors chose to buy them, and no estimate here was verified against tracer-gas or filter measurements."))
    ),

    nav_panel("Wildfire smoke",
      heading("How much wildfire smoke reaches indoor air?"),
      question("When wildfire smoke reaches a neighbourhood, how much of it gets inside homes, and does this differ",
               "between parts of the world?"),
      takeaways(
        paste0("In North America, indoor PM2.5 rose by only ", rng(sbc_na$indoor_per_outdoor_rise, 0, 100), "% of the outdoor rise on smoke days."),
        paste0("For each home we first used its clear days to predict how much indoor PM2.5 to expect at a given outdoor level.",
               " On smoke days, European homes ended up with ", round(100 * (exp(eu_prot$estimate) - 1)),
               "% more indoor PM2.5 relative to that prediction than North American homes did, after also adjusting for outdoor",
               " PM2.5, temperature and month. This difference held under every correction we tried. European smoke days are few",
               " and harder to identify than North American ones, so we treat this result as exploratory."),
        paste0("The manuscript analyses episodes of high outdoor PM2.5 and reaches a different result for Europe. After allowing for placebo periods, indoor PM2.5 was about 10% below",
               " the expected level in North American homes and 30–35% below it in European homes (52 episodes). The response was associated with heavy outdoor pollution and not",
               " with wildfire smoke in particular. Its cause was not observed, so we do not attribute it to deliberate action by households."),
        paste0("The typical North American home was only modestly protected, with ", round(100 * (1 - na_prot)), "% less indoor PM2.5 than its clear days predicted. Homes varied widely."),
        paste0("North American homes also had more CO2 indoors on smoke days (about ", rng(sbc_na$co2_anom), " ppm more), which is consistent with less ventilation or more time at home. We did not observe either directly."),
        "In Southeast Asia, homes were already shut through the smoky dry season (January to April), so smoke days brought little further change."),
      how(
        step("Where the smoke data come from",
          p(tags$b("North America: "), "the NOAA Hazard Mapping System (HMS), in which analysts outline smoke plumes on",
            "satellite images every day. A home counts as under a plume if it falls inside an HMS smoke polygon."),
          p(tags$b("Elsewhere: "), "HMS covers only North America, so this page uses NASA FIRMS active-fire detections from the",
            "VIIRS satellite instrument, counting fire activity within 300 km of each home. The manuscript identifies European smoke days",
            "from satellite aerosol retrievals (MAIAC) for its smoke-day and episode analyses, and treats those results as exploratory."),
          p(tags$b("Confirming smoke at ground level: "), "plumes often stay high in the air, so a day only counted as a",
            "smoke day if outdoor PM2.5 also rose. The outdoor value came from an outdoor AirGradient within 100 m, or else",
            "the median of outdoor AirGradients within 25 km.")),
        step("Rises on smoke days",
          p("For each home and day we compared PM2.5 with the same home’s usual level on smoke-free days in the same",
            "calendar month:"),
          eq("rise<sub><i>d</i></sub> = PM<sub>2.5,<i>d</i></sub> − median(PM<sub>2.5</sub> on smoke-free days in the same month)"),
          p("We did this for outdoor and indoor PM2.5 and for indoor CO2, and grouped smoke days by the outdoor rise:",
            "+5 to 15, +15 to 35, and 35 µg/m³ or more.")),
        step("The protection ratio",
          p("The indoor/outdoor ratio falls automatically when outdoor PM2.5 rises, even if nothing changes in the home,",
            "because indoor sources (cooking, people) stay the same while the denominator grows. So we compared each home",
            "with itself instead. On clear days in the same months we fitted"),
          eq("indoor<sub><i>d</i></sub> = <i>a</i> + <i>b</i> × outdoor<sub><i>d</i></sub>"),
          p("and used it to predict the indoor level expected on each smoke day from that day’s outdoor level. Then"),
          eq("protection ratio = observed indoor PM<sub>2.5</sub> on smoke days / expected indoor PM<sub>2.5</sub>"),
          p("A ratio below 1 means the home had less smoke inside than its normal behaviour predicts. Closed windows or a running filter",
            "would produce this, but we did not observe either. A ratio of 1 means no change.")),
        step("Comparing regions",
          p("To compare regions fairly we modelled the log protection ratio on smoke days, adjusting for things that differ",
            "between regions:"),
          eq("log(protection) = region + log(outdoor PM<sub>2.5</sub>) + temperature + temperature<sup>2</sup> + month",
             " + day of the smoke episode + home’s clear-day level + <i>ε</i>"),
          p("The exponentiated region term is the ratio relative to North America. Confidence intervals come from",
            "resampling whole smoke episodes, so that homes hit by the same smoke are not treated as independent."))),
      layout_columns(col_widths = c(6, 6),
        card_plot("Indoor PM2.5 relative to each home’s clear-day level, vs North America", "p_prot",
          reads(paste0("European, Oceanian and other Asian homes had ", rng(100 * (exp(pr_raw$estimate) - 1)), "% more indoor PM2.5 on smoke days than North American"),
                "homes, relative to their own normal. Southeast Asia was no different. The three colours (calibration",
                "versions) agree, so the result does not depend on the correction."),
          note("Above 1 = less protection than North American homes. Bars are 95% confidence intervals.")),
        card(card_header("Indoor rise on smoke days, by smoke class"),
             selectInput("smoke_region", NULL, choices = unique(D$smoke_by_class$region), selected = "North America"),
             plotOutput("p_smoke", height = "340px"),
             reads("how much indoor PM2.5 rose compared with outdoor PM2.5 as smoke got heavier."),
             note("Medians per sensor, then across sensors, relative to the same sensor’s smoke-free days in that month."))),
      layout_columns(col_widths = c(6, 6),
        card_plot("Homes with an outdoor monitor next door: indoor/outdoor ratio", "p_io", height = "340px",
          reads(paste0("in North America the ratio fell from ", sio$io_clear[sio$region == "North America"], " to ",
                       sio$io_smoke[sio$region == "North America"], " on smoke days, while in Europe it barely changed. Part of",
                       " the North American drop is mechanical and depends on the calibration, which is why the protection",
                       " ratio above is the more reliable measure."))),
        card_plot("Southeast Asia through the year", "p_sea", height = "340px",
          reads("surface smoke is present on most days from January to April, and indoor/outdoor ratios are lowest then,",
                "consistent with homes being kept shut through the burning season."))),
      card_table("Smoke-day patterns: protection and CO2 change", "t_pat",
        reads(paste0("in North America ", pct(lowpm("North America")), " of homes had less indoor PM2.5 than expected on smoke days, compared with ", pct(lowpm("Europe")), " in Europe."),
              "Whether a home was protected was unrelated to how much its CO2 changed."),
        note("Lower PM: smoke-day indoor PM2.5 at most 0.8 of expected. CO2 up: at least +20 ppm."))
    ),

    nav_panel("Smoke and extreme heat",
      heading("What happens indoors when smoke and heatwaves coincide?"),
      question("What happens indoors when wildfire smoke and a heatwave arrive together? Closing windows keeps smoke out",
               "but traps heat, and opening them cools the home but lets smoke in. How do indoor particles and temperature change on these days?"),
      takeaways(
        htx("Days with both surface smoke and a heatwave are not rare: ", fmt(SD("North America", "smoke + heat", "days"), 0),
            " days of monitoring across homes in North America and ", fmt(SD("Europe", "smoke + heat", "days"), 0), " in Europe."),
        htx("<b>In North America, a smaller share of outdoor PM2.5 was found indoors on days with both smoke and heat.</b> On smoke + heat days the indoor/outdoor PM2.5 ratio was lower than on",
            " smoke-only days (", fmt(SC("North America", "smoke only", "io", "median_a")), " compared with ",
            fmt(SC("North America", "smoke only", "io", "median_b")), ", lower in ", pct(100 - SC("North America", "smoke only", "io", "pct_homes_up")),
            " of ", SC("North America", "smoke only", "io", "homes"), " homes), and indoor temperature was no higher than on",
            " heatwave days without smoke. Closed windows and air conditioning would produce this pattern, but we did not observe either."),
        htx("<b>European homes showed higher indoor-to-outdoor particle ratios on days with both smoke and heat.</b> On smoke + heat days the ratio was higher than on smoke-only days (",
            fmt(SC("Europe", "smoke only", "io", "median_a")), " compared with ", fmt(SC("Europe", "smoke only", "io", "median_b")),
            ", higher in ", pct(SC("Europe", "smoke only", "io", "pct_homes_up")), " of ", SC("Europe", "smoke only", "io", "homes"),
            " homes), and homes were at their hottest, a median ", fmt(SD("Europe", "smoke + heat", "in_mean"), 1), " °C indoors."),
        htx("In the manuscript, which uses every warm-season day and no smoke label, the share of outdoor PM2.5 that got inside rose by 0.34 on heatwave days in European homes",
            " (95% CI 0.18 to 0.50) and did not change in North American homes (−0.01, −0.05 to 0.03). The earlier model in the table below, which also separates smoke days, gave a smaller European increase of ",
            sgn(SM("Europe", "indoor PM2.5", "out_pm_x_heat")), " (95% CI ", ci("Europe", "indoor PM2.5", "out_pm_x_heat"), ") and ",
            sgn(SM("North America", "indoor PM2.5", "out_pm_x_heat")), " in North America."),
        "Where homes do not keep a stable indoor temperature, keeping windows closed during smoke can leave them hot. Ways of keeping homes cool should therefore take outdoor air quality into account."),
      how(
        step("Four kinds of summer day",
          p("Each warm-season day (May–September, or November–March south of the equator) in each home was put into one of four groups:"),
          tags$ul(tags$li(tags$b("Neither: "), "no smoke plume (North America) or fire within 300 km (elsewhere), and not a heatwave day."),
                  tags$li(tags$b("Heat only: "), "a heatwave day (2 or more days in a row above the home’s own 95th percentile of summer outdoor temperature), with no smoke."),
                  tags$li(tags$b("Smoke only: "), "surface smoke (a plume or fire, and outdoor PM2.5 at least 5 µg/m³ above the home’s usual level), not a heatwave day."),
                  tags$li(tags$b("Smoke + heat: "), "both.")),
          p("Days with a plume but no rise at ground level, or with no outdoor monitor nearby, were left out. For each home we",
            "averaged each measure on each kind of day, then took the median across homes.")),
        step("Comparing days within the same home",
          p("To ask whether heat changes how much smoke gets in, we compared each home’s smoke + heat days with its own",
            "smoke-only days. To ask whether smoke changes how hot homes get, we compared smoke + heat days with heat-only days.",
            "Only homes with both kinds of day count, and the test is a Wilcoxon signed-rank test of the differences.")),
        step("The models, with equations",
          p("We also fitted models in which each home has its own intercept (so homes are only compared with themselves),",
            "with standard errors that allow for repeated days from the same home:"),
          eq("indoor PM2.5 = home + b<sub>1</sub> × outdoor PM2.5 + b<sub>2</sub> × (outdoor PM2.5 − 10) × heat + b<sub>3</sub> × heat"),
          p("b", tags$sub("1"), " is the share of outdoor PM2.5 that gets in on ordinary days, and b", tags$sub("2"), " is how much that",
            "share changes on heatwave days. A positive b", tags$sub("2"), " means more of the outdoor smoke gets in when it is hot."),
          eq("indoor temperature = home + c<sub>1</sub> × outdoor temperature + c<sub>2</sub> × (outdoor temperature − 25) × smoke + c<sub>3</sub> × smoke"),
          p("c", tags$sub("1"), " is how many degrees the home warms for each degree outdoors, and a negative c", tags$sub("2"),
            " means the home follows the outdoor temperature less closely on smoke days, which is what closing up and",
            "running air conditioning would do. c", tags$sub("3"), " is how much warmer the home is on a smoke day at 25 °C outdoors.")),
        step("Checks",
          p("We repeated everything with single hot days (above the home’s 90th percentile) instead of heatwaves, and",
            "separately for homes that stay below 30 °C indoors in hot weather (homes that maintain relatively stable indoor temperatures)",
            "and homes that do not. We cannot see windows or air conditioners, so behaviour is inferred from these signals."))),
      card_plot("The four kinds of summer day, North America and Europe", "p_sh", height = "520px",
        reads("panels show the median home. In North America the indoor/outdoor ratio is lowest on smoke + heat days and",
              "indoor temperature barely moves; in Europe the ratio and the indoor temperature are both highest on smoke + heat days.")),
      card_table("Comparing days within the same home", "t_shc",
        note("Medians across homes that had both kinds of day. “Higher on smoke + heat days” is the share of homes where",
             "the smoke + heat value was higher.")),
      card_table("Models with a separate baseline for each home", "t_shm",
        note("Interactions are centred at 10 µg/m³ and 25 °C. Standard errors are clustered by home."))
    )
  ),

  nav_menu("Exposure assessment",
    nav_panel("Building model performance",
      heading("Can a building model predict how much outdoor air enters a home?"),
      p(class = "lead", "Large health studies cannot measure every home. Many estimate indoor exposure with a model that predicts how quickly outdoor air replaces indoor air",
        "from a building's age, size and height and from the weather. We tested that model against occupied homes."),
      if (!has_paper) paper_missing else tagList(
      takeaways(
        paste0("The building model underestimated average air exchange. In the cold season it predicted that outdoor air replaces indoor air ", fmt(MA("North America", "predicted_aer")),
               " times per hour in North America and ", fmt(MA("Europe", "predicted_aer")), " times in Europe. Estimates from the decline of indoor CO2 were ",
               fmt(MA("North America", "measured_aer_co2")), " and ", fmt(MA("Europe", "measured_aer_co2")), ", about ",
               fmt(MA("North America", "measured_aer_co2") / MA("North America", "predicted_aer"), 1), " and ", fmt(MA("Europe", "measured_aer_co2") / MA("Europe", "predicted_aer"), 1), " times higher."),
        paste0("The model poorly distinguished between homes. Homes with higher predicted air exchange did not have higher measured air exchange (rank correlation ",
               s2(MA("North America", "spearman")), " in North America and ", s2(MA("Europe", "spearman")), " in Europe)."),
        "The two quantities are not identical. The model describes leakage through the building envelope, whereas the CO2 estimate reflects all air exchange in an occupied home, including open windows and mechanical ventilation.",
        paste0("The model predicted that less outdoor pollution would enter homes on warm days (", spts(TC("Europe", "model_predicted_change")), " percentage points in Europe). The European observations showed an increase of ",
               round(100 * obs_eu[1]), " to ", round(100 * obs_eu[2]), " points."),
        paste0("The model's error depended on how homes regulate indoor temperature. Where indoor temperature followed outdoor temperature, the model underestimated infiltration on days at 20 °C or more by ",
               round(100 * abs(est1(RE("United States", "follows", "bias")))), " percentage points in the United States and ", round(100 * abs(est1(RE("Europe", "follows", "bias")))),
               " in Europe. In U.S. homes with stable indoor temperatures its average error was small (", spts(est1(RE("United States", "held", "bias"))), " points).")),
      how(
        step("The building model",
          p("The model predicts air exchange from construction year, floor area, building height, indoor and outdoor temperature, wind and shelter from surrounding buildings.",
            "Air exchange a is converted to the share of outdoor particles remaining indoors:"),
          eq("F<sub>inf</sub> = P · a / (a + k)"),
          p("where P = 0.84 is the fraction of particles that pass through the building envelope and k = 0.21 per hour is the rate at which particles settle indoors.")),
        step("Air exchange from CO2",
          p("When occupants leave or go to sleep, indoor CO2 declines towards the outdoor level at a rate set by air exchange. We estimated that rate for each home from repeated declines.",
            "Two halves of each home's events agreed with a reliability of ", fmt(pma$co2_reliability[1]), " in ", pma$co2_reliability_homes[1],
            " North American homes with six or more declines. This describes repeatability and not accuracy."))),
      layout_columns(col_widths = c(5, 7),
        card_plot("How quickly outdoor air replaces indoor air, cold season", "p_model_aer", height = "380px",
          reads("in both regions the estimate from CO2 was more than twice the model's prediction.")),
        card_table("Building model on days at 20 °C or more, by how closely indoor temperature follows outdoor temperature", "t_reg",
          note("Values are shares of outdoor particles remaining indoors. Bias is the model's value minus the estimate from sensor measurements. The rank correlation shows whether the model orders homes correctly."))),
      note("The small average error in U.S. homes with stable indoor temperatures does not validate the model there. In U.S. homes whose sensors were less affected by near-zero readings, the model underestimated infiltration on days at 20 °C or more by 9 percentage points. A model that predicts too little and sensors that read too low can partly cancel."))
    ),

    nav_panel("Estimating indoor exposure",
      heading("How should studies estimate indoor exposure to outdoor pollution?"),
      p(class = "lead", "A study that knows only the outdoor concentration must assume how much of it reaches indoor air. We compared six ways of making that assumption."),
      if (!has_paper) paper_missing else tagList(
      takeaways(
        paste0("On warm European days, regional estimates that vary with temperature reduced the error of the building model by ", red("Europe", "20 or more"),
               "%. These estimates came from other homes, so no home contributed to its own value. A regional value by season did almost as well on those days (error ",
               sprintf("%.3f", ME("Europe", "20 or more", "C.")), " against ", sprintf("%.3f", ME("Europe", "20 or more", "D.")), "), so the gain does not depend on replacing season with temperature."),
        paste0("Across all temperatures the reduction was ", red("Europe", "all ranges"), "% in Europe and ", red("United States", "all ranges"), "% in the United States."),
        paste0("In the United States the gain on warm days was ", red("United States", "20 or more"), "%, and a single regional value performed about as well. Because sensor limitations could produce the U.S. temperature pattern, we are cautious about recommending temperature-specific values there."),
        "A home's own measurements gave the smallest error in both regions. Where indoor monitors exist, they are the best basis for estimating exposure."),
      how(
        step("The six approaches",
          p("A regional constant, the building model, a regional value by season, a regional value by temperature range, the home's own constant and the home's own value by temperature range.")),
        step("How they were tested",
          p("Each home's data were split into alternate weeks. Values were derived from one set of weeks and compared with the home's own estimate from the weeks set aside.",
            "Regional values were always taken from homes excluded when the value was developed."))),
      card_plot("Error of each approach, by outdoor temperature", "p_method", height = "430px",
        reads("the building model had the largest error on warm European days. A regional value by temperature came closest among approaches that do not use the home's own sensors.")),
      card_table("Error of each approach", "t_method",
        note("The error is the mean absolute difference between the assigned share of outdoor particles remaining indoors and the home's own estimate from weeks set aside (0.24 means 24 percentage points).")),
      if (has_new) tagList(
        h4(class = "mt-4", "Is season enough, or does temperature add information?"),
        p("On days when season and outdoor temperature pointed to the same value, the seasonal and the temperature-specific regional values had the same error.",
          "In Europe the temperature-specific value helped mainly on cool days in the warm season, and the seasonal value was slightly better on mild days in the cold season.",
          "In the United States the two did not differ. Season alone therefore captures most of the temperature dependence."),
        card_table("Regional value by season against regional value by temperature, on days set aside", "t_season",
          note("Seasons are cold (November–March), shoulder (April and October) and warm (May–September). Errors are mean absolute differences from the home's own estimate. A positive difference means that the temperature-specific value had the smaller error."))))
    ),

    nav_panel("Health-effect estimates",
      heading("Can exposure estimates make outdoor pollution appear more harmful in warm weather?"),
      p(class = "lead", "Many health studies relate outcomes to outdoor PM2.5. If more outdoor pollution reaches indoor air on warm days, the same outdoor concentration produces a larger indoor exposure in warm weather.",
        "We calculated how large that difference would appear in a health study in which a given indoor exposure is equally harmful on every day."),
      if (!has_new) paper_missing else tagList(
      takeaways(
        paste0("In European homes, a study relating health to outdoor PM2.5 alone would be expected to find an association ", hr1("Europe", "1."),
               " times stronger on days at 20 °C or more than on days below 10 °C (95% interval ", hci("Europe", "1."),
               "), although the assumed effect of indoor exposure was identical on all days. The building model (", hr1("Europe", "2."), ") and a single regional value (", hr1("Europe", "5."), ") gave similar ratios."),
        paste0("A regional value that varies by season brought the ratio to ", hr1("Europe", "3."), ", and a regional value that varies by temperature brought it to ", hr1("Europe", "4."),
               ". Across six definitions of the assumed true exposure the seasonal value gave ", rng(HS("Europe", "3."), 2), ", so seasonal adjustment removed most of the difference."),
        "The ratio reflects a real difference in the exposure produced by a given outdoor concentration. It does not show a difference in toxicity, and it misleads only when a stronger warm-weather association is read as pollution being more harmful in warm weather.",
        paste0("Time away from home reduces the ratio. When 90%, 80% and 70% of time was spent at home and the remainder was assigned to outdoor air, the European ratio for outdoor PM2.5 alone fell to ",
               fmt(HS("Europe", "1.", 0.9), 2), ", ", fmt(HS("Europe", "1.", 0.8), 2), " and ", fmt(HS("Europe", "1.", 0.7), 2), "."),
        paste0("The U.S. result is not robust. The ratio for outdoor PM2.5 alone was ", rng(HS("United States", "1."), 2),
               " across the six definitions, and it depends on cold-weather estimates that are sensitive to sensor readings near zero.")),
      how(
        step("The assumed true exposure",
          p("Each home's own share of outdoor particles remaining indoors, estimated separately for each temperature range, was multiplied by outdoor PM2.5 to give the assumed true exposure.",
            "This is a simulated benchmark derived from the same sensor observations. It is not an independent measurement of personal exposure.")),
        step("The calculation",
          p("The exposure assigned by each approach replaced the assumed true exposure in a comparison of days within the same home, adjusted for temperature range and calendar month.",
            "The expected estimate equals the true effect multiplied by the slope of the assumed true exposure on the assigned exposure, which we calculated separately for cold and warm days.",
            "Intervals come from 500 resamples of homes.")),
        step("Other definitions and time away from home",
          p("We repeated the calculation with the home's value estimated by season, by season and temperature together, from particle numbers, from uncorrected PM2.5 in homes that rarely read near zero and with near-zero readings treated as unobserved.",
            "We also assigned 10%, 20% or 30% of time to outdoor air, which probably overstates the effect of time away from home because part of that time is spent in other buildings."))),
      card_plot("Apparent strength of the association on warm days relative to cold days", "p_health", height = "400px",
        reads("a value of 1 (dashed line) means that the study would find the same association on warm and cold days, as assumed. Outdoor PM2.5 alone, a single regional value and the building model all gave values well above 1 in Europe.",
              paste0("Based on ", phm$homes[phm$area == "Europe"][1], " European and ", phm$homes[phm$area == "United States"][1], " U.S. homes."))),
      card_table("Other definitions of the assumed true exposure and time away from home", "t_health",
        note("Estimates are shown relative to the assumed true effect, with 95% intervals from 500 resamples of homes. These comparisons use homes with days both below 10 °C and at 20 °C or more.")),
      note("These ratios describe differences in exposure only. They do not include any real change in toxicity or susceptibility with temperature, and the U.S. values should be read with the sensor limitations in mind."))
    ),

    nav_panel("Comparisons with other studies",
      heading("How do these findings compare with other monitoring networks and published studies?"),
      question("Are the AirGradient homes like the homes in other published studies, and does a home’s neighbourhood",
               "say anything about its air?"),
      takeaways(
        paste0("We built ", format(PSn("PurpleAir", "PurpleAir", "home-days"), big.mark = ","), " PurpleAir indoor/outdoor pairs in the",
               " lower 48 states for January 2022 to August 2025 and processed them exactly like the AirGradient homes. Measured the",
               " same way, AirGradient homes let in about half as much outdoor particle pollution (night-time infiltration ",
               PS("AirGradient", "any outdoor", "night infiltration"), ", compared with ", PS("PurpleAir", "PurpleAir", "night infiltration"),
               " in PurpleAir homes). So the different study periods do not explain why these homes let in less than published PurpleAir homes.",
               " Both values come from corrected readings, and near-zero sensor readings lower the AirGradient estimate. In North American AirGradient homes that rarely read near zero, cold-season infiltration from uncorrected readings was 0.28, against 0.07 across all homes.",
               " Much of the difference from PurpleAir and from published studies may therefore come from the sensors and not from the homes."),
        htx("On the ratio metrics published for PurpleAir homes, North American AirGradient homes looked similar on ordinary days to",
            " the homes studied by ", cite("Liang et al. (2021)", "liang"), " and ", cite("Burke et al. (2022)", "burke"),
            ". These ratios depend strongly on the PM2.5 correction at low concentrations, so the infiltration comparison above is more reliable."),
        htx("On heavily polluted days they let in less (night-time indoor/outdoor ratio ", sub(" .*", "", liang_hi$airgradient),
            ", compared with ", sub(" .*", "", liang_hi$published), " in California homes in 2020, ", cite("Liang et al. 2021", "liang"), ")."),
        htx("Several other studies found higher infiltration than ours. West Coast PurpleAir homes let in a median 24% of outdoor",
            " particle pollution (", cite("Wallace et al. 2022", "wallace"), ", ", cite("Bi et al. 2021", "bi"),
            "), compared with 12–17% here, and homes in London (", cite("Vu et al. 2022", "vu"), ") and Santiago (",
            cite("Nourani et al. 2026", "nourani"), ") let in more than European AirGradient homes. Published air change rates,",
            " about 0.6–0.7 per hour in winter (", cite("Rosofsky et al. 2019", "rosofsky"), ", ", cite("Vu et al. 2022", "vu"),
            "), are also higher than our 0.3."),
        paste0("Leaving out the ", n_purif, " homes with an air-cleaner pattern (homes in the top quarter for how fast indoor",
               " particulate matter peaks cleared and the bottom quarter for how much outdoor pollution got in) barely changed",
               " these values, so a few filtered homes do not explain the difference."),
        "Census-tract and Canadian dissemination-area characteristics were only weakly related to ventilation and infiltration. They describe neighbourhoods rather than individual homes, and near-zero sensor readings can hide differences between groups, so these are weak tests.",
        "In the manuscript, the indoor PM2.5 excess on high-pollution days in U.S. PurpleAir homes was 2.62 times higher in the lowest than in the highest third of tract income (95% CI 1.93 to 3.08). Most of this gap came from more frequent high-pollution days."),
      how(
        step("Recomputing published metrics",
          p("We recomputed the main results of three PurpleAir studies on the AirGradient homes, using definitions as close",
            "to the originals as possible: the geometric-mean indoor/outdoor ratio of Liang et al. (2021), the smoke-day",
            "increases of O’Dell et al. (2023) and the distributed-lag infiltration of Burke et al. (2022). The second table",
            "compares infiltration and air change rates with other published studies of homes.")),
        step("PurpleAir homes in the same years",
          p("From an archive of hourly PurpleAir data, each indoor PurpleAir was paired every month with the nearest outdoor",
            "PurpleAir within 100 m. PM2.5 was corrected with the same EPA equation (applied to the mean of the two CF=1",
            "channels with the sensor’s own humidity), and days, nights and smoke days were defined exactly as for the",
            "AirGradient homes, over the same months (January 2022 to August 2025, when the archive ends). Most AirGradient",
            "indoor monitors were installed later, so this comparison uses the AirGradient homes that were running then.")),
        step("Neighbourhood data",
          p("U.S. homes were linked to their 2020 census tract (American Community Survey 2020–2024) and Canadian homes to",
            "their 2021 Census dissemination area. Each home took on its neighbourhood’s median income, housing age, share",
            "of detached homes and population density. Locations are not shown.")),
        step("Household behaviour indicators",
          p("These indicators are inferred from the data, not reported by owners. Distributed-lag infiltration sums the",
            "indoor response to outdoor PM2.5 over the current and previous three hours. The particle loss rate is how fast",
            "indoor peaks clear. Homes in the top quarter for loss rate and bottom quarter for infiltration were classed as",
            "likely running air cleaners. Homes whose indoor temperature reached 30 °C on hot days were classed as probably",
            "lacking air conditioning."))),
      layout_columns(col_widths = c(5, 7),
        card_plot("Smoke days, same years and area: indoor rise per outdoor rise", "p_pasame", height = "360px",
          reads("on surface-smoke days, indoor PM2.5 in AirGradient homes rose by a smaller share of the outdoor rise than in",
                "PurpleAir homes at every smoke level.")),
        card_table("PurpleAir and AirGradient homes, January 2022 to August 2025, processed the same way", "t_pasame",
          note("Medians (IQR) across homes. Uncorrected = the raw Plantower output, for PurpleAir only."))),
      card_table("AirGradient homes compared with published PurpleAir indoor/outdoor studies", "t_pa",
        note("Liang et al. 2021 (1,400 California buildings), O’Dell et al. 2023 (western U.S.), Burke et al. 2022",
             "(1,520 U.S. homes). Study periods differ: 2020 for Liang and O’Dell, 2022–2026 here.")),
      card_table("Other published studies of homes", "t_lit",
        note("Studies differ in sensor correction, averaging time and method, so these comparisons are indicative only.")),
      layout_columns(col_widths = c(6, 6),
        card(card_header("U.S. homes by census-tract characteristics"),
             selectInput("tract_by", NULL, choices = c("Year built" = "year_built_group", "Income" = "income_group",
                                                     "Urbanicity" = "urbanicity", "Census region" = "region",
                                                     "Detached share" = "detached_group", "Gas heating" = "gas_group")),
             DTOutput("t_tract"),
             note("Tract statistics describe neighbourhoods, not the homes themselves.")),
        card(card_header("Canada: dissemination areas of AirGradient homes vs their provinces"), DTOutput("t_can"),
             reads("Canadian owners live in neighbourhoods with incomes close to their provincial medians, a much smaller",
                   "skew than in the United States."))),
      card_table("Household behaviour indicators (U.S. and Canadian homes)", "t_beh",
        note("Infiltration is the share of outdoor PM2.5 that reaches indoors. The particle loss rate measures how fast",
             "indoor peaks clear. The air-cleaner and NOx-index groupings are exploratory."))
    )
  ),

  nav_panel("Methods and glossary",
    heading("How were the data collected and analysed?"),
    card(card_header("Data and methods"),
      p("Hourly data from all public AirGradient locations, 2019 to 1 October 2026, were provided by AirGradient.",
        "Locations whose data came from other networks (a Thai government station, PurpleAir sensors and a weather",
        "station) were excluded. PM2.5 was corrected with the U.S. EPA extended PurpleAir equation using the Plantower",
        "ATM output and raw relative humidity. The infiltration analyses use records from January 2022 onward in 1,671 homes",
        "(1,280 in North America and 391 in Europe)."),
      p("PurpleAir indoor monitors in the United States, paired with an outdoor PurpleAir monitor within 100 m (4,285 homes and 1,461,240 home-days, 2018 to August 2025),",
        "were processed in the same way and serve as an independent check."),
      p("The results on infiltration, temperature, building models and health-effect estimates are described in the manuscript",
        tags$i("Distinguishing temperature-dependent particle infiltration from sensor measurement error in residential exposure assessment"),
        ", which is being prepared for submission. The pages on wildfire smoke, smoke and extreme heat, seasonal ventilation and gas sensors include earlier analyses that are secondary or are not part of the manuscript."),
      tags$ul(
        tags$li(tags$b("PM2.5 reference monitors: "), "U.S. EPA Air Quality System (AQS), and government monitors worldwide through OpenAQ."),
        tags$li(tags$b("CO2: "), "BEACO2N research network (California) and the NOAA global marine background."),
        tags$li(tags$b("NO2: "), "U.S. EPA AQS and government monitors through OpenAQ."),
        tags$li(tags$b("Wildfire smoke: "), "NOAA Hazard Mapping System smoke plumes in North America and NASA FIRMS (VIIRS) fire detections elsewhere, each confirmed by a rise in outdoor PM2.5. The manuscript uses satellite aerosol retrievals (MAIAC) for its European smoke-day and episode analyses."),
        tags$li(tags$b("Households and neighbourhoods: "), "2020 Residential Energy Consumption Survey, American Community Survey 2020–2024, 2021 Census of Canada.")),
      p("Analysis code is available at ", tags$a(href = "https://github.com/pdez90/AirGradient", "github.com/pdez90/AirGradient"), "."),
      note(paste(info, collapse = " · "))),
    card(card_header("Glossary"),
      tags$dl(
        tags$dt("PM2.5"), tags$dd("Particles smaller than 2.5 micrometres, measured in micrograms per cubic metre (µg/m³). Wildfire smoke is mostly PM2.5."),
        tags$dt("CO2 and ppm"), tags$dd("Carbon dioxide, in parts per million. Outdoor air is about 425 ppm. Indoors it rises as people breathe, so it indicates how well a space is ventilated."),
        tags$dt("Reference monitor"), tags$dd("A government or research instrument that meets regulatory standards, used as the “truth”."),
        tags$dt("R², slope, bias, RMSE"), tags$dd("Measures of agreement with the reference. R² is how well the sensor follows ups and downs, slope whether it exaggerates changes, bias the average difference and RMSE the typical error."),
        tags$dt("EPA correction"), tags$dd("An equation from the U.S. EPA that converts PurpleAir (Plantower) readings to values that match reference monitors, using humidity."),
        tags$dt("ABC"), tags$dd("Automatic baseline correction in the CO2 sensor, which treats the lowest reading over about 8 days as 400 ppm."),
        tags$dt("NOx index"), tags$dd("A relative signal from a metal-oxide gas sensor. It sits at 1 in normal conditions and rises when oxidising gases such as NO2 increase. It is not a concentration."),
        tags$dt("AUC"), tags$dd("Area under the ROC curve: the chance that a detector scores a real event higher than a non-event. 0.5 is chance, 1 is perfect."),
        tags$dt("Indoor/outdoor ratio"), tags$dd("Indoor PM2.5 divided by outdoor PM2.5 on the same day."),
        tags$dt("Infiltration"), tags$dd("The share of outdoor particle pollution that remains airborne indoors. An infiltration of 0.4, or 40%, means that 20 µg/m³ outdoors adds 8 µg/m³ indoors. Also called the infiltration factor."),
        tags$dt("Near-zero sensor readings"), tags$dd("Readings under 1 µg/m³ from sensors that cannot register low concentrations. Some reflect clean air and some reflect a limitation of the sensor."),
        tags$dt("Building model"), tags$dd("A model that predicts how quickly outdoor air replaces indoor air from a building\u2019s age, size and height and from the weather."),
        tags$dt("Percentage points"), tags$dd("The difference between two percentages. A rise from 21% to 58% is 37 percentage points."),
        tags$dt("Protection ratio"), tags$dd("Observed indoor PM2.5 on a smoke day divided by the level expected from the home’s own clear days. Below 1 means better protected than usual."),
        tags$dt("Air changes per hour"), tags$dd("How many times per hour the indoor air is replaced with outdoor air, estimated from how fast CO2 falls."),
        tags$dt("HMS"), tags$dd("NOAA Hazard Mapping System: daily satellite-based maps of smoke plumes over North America."),
        tags$dt("FIRMS / VIIRS"), tags$dd("NASA Fire Information for Resource Management System: satellite detections of active fires worldwide from the VIIRS instrument."),
        tags$dt("OpenAQ"), tags$dd("An open database that collects official air quality measurements from around the world."),
        tags$dt("BEACO2N"), tags$dd("Berkeley Environmental Air-quality and CO2 Network, a calibrated research network in California."))),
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
  output$p_eval <- renderPlot({
    l <- rbind(data.frame(region = ev$region, data = "Raw", m = "R² (follows ups and downs)", v = ev$raw_r2),
               data.frame(region = ev$region, data = "EPA-corrected", m = "R² (follows ups and downs)", v = ev$epa_r2),
               data.frame(region = ev$region, data = "Raw", m = "Mean bias (µg/m³)", v = ev$raw_bias),
               data.frame(region = ev$region, data = "EPA-corrected", m = "Mean bias (µg/m³)", v = ev$epa_bias),
               data.frame(region = ev$region, data = "Raw", m = "RMSE (µg/m³)", v = ev$raw_rmse),
               data.frame(region = ev$region, data = "EPA-corrected", m = "RMSE (µg/m³)", v = ev$epa_rmse))
    l$region <- factor(l$region, levels = rev(ev$region)); l$data <- factor(l$data, levels = c("Raw", "EPA-corrected"))
    l$m <- factor(l$m, levels = c("R² (follows ups and downs)", "Mean bias (µg/m³)", "RMSE (µg/m³)"))
    ref <- data.frame(m = factor(c("Mean bias (µg/m³)", "RMSE (µg/m³)"), levels = levels(l$m)), x = 0)
    ggplot(l, aes(v, region, color = data)) + geom_vline(data = ref, aes(xintercept = x), color = ink2, linewidth = 0.4) +
      geom_point(size = 3.5) + facet_wrap(~m, scales = "free_x") +
      scale_color_manual(values = c(Raw = pal[["gray"]], `EPA-corrected` = pal[["blue"]])) + labs(x = NULL, y = NULL) + theme_ag(13)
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

  # CO2
  output$p_co2 <- renderPlot({
    x <- D$co2_network_offset; x$d <- as.Date(paste0(x$month, "-15"))
    ggplot(x, aes(d, offset)) + geom_hline(yintercept = 0, color = ink2, linewidth = 0.4) +
      geom_line(color = pal[["blue"]], linewidth = 1) + labs(x = NULL, y = "ppm added to AirGradient readings") + theme_ag()
  })
  output$co2_text <- renderUI({
    b <- bc
    tagList(
      p(sprintf("We compared %d outdoor AirGradient monitors with BEACO2N research nodes within 2 km.", b$sensors)),
      tags$table(class = "table table-sm",
        tags$thead(tags$tr(tags$th(""), tags$th("Typical difference (ppm)"), tags$th("Typical error (ppm)"))),
        tags$tbody(
          tags$tr(tags$td("Before correction"), tags$td(sprintf("%s (AirGradient lower)", fmt(b$absmed_before, 1))), tags$td(fmt(b$mae_before, 1))),
          tags$tr(tags$td("Network-wide offset"), tags$td(fmt(b$absmed_network, 1)), tags$td(fmt(b$mae_network, 1))),
          tags$tr(tags$td("Offset for each monitor"), tags$td(fmt(b$absmed_sensor, 1)), tags$td(fmt(b$mae_sensor, 1))))),
      reads("AirGradient monitors read low before correction. The network-wide offset removes the average gap",
            sprintf("(the median signed difference becomes %s ppm), but each monitor keeps its own offset, so correcting each", fmt(b$median_network, 1)),
            "monitor separately works much better. Offsets for each monitor were fitted and tested on the same data, so",
            "they are optimistic."),
      p(class = "mt-3", "Across the whole network, outdoor daily minima stayed near 406–410 ppm from 2024 to 2026 while",
        "the global background rose past 425 ppm. That is what a sensor that keeps resetting its lowest reading to about",
        "400 ppm would show."),
      note("Typical difference = median across monitors of the absolute median hourly difference (BEACO2N minus AirGradient).",
           "Typical error = median across monitors of the mean absolute hourly error. Individual monitors are not shown."))
  })

  # NOx
  output$p_nox <- renderPlot({
    x <- D$nox_region; x$region <- factor(x$region, levels = rev(x$region[order(x$auc_sensor_median)]))
    ggplot(x, aes(auc_sensor_median, region)) + geom_vline(xintercept = 0.5, color = ink2, linetype = 2) +
      geom_point(size = 4, color = pal[["blue"]]) + scale_x_continuous(limits = c(0.3, 0.7)) +
      annotate("text", x = 0.5, y = 0.5, label = "chance", color = ink2, hjust = -0.1, size = 3.5) +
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
    x <- sio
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
      labs(x = "Share of outdoor PM2.5 that gets in", y = NULL) + theme_ag()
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
    names(x) <- c("Country", "Homes", "Night CO2, cold days (ppm)", "Air changes per hour", "Infiltration, cold", "Infiltration, warm", "Indoor PM2.5 cold", "Indoor PM2.5 warm")
    dt(x)
  })
  hwr <- ohr[ohr$rgroup %in% c("North America", "Europe", "Southeast Asia", "Oceania", "Other Asia"), ]
  output$p_hwbin <- renderPlot({
    x <- D$overheat_bins; x <- x[x$rgroup %in% c("North America", "Europe"), ]
    x$bin <- factor(x$bin, levels = c("<15", "15-20", "20-24", "24-27", "27-30", ">=30"))
    l <- rbind(data.frame(rg = x$rgroup, bin = x$bin, m = "Indoor daily mean", v = x$in_mean),
               data.frame(rg = x$rgroup, bin = x$bin, m = "Indoor night (midnight–6 am)", v = x$in_night))
    ggplot(l, aes(bin, v, color = rg, group = rg)) + geom_line(linewidth = 1) + geom_point(size = 2.8) + facet_wrap(~m) +
      scale_color_manual(values = c(`North America` = pal[["blue"]], Europe = pal[["orange"]])) +
      labs(x = "Outdoor daily mean (°C)", y = "Indoor temperature (°C)") + theme_ag(13)
  })
  output$p_hwreg <- renderPlot({
    x <- hwr; x$hw <- factor(ifelse(grepl("local", x$heatwave), "Local 95th percentile", "Fixed threshold"), levels = c("Local 95th percentile", "Fixed threshold"))
    l <- rbind(data.frame(rg = x$rgroup, hw = x$hw, m = "Indoor daily-mean rise (°C)", v = x$indoor_mean_rise),
               data.frame(rg = x$rgroup, hw = x$hw, m = "Homes above 26 °C on most heatwave nights (%)", v = x$pct_homes_night_over26))
    l$rg <- factor(l$rg, levels = rev(c("North America", "Europe", "Oceania", "Other Asia", "Southeast Asia")))
    l$m <- factor(l$m, levels = unique(l$m))
    ggplot(l, aes(v, rg, color = hw)) + geom_point(size = 3.5, position = position_dodge(width = 0.5)) + facet_wrap(~m, scales = "free_x") +
      scale_color_manual(values = setNames(c(pal[["blue"]], pal[["gray"]]), c("Local 95th percentile", "Fixed threshold")),
                         labels = c("Local 95th percentile", "Outdoor daily mean of 27 °C or more")) +
      labs(x = NULL, y = NULL) + theme_ag(13)
  })
  output$t_heatwave <- renderDT({
    x <- hwr[, c("heatwave", "rgroup", "homes", "hw_days", "outdoor_hw", "outdoor_rise", "indoor_mean_rise", "indoor_per_outdoor",
                 "indoor_night_hw", "hours_ge26", "pct_homes_night_over26", "pct_homes_max_over30")]
    x$heatwave <- ifelse(grepl("local", x$heatwave), "Local 95th percentile", "Fixed, 27 °C")
    names(x) <- c("Heatwave definition", "Region", "Homes", "Heatwave days (median)", "Outdoor, heatwave days", "Outdoor rise",
                  "Indoor rise", "Indoor / outdoor rise", "Indoor night, heatwave days", "Hours ≥ 26 °C a day",
                  "% homes > 26 °C at night", "% homes ≥ 30 °C max"); dt(x, 2)
  })
  output$p_sh <- renderPlot({
    x <- shd[shd$region %in% c("North America", "Europe"), ]
    ms <- c(out_ref = "Outdoor PM2.5 (µg/m³)", in_pm = "Indoor PM2.5 (µg/m³)", io = "Indoor/outdoor PM2.5 ratio",
            in_mean = "Indoor daily mean (°C)", h26 = "Hours indoors at 26 °C or more", co2_anom = "Indoor CO2 above usual (ppm)")
    l <- do.call(rbind, lapply(names(ms), function(k) data.frame(rg = x$region, type = x$type, m = ms[[k]], v = x[[k]])))
    l$type <- factor(l$type, levels = c("neither", "heat only", "smoke only", "smoke + heat"))
    l$m <- factor(l$m, levels = ms); l$rg <- factor(l$rg, levels = c("North America", "Europe"))
    ggplot(l, aes(type, v, color = rg, group = rg)) + geom_line(linewidth = 0.8, alpha = 0.5) + geom_point(size = 3.2) +
      facet_wrap(~m, scales = "free_y", ncol = 3) + scale_color_manual(values = c(`North America` = pal[["blue"]], Europe = pal[["orange"]])) +
      labs(x = NULL, y = NULL) + theme_ag(13)
  })
  output$t_shc <- renderDT({
    lb <- c(io = "Indoor/outdoor PM2.5 ratio", in_pm = "Indoor PM2.5 (µg/m³)", out_ref = "Outdoor PM2.5 (µg/m³)", co2_anom = "CO2 above usual (ppm)",
            in_mean = "Indoor daily mean (°C)", in_night = "Indoor night (°C)", out_temp = "Outdoor daily mean (°C)", h26 = "Hours ≥ 26 °C")
    x <- shc[shc$region %in% c("North America", "Europe"), ]
    x <- data.frame(Region = x$region, Comparison = sub("smoke \\+ heat minus ", "smoke + heat vs ", x$contrast), Measure = lb[x$outcome],
                    Homes = x$homes, `Smoke + heat days` = x$median_a, `Comparison days` = x$median_b, `Median difference` = x$median_diff,
                    `Higher on smoke + heat days (%)` = x$pct_homes_up, p = x$p_wilcoxon, check.names = FALSE)
    dt(x, 2)
  })
  output$t_shm <- renderDT({
    tl <- c(out_ref = "Outdoor PM2.5", out_pm_x_heat = "× heat day", heat = "Heat day", out_temp = "Outdoor temperature",
            out_t_x_smoke = "× smoke day", smoke_day = "Smoke day", heat_x_smoke = "Heat × smoke")
    x <- shm[shm$region %in% c("North America", "Europe"), ]
    x <- data.frame(`Heat definition` = ifelse(startsWith(x$heat_definition, "heatwave"), "Heatwave", "Hot day (90th pct)"),
                    Region = x$region, Homes = x$ac, Outcome = x$model, Term = tl[x$term], Estimate = x$estimate, SE = x$se, p = x$p,
                    `Homes (n)` = x$homes, check.names = FALSE)
    dt(x, 3)
  })
  output$p_voc <- renderPlot({
    x <- voce[voce$rgroup %in% c("North America", "Europe"), ]
    l <- rbind(data.frame(rg = x$rgroup, day = x$day, m = "VOC index: change in daily maximum", v = x$voc_max_rise),
               data.frame(rg = x$rgroup, day = x$day, m = "Indoor PM2.5: change (µg/m³)", v = x$indoor_pm_rise))
    ggplot(l, aes(day, v, color = rg)) + geom_hline(yintercept = 0, color = ink2, linewidth = 0.4) +
      geom_vline(xintercept = 0, color = ink2, linetype = 2) + geom_line(linewidth = 1) + geom_point(size = 2.5) +
      facet_wrap(~m, ncol = 1, scales = "free_y") +
      scale_color_manual(values = c(`North America` = pal[["blue"]], Europe = pal[["orange"]])) +
      labs(x = "Days from the first smoke day", y = NULL) + theme_ag(13)
  })
  output$t_voc <- renderDT({
    x <- vcl[, c("rgroup", "k", "homes", "voc_max", "rise_daily_max", "pct_homes_max_up", "extra_hours_ge200", "indoor_pm_rise")]
    x$k <- substring(x$k, 3)
    names(x) <- c("Region", "Smoke class", "Homes", "Daily max (index)", "Rise in daily max", "% homes with a rise",
                  "Extra hours ≥ 200", "Indoor PM2.5 rise (µg/m³)"); dt(x, 1)
  })
  output$p_pasame <- renderPlot({
    x <- D$pa_same_period_class; x <- x[x$network != "AirGradient, 100 m", ]
    x$network <- ifelse(x$network == "PurpleAir", "PurpleAir homes", "AirGradient homes")
    x$k <- factor(x$k, levels = c("+5 to 15", "+15 to 35", "+35 or more"))
    ggplot(x, aes(k, in_per_out, fill = network)) + geom_col(position = position_dodge(width = 0.8), width = 0.75, color = "white", linewidth = 0.5) +
      scale_fill_manual(values = c(`PurpleAir homes` = pal[["violet"]], `AirGradient homes` = pal[["blue"]])) +
      labs(x = "Smoke class (outdoor PM2.5 rise, µg/m³)", y = "Indoor rise / outdoor rise") + theme_ag()
  })
  output$t_pasame <- renderDT({
    x <- psp; x <- x[x$metric != "home-days", ]
    x$col <- ifelse(x$network == "PurpleAir", paste0("PurpleAir, ", x$pm),
                    ifelse(grepl("within 100 m", x$pairing), "AirGradient, monitor within 100 m", "AirGradient, any outdoor reference"))
    x$col[grepl("^AirGradient", x$col) & x$pm == "uncorrected"] <- NA
    x <- x[!is.na(x$col), ]
    x$metric <- gsub("ug/m3", "µg/m³", x$metric)
    x$value <- gsub("-", "\u2212", sub("\\((-?[0-9.]+)-(-?[0-9.]+)\\)", "(\\1 to \\2)", gsub("IQR ", "", x$value)))
    x$value <- gsub("\u2212>", "\u2192", x$value)
    w <- reshape(x[, c("metric", "col", "value")], idvar = "metric", timevar = "col", direction = "wide")
    names(w) <- sub("^value\\.", "", names(w)); names(w)[1] <- "Metric"
    keep <- intersect(c("Metric", "PurpleAir, EPA-corrected", "PurpleAir, uncorrected", "AirGradient, any outdoor reference",
                        "AirGradient, monitor within 100 m"), names(w))
    datatable(w[, keep], rownames = FALSE, options = list(dom = "t", pageLength = 20, scrollX = TRUE))
  })
  output$t_hmod <- renderDT({ x <- D$heat_region_models; names(x) <- c("Outcome", "Region", "Estimate", "SE", "p", "Homes"); dt(x, 3) })

  # comparisons
  output$t_pa <- renderDT({
    x <- D$purpleair_comparison; x$metric <- gsub("ug/m3", "µg/m³", x$metric)
    k <- c(Liang = "liang", Burke = "burke", "O'Dell" = "odell")[sub(" .*", "", x$study)]
    x$study <- ifelse(is.na(k), x$study, mapply(function(l, kk) if (is.na(kk)) l else cite(l, kk), x$study, k))
    names(x) <- c("Study", "Metric", "Published", "Sample", "AirGradient homes", "Homes", "Definition here"); dt(x, escape = FALSE)
  })
  output$t_lit <- renderDT({
    x <- D$literature_benchmarks
    key <- c(Wallace = "wallace", Bi = "bi", Vu = "vu", Nourani = "nourani", Lu = "lu", "O’Dell" = "odell", Teigen = "teigen",
             Rosofsky = "rosofsky")
    k <- ifelse(grepl("Wallace and Ott", x$study), "wallaceott", key[sub(" .*", "", x$study)])
    x$study <- ifelse(is.na(k), htmltools::htmlEscape(x$study), vapply(seq_along(k), function(i) if (is.na(k[i])) x$study[i] else cite(x$study[i], k[i]), ""))
    names(x) <- c("Study", "Place and years", "Homes", "PM2.5 correction", "Published result", "AirGradient homes"); dt(x, escape = FALSE)
  })
  output$t_tract <- renderDT({
    x <- D$us_tract_groups; x <- x[x$by == input$tract_by, c("level", "homes", "cold_co2_night", "aer", "finf", "finf_cold", "finf_warm", "smoke_days_per_year")]
    names(x) <- c("Group", "Homes", "Night CO2, cold days", "Air changes per hour", "Infiltration", "Infiltration, cold", "Infiltration, warm", "Smoke days per year"); dt(x)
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
    names(x) <- c("Grouping", "Level", "Homes", "Infiltration (distributed lag)", "on smoke days", "on other days", "Infiltration, warm nights",
                  "Particle loss rate (/h)", "on smoke days", "% indoor peaks with NOx-index rise", "Indoor-generated PM2.5")
    dt(x)
  })

  # infiltration explainer
  output$ex_result <- renderUI({
    v <- input$ex_out * input$ex_inf / 100
    div(tags$div(class = "text-secondary small", "Indoor PM2.5 that came from outdoors"),
        tags$div(style = "font-size: 2rem; font-weight: 600;", paste0(fmt(v, 1), " µg/m³")),
        tags$div(class = "text-secondary small", paste0(input$ex_inf, "% of ", input$ex_out, " µg/m³")))
  })

  # near-zero readings, temperature, building model and exposure estimation (infiltration paper)
  if (has_paper) {
    pc_axis <- function(x) paste0(round(100 * x), "%")
    band_lab <- function(b) factor(b, levels = pfr$reference_ugm3)
    output$p_floor_ref <- renderPlot({
      l <- rbind(data.frame(band = band_lab(pfr$reference_ugm3), what = "Under 1 µg/m³", pct = pfr$pct_raw_under_1),
                 data.frame(band = band_lab(pfr$reference_ugm3), what = "Exactly 0", pct = pfr$pct_raw_exactly_0))
      ggplot(l, aes(band, pct, color = what, group = what)) + geom_line(linewidth = 1) + geom_point(size = 3) +
        scale_color_manual(values = two, breaks = c("Under 1 µg/m³", "Exactly 0")) + scale_y_continuous(limits = c(0, NA)) +
        labs(x = "Regulatory monitor PM2.5 (µg/m³)", y = "% of hours, uncorrected sensor reading") + theme_ag()
    })
    output$p_floor_resp <- renderPlot({
      x <- pfs; x$mid <- vapply(strsplit(gsub("\\[|\\)|\\]", "", x$regulatory_daily_ugm3), ","), function(v) mean(as.numeric(v)), 0)
      x <- x[x$mid <= 15, ]; x$group <- paste0(toupper(substr(x$group, 1, 1)), substring(x$group, 2), " sensors")
      ggplot(x, aes(mid, sensor_median, color = group)) + geom_abline(slope = 1, intercept = 0, color = ink2, linetype = "dashed", linewidth = 0.4) +
        geom_line(linewidth = 1) + geom_point(size = 3) + scale_color_manual(values = two) +
        labs(x = "Regulatory monitor, daily mean PM2.5 (µg/m³)", y = "Sensor, median daily reading (µg/m³)", caption = "Dashed line: sensor equals monitor. Uncorrected readings.") + theme_ag()
    })
    output$t_floor_homes <- renderDT({
      x <- pfh[order(pfh$region, pfh$season), c("region", "season", "homes", "outdoor_raw_median", "indoor_raw_median", "pct_nights_indoor_exactly_0",
                   "pct_nights_indoor_under_1", "pct_nights_under_1_when_outdoor_10_or_more", "pct_homes_over_half_nights_under_1")]
      names(x) <- c("Region", "Season", "Homes", "Median outdoor (µg/m³)", "Median indoor (µg/m³)", "% nights exactly 0", "% nights under 1",
                    "% under 1 when outdoor ≥ 10", "% homes under 1 on over half of nights"); dt(x, 1)
    })
    treat_lab <- function(a) { a <- sub(" \\(as script 80, raw\\)", "", a); a <- sub(", all nights$", "", a); a <- sub("ordinary slope", "no adjustment", a)
      a <- gsub("outdoor raw", "outdoor PM2.5 of", a); a <- gsub("under the floor", "reading near zero", a); a <- sub("^censored \\(Tobit\\) regression", "near-zero readings treated as unobserved (Tobit)", a)
      paste0(toupper(substr(a, 1, 1)), substring(a, 2)) }
    output$p_floor_treat <- renderPlot({
      l <- rbind(data.frame(a = treat_lab(pft$approach), region = pft$region, season = "Cold season", v = pft$cold_median),
                 data.frame(a = treat_lab(pft$approach), region = pft$region, season = "Warm season", v = pft$warm_median))
      l$a <- factor(l$a, levels = rev(unique(treat_lab(pft$approach))))
      ggplot(l, aes(v, a, color = season)) + geom_line(aes(group = a), color = grid, linewidth = 1.2) + geom_point(size = 3.5) +
        facet_wrap(~region) + scale_color_manual(values = two) + scale_x_continuous(limits = c(0, NA), labels = pc_axis) +
        scale_y_discrete(labels = function(v) vapply(v, function(s) paste(strwrap(s, 38), collapse = "\n"), "")) +
        labs(x = "Share of outdoor PM2.5 remaining indoors at night (median home)", y = NULL) + theme_ag()
    })
    output$t_floor_treat <- renderDT({
      x <- pft; x$approach <- treat_lab(x$approach)
      names(x) <- c("Approach", "Region", "Homes, cold", "Cold median", "Homes, warm", "Warm median", "Homes in both", "Warm minus cold (95% CI)", "% homes rising"); dt(x)
    })
    output$p_temp <- renderPlot({
      x <- ptc[ptc$estimator == input$temp_est, ]
      rgs <- c("Below 10 °C", "10–20 °C", "20 °C or more")
      l <- do.call(rbind, lapply(seq_len(nrow(x)), function(i) data.frame(area = x$area[i], range = factor(rgs, levels = rgs),
             v = c(x$median_below_10[i], x$median_10_20[i], x$median_20_or_more[i]))))
      ggplot(l, aes(range, v, color = area, group = area)) + geom_line(linewidth = 1) + geom_point(size = 3.5) +
        geom_text(data = l[l$range == rgs[3], ], aes(label = area), hjust = -0.15, size = 4.5, show.legend = FALSE) +
        scale_color_manual(values = c(Europe = pal[["blue"]], `United States` = pal[["orange"]])) +
        scale_y_continuous(limits = c(0, max(0.8, max(l$v, na.rm = TRUE))), labels = pc_axis) + scale_x_discrete(expand = expansion(mult = c(0.1, 0.5))) +
        labs(x = "Daily mean outdoor temperature", y = "Share of outdoor particles remaining indoors\n(median home)") + theme_ag() + theme(legend.position = "none")
    })
    output$p_sim <- renderPlot({
      lab <- paste0(est_lab(psim$estimator), "\n", psim$indoor_sensor, " indoor sensors")
      lab <- vapply(lab, function(s) paste(unlist(lapply(strsplit(s, "\n")[[1]], strwrap, 46)), collapse = "\n"), "")
      l <- rbind(data.frame(lab = lab, area = "Europe", lo = psim$europe_min, hi = psim$europe_max),
                 data.frame(lab = lab, area = "United States", lo = psim$us_min, hi = psim$us_max))
      l$lab <- factor(l$lab, levels = rev(sort(unique(lab))))
      band <- data.frame(area = c("Europe", "United States"), lo = c(obs_eu[1], obs_us[1]), hi = c(obs_eu[2], obs_us[2]))
      ggplot(l) + geom_rect(data = band, aes(xmin = lo, xmax = hi, ymin = -Inf, ymax = Inf), fill = pal[["orange"]], alpha = 0.25) +
        geom_vline(xintercept = 0, color = ink2, linewidth = 0.4) +
        geom_segment(aes(x = lo, xend = hi, y = lab, yend = lab), color = pal[["blue"]], linewidth = 4, lineend = "round") +
        facet_wrap(~area) + scale_x_continuous(labels = function(v) round(100 * v)) +
        labs(x = "Change between cold and warm days (percentage points)", y = NULL) + theme_ag(13)
    })
    output$t_temp <- renderDT({
      x <- ptc[, c("area", "estimator", "homes_both", "median_below_10", "median_10_20", "median_20_or_more", "change_below_10_to_20_or_more",
                   "pct_homes_rising", "model_predicted_change")]
      x$estimator <- est_lab(x$estimator)
      names(x) <- c("Region", "Estimate based on", "Homes", "Below 10 °C", "10–20 °C", "20 °C or more", "Change within homes (95% CI)", "% homes rising", "Change predicted by building model"); dt(x)
    })
    output$t_wm <- renderDT({
      x <- pwm[, c("area", "measure", "months", "homes", "days", "per_home_change_in_slope_per_10C", "pct_homes_positive", "pooled_change_in_slope_per_10C")]
      x$measure <- sub("PM0.3 counts", "Number of particles larger than 0.3 µm", sub("raw PM2.5", "Uncorrected PM2.5", sub("EPA-corrected PM2.5", "Corrected PM2.5", x$measure)))
      names(x) <- c("Region", "Estimate based on", "Months", "Homes", "Days", "Change per 10 °C, individual homes (95% CI)", "% homes positive", "Change per 10 °C, all homes together (95% CI)"); dt(x)
    })
    output$t_regchange <- renderDT({
      x <- prc[, c("area", "estimator", "group", "homes_both", "median_below_10", "median_20_or_more", "change_below_10_to_20_or_more", "pct_homes_rising")]
      x$estimator <- est_lab(x$estimator); x$group <- ifelse(x$group == "all", "All homes", class_lab(x$group))
      names(x) <- c("Region", "Estimate based on", "Indoor temperature", "Homes", "Below 10 °C", "20 °C or more", "Change within homes (95% CI)", "% homes rising"); dt(x)
    })
    output$p_model_aer <- renderPlot({
      l <- rbind(data.frame(region = pma$region, what = "Building model", v = pma$predicted_aer),
                 data.frame(region = pma$region, what = "Estimated from indoor CO2", v = pma$measured_aer_co2))
      ggplot(l, aes(region, v, fill = what)) + geom_col(position = position_dodge(width = 0.75), width = 0.7, color = "white", linewidth = 0.8) +
        geom_text(aes(label = fmt(v), y = v + 0.012), position = position_dodge(width = 0.75), color = ink, size = 4.5) +
        scale_fill_manual(values = two) + labs(x = NULL, y = "Air changes per hour (median home)") + theme_ag()
    })
    output$t_reg <- renderDT({
      x <- pre[pre$days == "20 or more", c("area", "class", "homes", "sensor_derived_median", "model_median", "bias", "mae", "spearman")]
      x$class <- class_lab(x$class)
      names(x) <- c("Region", "Indoor temperature", "Homes", "Estimated from sensors (median)", "Building model (median)", "Bias (95% CI)", "Mean absolute error", "Rank correlation"); dt(x)
    })
    rg_lab <- function(r) factor(c(`below 10` = "Below 10 °C", `10-20` = "10–20 °C", `20 or more` = "20 °C or more", `all ranges` = "All temperatures")[r],
                                 levels = c("Below 10 °C", "10–20 °C", "20 °C or more", "All temperatures"))
    output$p_method <- renderPlot({
      x <- pme[pme$range != "all ranges", ]; x$range <- droplevels(rg_lab(x$range))
      ml <- meth_lab(x$method); x$method <- factor(ml, levels = rev(unique(ml[order(x$method)])))
      ggplot(x, aes(mae, method, color = range)) + geom_point(size = 3.5) + facet_wrap(~area) +
        scale_color_manual(values = c(pal[["blue"]], pal[["aqua"]], pal[["orange"]])) + scale_x_continuous(limits = c(0, NA), labels = function(v) round(100 * v)) +
        labs(x = "Mean absolute error (percentage points)", y = NULL) + theme_ag(13)
    })
    output$t_method <- renderDT({
      x <- pme[, c("area", "range", "method", "units", "benchmark_median", "method_median", "bias", "mae")]
      x$range <- as.character(rg_lab(x$range)); x$method <- meth_lab(x$method)
      names(x) <- c("Region", "Outdoor temperature", "Approach", "Homes × temperature ranges", "Home's own estimate (median)", "Assigned value (median)", "Mean error", "Mean absolute error"); dt(x)
    })
  }
  if (has_new) {
    grp_lab <- function(g) paste0(toupper(substr(g, 1, 1)), substring(g, 2))
    output$t_calgroups <- renderDT({
      x <- pcg[, c("area", "version", "indoor_sensor", "outdoor_reference_built_from", "homes_both", "median_below_10", "median_20_or_more", "change_below_10_to_20_or_more", "pct_homes_rising")]
      x$version <- ifelse(x$version == "raw mass", "Uncorrected PM2.5", "Number of particles larger than 0.3 µm")
      x$indoor_sensor <- grp_lab(x$indoor_sensor); x$outdoor_reference_built_from <- grp_lab(x$outdoor_reference_built_from)
      names(x) <- c("Region", "Estimate based on", "Indoor sensor", "Outdoor reference built from", "Homes", "Below 10 °C", "20 °C or more", "Change within homes (95% CI)", "% homes rising"); dt(x)
    })
    output$t_season <- renderDT({
      x <- pst[, c("area", "both", "homes", "benchmark_median", "assigned_C", "mae_C", "assigned_D", "mae_D", "mae_C_minus_D")]
      b <- sub("10-20", "10–20", sub(" \\| ", " season, ", x$both)); x$both <- paste0(grp_lab(b), " °C")
      names(x) <- c("Region", "Season and outdoor temperature", "Homes", "Home's own estimate (median)", "Seasonal value", "Error of seasonal value", "Temperature-specific value",
                    "Error of temperature-specific value", "Difference in error (95% CI)"); dt(x, digits = 3)
    })
    output$p_health <- renderPlot({
      v <- ci3(phm$apparent_ratio_warm_to_cold)
      x <- data.frame(area = phm$area, method = hlab(phm$assigned_exposure), est = v[, 1], lo = v[, 2], hi = v[, 3])
      x$method <- factor(x$method, levels = rev(c("Outdoor PM2.5 alone", "Regional constant", "Building model", "Regional value by season", "Regional value by temperature")))
      ggplot(x, aes(est, method)) + geom_vline(xintercept = 1, linetype = "dashed", color = ink2) +
        geom_segment(aes(x = lo, xend = hi, y = method, yend = method), color = pal[["blue"]], linewidth = 1) + geom_point(size = 3.5, color = pal[["blue"]]) +
        facet_wrap(~area) + scale_x_log10(breaks = c(0.5, 1, 2, 3, 4)) +
        labs(x = "Estimated association on days at 20 °C or more ÷ days below 10 °C", y = NULL) + theme_ag(13)
    })
    output$t_health <- renderDT({
      x <- phs[, c("area", "true_exposure", "share_of_time_at_home", "homes", "assigned_exposure", "estimate_below_10", "estimate_20_or_more", "apparent_ratio_warm_to_cold")]
      x$true_exposure <- grp_lab(sub("EPA-corrected", "corrected PM2.5", sub("^T[0-9] ", "", x$true_exposure))); x$assigned_exposure <- hlab(x$assigned_exposure)
      x$share_of_time_at_home <- paste0(round(100 * x$share_of_time_at_home), "%")
      names(x) <- c("Region", "Assumed true exposure based on", "Time at home", "Homes", "Exposure assigned by", "Estimate below 10 °C", "Estimate at 20 °C or more", "Warm ÷ cold (95% interval)"); dt(x)
    })
  }
}

shinyApp(ui, server)
