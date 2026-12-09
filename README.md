# What a global network of consumer air monitors reveals about indoor air

Analysis code for a study of the public AirGradient network (2019 to October 2026) by Priyanka deSouza (University of Colorado Denver). The study evaluates how well the monitors measure PM2.5, CO2 and NOx against government and research reference monitors, and uses the indoor monitors to compare how homes in different world regions respond to wildfire smoke and the heating season.

An interactive summary of the results is online at https://01a23ca2-3544-e645-c57a-f789c60c5261.share.connect.posit.cloud/. Its source is in `app/`, a Shiny app published on Posit Connect Cloud.

## What is and is not in this repository

The repository holds the analysis scripts and the summary app. It does not hold any data. AirGradient shared the hourly exports and monitor coordinates for this research, and the coordinates are entered by owners and are exact, so they are not published. API keys for EPA AQS, the U.S. Census, NASA FIRMS and OpenAQ are read from text files that are kept out of the repository.

The app only uses the aggregated tables in `app/data/`, which `R/28_export_app_data.R` writes. That script never exports monitor IDs, names, coordinates, census tracts or dissemination areas, drops any group with fewer than five homes or sensors, and pools countries with fewer than ten monitors.

## Running the analysis

The scripts expect the project folder at `~/Downloads/AirGradient`, with the AirGradient exports in `data/raw` and Parquet copies in `data/parquet`. Run them in number order from the `R` folder, for example

```
cd ~/Downloads/AirGradient/R
Rscript 00_add_sensor_models.R 2>&1 | tee log_00.txt
```

In brief, scripts 00 to 01 set up and clean the data, 02 to 08 pair monitors with EPA reference sites and evaluate accuracy and ageing, 09 to 11 compare CO2 with BEACO2N and the NOAA background, 12 to 16 cover smoke days, census tracts, ventilation and household behaviour in North America, 17 and 23 test the NOx index, 18 describes the sites, 19 to 22 extend the evaluation, smoke and heating analyses worldwide, 14b links Canadian homes to dissemination areas, 24 to 27 are sensitivity checks and the comparison with PurpleAir studies, 28 exports the summary tables for the app, and 29 to 31 compare PurpleAir homes from the same years (from a separate PurpleAir hourly archive), measure indoor overheating during heatwaves and test the VOC index on smoke days. All scripts are R. They need the packages DBI, duckdb and sf, and 18a needs the pdftotext command (poppler).

## The summary app

To run the app locally, install the packages `shiny`, `bslib`, `ggplot2` and `DT`, then run `shiny::runApp("app")` from the repository folder.

To publish it on Posit Connect Cloud, create `app/manifest.json` once with `rsconnect::writeManifest(appDir = "app")`, commit it, and in Connect Cloud choose Publish, then Shiny, then this repository with `app/app.R` as the primary file. After rerunning the analysis, run `R/28_export_app_data.R`, which writes straight to `app/data`, then commit and push. The numbers quoted in the app text are read from these tables, so they update automatically. A few fixed facts from the paper (for example the 11 of 12 sensors that read lower after January 2025, and the published study values) are typed into `app/app.R` and only change if those analyses change. Connect Cloud can republish automatically when the repository changes.
