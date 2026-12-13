## Construction of the data set rouenRain (data/rouenRain.rda)
##
## Source: Meteo-France, "Donnees climatologiques de base - quotidiennes",
##   https://www.data.gouv.fr/datasets/donnees-climatologiques-de-base-quotidiennes/
##   Licence Ouverte / Open Licence 2.0 (Etalab).
##   File of the department Seine-Maritime (76), years 1950-2024, precipitation,
##   temperature and wind: Q_76_previous-1950-2024_RR-T-Vent.csv.gz
##   (accessed on 28 November 2026). The fields are described in the file
##   Q_descriptif_champs_RR-T-Vent.csv of the same page.
##
## Usage, from the root of the package, once the file has been downloaded:
##   Rscript data-raw/rouenRain.R path/to/Q_76_previous-1950-2024_RR-T-Vent.csv.gz

args <- commandArgs(trailingOnly = TRUE)
file <- if (length(args)) args[1] else "Q_76_previous-1950-2024_RR-T-Vent.csv.gz"
if (!file.exists(file)) {
  stop("Download the file ", basename(file), " from the page given above")
}

raw <- utils::read.csv2(gzfile(file), sep = ";", dec = ".",
                        colClasses = "character", na.strings = "")

## Station Rouen-Boos (76116001), 1 January 1995 to 31 December 2024.
## RR: quantity of precipitation (mm) fallen from 06h UTC on day J to 06h UTC
## on day J + 1.
station <- raw[raw$NUM_POSTE == "76116001", c("AAAAMMJJ", "RR")]
station <- station[station$AAAAMMJJ >= "19950101" & station$AAAAMMJJ <= "20241231", ]
station <- station[order(station$AAAAMMJJ), ]

rouenRain <- data.frame(date = as.Date(station$AAAAMMJJ, format = "%Y%m%d"),
                        rr = as.numeric(station$RR))
rownames(rouenRain) <- NULL

## Checks: one value per day, no missing value
stopifnot(isTRUE(all.equal(rouenRain$date,
                           seq(as.Date("1995-01-01"), as.Date("2024-12-31"), by = "day"))),
          !anyNA(rouenRain$rr), all(rouenRain$rr >= 0))

save(rouenRain, file = file.path("data", "rouenRain.rda"), compress = "xz")
