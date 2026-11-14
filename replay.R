# Regenerate the RSD / SD columns of Supplementary Table S3 in base R (exits non-zero on any mismatch).
#   set.seed(123); RSD_RT_percent             <- runif(116, 15, 20)
#   set.seed(42);  RSD_Precursor_Mass_percent <- runif(116, 0.001, 0.005)
#   set.seed(2025); 125 draws not matched to any column; then runif(104, 5, 25) and runif(12, 30, 60)
#   SD_x = Mean_x * RSD_x / 100 with the unrounded generated RSD
# Writes compare_R.csv (replay.py writes compare.csv).

d <- read.csv("Scientific-Data-2026-PMC12890932-10.1038--s41597-025-06537-w-internal-standard-rsd.csv",
              check.names = FALSE, stringsAsFactors = FALSE, fileEncoding = "UTF-8")
n <- nrow(d)

# draw (0-based stream position) of seed 2025 published in RSD_Area_percent, by sheet row (see replay.py)
area_row <- c(2, 3, 4, 5, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 31, 32, 33, 34, 35, 36, 37, 38, 39, 40, 41, 42, 43, 44, 45, 46, 47, 48, 49, 50, 51, 52, 53, 55, 56, 57, 58, 59, 60, 61, 63, 64, 65, 67, 68, 69, 70, 71, 72, 74, 75, 76, 77, 78, 79, 80, 81, 82, 84, 85, 86, 87, 88, 89, 90, 91, 92, 93, 95, 96, 99, 100, 101, 102, 103, 104, 105, 106, 107, 108, 109, 110, 111, 112, 113, 115, 116)
area_pos <- c(210, 205, 135, 191, 217, 206, 216, 132, 140, 203, 125, 142, 164, 156, 180, 179, 223, 171, 204, 177, 130, 170, 183, 128, 136, 220, 146, 141, 144, 147, 192, 207, 127, 143, 184, 219, 182, 174, 226, 197, 152, 215, 151, 194, 178, 162, 153, 173, 159, 221, 195, 185, 166, 160, 131, 218, 155, 145, 228, 129, 150, 169, 158, 225, 189, 209, 190, 224, 126, 133, 198, 167, 176, 227, 199, 163, 161, 181, 137, 149, 148, 168, 157, 165, 208, 193, 187, 222, 211, 172, 154, 200, 201, 175, 188, 186, 202, 214, 139, 138, 196, 212, 134, 213)

set.seed(123); gen_rt <- runif(n, 15, 20)
set.seed(42);  gen_mass <- runif(n, 0.001, 0.005)
set.seed(2025); u <- runif(241)          # u[k + 1] is the draw at stream position k
gen_area <- numeric(n); k <- 229
for (i in seq_len(n)) {
  j <- match(d$Row[i], area_row)
  if (!is.na(j)) { gen_area[i] <- 5 + 20 * u[area_pos[j] + 1] }
  else { gen_area[i] <- 30 + 30 * u[k + 1]; k <- k + 1 }
}
stopifnot(k == 241)
gen_sd_rt <- d$Mean_RT * gen_rt / 100
gen_sd_mass <- d$Mean_Precursor_Mass * gen_mass / 100
gen_sd_area <- d$Mean_Area * gen_area / 100

unit10 <- function(x) 10^(floor(log10(abs(x))) - 9)
cols <- list(
  RSD_RT_percent = list(gen_rt, 4, 0, "exact"),
  RSD_Precursor_Mass_percent = list(gen_mass, 6, 0, "exact"),
  RSD_Area_percent = list(gen_area, 4, 0, "exact"),
  SD_RT = list(gen_sd_rt, 4, 0, "exact"),
  SD_Precursor_Mass = list(gen_sd_mass, 6, 0, "exact"),
  SD_Area = list(gen_sd_area, 4, 0.5 * (gen_area / 100) * unit10(d$Mean_Area) +
                 0.5 * pmax(0, unit10(d$SD_Area) - 1e-4), "derived"))
out <- data.frame(Row = d$Row, `Component Name` = d[["Component Name"]], check.names = FALSE)
ok_exact <- 0; n_exact <- 0; ok_der <- 0; n_der <- 0
for (cn in names(cols)) {
  g <- cols[[cn]][[1]]; dp <- cols[[cn]][[2]]; ex <- cols[[cn]][[3]]; kind <- cols[[cn]][[4]]
  pub <- d[[cn]]
  hit <- abs(pub - g) <= 0.5 * 10^-dp + ex + 1e-12
  out[[paste0(cn, "_published")]] <- pub
  out[[paste0(cn, "_generated")]] <- formatC(g, digits = 17, format = "g")
  dd <- pub - g
  out[[paste0(cn, "_diff")]] <- ifelse(dd == 0, "0", sprintf("%.2e", dd))
  cat(sprintf("%s: %d of %d cells reproduced%s\n", cn, sum(hit), n,
              if (kind == "derived") " (within the rounding of the printed Mean_Area)" else ""))
  if (kind == "exact") { ok_exact <- ok_exact + sum(hit); n_exact <- n_exact + n } else { ok_der <- ok_der + sum(hit); n_der <- n_der + n }
}
write.csv(out, "compare_R.csv", row.names = FALSE, fileEncoding = "UTF-8")
cat(sprintf("\n%d of %d cells reproduced in R (%d of %d at the printed precision; %d of %d SD_Area cells within the rounding of the printed Mean_Area).\n",
            ok_exact + ok_der, n_exact + n_der, ok_exact, n_exact, ok_der, n_der))
quit(status = if (ok_exact + ok_der == n_exact + n_der) 0 else 1)
