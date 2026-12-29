# Builds the files that users download from GitHub: downloads/<pkg>_<version>.tar.gz, downloads/<pkg>_<version>.zip (Windows)
# and manual/omniml-functions.html. Run from the package root on Linux or macOS: Rscript data-raw/build_release.R
# On Windows, `R CMD INSTALL --build omniml_<version>.tar.gz` makes the .zip directly.
stopifnot(file.exists("DESCRIPTION"), .Platform$OS.type == "unix")
d <- read.dcf("DESCRIPTION")[1, ]; pkg <- d[["Package"]]; ver <- d[["Version"]]; root <- getwd(); tar <- paste0(pkg, "_", ver, ".tar.gz"); zip <- paste0(pkg, "_", ver, ".zip")
R <- function(...) if (system2(file.path(R.home("bin"), "R"), c("CMD", ...)) != 0) stop("R CMD ", ..1, " failed.")
w <- tempfile("release"); dir.create(w); setwd(w)
R("build", shQuote(root)); lib <- file.path(w, "lib"); dir.create(lib); R("INSTALL", "--no-test-load", "-l", shQuote(lib), tar)

# The package has no compiled code, so an installed copy differs between systems only in the platform field.
inst <- file.path(lib, pkg); f <- file.path(inst, "DESCRIPTION"); x <- readLines(f, encoding = "UTF-8"); i <- grep("^Built:", x); x[i] <- sub("; *unix *$", "; windows", x[i]); stopifnot(grepl("; windows$", x[i])); writeLines(x, f, useBytes = TRUE)
f <- file.path(inst, "Meta", "package.rds"); p <- readRDS(f); p$Built$OStype <- "windows"; p$DESCRIPTION[["Built"]] <- sub("; *unix *$", "; windows", p$DESCRIPTION[["Built"]]); saveRDS(p, f)
stopifnot(!dir.exists(file.path(inst, "libs")))
a <- sort(list.files(inst, recursive = TRUE, all.files = TRUE)); a <- setdiff(a, "MD5"); writeLines(paste0(tools::md5sum(file.path(inst, a)), " *", a), file.path(inst, "MD5"))
setwd(lib); if (utils::zip(file.path(w, zip), pkg, flags = "-r9Xq") != 0) stop("zip failed."); setwd(root)

dir.create("downloads", FALSE); dir.create("manual", FALSE); unlink(list.files("downloads", paste0("^", pkg, "_"), full.names = TRUE)); stopifnot(file.copy(file.path(w, c(tar, zip)), "downloads", overwrite = TRUE))
stopifnot(file.copy(file.path(inst, "manual", "omniml-functions.html"), "manual/omniml-functions.html", overwrite = TRUE))
cat("Built", tar, "and", zip, "\nCheck that _config.yml, README.md and README.ko.md name version", ver, "\n")
