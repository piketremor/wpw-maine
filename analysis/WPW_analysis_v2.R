################################################################################
## WPW probability model — full reanalysis v2
## Noone-Price M.E., Premer M.I., Livingston W.H.
## December 2026
## Runs on Ohio Supercomputer Center (OSC)
##
## Changes from original (MNP_01222025ProbWeevilCode.R):
##   1. All naturally regenerated subplots (not EWP-only)
##   2. EWP TPH as primary density covariate (not TPA.alltrees)
##   3. Water surplus from nf_water_surplus() — 20 m terrain-corrected,
##      plot-specific 3-year window ending at INVYR-1 (Premer 2026)
##   4. Soil covariates from regional 20 m maps (Premer 2026)
##   5. Locations fuzzed 500 m; secretlocs never written to output
################################################################################

## ---- COMMAND-LINE ARGS (passed by SLURM script) ----------------------------
library(argparse)
parser <- ArgumentParser()
parser$add_argument("--tree_csv",    default = "MEFIA_09.26.2024.csv")
parser$add_argument("--cond_csv",    default = "ME_COND.csv")
parser$add_argument("--locs_csv",    default = "secretlocs.csv")
parser$add_argument("--zenodo_ws",   default = "zenodo_ws_v1")
parser$add_argument("--soil_dir",    default = "NF_soil_rasters")
parser$add_argument("--terrain_tif", default = "Maine_2023Stack_v2.tif")
parser$add_argument("--out_dir",     default = "WPW_v2_output")
parser$add_argument("--ncores",      type = "integer", default = 10)
args <- parser$parse_args()

dir.create(args$out_dir, showWarnings = FALSE, recursive = TRUE)
log_path <- file.path(args$out_dir, "run_log.txt")
con <- file(log_path, open = "wt")
sink(con, type = "output"); sink(con, type = "message")
message("WPW analysis v2 — ", Sys.time())
message("Cores: ", args$ncores)

## ---- PACKAGES ---------------------------------------------------------------
pkgs <- c("tidyverse", "plyr", "MASS", "nlme", "VSURF", "randomForest",
          "pROC", "caret", "sf", "terra", "MEForLab", "performance")
for (p in pkgs) {
  if (!requireNamespace(p, quietly = TRUE)) {
    if (p == "MEForLab") remotes::install_github("piketremor/MEForLab")
    else install.packages(p, repos = "https://cloud.r-project.org")
  }
  suppressPackageStartupMessages(library(p, character.only = TRUE))
}

## ---- FIA DATA ---------------------------------------------------------------
message("\n--- FIA data ---")
tree <- read.csv(args$tree_csv)
cond <- read.csv(args$cond_csv)

tree <- tree %>%
  mutate(
    alt.host   = as.numeric(Species %in% c("NS", "JP", "PP", "SC")),
    wvewp      = if_else(Species == "WP" & wv == 1, 1, 0, NA_real_),
    wvalt.host = if_else(alt.host == 1 & wv == 1, 1, 0, NA_real_),
    TPA.wp     = TPA * ewp
  )

excl <- c(14335:14343, 54180:54193, 71867, 71868, 77134:77142,
          80338, 80339, 108068:108077, 110000, 110368:110380,
          110432:110440, 110447:110452, 112017:112019,
          140180:140183, 140711, 140712, 141314:141318,
          142723:142728, 146651, 146752:146782, 147350:147355,
          162791:162810)
tree <- tree[-excl[excl <= nrow(tree)], ]

tree.sub <- plyr::ddply(
  tree, .(uid, INVYR), summarize,
  n_trees      = sum(Tree_Tally),
  BAA.alltrees = sum(BAA),
  BAA.ewp      = sum(BAAWP),
  TPA.alltrees = sum(TPA),
  TPA.ewp      = sum(TPA.wp),
  tot.ewp      = sum(ewp),
  tot.wv       = sum(wv),
  wv.ewp       = sum(wvewp),
  tot.alt.host = sum(alt.host),
  wv.althost   = sum(wvalt.host)
) %>%
  mutate(
    tot.alt.host = replace_na(tot.alt.host, 0),
    perc.alt.host = replace_na(tot.alt.host / n_trees, 0),
    perc.ewp     = replace_na(tot.ewp / n_trees, 0),
    qmd          = sqrt(BAA.alltrees / TPA.alltrees / 0.00454),
    reldnsty     = BAA.alltrees / sqrt(qmd),
    ## Key change: EWP TPH (not TPA.alltrees) is the primary density metric
    TPH.ewp      = TPA.ewp * 2.471,     # TPA → stems/ha
    TPH.alltrees = TPA.alltrees * 2.471,
    BAPHA.ewp    = BAA.ewp * 0.2296,    # ft²/ac → m²/ha
    BAPHA.all    = BAA.alltrees * 0.2296,
    perc.wv.ewp  = replace_na(wv.ewp / tot.wv, 0)
  )

## ---- CONDITION FILTER -------------------------------------------------------
message("--- Condition filter: natural regeneration, all subplots ---")
cond2 <- cond[c(3, 5:7, 26, 44, 46, 48)] %>%
  mutate(STDORGCD = replace_na(STDORGCD, 0)) %>%
  dplyr::filter(INVYR >= 2016) %>%
  distinct() %>%
  na.omit() %>%
  mutate(uid_plt = paste0(UNITCD, ".", COUNTYCD, ".", PLOT)) %>%
  dplyr::select(INVYR, uid_plt, STDORGCD, TRTCD1)

## KEY CHANGE: Keep all natural regeneration subplots regardless of EWP presence
hostsdf <- tree.sub %>%
  left_join(cond2, by = c("uid_plt", "INVYR")) %>%
  dplyr::filter(STDORGCD == 0, TRTCD1 == 0 | TRTCD1 == 40) %>%
  group_by(uid) %>%
  top_n(1, wt = INVYR) %>%
  ungroup() %>%
  mutate(
    wvhosts      = replace_na(wv.ewp + wvalt.host, 0),
    perc.wvhosts = replace_na(wvhosts / tot.wv, 0),
    ## WPW positive: any EWP tree with damage code on this subplot
    weevil.dummy = factor(ifelse(perc.wvhosts > 0, 1, 0))
  )

message(sprintf("Subplots total:    %d", nrow(hostsdf)))
message(sprintf("With EWP:          %d (%.1f%%)",
                sum(hostsdf$tot.ewp > 0), 100*mean(hostsdf$tot.ewp > 0)))
message(sprintf("WPW positive:      %d (%.1f%%)",
                sum(hostsdf$weevil.dummy == 1),
                100*mean(hostsdf$weevil.dummy == 1)))

## ---- LOCATIONS --------------------------------------------------------------
message("--- Locations (raw for extraction, fuzzed for output) ---")
locs_raw <- read.csv(args$locs_csv) %>%
  dplyr::filter(!is.na(lat), !is.na(long), lat > 0)

df <- hostsdf %>%
  left_join(locs_raw, by = "uid") %>%
  dplyr::filter(!is.na(lat), lat > 0) %>%
  distinct()

## Fuzz output coords (500 m radius, seed 2025)
set.seed(2025)
df_sf_utm <- df %>%
  st_as_sf(coords = c("long", "lat"), crs = 4326) %>%
  st_transform(26919)
n  <- nrow(df_sf_utm)
xy <- st_coordinates(df_sf_utm)
a  <- runif(n, 0, 2*pi); r <- sqrt(runif(n)) * 500
fuzz_sf <- st_sfc(mapply(function(x,y,ri,ai)
  st_point(c(x+ri*cos(ai), y+ri*sin(ai))),
  xy[,1], xy[,2], r, a, SIMPLIFY=FALSE), crs=26919) %>%
  st_transform(4326)
df$lat_fuzz  <- st_coordinates(fuzz_sf)[,2]
df$long_fuzz <- st_coordinates(fuzz_sf)[,1]

## Small spatial jitter for GLMM correlation structure (not for maps)
df$lat_jit  <- jitter(df$lat,  amount = 0.001)
df$long_jit <- jitter(df$long, amount = 0.001)

## ---- WATER SURPLUS — nf_water_surplus() ------------------------------------
message("--- Water surplus (Premer 2026) ---")
options(nfws.data_dir = args$zenodo_ws)

ws_input <- df %>%
  transmute(
    id    = uid,
    lat   = lat,
    lon   = long,
    ## 3-year lookback: damage observed at INVYR reflects feeding from prior years
    start = paste0(INVYR - 3, "-01"),
    end   = paste0(INVYR - 1, "-12")
  )

ws_out <- nf_water_surplus(
  ws_input,
  id        = "id",
  start     = "start",
  end       = "end",
  threshold = 5,         # growing season >= 5°C monthly mean
  eto       = "terrain"  # terrain-corrected ET (slope, aspect, shading)
)

## Also get annual surplus for the 30-yr normal period (for comparison)
ws_30yr <- nf_water_surplus(
  df %>% transmute(id = uid, lat = lat, lon = long,
                   start = "1991-01", end = "2020-12"),
  id = "id", start = "start", end = "end",
  threshold = 5, eto = "terrain"
)

df <- df %>%
  left_join(ws_out$summary  %>% rename(uid=id) %>%
              select(uid, ws_annual=ws_annual_mm, ws_gs=ws_gs_mm,
                     gs_deficit_n, ws_total=ws_total_mm), by="uid") %>%
  left_join(ws_30yr$summary %>% rename(uid=id) %>%
              select(uid, ws30_annual=ws_annual_mm, ws30_gs=ws_gs_mm), by="uid")

message(sprintf("WS extracted: %d of %d subplots",
                sum(!is.na(df$ws_annual)), nrow(df)))

## ---- SOIL COVARIATES — 20 m regional maps (Premer 2026) -------------------
message("--- Soil covariates (20 m, Premer 2026) ---")
soil_files <- list.files(args$soil_dir, pattern="\\.tif$", full.names=TRUE)
if (length(soil_files) > 0) {
  soil_stack <- terra::rast(soil_files)
  pts <- terra::vect(df, geom=c("long","lat"), crs="EPSG:4326") %>%
    terra::project(terra::crs(soil_stack))
  soil_ext <- terra::extract(soil_stack, pts, ID=FALSE)
  ## Rename to something recognisable if filenames are verbose
  names(soil_ext) <- gsub("\\.tif$","", basename(soil_files))
  df <- bind_cols(df, soil_ext)
  message(sprintf("Soil variables extracted: %d", ncol(soil_ext)))
} else {
  message("WARNING: No soil rasters in ", args$soil_dir)
}

## ---- TERRAIN COVARIATES — original stack -----------------------------------
message("--- Terrain covariates ---")
if (file.exists(args$terrain_tif)) {
  covs <- terra::rast(args$terrain_tif)
  names(covs) <- c("elevation","tri","tpi","roughness","slope","aspect",
                   "flowdir","tmin","tmean","tmax","dew","vpdmax","vpdmin",
                   "McNab","Bolstad","Profile","Planform","Winds10","Winds50",
                   "SWI","RAD","ppt","Parent","Densic","Lithic","Redox",
                   "Min_depth","WD2000","WD2020","WHC","ex.mg","ex.ca",
                   "ph","dep","ex.k","nit","SWC2")
  pts_t <- terra::vect(df, geom=c("long","lat"), crs="EPSG:4326") %>%
    terra::project(terra::crs(covs))
  terr_ext <- terra::extract(covs, pts_t, ID=FALSE)
  df <- bind_cols(df, terr_ext)
  message("Terrain covariates extracted")
}

## ---- VSURF ------------------------------------------------------------------
message("\n--- VSURF variable selection ---")

## Predictor pool — new WS + new soil + terrain + stand
pred_vars <- c(
  ## Stand
  "TPH.ewp", "TPH.alltrees", "BAPHA.ewp", "BAPHA.all", "perc.ewp", "qmd",
  ## New water surplus (plot-specific window)
  "ws_annual", "ws_gs", "gs_deficit_n",
  ## 30-yr normal WS (for comparison with original approach)
  "ws30_annual", "ws30_gs",
  ## New 20 m soil properties (whatever was extracted)
  grep("^(ph|org|clay|bs|cec|ex_mg|coarse|bulk)", names(df), value=TRUE),
  ## Original terrain
  c("elevation","tri","roughness","slope","aspect","McNab","Bolstad",
    "SWI","RAD","tmin","tmean","tmax","dew","vpdmax","vpdmin","ppt",
    "dep","WHC","SWC2","Winds10","Winds50","ex.k","nit","ex.ca","ex.mg","ph")
) %>%
  unique() %>%
  intersect(names(df))

complete_rows <- complete.cases(df[pred_vars])
preds <- df[complete_rows, pred_vars] %>%
  mutate(across(everything(), as.numeric)) %>%
  randomForest::na.roughfix()
obs   <- df$weevil.dummy[complete_rows]

message(sprintf("VSURF: %d predictors × %d subplots", ncol(preds), nrow(preds)))
message("Running VSURF (parallel, ", args$ncores, " cores)...")

set.seed(2025)
vsurf <- VSURF(preds, obs, parallel=TRUE, ncores=args$ncores)

selected <- pred_vars[vsurf$varselect.pred]
message("Selected: ", paste(selected, collapse=", "))
saveRDS(vsurf, file.path(args$out_dir, "vsurf_result.rds"))
write.csv(data.frame(rank=seq_along(selected), variable=selected),
          file.path(args$out_dir, "vsurf_selected.csv"), row.names=FALSE)

## ---- GLMM -------------------------------------------------------------------
message("\n--- GLMM ---")
mod_df <- df[c("uid","uid_plt","weevil.dummy","lat_jit","long_jit",
               selected)] %>%
  na.omit()
mod_df <- nlme::groupedData(weevil.dummy ~ 1 | uid_plt, data=mod_df)

## Separate stand vs site/climate from VSURF selection
stand_pool <- c("TPH.ewp","TPH.alltrees","BAPHA.ewp","BAPHA.all","perc.ewp","qmd")
stand_sel  <- intersect(selected, stand_pool)
site_sel   <- setdiff(selected, stand_pool)

fit_model <- function(preds_vec, data, label) {
  message("Fitting ", label, ": ", paste(preds_vec, collapse=" + "))
  fmla <- as.formula(paste("weevil.dummy ~", paste(preds_vec, collapse=" + ")))
  tryCatch(
    glmmPQL(fmla, random=~1|uid_plt, data=data,
            correlation=corExp(form=~long_jit+lat_jit, nugget=TRUE),
            family=binomial(link="logit"),
            control=lmeControl(msMaxIter=1000, msMaxEval=1000)),
    error=function(e){message("  FAILED: ",e$message); NULL}
  )
}

## Build models hierarchically: stand → stand+site1 → stand+site1+site2 …
model_list <- list()

## Model D: best stand predictor only
if (length(stand_sel) > 0) {
  model_list[["D"]] <- fit_model(stand_sel[1], mod_df, "D")
}

## Models A/B/C: add site/climate vars one at a time
current <- stand_sel[1]
for (i in seq_along(site_sel)[1:min(4, length(site_sel))]) {
  nm  <- LETTERS[i]
  current <- c(current, site_sel[i])
  model_list[[nm]] <- fit_model(current, mod_df, nm)
}

## ---- EVALUATION -------------------------------------------------------------
message("\n--- Model evaluation ---")
eval_model <- function(mod, data, name) {
  if (is.null(mod)) return(NULL)
  probs <- predict(mod, data, type="response", allow.new.levels=TRUE)
  obs   <- as.numeric(as.character(data$weevil.dummy))
  roc   <- pROC::roc(obs, probs, quiet=TRUE)
  thr   <- pROC::coords(roc,"best","closest.topleft")$threshold
  cm    <- caret::confusionMatrix(factor(ifelse(probs>=thr,1,0)), factor(obs))
  ## VIF
  vif_vals <- tryCatch(performance::check_collinearity(mod)$VIF,
                       error=function(e) NA)
  data.frame(model=name, AUC=as.numeric(roc$auc),
             sensitivity=cm$byClass["Sensitivity"],
             specificity=cm$byClass["Specificity"],
             accuracy=cm$overall["Accuracy"],
             max_VIF=max(vif_vals, na.rm=TRUE), n=nrow(data))
}

results <- bind_rows(
  mapply(eval_model, model_list, list(mod_df), names(model_list),
         SIMPLIFY=FALSE))
print(results)
write.csv(results, file.path(args$out_dir, "model_comparison.csv"),
          row.names=FALSE)

## Preferred model: highest AUC with max VIF < 2.5
preferred <- results %>%
  dplyr::filter(max_VIF < 2.5 | is.na(max_VIF)) %>%
  slice_max(AUC, n=1)
message("Preferred model: ", preferred$model)
best_mod  <- model_list[[preferred$model]]

## Full summary to file
sink()  # release log temporarily
capture.output(summary(best_mod),
               file=file.path(args$out_dir, "best_model_summary.txt"))
sink(con, type="output"); sink(con, type="message")

## Standardized coefficients
best_preds <- all.vars(formula(best_mod))[-1]
mod_df_std <- mod_df
for (v in best_preds) if (is.numeric(mod_df[[v]])) {
  mod_df_std[[paste0(v,"_z")]] <- as.numeric(scale(mod_df[[v]]))
}
std_preds <- paste0(best_preds[best_preds %in% names(mod_df_std) |
                                  paste0(best_preds,"_z") %in% names(mod_df_std)],
                    ifelse(paste0(best_preds,"_z") %in% names(mod_df_std),"_z",""))
std_preds <- intersect(std_preds, names(mod_df_std))
if (length(std_preds) > 0) {
  mod_std <- fit_model(std_preds, mod_df_std, "standardized")
  if (!is.null(mod_std)) {
    capture.output(summary(mod_std)$tTable,
                   file=file.path(args$out_dir, "standardized_coefficients.txt"))
    message("Standardized coefficients saved")
  }
}

## ---- SAVE ANALYSIS DATASET (FUZZED COORDS ONLY) ----------------------------
message("\n--- Saving output dataset ---")
df_out <- df %>%
  dplyr::select(uid, uid_plt, INVYR,
                weevil.dummy, TPH.ewp, TPH.alltrees, perc.ewp, qmd,
                ws_annual, ws_gs, gs_deficit_n, ws30_annual,
                any_of(c("elevation","tmin","dew","SWC2",
                         grep("^(ph|org|clay|bs|cec)",
                              names(df), value=TRUE))),
                lat_fuzz, long_fuzz) %>%     # fuzzed only — no raw coords
  mutate(weevil.dummy = as.integer(as.character(weevil.dummy)))

write.csv(df_out, file.path(args$out_dir, "WPW_subplot_data_fuzzed.csv"),
          row.names=FALSE)

message("\nDone: ", Sys.time())
message("Results in: ", args$out_dir)
sink()
