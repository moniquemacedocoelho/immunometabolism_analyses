# Adipokines, fat mass and age in Governador Valadares, Brazil
# Run from the project root with Rscript valadares_analysis.R (R >= 4.1).
# Place the five original workbooks and the private record_review.csv file in raw_data/.
# Keep raw_data/ and derived_data/ out of the public repository.
# Tables and TIFF figures are written to results/.

packages <- c("readxl", "dplyr", "tidyr", "stringr", "purrr", "ggplot2", "patchwork",
             "sandwich", "lmtest", "emmeans", "mgcv", "ggrepel", "scales", "segmented")
missing_packages <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) {
  stop("Install the missing R packages: ", paste(missing_packages, collapse = ", "), call. = FALSE)
}
invisible(lapply(packages, library, character.only = TRUE))

select <- dplyr::select

RAW_DIR <- Sys.getenv("VALADARES_RAW_DIR", Sys.getenv("LEPTINA_DADOS", "raw_data"))
DERIVED_DIR <- Sys.getenv("VALADARES_DERIVED_DIR", Sys.getenv("LEPTINA_SAIDA", "derived_data"))
RESULTS_DIR <- Sys.getenv("VALADARES_RESULTS_DIR", Sys.getenv("LEPTINA_RESULTADOS", "results"))
input_path <- function(name) file.path(RAW_DIR, name)
input_files <- c("Banco de dados completo Tati.xlsx", "BANCO DE DADOS POLYANA 2.0.xls",
              "ADIPOCINAS com absorbância 17.02.16.xls",
              "BANCO DE DADOS PROJETO ENVELHECIMENTO SAUDÁVEL CASA UNIMED.xlsx",
              "Luminex JUAN.xlsx")
missing_files <- input_files[!file.exists(input_path(input_files))]
if (length(missing_files)) stop("Missing files in ", RAW_DIR, ": ", paste(missing_files, collapse = ", "))
dir.create(DERIVED_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(RESULTS_DIR, showWarnings = FALSE, recursive = TRUE)

log_txt <- character()
log_message <- function(...) {
  msg <- paste0(...)
  log_txt <<- c(log_txt, msg)
  message(msg)
}
check_data <- function(cond, msg) {
  log_message(if (isTRUE(cond)) "[OK]    " else "[FAILED] ", msg)
  invisible(cond)
}
num <- function(x) suppressWarnings(as.numeric(x))

# Participant IDs and adipokines from the study registry
registry <- read_excel(input_path("Banco de dados completo Tati.xlsx"), sheet = 1) |>
  filter(!is.na(`N° ID projeto`)) |>
  transmute(
    id         = as.integer(`N° ID projeto`),
    sex       = factor(Sexo, levels = c(1, 2), labels = c("Female", "Male")),
    age      = num(Age),
    age_group_orig = Grupos,
    leptin_registry   = num(`Leptin (pg/ml)`),
    resistin_registry = num(`Resistin (pg/ml)`),
    il4_elisa  = num(`IL-4 (pg/ml)`),
    il10_elisa = num(`IL-!0`),
    ifng_elisa = num(IFN),
    il17_elisa = num(`IL-17`)
  )
check_data(nrow(registry) == 54 && !anyDuplicated(registry$id), "Registry contains 54 participants with unique IDs")

# Anthropometry and ELISA well codes
poly_raw <- read_excel(input_path("BANCO DE DADOS POLYANA 2.0.xls"), sheet = 1)
names(poly_raw) <- str_trim(names(poly_raw))
poly <- poly_raw |>
  filter(!is.na(`N° ID`)) |>
  transmute(
    id      = as.integer(num(`N° ID`)) - 1000L,
    sex_poly = num(Sexo),
    weight    = num(P),
    height  = num(A),
    bmi     = num(BMI),
    body_fat_pct = num(Fatmass),          # Body fat percentage estimated from skinfolds
    waist = num(Waist.circunference),
    hip = num(CQ),
    whr     = num(RelationWH),
    pct     = rowMeans(cbind(num(`PCT 1`), num(PCT2), num(PCT3)), na.rm = TRUE), # Triceps skinfold thickness
    elisa_well_code = str_to_lower(str_trim(ELISAS))
  ) |>
  mutate(fat_mass_kg = weight * body_fat_pct / 100,
         pct = ifelse(is.nan(pct), NA, pct))

check_data(setequal(poly$id, registry$id) && !anyDuplicated(poly$id) && nrow(poly) == 54, "Polyana contains the same 54 unique IDs as the registry")
height_by_sex <- tapply(poly$height, poly$sex_poly, median, na.rm = TRUE)
check_data(height_by_sex["2"] - height_by_sex["1"] > 0.08,
        sprintf("Median height is greater in men than women (%.2f vs %.2f m)", height_by_sex["2"], height_by_sex["1"]))

# Adipokine concentrations from the assay plates
# Well 7c is column 7, row C. The plates use columns 3 through 9.
read_plate <- function(sheet_name, cell_range) {
  m <- read_excel(input_path("ADIPOCINAS com absorbância 17.02.16.xls"), sheet = sheet_name,
                  range = cell_range, col_names = FALSE, .name_repair = "minimal")
  as.matrix(sapply(m, num))
}
plate_adipo <- read_plate("Adiponectina_Poly", "O13:U20")
plate_res   <- read_plate("Resistina_Poly",    "M12:S19")
plate_lep   <- read_plate("Leptina_Poly",      "O16:U23")
well_value <- function(plate, code) {
  col <- as.integer(str_extract(code, "^[0-9]+")) - 2L
  row_index <- match(str_extract(code, "[a-h]$"), letters[1:8])
  plate[cbind(row_index, col)]
}
poly <- poly |>
  mutate(adiponectin = well_value(plate_adipo, elisa_well_code),
         resistin_plate = well_value(plate_res, elisa_well_code),
         leptin_plate   = well_value(plate_lep, elisa_well_code))

# CASA UNIMED questionnaire and laboratory results
# Questionnaire responses align with participant IDs.
# The anthropometry and laboratory rows are offset in this workbook.
# Match weight, waist and hip circumference to the Polyana records to recover the laboratory IDs.
uni <- read_excel(input_path("BANCO DE DADOS PROJETO ENVELHECIMENTO SAUDÁVEL CASA UNIMED.xlsx"), sheet = 1)
uni <- uni[!is.na(uni$`N° ID projeto`), ]

questionnaire <- uni |>
  transmute(
    id = as.integer(`N° ID projeto`),
    sex_uni = num(Sexo),
    education = num(Escolaridade),
    income = num(`Renda Fam. Total`),
    hypertension = num(HAS) == 1,
    dm  = num(DM) == 1,
    high_triglycerides = num(`TGL Alto`) == 1,
    high_cholesterol = num(Colest.) == 1,
    smoker = num(Fumante) == 1,
    self_rated_health = num(Class.Saúde),
    alcohol_frequency = num(`Beb. Alcool_freq`),
    regular_medication = num(Med.I) == 1,
    medications = str_to_lower(coalesce(as.character(`Med. II`), "")),
    other_conditions = as.character(Outras_doenças),
    sleeps_well = num(`Quest. 3.7`) == 1,
    sleep_hours = ifelse(num(`Quest. 3.7.1`) > 0, num(`Quest. 3.7.1`) / 60, NA),
    exercises = num(`Quest. 3.8`) == 1,
    tv_category = num(Quest.3.9),          # TV time categories in hours: 1 (<1), 2 (1–2), 3 (3–4), 4 (4–5), 5 (>6)
    poor_physical_health_days = num(`Quest. III.2`),   # Days of poor physical health in the past month
    visits_past_year = num(`Quest. III.3`),
    hospitalized_past_year = num(Quest.III.4) > 0
  ) |>
  mutate(
    statin   = str_detect(medications, "statina|vastatina|sinva|atorva|atrofast|rusova|rosuva|liptor|lipitor|sivalip|cristor|\\bsimb\\b"),
    antihypertensive= str_detect(medications, "losart|lotar|hidroclor|hridroclor|natrilix|indap|atenol|carvedil|enalapril|captopril|lisinopril|valtan|diov|atacand|furosem|espironol|adactone|nimodip|alogepino|anlodip|rebaten|press[aã]o alta|naprix|lozic|higiontom|caltren|caltrin"),
    antidiabetic   = str_detect(medications, "metformin|glifag|glivage|insulin|diamicron|diabetes"),
    corticosteroid = str_detect(medications, "prednis"),
    sex_hormone= str_detect(medications, "yasmin|climene"),
    levothyroxine  = str_detect(medications, "levotirox|puran|sintr[oó]ide|lev[oó]ide"),
    psychotropic = str_detect(medications, "rivotril|amitript|mirtaz|pristi|exodus|sitdopran|somalium|depress"),
    n_medications = ifelse(medications == "" | str_detect(medications, "^n[aã]o sabe"), 0,
                        str_count(medications, ",") + 1)
  ) |>
  select(-medications)

# Assign laboratory results only when all three measurements identify a unique participant.
matched_id <- map_int(seq_len(nrow(uni)), function(i) {
  h <- which(poly$weight == num(uni$P[i]) & poly$waist == num(uni$CC[i]) & poly$hip == num(uni$CQ[i]))
  if (length(h) == 1) poly$id[h] else NA_integer_
})
check_data(sum(!is.na(matched_id)) == 53 && !anyDuplicated(na.omit(matched_id)),
        sprintf("Laboratory records matched to a unique participant: %d of 54", sum(!is.na(matched_id))))

i0 <- which(names(uni) == "Albumin")
i1 <- which(names(uni) == "B12_Vitamin")
lab_tests <- uni[, i0:i1]
names(lab_tests) <- c("albumin","leukocytes","basophils_pct","basophils_abs","eosinophils_pct","eosinophils_abs",
                   "myelocytes_pct","myelocytes_abs","metamyelocytes_pct","metamyelocytes_abs",
                   "bands_pct","bands_abs","neutrophils_pct","neutrophils_abs",
                   "lymphocytes_pct","lymphocytes_abs","monocytes_pct","monocytes_abs",
                   "atypical_lymphocytes_pct","atypical_lymphocytes_abs","erythrocytes","hemoglobin","hematocrit",
                   "mcv","mch","mchc","rdw","platelets","cbc_result",
                   "total_cholesterol","hdl","ldl","vldl","chloride","magnesium","potassium","vit_b12")
lab_tests <- lab_tests |>
  select(-cbc_result, -starts_with("myelocytes"), -starts_with("metamyelocytes"), -starts_with("atypical_lymphocytes")) |>
  mutate(across(everything(), num)) |>
  mutate(id = matched_id, nlr = neutrophils_abs / lymphocytes_abs) |>
  filter(!is.na(id))

# Read the record corrections and exclusion flags from a private CSV.
# Columns: action, id, corrected_id. Only ID corrections need a corrected_id.
record_review <- read.csv(input_path("record_review.csv"))
stopifnot(all(c("action", "id", "corrected_id") %in% names(record_review)),
          all(record_review$action %in% c("correct_luminex_id", "clinical_exclusion", "luminex_failure")),
          !anyNA(record_review$id))
id_corrections <- filter(record_review, action == "correct_luminex_id")
stopifnot(!anyDuplicated(id_corrections$id), !anyNA(id_corrections$corrected_id))

# Luminex measurements from the original "dados" worksheet. Empty cells indicate values below detection.
lum <- read_excel(input_path("Luminex JUAN.xlsx"), sheet = "dados")
names(lum) <- str_trim(names(lum))
lum <- lum |>
  mutate(id = as.integer(str_remove(`Identificação`, "HA")),
         id = coalesce(as.integer(id_corrections$corrected_id[match(id, id_corrections$id)]), id)) |>
  select(id, age_lum = `Age (years)`, `IL-2`:`FGF basic`) |>
  mutate(across(-id, num))
luminex_names <- c("IL-2"="IL2","IL-4"="IL4","IL-5"="IL5","IL-7"="IL7","IL-9"="IL9","IL-10"="IL10",
               "IL-13"="IL13","IL-15"="IL15","GM-CSF"="GMCSF","Eotaxin"="CCL11","G-CSF"="GCSF",
               "IFN-gamma"="IFNG","IL-1 beta"="IL1B","IL-1ra"="IL1RA","IL-6"="IL6","TNF-alpha"="TNF",
               "CXCL-8"="CXCL8","IL-12(p70)"="IL12P70","IL-17A"="IL17A","CXCL-10"="CXCL10",
               "CCL-2"="CCL2","CCL-3"="CCL3","CCL-4"="CCL4","PDGF"="PDGFBB","CCL-5"="CCL5",
               "VEGF"="VEGF","FGF basic"="FGF2")
names(lum)[names(lum) %in% names(luminex_names)] <- paste0("lum_", luminex_names[names(lum)[names(lum) %in% names(luminex_names)]])
check_data(all(lum$id %in% registry$id) && nrow(lum) == 40, "All 40 Luminex participants appear in the registry")

# Merge participant records
# Study IDs flagged for clinical exclusion during data review
clinical_exclusion_ids <- record_review$id[record_review$action == "clinical_exclusion"]
stopifnot(all(clinical_exclusion_ids %in% registry$id))

stopifnot(!anyDuplicated(registry$id), !anyDuplicated(poly$id), !anyDuplicated(questionnaire$id),
          !anyDuplicated(lab_tests$id), !anyDuplicated(lum$id))

study_data <- registry |>
  left_join(poly, by = "id") |>
  left_join(questionnaire, by = "id") |>
  left_join(lab_tests, by = "id") |>
  left_join(lum, by = "id") |>
  mutate(
    age_group = cut(age, c(-Inf, 60, 75, Inf), labels = c("40-60", "61-75", ">75")),
    leptin = leptin_plate,
    resistin = resistin_plate,
    leptin_per_kg_fat = leptin / fat_mass_kg,
    leptin_adiponectin_ratio = leptin / adiponectin,
    exclusion_reason = case_when(
      age < 40 ~ "age < 40",
      id %in% clinical_exclusion_ids ~ "clinical exclusion",
      TRUE ~ NA_character_),
    primary_analysis = is.na(exclusion_reason),
    has_luminex = id %in% lum$id
  )

check_data(all(study_data$sex_poly == as.integer(study_data$sex), na.rm = TRUE) &&
        all(study_data$sex_uni == as.integer(study_data$sex), na.rm = TRUE), "Sex agrees across the three workbooks")
check_data(all(abs(study_data$leptin - study_data$leptin_registry) < 0.01),   "Plate and registry leptin values agree for all 54 participants")
check_data(all(abs(study_data$resistin - study_data$resistin_registry) < 0.01), "Plate and registry resistin values agree for all 54 participants")
check_data(n_distinct(study_data$adiponectin) == 54, "Reconstructed adiponectin concentrations have 54 distinct values")
check_data(all(as.character(study_data$age_group) == recode(study_data$age_group_orig, "40-60"="40-60","61-75"="61-75","76-90"=">75")),
        "Age-derived groups agree with the workbook groups")
hb <- tapply(study_data$hemoglobin, study_data$sex, median, na.rm = TRUE)
log_message(sprintf("[INFO]  Matched hemoglobin medians: women %.1f, men %.1f g/dL", hb[1], hb[2]))
log_message(sprintf("[INFO]  Primary analysis: %d participants (%s); with Luminex measurements: %d",
              sum(study_data$primary_analysis),
              paste(names(table(study_data$age_group[study_data$primary_analysis])), table(study_data$age_group[study_data$primary_analysis]), sep = ": ", collapse = ", "),
              sum(study_data$primary_analysis & study_data$has_luminex)))

study_data <- study_data |> select(-leptin_registry, -resistin_registry, -leptin_plate, -resistin_plate,
                         -sex_poly, -sex_uni, -age_group_orig, -age_lum)

write.csv(study_data, file.path(DERIVED_DIR, "clean_dataset.csv"), row.names = FALSE, na = "")
saveRDS(study_data, file.path(DERIVED_DIR, "clean_dataset.rds"))
writeLines(log_txt, file.path(DERIVED_DIR, "validation_checks.txt"))

data_dictionary <- tibble(variable = names(study_data)) |>
  mutate(source = case_when(
    variable %in% c("id","sex","age","age_group","il4_elisa","il10_elisa","ifng_elisa","il17_elisa") ~ "Banco de dados completo Tati",
    variable %in% c("weight","height","bmi","body_fat_pct","fat_mass_kg","waist","hip","whr","pct","elisa_well_code") ~ "BANCO DE DADOS POLYANA 2.0",
    variable %in% c("leptin","resistin","adiponectin") ~ "ADIPOCINAS com absorbância 17.02.16 (matched by well code)",
    str_starts(variable, "lum_") ~ "Luminex JUAN, worksheet 'dados' (blank indicates below detection)",
    variable %in% names(lab_tests) ~ "CASA UNIMED laboratory results matched by anthropometry",
    variable %in% names(questionnaire) ~ "CASA UNIMED questionnaire",
    TRUE ~ "Derived in this script"))
write.csv(data_dictionary, file.path(DERIVED_DIR, "data_dictionary.csv"), row.names = FALSE)
message("Dataset saved to ", normalizePath(DERIVED_DIR))

set.seed(2026)
dir.create(file.path(RESULTS_DIR, "tables"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(RESULTS_DIR, "figures"), recursive = TRUE, showWarnings = FALSE)
save_table <- function(x, name) write.csv(x, file.path(RESULTS_DIR, "tables", paste0(name, ".csv")), row.names = FALSE, na = "")
save_figure <- function(p, name, w = 7, h = 5) {
  # Manuscript figures use 300 dpi TIFFs with LZW compression and a white background.
  ggsave(file.path(RESULTS_DIR, "figures", paste0(name, ".tiff")), p, width = w, height = h, dpi = 300,
         bg = "white", device = "tiff", compression = "lzw")
}

all_participants <- study_data |>
  mutate(age_group = factor(age_group, levels = c("40-60", "61-75", ">75")))
d <- filter(all_participants, primary_analysis)
stopifnot(nrow(d) == 47, all(table(d$age_group) == c(16, 16, 15)))

# Plot colors and labels
group_colors <- c("40-60" = "#4D4D4D", "61-75" = "#E8590C", ">75" = "#2B8A3E")
sex_colors  <- c("Female" = "#2E5C9E", "Male" = "#C9488A")
purple <- "#5E3C99"; orange <- "#E66101"; mid_color <- "#F7F7F7"
plot_sex <- function(x) factor(x, levels = c("Female", "Male"), labels = c("Female", "Male"))
plot_theme <- theme_classic(base_size = 11, base_family = "serif") +
  theme(text = element_text(colour = "black", family = "serif"),
        axis.text = element_text(colour = "black"), axis.title = element_text(colour = "black"),
        axis.line = element_line(colour = "black", linewidth = .4), axis.ticks = element_line(colour = "black"),
        strip.background = element_blank(), strip.text = element_text(colour = "black", face = "bold"),
        legend.text = element_text(colour = "black"), legend.title = element_text(colour = "black"),
        legend.position = "bottom", plot.title = element_text(face = "bold", size = 12, colour = "black"),
        plot.subtitle = element_text(colour = "black"), plot.caption = element_text(colour = "black", hjust = 0))
theme_set(plot_theme)
update_geom_defaults("text", list(family = "serif", colour = "black"))
fmt_p_en <- function(p) ifelse(p < 0.001, "<0.001", formatC(p, format = "f", digits = 3))

fmt_p <- function(p) ifelse(is.na(p), NA, ifelse(p < 0.001, "<0.001", formatC(p, format = "f", digits = 3, decimal.mark = ".")))

# Omnibus Wald test for age group with HC3 robust standard errors
robust_group_p <- function(m, term = "^age_group") {
  b <- coef(m); idx <- grep(term, names(b)); idx <- idx[!grepl(":", names(b)[idx])]
  V <- sandwich::vcovHC(m, type = "HC3")[idx, idx, drop = FALSE]
  W <- tryCatch(as.numeric(t(b[idx]) %*% solve(V) %*% b[idx]), error = function(e) NA_real_)
  pf(W / length(idx), length(idx), df.residual(m), lower.tail = FALSE)
}
# Age-group contrasts as ratios of geometric means with robust 95% confidence intervals
group_contrasts <- function(m) {
  em <- emmeans(m, ~ age_group, vcov. = sandwich::vcovHC(m, type = "HC3"))
  ct <- contrast(em, method = "trt.vs.ctrl", ref = 1, adjust = "none")
  s  <- summary(ct, infer = TRUE)
  tibble(comparison = c("61-75 vs 40-60", ">75 vs 40-60"),
         dif_pct = (exp(s$estimate) - 1) * 100,
         ci_low  = (exp(s$lower.CL) - 1) * 100,
         ci_high  = (exp(s$upper.CL) - 1) * 100,
         p = s$p.value)
}

# Table 1. Participant characteristics
desc_num <- function(x) sprintf("%.1f (%.1f-%.1f)", median(x, na.rm = TRUE),
                                quantile(x, .25, na.rm = TRUE), quantile(x, .75, na.rm = TRUE))
desc_cat <- function(x) sprintf("%d (%.0f%%)", sum(x, na.rm = TRUE), 100 * mean(x, na.rm = TRUE))
vars_num <- c(age = "Age (years)", bmi = "BMI (kg/m²)", waist = "Waist circumference (cm)", whr = "Waist-to-hip ratio",
              body_fat_pct = "Body fat (%)", fat_mass_kg = "Fat mass (kg)", pct = "Triceps skinfold thickness (mm)",
              n_medications = "Number of medications", education = "Education (years)", income = "Household income (BRL)",
              sleep_hours = "Sleep (hours/night)", poor_physical_health_days = "Days of poor physical health in the past month",
              visits_past_year = "Medical visits in the past year")
vars_num <- c(vars_num, weight = "Weight (kg)", height = "Height (m)",
              leukocytes = "Leukocytes", neutrophils_abs = "Neutrophils",
              lymphocytes_abs = "Lymphocytes", monocytes_abs = "Monocytes", eosinophils_abs = "Eosinophils",
              nlr = "Neutrophil-to-lymphocyte ratio", hemoglobin = "Hemoglobin", platelets = "Platelets",
              total_cholesterol = "Total cholesterol", hdl = "HDL", ldl = "LDL",
              albumin = "Albumin", vit_b12 = "Vitamin B12")
vars_cat <- c(female = "Female sex", hypertension = "Hypertension", dm = "Diabetes", high_cholesterol = "High cholesterol",
              smoker = "Smoker", statin = "Statin use", antihypertensive = "Antihypertensive use",
              antidiabetic = "Antidiabetic medication use", sex_hormone = "Sex hormone use", levothyroxine = "Levothyroxine use",
              psychotropic = "Psychotropic medication use", exercises = "Exercises", sleeps_well = "Reports sleeping well",
              good_health = "Very good or good self-rated health", hospitalized_past_year = "Hospitalized in the past year")
vars_cat <- c(vars_cat, high_triglycerides = "High triglycerides", regular_medication = "Regular medication use",
              tv_3h = "Watches television for at least 3 hours/day")
d_t1 <- mutate(d, female = sex == "Female",
               good_health = if_else(is.na(self_rated_health), NA, self_rated_health %in% c(1, 2)),
               tv_3h = tv_category >= 3)
tab1 <- bind_rows(
  map_dfr(names(vars_num), function(v) {
    tibble(variable = vars_num[[v]], Total = desc_num(d_t1[[v]]),
           `40-60` = desc_num(d_t1[[v]][d_t1$age_group == "40-60"]),
           `61-75` = desc_num(d_t1[[v]][d_t1$age_group == "61-75"]),
           `>75`   = desc_num(d_t1[[v]][d_t1$age_group == ">75"]),
           test = "Kruskal-Wallis", p = fmt_p(kruskal.test(d_t1[[v]] ~ d_t1$age_group)$p.value))
  }),
  map_dfr(names(vars_cat), function(v) {
    tibble(variable = vars_cat[[v]], Total = desc_cat(d_t1[[v]]),
           `40-60` = desc_cat(d_t1[[v]][d_t1$age_group == "40-60"]),
           `61-75` = desc_cat(d_t1[[v]][d_t1$age_group == "61-75"]),
           `>75`   = desc_cat(d_t1[[v]][d_t1$age_group == ">75"]),
           test = "Fisher", p = fmt_p(tryCatch(fisher.test(table(d_t1$age_group, d_t1[[v]]))$p.value, error = function(e) NA)))
  }))
tab1 <- bind_rows(tibble(variable = "n", Total = as.character(nrow(d)), `40-60` = as.character(sum(d$age_group == "40-60")),
                         `61-75` = as.character(sum(d$age_group == "61-75")), `>75` = as.character(sum(d$age_group == ">75"))), tab1)
save_table(tab1, "A_table1")

# Anthropometry and laboratory measures by age group, adjusted for sex
vars_b <- c("bmi","waist","whr","body_fat_pct","fat_mass_kg","pct","total_cholesterol","hdl","ldl","vldl",
            "albumin","hemoglobin","leukocytes","neutrophils_abs","lymphocytes_abs","monocytes_abs","nlr","platelets","rdw","vit_b12")
table_out_b <- map_dfr(vars_b, function(v) {
  dd <- d |> filter(!is.na(.data[[v]]), .data[[v]] > 0)
  m <- lm(as.formula(paste0("log(", v, ") ~ age_group + sex")), data = dd)
  bind_cols(tibble(variable = v, n = nobs(m), p_age_group = robust_group_p(m)), group_contrasts(m) |>
              pivot_wider(names_from = comparison, values_from = c(dif_pct, ci_low, ci_high, p)))
}) |> mutate(p_age_group_fdr = p.adjust(p_age_group, "BH"))
save_table(table_out_b, "B_anthropometry_lab_tests_by_age_group")

# Age-group differences in adipokines
adipo <- c(leptin = "Leptin", adiponectin = "Adiponectin", resistin = "Resistin",
           leptin_adiponectin_ratio = "Leptin-to-adiponectin ratio", leptin_per_kg_fat = "Leptin per kg fat mass")
models_c <- list()
table_out_c <- map_dfr(names(adipo), function(v) {
  dd <- d |> filter(!is.na(.data[[v]]), !is.na(fat_mass_kg))
  adjustment <- if (v == "leptin_per_kg_fat") "age_group + sex" else "age_group + sex + fat_mass_kg"
  sex_adjusted_model <- lm(as.formula(paste0("log(", v, ") ~ age_group + sex")), data = dd)
  m_full <- lm(as.formula(paste0("log(", v, ") ~ ", adjustment)), data = dd)
  models_c[[v]] <<- m_full
  bind_rows(
    bind_cols(tibble(outcome = adipo[[v]], model = "sex_only", adjustment = "sex", n = nrow(dd), p_age_group = robust_group_p(sex_adjusted_model)), group_contrasts(sex_adjusted_model)),
    bind_cols(tibble(outcome = adipo[[v]], model = "full_model", adjustment = str_remove(adjustment, "age_group \\+ "), n = nrow(dd), p_age_group = robust_group_p(m_full)), group_contrasts(m_full)))
})
save_table(table_out_c, "C_adipokines_by_age_group")

# Continuous age and leptin with an estimated breakpoint
d_seg <- d |> filter(!is.na(leptin), !is.na(fat_mass_kg))
linear_model <- lm(log(leptin) ~ age + sex + fat_mass_kg, data = d_seg)
davies <- davies.test(linear_model, seg.Z = ~ age, k = 10)
m_seg <- tryCatch(segmented(linear_model, seg.Z = ~ age, psi = 70), error = function(e) NULL)
seg_res <- tibble(
  davies_test_p = davies$p.value,
  breakpoint = if (!is.null(m_seg)) m_seg$psi[1, "Est."] else NA,
  breakpoint_se = if (!is.null(m_seg)) m_seg$psi[1, "St.Err"] else NA,
  slope_before_pct_year = if (!is.null(m_seg)) (exp(slope(m_seg)$age[1, "Est."]) - 1) * 100 else NA,
  slope_after_pct_year = if (!is.null(m_seg)) (exp(slope(m_seg)$age[2, "Est."]) - 1) * 100 else NA,
  AIC_linear = AIC(linear_model), AIC_segmented = if (!is.null(m_seg)) AIC(m_seg) else NA)
if (!is.null(m_seg)) {
  ci <- confint(m_seg)
  seg_res$breakpoint_ci_low <- ci[1, 2]; seg_res$breakpoint_ci_high <- ci[1, 3]
}
save_table(seg_res, "C2_leptin_breakpoint")

# Figure 2. Leptin across age
prediction_grid <- expand.grid(age = seq(40, 90, 0.5), sex = levels(d$sex), fat_mass_kg = median(d_seg$fat_mass_kg))
use_segmented <- !is.null(m_seg) && davies$p.value < 0.05
prediction_grid$pred <- exp(predict(if (use_segmented) m_seg else linear_model, newdata = prediction_grid))
sub_fig2 <- if (use_segmented) sprintf("Lines: segmented model (breakpoint %.0f years; Davies p = %s), adjusted for sex and fat mass (median)", seg_res$breakpoint, fmt_p_en(seg_res$davies_test_p)) else sprintf("Lines: linear model adjusted for sex and fat mass (median). No evidence of a breakpoint (Davies p = %s)", fmt_p_en(seg_res$davies_test_p))
fig2 <- ggplot(mutate(d_seg, sex = plot_sex(sex)), aes(age, leptin / 1000)) +
  geom_vline(xintercept = c(60, 75), linetype = "dotted", colour = "grey55") +
  geom_point(aes(colour = sex), size = 2.3, alpha = .9) +
  geom_line(data = mutate(prediction_grid, sex = plot_sex(sex)), aes(y = pred / 1000, colour = sex), linewidth = 1) +
  scale_colour_manual(values = sex_colors, name = NULL) +
  labs(x = "Age (years)", y = "Leptin (ng/mL)", title = "Leptin across age", subtitle = sub_fig2) +
  theme(plot.subtitle = element_text(size = 9))
save_figure(fig2, "Fig2_leptin_age", 7, 5)

# Figure 1b. Adipokines by age group
long_ad <- d |> select(id, age_group, sex, leptin, adiponectin, resistin) |>
  pivot_longer(c(leptin, adiponectin, resistin), names_to = "adipokine", values_to = "value") |>
  mutate(adipokine = factor(adipokine, c("leptin","adiponectin","resistin"), c("Leptin","Adiponectin","Resistin")),
         sex = plot_sex(sex))
fig1 <- ggplot(long_ad, aes(age_group, value / 1000)) +
  geom_boxplot(outlier.shape = NA, width = .5, colour = "black", fill = NA, linewidth = .4) +
  geom_jitter(aes(colour = sex), width = .12, size = 1.9, alpha = .9) +
  facet_wrap(~ adipokine, scales = "free_y") +
  scale_colour_manual(values = sex_colors, name = NULL) +
  labs(x = "Age group (years)", y = "ng/mL", title = "Adipokines by age group")
# Mark contrasts against ages 40–60 with unadjusted p < 0.05 from sex-adjusted log models with HC3 standard errors.
stars <- function(p) ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", "")))
panel_limits <- long_ad |> group_by(adipokine) |> summarise(ymax = max(value, na.rm = TRUE) / 1000,
                                                     ymin = min(value, na.rm = TRUE) / 1000, .groups = "drop")
# The figure contrasts use all eligible participants with adipokine, age and sex data.
group_contrasts_fig1 <- map_dfr(c("leptin", "adiponectin", "resistin"), function(v) {
  m <- lm(reformulate(c("age_group", "sex"), paste0("log(", v, ")")), data = d)
  mutate(group_contrasts(m), outcome = adipo[[v]], n = nobs(m))
})
save_table(group_contrasts_fig1, "group_contrasts_figure1")
sig1 <- group_contrasts_fig1 |> filter(p < 0.05) |>
  mutate(adipokine = factor(recode(outcome, Leptin = "Leptin", Adiponectin = "Adiponectin", Resistin = "Resistin"),
                            levels(long_ad$adipokine)),
         x2 = ifelse(comparison == "61-75 vs 40-60", 2, 3)) |>
  group_by(adipokine) |> mutate(level = row_number()) |> ungroup() |>
  left_join(panel_limits, by = "adipokine") |>
  mutate(cell_range = ymax - ymin, y = ymax + cell_range * (0.06 + 0.11 * (level - 1)), lab = stars(p))
fig1 <- fig1 +
  geom_segment(data = sig1, aes(x = 1, xend = x2, y = y, yend = y), inherit.aes = FALSE, linewidth = .4) +
  geom_segment(data = sig1, aes(x = 1, xend = 1, y = y, yend = y - cell_range * .025), inherit.aes = FALSE, linewidth = .4) +
  geom_segment(data = sig1, aes(x = x2, xend = x2, y = y, yend = y - cell_range * .025), inherit.aes = FALSE, linewidth = .4) +
  geom_text(data = sig1, aes(x = (1 + x2) / 2, y = y + cell_range * .01, label = lab), inherit.aes = FALSE,
            size = 5, vjust = 0, family = "serif") +
  geom_blank(data = mutate(panel_limits, y = ymax + (ymax - ymin) * .2), aes(x = 1, y = y), inherit.aes = FALSE) +
  scale_y_continuous(breaks = scales::breaks_pretty(n = 6)) +
  labs(caption = "* p < 0.05 vs. 40-60 group (log-linear model adjusted for sex, robust SE; not corrected for multiple testing).")
save_figure(fig1, "Fig1_adipokines_groups", 8, 4.3)

# Immune mediators by age group
dl_including_failures <- d |> filter(has_luminex)
med_cols <- grep("^lum_", names(dl_including_failures), value = TRUE)
# Flag Luminex samples when at least 9 of the 15 frequently detected mediators fall below detection.
# Frequently detected mediators were measurable in at least 75% of the 36 samples.
# Exclude flagged samples from the primary analysis and include them in the sensitivity analysis.
luminex_failure_ids <- record_review$id[record_review$action == "luminex_failure"]
dl <- filter(dl_including_failures, !id %in% luminex_failure_ids)
stopifnot(nrow(dl_including_failures) == 36, nrow(dl) == 30)
message(sprintf("Luminex: %d samples, %d excluded for technical failure, %d in the primary analysis",
                nrow(dl_including_failures), sum(dl_including_failures$id %in% luminex_failure_ids), nrow(dl)))

detection_rates <- function(study_data) tibble(mediator = str_remove(med_cols, "lum_"), col = med_cols,
                                        pct_detected = sapply(med_cols, function(v) 100 * mean(!is.na(study_data[[v]]))))
detection <- detection_rates(dl)
save_table(select(detection, -col), "D0_detection_mediators")
frequently_detected <- detection$col[detection$pct_detected >= 75]
rarely_detected <- detection$col[detection$pct_detected < 75]

# Replace values below detection with the lowest observed positive value divided by the square root of two.
impute <- function(x) { lod <- min(x[x > 0], na.rm = TRUE); x[is.na(x) | x <= 0] <- lod / sqrt(2); x }
for (v in frequently_detected) dl[[paste0(v, "_imp")]] <- impute(dl[[v]])
nm <- function(v) str_remove(str_remove(v, "^lum_"), "_imp$")

compute_d1 <- function(dl, frequently_detected) {
  table_out <- map_dfr(frequently_detected, function(v) {
    m <- lm(as.formula(paste0("log(", v, "_imp) ~ age_group + sex")), data = dl)
    bind_cols(tibble(mediator = nm(v), n = nobs(m), p_age_group = robust_group_p(m)), group_contrasts(m))
  }) |> group_by(comparison) |> mutate(p_fdr = p.adjust(p, "BH")) |> ungroup()
  p_glob <- table_out |> distinct(mediator, p_age_group) |> mutate(p_age_group_fdr = p.adjust(p_age_group, "BH"))
  left_join(table_out, p_glob, by = c("mediator", "p_age_group"))
}
table_out_d <- compute_d1(dl, frequently_detected)
save_table(table_out_d, "D1_mediators_by_age_group")

table_out_d2 <- map_dfr(rarely_detected, function(v) {
  det <- !is.na(dl[[v]])
  tibble(mediator = nm(v),
         `40-60` = sprintf("%d/%d", sum(det[dl$age_group == "40-60"]), sum(dl$age_group == "40-60")),
         `61-75` = sprintf("%d/%d", sum(det[dl$age_group == "61-75"]), sum(dl$age_group == "61-75")),
         `>75`   = sprintf("%d/%d", sum(det[dl$age_group == ">75"]),   sum(dl$age_group == ">75")),
         p_fisher = tryCatch(fisher.test(table(dl$age_group, det))$p.value, error = function(e) NA))
}) |> mutate(p_fdr = p.adjust(p_fisher, "BH"))
save_table(table_out_d2, "D2_mediators_rarely_detected")

# Figure 3. Forest plot of adjusted adipokine and mediator contrasts
forest <- bind_rows(
  table_out_c |> filter(model == "full_model", outcome %in% adipo[c("leptin","adiponectin","resistin","leptin_per_kg_fat")]) |>
    mutate(p_fdr = p.adjust(p, "BH"),
           outcome = recode(outcome, "Leptin" = "Leptin", "Adiponectin" = "Adiponectin", "Resistin" = "Resistin",
                             "Leptin per kg fat mass" = "Leptin per kg fat mass")) |>
    transmute(panel = "Adipokines", item = outcome, comparison, dif_pct, ci_low, ci_high, p, p_fdr),
  table_out_d |> transmute(panel = "Immune mediators (Luminex)", item = mediator, comparison, dif_pct, ci_low, ci_high, p, p_fdr)) |>
  mutate(sig = factor(p < 0.05, levels = c(FALSE, TRUE)),  # P values are unadjusted for multiple testing.
          comparison = factor(comparison, c("61-75 vs 40-60", ">75 vs 40-60")),
         ratio = 1 + dif_pct / 100, r_inf = 1 + ci_low / 100, r_sup = 1 + ci_high / 100)
display_label_pct <- function(x) ifelse(abs(x - 1) < 1e-9, "0%", paste0(ifelse(x > 1, "+", ""), round((x - 1) * 100), "%"))
fig3 <- ggplot(forest, aes(ratio, reorder(item, dif_pct), colour = comparison)) +
  geom_vline(xintercept = 1, colour = "black", linewidth = .3, linetype = "dashed") +
  geom_pointrange(aes(xmin = r_inf, xmax = r_sup, shape = sig), position = position_dodge(width = .6), size = .3, show.legend = TRUE) +
  scale_x_continuous(trans = "log10", breaks = c(0.125, 0.25, 0.5, 1, 2, 4, 8, 16), labels = display_label_pct) +
  scale_shape_manual(values = c(`FALSE` = 1, `TRUE` = 19), limits = c("FALSE", "TRUE"), drop = FALSE,
                     labels = c("p ≥ 0.05", "p < 0.05"), name = NULL) +
  scale_colour_manual(values = c("61-75 vs 40-60" = group_colors[["61-75"]], ">75 vs 40-60" = group_colors[[">75"]]), name = NULL) +
  facet_grid(panel ~ ., scales = "free", space = "free_y") +
  labs(x = "Difference vs. 40-60 group (%, log scale of ratio of geometric means), 95% CI", y = NULL,
       title = "Adjusted differences between age groups",
       caption = "Adjusted for sex; adipokines also for fat mass (leptin per kg fat mass: sex only). p values not corrected for multiple testing.") +
  theme(panel.grid.major.y = element_line(colour = "grey92", linewidth = .3))
save_figure(fig3, "Fig3_forest_groups", 7.5, 8)

# Principal component analysis of the immune profile
X <- scale(log(as.matrix(dl[, paste0(frequently_detected, "_imp")])))
colnames(X) <- nm(colnames(X))
pca <- prcomp(X)
var_exp <- summary(pca)$importance[2, 1:5] * 100
dl$PC1 <- pca$x[, 1]; dl$PC2 <- pca$x[, 2]
table_out_e <- bind_rows(
  map_dfr(c("PC1","PC2"), function(pc) {
    m <- lm(as.formula(paste(pc, "~ age_group + sex")), data = dl)
    tibble(component = pc, var_explained_pct = var_exp[pc], p_age_group = robust_group_p(m))
  }))
save_table(table_out_e, "E1_pca_by_age_group")
save_table(tibble(mediator = rownames(pca$rotation), PC1 = pca$rotation[, 1], PC2 = pca$rotation[, 2]), "E2_pca_loadings")
loadings <- as.data.frame(pca$rotation[, 1:2]) |> mutate(mediator = rownames(pca$rotation))
axis_label_pc1 <- sprintf("PC1 (%.0f%%)", var_exp[1]); axis_label_pc2 <- sprintf("PC2 (%.0f%%)", var_exp[2])
fig5a <- ggplot(mutate(dl, sex = plot_sex(sex)), aes(PC1, PC2)) +
  geom_hline(yintercept = 0, colour = "grey85") + geom_vline(xintercept = 0, colour = "grey85") +
  stat_ellipse(aes(colour = age_group), level = .68, type = "norm") +
  geom_point(aes(colour = age_group, shape = sex), size = 2.4) +
  scale_colour_manual(values = group_colors, name = "Age group") +
  labs(x = axis_label_pc1, y = axis_label_pc2, title = "A. Scores", shape = NULL)
lim_c <- max(abs(loadings[, c("PC1", "PC2")])) * 1.25
fig5b <- ggplot(loadings, aes(PC1, PC2)) +
  geom_hline(yintercept = 0, colour = "grey85") + geom_vline(xintercept = 0, colour = "grey85") +
  geom_segment(aes(x = 0, y = 0, xend = PC1, yend = PC2), colour = "grey55", arrow = arrow(length = unit(2, "mm"))) +
  ggrepel::geom_text_repel(aes(label = mediator), size = 3, colour = "black", family = "serif", max.overlaps = Inf, seed = 1,
                           bg.colour = "white", bg.r = .15, box.padding = .3, min.segment.length = 0, segment.colour = "grey80") +
  coord_equal(xlim = c(-lim_c, lim_c), ylim = c(-lim_c, lim_c)) +
  labs(x = axis_label_pc1, y = axis_label_pc2, title = "B. Mediator loadings")
fig5 <- (fig5a | fig5b) + plot_layout(widths = c(1.15, 1), guides = "collect") +
  plot_annotation(title = "Immune mediator profile (PCA)",
                  theme = theme(plot.title = element_text(face = "bold", size = 12, family = "serif", colour = "black"))) &
  theme(legend.position = "bottom")
save_figure(fig5, "Fig5_pca", 11, 5.5)

# Partial Spearman correlations adjusted for sex and fat mass
partial <- function(x, y, study_data, cov = c("sex", "fat_mass_kg")) {
  ok <- complete.cases(study_data[, c(x, y, cov)])
  dd <- study_data[ok, ]
  rx <- resid(lm(as.formula(paste0("rank(", x, ") ~ ", paste(cov, collapse = "+"))), data = dd))
  ry <- resid(lm(as.formula(paste0("rank(", y, ") ~ ", paste(cov, collapse = "+"))), data = dd))
  r <- cor(rx, ry); n <- sum(ok); k <- length(cov)
  t <- r * sqrt((n - 2 - k) / (1 - r^2))
  tibble(rho_partial = r, n = n, p = 2 * pt(-abs(t), n - 2 - k))
}
adipo_f <- c("leptin", "adiponectin", "resistin")
compute_f <- function(dl, frequently_detected) map_dfr(adipo_f, function(a) map_dfr(frequently_detected, function(v)
  bind_cols(tibble(adipokine = a, mediator = nm(v)), partial(a, paste0(v, "_imp"), dl)))) |>
  group_by(adipokine) |> mutate(p_fdr = p.adjust(p, "BH")) |> ungroup()
table_out_f <- compute_f(dl, frequently_detected)
save_table(table_out_f, "F_partial_correlations_adipokines_mediators")
# Figure 4. Dot size represents absolute rho, color represents signed rho. Order mediators by hierarchical clustering.
M4 <- table_out_f |> select(adipokine, mediator, rho_partial) |> pivot_wider(names_from = adipokine, values_from = rho_partial)
order_med <- M4$mediator[hclust(dist(as.matrix(M4[, -1])), method = "average")$order]
study_data_f4 <- table_out_f |>
  mutate(mediator = factor(mediator, order_med),
         adipokine = factor(adipokine, rev(adipo_f), c("Resistin", "Adiponectin", "Leptin")),
         level = factor(ifelse(p < 0.05, "p < 0.05", "n.s."), levels = c("n.s.", "p < 0.05")))
fig4 <- ggplot(study_data_f4, aes(mediator, adipokine)) +
  geom_tile(fill = NA, colour = "grey88", linewidth = .3) +
  geom_point(aes(size = abs(rho_partial), fill = rho_partial, stroke = ifelse(level == "p < 0.05", 1.6, .25)),
             shape = 21, colour = "black") +
  scale_fill_gradient2(low = purple, mid = mid_color, high = orange, midpoint = 0, limits = c(-.6, .6),
                       breaks = c(-.6, -.3, 0, .3, .6), oob = scales::squish, name = expression("Partial "*rho)) +
  scale_size_area(max_size = 9, limits = c(0, .6), oob = scales::squish, breaks = c(.2, .4, .6), name = expression("|"*rho*"|")) +
  scale_x_discrete(position = "top") +
  labs(x = NULL, y = NULL, title = "Adipokines and immune mediators",
       caption = "Partial Spearman correlation adjusted for sex and fat mass. Thick outline: p < 0.05 (not corrected for multiple testing).") +
  guides(fill = guide_colourbar(barwidth = unit(4, "cm"), barheight = unit(.35, "cm"), title.vjust = .8)) +
  theme(axis.line = element_blank(), axis.ticks = element_blank(),
        axis.text.x.top = element_text(angle = 45, hjust = 0, vjust = 0), legend.box = "horizontal")
save_figure(fig4, "Fig4_adipokines_mediators", 8.5, 3.8)

# Mediator correlations and dispersion by age group
# G1. Test whether the association between leptin and each mediator varies by age group.
table_out_g1 <- map_dfr(frequently_detected, function(v) {
  m <- lm(as.formula(paste0("log(", v, "_imp) ~ log(leptin) * age_group + sex + fat_mass_kg")), data = dl)
  m0 <- lm(as.formula(paste0("log(", v, "_imp) ~ log(leptin) + age_group + sex + fat_mass_kg")), data = dl)
  inc <- sapply(levels(dl$age_group), function(g) {
    dg <- dl[dl$age_group == g, ]; coef(lm(as.formula(paste0("log(", v, "_imp) ~ log(leptin)")), data = dg))[2] })
  tibble(mediator = nm(v), p_interaction = anova(m0, m)$`Pr(>F)`[2],
         slope_40_60 = inc[1], slope_61_75 = inc[2], slope_over75 = inc[3])
}) |> mutate(p_interaction_fdr = p.adjust(p_interaction, "BH"))
save_table(table_out_g1, "G1_interaction_leptin_age_group")

# G2. Compare mean absolute inter-mediator correlations across groups by permutation.
compute_g2 <- function(dl, frequently_detected, nperm = 5000) {
  coherence <- function(study_data) {
    M <- cor(log(as.matrix(study_data[, paste0(frequently_detected, "_imp")])), method = "spearman")
    v <- abs(M[upper.tri(M)]); c(mean_abs_rho = mean(v, na.rm = TRUE), strong_links = sum(v > .5, na.rm = TRUE))
  }
  obs <- sapply(levels(dl$age_group), function(g) coherence(dl[dl$age_group == g, ]))
  perm <- replicate(nperm, {
    gp <- sample(dl$age_group)
    sapply(levels(dl$age_group), function(g) coherence(dl[gp == g, ])["mean_abs_rho"])
  })
  dif_obs <- obs["mean_abs_rho", ">75"] - mean(obs["mean_abs_rho", c("40-60", "61-75")])
  dif_perm <- perm[3, ] - colMeans(perm[1:2, ])
  tibble(age_group = colnames(obs), n = as.integer(table(dl$age_group)),
         mean_abs_rho = obs["mean_abs_rho", ], links_abs_rho_over_0.5 = obs["strong_links", ],
         p_perm_over75_vs_others = mean(abs(dif_perm) >= abs(dif_obs)))
}
table_out_g2 <- compute_g2(dl, frequently_detected)
save_table(table_out_g2, "G2_network_coherence_by_age_group")

# G3. Measure each participant's distance from the group centroid in PCA space.
cent <- aggregate(pca$x[, 1:5], list(age_group = dl$age_group), mean)
dl$dist_centroid <- sqrt(rowSums((pca$x[, 1:5] - as.matrix(cent[match(dl$age_group, cent$age_group), -1]))^2))
perm_disp <- replicate(5000, { g <- sample(dl$age_group); summary(aov(dl$dist_centroid ~ g))[[1]]$`F value`[1] })
F_obs <- summary(aov(dist_centroid ~ age_group, data = dl))[[1]]$`F value`[1]
table_out_g3 <- dl |> group_by(age_group) |> summarise(n = n(), dist_mean = mean(dist_centroid), distance_sd = sd(dist_centroid)) |>
  mutate(p_perm = mean(perm_disp >= F_obs))
save_table(table_out_g3, "G3_dispersion_by_age_group")

# Figure S1. Correlation matrices by age group
mats <- map_dfr(levels(dl$age_group), function(g) {
  M <- cor(log(as.matrix(dl[dl$age_group == g, paste0(frequently_detected, "_imp")])), method = "spearman")
  dimnames(M) <- list(nm(colnames(M)), nm(colnames(M)))
  as.data.frame(as.table(M)) |> mutate(age_group = g)
}) |> mutate(age_group = factor(age_group, levels(dl$age_group)))
order_s1 <- levels(factor(mats$Var1))
mats_tri <- mats |> filter(as.integer(factor(Var1, order_s1)) > as.integer(factor(Var2, order_s1)))
figS1 <- ggplot(mats_tri, aes(Var1, Var2, fill = Freq)) +
  geom_tile(colour = "white", linewidth = .4) + facet_wrap(~ age_group) +
  scale_fill_gradient2(low = purple, mid = mid_color, high = orange, limits = c(-1, 1), name = expression(rho)) +
  coord_equal() +
  labs(x = NULL, y = NULL, title = "Correlation between immune mediators within each age group") +
  theme(axis.line = element_blank(), axis.ticks = element_blank(),
        axis.text.x = element_text(angle = 90, hjust = 1, vjust = .5, size = 7), axis.text.y = element_text(size = 7))
save_figure(figS1, "FigS1_mediator_networks", 11, 4.5)

# Sensitivity analyses for the primary leptin model
run_lep <- function(study_data, formula_txt, display_label) {
  dd <- study_data |> filter(!is.na(leptin))
  m <- lm(as.formula(formula_txt), data = dd)
  bind_cols(tibble(scenario = display_label, n = nobs(m), p_age_group = robust_group_p(m)), group_contrasts(m))
}
table_out_h <- bind_rows(
  run_lep(d, "log(leptin) ~ age_group + sex + fat_mass_kg", "Primary model (sex and fat mass)"),
  run_lep(filter(all_participants, age >= 40), "log(leptin) ~ age_group + sex + fat_mass_kg", "Including the six clinical exclusions"),
  run_lep(d, "log(leptin) ~ age_group + sex + bmi", "Adjusted for BMI in place of fat mass"),
  run_lep(d, "log(leptin) ~ age_group + sex + waist", "Adjusted for waist circumference in place of fat mass"),
  run_lep(d, "log(leptin) ~ age_group + sex", "Adjusted for sex only"),
  run_lep(filter(d, !corticosteroid, !statin, !sex_hormone), "log(leptin) ~ age_group + sex + fat_mass_kg", "Excluding corticosteroid, statin or sex hormone users"),
  run_lep(filter(d, sex == "Female"), "log(leptin) ~ age_group + fat_mass_kg", "Women only"))
save_table(table_out_h, "H_sensitivity_leptin")

# Minimum detectable effect at 80% power and 5% significance
mde_f2 <- function(n, u, v_extra, power = .8, alpha = .05) {
  v <- n - u - v_extra - 1
  uniroot(function(f2) 1 - pf(qf(1 - alpha, u, v), u, v, ncp = f2 * (u + v + 1)) - power, c(1e-4, 5))$root
}
table_out_i <- tibble(
  analysis = c("Leptin by age group (primary sample)", "Mediators by age group (Luminex)", "Partial correlation"),
  n = c(nrow(d_seg), nrow(dl), nrow(dl)),
  f2_minimum = c(mde_f2(nrow(d_seg), 2, 2), mde_f2(nrow(dl), 2, 1), NA)) |>
  mutate(rho_minimum = c(NA, NA, {
    n <- nrow(dl) - 2; uniroot(function(r) pnorm(atanh(r) * sqrt(n - 3) - qnorm(.975)) - .8, c(.01, .99))$root }),
    interpretation = c("Small, medium and large f²: 0.02, 0.15 and 0.35", "Same f² benchmarks", "Minimum detectable absolute rho"))
save_table(table_out_i, "I_minimum_detectable_effect")

# Run Luminex sensitivity analyses here to preserve the sampling sequence above.
# J1. Recalculate detection rates, eligible mediators and imputed values with all 36 samples.
det_cf <- detection_rates(dl_including_failures)
frequently_detected_cf <- det_cf$col[det_cf$pct_detected >= 75]
for (v in frequently_detected_cf) dl_including_failures[[paste0(v, "_imp")]] <- impute(dl_including_failures[[v]])
dl_including_failures$n_below_lod <- rowSums(sapply(frequently_detected_cf, function(v) is.na(dl_including_failures[[v]]) | dl_including_failures[[v]] <= 0))
participant_qc <- dl_including_failures |> transmute(id, age_group, sex, n_below_lod, technical_failure = id %in% luminex_failure_ids) |>
            arrange(desc(n_below_lod))
write.csv(participant_qc, file.path(DERIVED_DIR, "J0_luminex_below_limit_by_participant.csv"), row.names = FALSE)
save_table(compute_d1(dl_including_failures, frequently_detected_cf), "D1_mediators_by_age_group_including_failures")
save_table(compute_f(dl_including_failures, frequently_detected_cf), "F_partial_correlations_adipokines_mediators_including_failures")
save_table(compute_g2(dl_including_failures, frequently_detected_cf), "G2_network_coherence_by_age_group_including_failures")

# J2. Use complete cases for mediators detected in at least 95% of samples without imputation.
# Repeat the network, dispersion and age-group analyses using a separate PCA.
run_network <- function(dd, cols, display_label, nperm = 5000) {
  ok <- complete.cases(dd[, cols]) & apply(as.matrix(dd[, cols]) > 0, 1, all)
  dd <- dd[ok %in% TRUE, ]
  coer <- function(x) {
    M <- cor(log(as.matrix(x[, cols])), method = "spearman"); v <- abs(M[upper.tri(M)])
    c(mean(v, na.rm = TRUE), sum(v > .5, na.rm = TRUE))
  }
  groups <- levels(dd$age_group)
  obs <- sapply(groups, function(g) coer(dd[dd$age_group == g, ]))
  perm <- replicate(nperm, { gp <- sample(dd$age_group); sapply(groups, function(g) coer(dd[gp == g, ])[1]) })
  dif_obs <- obs[1, 3] - mean(obs[1, 1:2]); dif_perm <- perm[3, ] - colMeans(perm[1:2, ])
  g2 <- tibble(scenario = display_label, age_group = groups, n = as.integer(table(dd$age_group)),
               mean_abs_rho = obs[1, ], links_abs_rho_over_0.5 = obs[2, ],
               p_perm_over75_vs_others = mean(abs(dif_perm) >= abs(dif_obs)))
  pc <- prcomp(scale(log(as.matrix(dd[, cols])))); k <- min(5, length(cols))
  cent <- aggregate(pc$x[, 1:k], list(age_group = dd$age_group), mean)
  dist <- sqrt(rowSums((pc$x[, 1:k] - as.matrix(cent[match(dd$age_group, cent$age_group), -1]))^2))
  g_obs <- dd$age_group
  F_obs <- summary(aov(dist ~ g_obs))[[1]]$`F value`[1]
  perm_disp <- replicate(nperm, { g <- sample(dd$age_group); summary(aov(dist ~ g))[[1]]$`F value`[1] })
  g3 <- tibble(scenario = display_label, age_group = groups, n = as.integer(table(dd$age_group)),
               dist_mean = as.numeric(tapply(dist, dd$age_group, mean)), distance_sd = as.numeric(tapply(dist, dd$age_group, sd)),
               p_perm = mean(perm_disp >= F_obs))
  ve <- summary(pc)$importance[2, ] * 100
  dd$PC1 <- pc$x[, 1]; dd$PC2 <- pc$x[, 2]
  e1 <- map_dfr(c("PC1", "PC2"), function(p) {
    m <- lm(as.formula(paste(p, "~ age_group + sex")), data = dd)
    tibble(scenario = display_label, component = p, n = nobs(m), var_explained_pct = ve[p], p_age_group = robust_group_p(m))
  })
  list(g2 = g2, g3 = g3, e1 = e1)
}
cen_5med <- run_network(dl, paste0("lum_", c("IL5", "CCL11", "IL17A", "VEGF", "PDGFBB")),
                      "IL5, CCL11, IL17A, VEGF and PDGFBB only, complete cases without imputation")
save_table(cen_5med$g2, "G2b_network_coherence_5_mediators")
save_table(cen_5med$g3, "G3b_dispersion_5_mediators")
save_table(cen_5med$e1, "E1b_pca_5_mediators")

# Adipokines, blood tests, clinical conditions and medication use. Check matched laboratory results against source reports.
lab_tests_k <- c("albumin","leukocytes","neutrophils_abs","lymphocytes_abs","monocytes_abs","eosinophils_abs","nlr",
              "erythrocytes","hemoglobin","hematocrit","mcv","rdw","platelets",
              "total_cholesterol","hdl","ldl","vldl","chloride","magnesium","potassium","vit_b12")
table_out_k1 <- map_dfr(adipo_f, function(a) map_dfr(lab_tests_k, function(v)
  bind_cols(tibble(adipokine = a, lab_test = v), partial(a, v, d)))) |>
  group_by(adipokine) |> mutate(p_fdr = p.adjust(p, "BH")) |> ungroup()
save_table(table_out_k1, "K1_partial_correlations_adipokines_lab_tests")

vars_k2 <- c(hypertension = "Hypertension", dm = "Diabetes", high_cholesterol = "High cholesterol", statin = "Statin use",
             antihypertensive = "Antihypertensive use", antidiabetic = "Antidiabetic medication use")
table_out_k2 <- map_dfr(adipo_f, function(a) map_dfr(names(vars_k2), function(v) {
  dd <- d |> filter(!is.na(.data[[a]]), !is.na(fat_mass_kg))
  m <- lm(as.formula(paste0("log(", a, ") ~ ", v, " + sex + fat_mass_kg + age")), data = dd)
  ct <- lmtest::coeftest(m, vcov = sandwich::vcovHC(m, type = "HC3"))
  row_index <- grep(paste0("^", v), rownames(ct))
  tibble(adipokine = a, variable = vars_k2[[v]], n = nobs(m), n_yes = sum(dd[[v]], na.rm = TRUE),
         dif_pct = (exp(ct[row_index, 1]) - 1) * 100, p = ct[row_index, 4])
})) |> group_by(adipokine) |> mutate(p_fdr = p.adjust(p, "BH")) |> ungroup()
save_table(table_out_k2, "K2_adipokines_conditions_medications")

# Lifestyle, self-rated health and cytokines measured by ELISA
vars_l <- c(sleep_hours = "Sleep (hours)", sleeps_well = "Reports sleeping well", tv_category = "TV viewing time (category)",
            self_rated_health = "Self-rated health (1 = very good)", poor_physical_health_days = "Days of poor physical health",
            visits_past_year = "Medical visits in the past year", hospitalized_past_year = "Hospitalized in the past year")
d_l <- d |> mutate(across(c(sleeps_well, hospitalized_past_year), as.numeric))
table_out_l1 <- map_dfr(adipo_f, function(a) map_dfr(names(vars_l), function(v)
  bind_cols(tibble(adipokine = a, variable = vars_l[[v]]), partial(a, v, d_l, cov = c("sex", "fat_mass_kg", "age"))))) |>
  group_by(adipokine) |> mutate(p_fdr = p.adjust(p, "BH")) |> ungroup()
save_table(table_out_l1, "L1_adipokines_lifestyle_health")

# ELISA detection by age group and agreement with paired Luminex measurements
elisa <- c(il4_elisa = "lum_IL4", il10_elisa = "lum_IL10", ifng_elisa = "lum_IFNG", il17_elisa = "lum_IL17A")
table_out_l2 <- map_dfr(names(elisa), function(v) {
  det <- !is.na(d[[v]])
  dd <- dl[!is.na(dl[[v]]) & !is.na(dl[[elisa[[v]]]]), ]
  tibble(cytokine = v,
         pct_detected = 100 * mean(det),
         `40-60` = sprintf("%d/%d", sum(det[d$age_group == "40-60"]), sum(d$age_group == "40-60")),
         `61-75` = sprintf("%d/%d", sum(det[d$age_group == "61-75"]), sum(d$age_group == "61-75")),
         `>75`   = sprintf("%d/%d", sum(det[d$age_group == ">75"]),   sum(d$age_group == ">75")),
         p_fisher_detection = tryCatch(fisher.test(table(d$age_group, det))$p.value, error = function(e) NA),
         n_paired_luminex = nrow(dd),
         rho_elisa_luminex = if (nrow(dd) >= 5) cor(dd[[v]], dd[[elisa[[v]]]], method = "spearman") else NA)
})
save_table(table_out_l2, "L2_elisa_detection_and_luminex_agreement")


set.seed(2026)
NBOOT <- 5000

# Leptin and fat mass by age group
leptin_sample <- d |> filter(!is.na(leptin), !is.na(fat_mass_kg))
m_p  <- lm(log(leptin) ~ fat_mass_kg * age_group + sex, data = leptin_sample)
m_p0 <- lm(log(leptin) ~ fat_mass_kg + age_group + sex, data = leptin_sample)
wald_rob <- function(m, idx) {
  b <- coef(m)[idx]; V <- sandwich::vcovHC(m, type = "HC3")[idx, idx, drop = FALSE]
  pf(as.numeric(t(b) %*% solve(V) %*% b) / length(idx), length(idx), df.residual(m), lower.tail = FALSE)
}
p_inter_p <- wald_rob(m_p, grep("^fat_mass_kg:age_group", names(coef(m_p))))
p_age_group_p <- robust_group_p(m_p0)
slopes <- map_dfr(levels(leptin_sample$age_group), function(g) {
  m <- lm(log(leptin) ~ fat_mass_kg + sex, data = filter(leptin_sample, age_group == g))
  ci <- lmtest::coefci(m, vcov. = sandwich::vcovHC(m, type = "HC3"))["fat_mass_kg", ]
  tibble(age_group = g, n = nobs(m), pct_per_kg = (exp(coef(m)[["fat_mass_kg"]]) - 1) * 100,
         ci_low = (exp(ci[1]) - 1) * 100, ci_high = (exp(ci[2]) - 1) * 100)
}) |> mutate(p_interaction_fat_mass_age_group = p_inter_p, p_group_at_equal_fat_mass = p_age_group_p)
save_table(slopes, "P_leptin_fat_mass_by_age_group")

# Average predictions for both sexes on the log scale within each group's observed fat mass range.
cell_range <- leptin_sample |> group_by(age_group) |> summarise(lo = min(fat_mass_kg), hi = max(fat_mass_kg))
prediction_grid_p <- map_dfr(seq_len(nrow(cell_range)), function(i)
  tidyr::crossing(age_group = as.character(cell_range$age_group[i]), fat_mass_kg = seq(cell_range$lo[i], cell_range$hi[i], length.out = 60),
                  sex = factor(levels(leptin_sample$sex), levels(leptin_sample$sex)))) |> mutate(age_group = factor(age_group, levels(leptin_sample$age_group)))
prediction_grid_p$pred <- predict(m_p, newdata = prediction_grid_p)
prediction_grid_p <- prediction_grid_p |> group_by(age_group, fat_mass_kg) |> summarise(pred = exp(mean(pred)), .groups = "drop")
figP <- ggplot(mutate(leptin_sample, sex = plot_sex(sex)), aes(fat_mass_kg, leptin / 1000)) +
  geom_point(aes(colour = age_group, shape = sex), size = 2.3, alpha = .9) +
  geom_line(data = prediction_grid_p, aes(y = pred / 1000, colour = age_group), linewidth = 1) +
  scale_y_log10(breaks = c(2, 3, 4, 5, 6, 8, 10, 12, 15, 20, 30)) +
  expand_limits(y = 3.8) +
  guides(colour = guide_legend(order = 1), shape = guide_legend(order = 2)) +
  scale_colour_manual(values = group_colors, name = "Age group") +
  scale_shape_manual(values = c(Female = 16, Male = 17), name = NULL) +
  labs(x = "Fat mass (kg)", y = "Leptin (ng/mL, log scale)", title = "Leptin and fat mass by age group",
       caption = sprintf("Lines: linear model on log(leptin) with fat mass x age group, adjusted for sex (average of both sexes).\nFat mass x age group interaction p = %s; age group at equal fat mass p = %s.",
                         fmt_p_en(p_inter_p), fmt_p_en(p_age_group_p)))
save_figure(figP, "Fig6_leptin_fatmass", 7, 5.2)

# Mediation analysis of age group, fat mass and leptin
# Path a estimates the age-group difference in fat mass after adjustment for sex.
# Path b estimates the association of fat mass with log leptin after adjustment for age group and sex.
# The indirect effect is a times b. The direct effect is the adjusted group coefficient. Their sum gives the total effect.
mediation_effects <- function(dd) {
  ma <- lm(fat_mass_kg ~ age_group + sex, data = dd)
  mb <- lm(log(leptin) ~ age_group + sex + fat_mass_kg, data = dd)
  b <- coef(mb)[["fat_mass_kg"]]
  out <- c()
  for (g in c("age_group61-75", "age_group>75")) {
    a <- coef(ma)[[g]]; dir <- coef(mb)[[g]]
    out <- c(out, setNames(c(a * b + dir, dir, a * b, a), paste(g, c("total", "direct", "indirect", "a"), sep = "|")))
  }
  out
}
est <- mediation_effects(leptin_sample)
boot <- t(replicate(NBOOT, {
  # Resample participants within age groups.
  idx <- unlist(lapply(split(seq_len(nrow(leptin_sample)), leptin_sample$age_group), function(i) sample(i, length(i), replace = TRUE)))
  mediation_effects(leptin_sample[idx, ])
}))
table_out_m <- tibble(name = names(est), est = est,
                ci_low = apply(boot, 2, quantile, .025), ci_high = apply(boot, 2, quantile, .975),
                p_boot = apply(boot, 2, function(x) min(1, 2 * min(mean(x <= 0), mean(x >= 0))))) |>
  tidyr::separate(name, c("term", "effect"), sep = "\\|") |>
  mutate(comparison = recode(term, "age_group61-75" = "61-75 vs 40-60", "age_group>75" = ">75 vs 40-60"))
prop <- table_out_m |> filter(effect %in% c("total", "indirect")) |> select(comparison, effect, est) |>
  pivot_wider(names_from = effect, values_from = est) |> mutate(prop_mediated_pct = 100 * indirect / total)
# Proportion mediated with bootstrap confidence intervals
prop_boot <- sapply(c("age_group61-75", "age_group>75"), function(g)
  quantile(100 * boot[, paste0(g, "|indirect")] / boot[, paste0(g, "|total")], c(.025, .975)))
prop$prop_ci_low <- prop_boot[1, ]; prop$prop_ci_high <- prop_boot[2, ]
table_out_m_out <- table_out_m |>
  mutate(pct = ifelse(effect == "a", est, (exp(est) - 1) * 100),
         pct_ci_low = ifelse(effect == "a", ci_low, (exp(ci_low) - 1) * 100),
         pct_ci_high = ifelse(effect == "a", ci_high, (exp(ci_high) - 1) * 100),
         unit = ifelse(effect == "a", "kg of fat mass", "% change in leptin")) |>
  select(comparison, effect, unit, pct, pct_ci_low, pct_ci_high, p_boot) |>
  left_join(select(prop, comparison, prop_mediated_pct, prop_ci_low, prop_ci_high), by = "comparison")
save_table(table_out_m_out, "M_mediation_age_fat_mass_leptin")

dm <- table_out_m_out |> filter(effect != "a") |>
  mutate(effect = factor(effect, c("total", "direct", "indirect"),
                         c("Total effect", "Direct effect\n(at equal fat mass)", "Indirect effect")),
         comparison = factor(comparison, c("61-75 vs 40-60", ">75 vs 40-60")))
axis_label_prop <- prop |> mutate(comparison = factor(comparison, levels(dm$comparison)),
                           txt = sprintf("Proportion mediated: %.0f%%", prop_mediated_pct))
figM <- ggplot(dm, aes(pct, factor(effect, rev(levels(effect))), colour = comparison)) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = .3) +
  geom_pointrange(aes(xmin = pct_ci_low, xmax = pct_ci_high), size = .45, linewidth = .7) +
  facet_wrap(~ comparison, ncol = 1) +
  scale_colour_manual(values = c("61-75 vs 40-60" = group_colors[["61-75"]], ">75 vs 40-60" = group_colors[[">75"]]), guide = "none") +
  labs(x = "Difference in leptin vs. 40-60 group (%), 95% bootstrap CI", y = NULL,
       title = "Does fat mass explain the age difference in leptin?",
       caption = sprintf("Mediation by product of coefficients, adjusted for sex; %d stratified bootstrap samples.\nProportion mediated (>75 vs 40-60): %.0f%% (95%% CI %.0f to %.0f).",
                         NBOOT, prop$prop_mediated_pct[prop$comparison == ">75 vs 40-60"],
                         prop$prop_ci_low[prop$comparison == ">75 vs 40-60"], prop$prop_ci_high[prop$comparison == ">75 vs 40-60"])) +
  theme(panel.grid.major.y = element_line(colour = "grey92", linewidth = .3))
save_figure(figM, "Fig7_mediation_leptin", 7, 5)

# Chemokine score
# Include all chemokines with at least 75% detection, regardless of the direction of association.
chemokines <- intersect(paste0("lum_", c("CCL2", "CCL3", "CCL4", "CCL5", "CCL11", "CXCL8", "CXCL10"), "_imp"),
                    paste0(frequently_detected, "_imp"))
Z <- scale(log(as.matrix(dl[, chemokines])))
dl$chemokine_score <- rowMeans(Z)
alpha <- { k <- ncol(Z); v <- var(Z); (k / (k - 1)) * (1 - sum(diag(v)) / sum(v)) }
m_n <- lm(chemokine_score ~ age_group + sex, data = dl)
em_n <- emmeans(m_n, ~ age_group, vcov. = sandwich::vcovHC(m_n, type = "HC3"))
ct_n <- summary(contrast(em_n, method = "trt.vs.ctrl", ref = 1, adjust = "none"), infer = TRUE)
table_out_n <- tibble(comparison = c("61-75 vs 40-60", ">75 vs 40-60"), score_difference = ct_n$estimate,
                ci_low = ct_n$lower.CL, ci_high = ct_n$upper.CL, p = ct_n$p.value,
                p_age_group = robust_group_p(m_n), n = nobs(m_n), chemokines_included = paste(nm(chemokines), collapse = ", "),
                alpha_cronbach = alpha)
# Sensitivity analysis excluding CCL5, the only chemokine that decreased with age
m_n2 <- lm(rowMeans(scale(log(as.matrix(dl[, setdiff(chemokines, "lum_CCL5_imp")])))) ~ age_group + sex, data = dl)
table_out_n$p_age_group_without_CCL5 <- robust_group_p(m_n2)
# Partial correlations with adipokines adjusted for sex and fat mass
table_out_n2 <- map_dfr(adipo_f, function(a) bind_cols(tibble(adipokine = a), partial(a, "chemokine_score", dl)))
save_table(table_out_n, "N1_chemokine_score_by_age_group")
save_table(table_out_n2, "N2_chemokine_score_adipokines")

emm_n <- summary(em_n, infer = TRUE) |> as_tibble()
figN <- ggplot(mutate(dl, sex = plot_sex(sex)), aes(age_group, chemokine_score)) +
  geom_hline(yintercept = 0, linetype = "dotted", colour = "grey55") +
  geom_jitter(aes(colour = sex), width = .1, size = 2, alpha = .85) +
  geom_errorbar(data = emm_n, aes(y = emmean, ymin = lower.CL, ymax = upper.CL), width = .15,
                linewidth = .7, colour = "black", position = position_nudge(x = .28)) +
  geom_point(data = emm_n, aes(y = emmean), shape = 23, size = 3, fill = "black",
             position = position_nudge(x = .28)) +
  scale_colour_manual(values = sex_colors, name = NULL) +
  labs(x = "Age group (years)", y = "Chemokine score (mean z-score)", title = "Chemokine score by age group",
       caption = sprintf("Score: mean of z-scored log %s (n = %d).\nDiamonds: sex-adjusted means with 95%% CI. Age group p = %s.",
                         paste(nm(chemokines), collapse = ", "), nobs(m_n), fmt_p_en(robust_group_p(m_n))))
save_figure(figN, "Fig8_chemokine_score", 6, 5)

# Continuous age models with smooth curves and a slope change at age 70
outcomes_o <- list(
  list(v = "leptin",                study_data = d,  adjustment = "sex + fat_mass_kg", axis_label = "Leptin (ng/mL)", div = 1000, log = TRUE),
  list(v = "leptin_per_kg_fat", study_data = d,  adjustment = "sex",              axis_label = "Leptin per kg fat mass (ng/mL/kg)", div = 1000, log = TRUE),
  list(v = "fat_mass_kg",             study_data = d,  adjustment = "sex",              axis_label = "Fat mass (kg)", div = 1, log = FALSE),
  list(v = "adiponectin",           study_data = d,  adjustment = "sex + fat_mass_kg", axis_label = "Adiponectin (ng/mL)", div = 1000, log = TRUE),
  list(v = "resistin",              study_data = d,  adjustment = "sex + fat_mass_kg", axis_label = "Resistin (ng/mL)", div = 1000, log = TRUE),
  list(v = "chemokine_score",          study_data = dl, adjustment = "sex",              axis_label = "Chemokine score (z)", div = 1, log = FALSE))
res_o <- list(); curves_o <- list(); points_o <- list()
for (o in outcomes_o) {
  dd <- o$study_data |> filter(!is.na(.data[[o$v]]), !is.na(fat_mass_kg)) |> mutate(hinge70 = pmax(age - 70, 0))
  y <- if (o$log) paste0("log(", o$v, ")") else o$v
  g  <- gam(as.formula(paste0(y, " ~ s(age, k = 5) + ", o$adjustment)), data = dd, method = "REML")
  ml <- lm(as.formula(paste0(y, " ~ age + ", o$adjustment)), data = dd)
  mh <- lm(as.formula(paste0(y, " ~ age + hinge70 + ", o$adjustment)), data = dd)
  V <- sandwich::vcovHC(mh, type = "HC3")
  b1 <- coef(mh)[["age"]]; b2 <- coef(mh)[["hinge70"]]
  tr <- function(x) if (o$log) (exp(10 * x) - 1) * 100 else 10 * x
  st <- summary(g)$s.table
  res_o[[o$v]] <- tibble(outcome = o$v, n = nrow(dd), unit = ifelse(o$log, "% per 10 years", "units per 10 years"),
                         slopes_linear = tr(coef(ml)[["age"]]),
                         p_linear = lmtest::coeftest(ml, vcov. = sandwich::vcovHC(ml, type = "HC3"))["age", 4],
                         slopes_before70 = tr(b1), slopes_after70 = tr(b1 + b2),
                         p_slope_change_at_70 = lmtest::coeftest(mh, vcov. = V)["hinge70", 4],
                         edf_spline = st[1, "edf"], p_spline = st[1, "p-value"],
                         AIC_linear = AIC(ml), AIC_hinge70 = AIC(mh))
  # Spline predictions for women at the median fat mass, shown on the original scale
  nd <- data.frame(age = seq(min(dd$age), max(dd$age), length.out = 100),
                   sex = factor("Female", levels(dd$sex)), fat_mass_kg = median(dd$fat_mass_kg))
  pr <- predict(g, nd, se.fit = TRUE)
  inv <- function(x) (if (o$log) exp(x) else x) / o$div
  # Partial residuals standardized to women at the median fat mass
  term_cov <- predict(g, dd, type = "terms")
  cov_cols <- setdiff(colnames(term_cov), "s(age)")
  ref_cov <- predict(g, mutate(dd, sex = factor("Female", levels(dd$sex)), fat_mass_kg = median(dd$fat_mass_kg)), type = "terms")[, cov_cols, drop = FALSE]
  y_obs <- if (o$log) log(dd[[o$v]]) else dd[[o$v]]
  y_adj <- y_obs - rowSums(term_cov[, cov_cols, drop = FALSE]) + rowSums(ref_cov)
  curves_o[[o$v]] <- tibble(panel = o$axis_label, age = nd$age, fit = inv(pr$fit),
                            lo = inv(pr$fit - 1.96 * pr$se.fit), hi = inv(pr$fit + 1.96 * pr$se.fit))
  points_o[[o$v]] <- tibble(panel = o$axis_label, age = dd$age, y = inv(y_adj), sex = plot_sex(dd$sex))
}
table_out_o <- bind_rows(res_o); save_table(table_out_o, "O_age_continuous_splines")
order_o <- sapply(outcomes_o, `[[`, "axis_label")
axis_label_o <- table_out_o |> mutate(panel = factor(order_o, order_o),
                         txt = sprintf("Slope change at 70: p = %s", fmt_p_en(p_slope_change_at_70)))
curves <- bind_rows(curves_o) |> mutate(panel = factor(panel, order_o))
points <- bind_rows(points_o) |> mutate(panel = factor(panel, order_o))
# Leave room for the label above the observations in each panel.
upper_bound_o <- bind_rows(select(points, panel, y), transmute(curves, panel, y = hi), transmute(curves, panel, y = lo)) |>
  group_by(panel) |> summarise(y = max(y) + 0.22 * (max(y) - min(y)), .groups = "drop") |> mutate(age = 65)
figO <- ggplot(curves, aes(age)) +
  geom_blank(data = upper_bound_o, aes(y = y)) +
  geom_vline(xintercept = 70, linetype = "dotted", colour = "grey55") +
  geom_point(data = points, aes(y = y, colour = sex), size = 1.6, alpha = .85) +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = "grey70", alpha = .35) +
  geom_line(aes(y = fit), linewidth = .9, colour = "black") +
  geom_text(data = axis_label_o, aes(x = -Inf, y = Inf, label = txt), hjust = -.05, vjust = 1.4, size = 3, family = "serif") +
  facet_wrap(~ panel, scales = "free_y", ncol = 3) +
  scale_colour_manual(values = sex_colors, name = NULL) +
  labs(x = "Age (years)", y = NULL, title = "Adipokines, fat mass and chemokines across age",
       caption = "Lines: penalized spline (GAM) with 95% CI. Leptin, adiponectin and resistin adjusted for sex and fat mass;\nother panels for sex. Points: values adjusted to a woman with median fat mass. Slope change: linear spline with a knot at 70 years.") +
  theme(strip.text = element_text(face = "bold"))
save_figure(figO, "Fig9_age_continuous", 10, 6.5)


# Leptin and adiponectin in relation to fat mass
compute_fat_mass <- function(v, axis_label_y, title) {
  dd <- d |> filter(!is.na(.data[[v]]), !is.na(fat_mass_kg))
  f_int <- as.formula(paste0("log(", v, ") ~ fat_mass_kg * age_group + sex"))
  f_add <- as.formula(paste0("log(", v, ") ~ fat_mass_kg + age_group + sex"))
  m_i <- lm(f_int, data = dd); m_a <- lm(f_add, data = dd)
  p_int <- wald_rob(m_i, grep("^fat_mass_kg:age_group", names(coef(m_i))))
  p_grp <- robust_group_p(m_a)
  fx <- dd |> group_by(age_group) |> summarise(lo = min(fat_mass_kg), hi = max(fat_mass_kg))
  gr <- map_dfr(seq_len(nrow(fx)), function(i)
    tidyr::crossing(age_group = as.character(fx$age_group[i]), fat_mass_kg = seq(fx$lo[i], fx$hi[i], length.out = 60),
                    sex = factor(levels(dd$sex), levels(dd$sex)))) |> mutate(age_group = factor(age_group, levels(dd$age_group)))
  gr$pred <- predict(m_i, newdata = gr)
  gr <- gr |> group_by(age_group, fat_mass_kg) |> summarise(pred = exp(mean(pred)), .groups = "drop")
  g <- ggplot(mutate(dd, sex = plot_sex(sex)), aes(fat_mass_kg, .data[[v]] / 1000)) +
    geom_point(aes(colour = age_group, shape = sex), size = 2.1, alpha = .9) +
    geom_line(data = gr, aes(y = pred / 1000, colour = age_group), linewidth = 1) +
    scale_y_log10(breaks = c(2, 3, 4, 5, 6, 8, 10, 12, 15, 20, 30)) +
  expand_limits(y = 3.8) +
  guides(colour = guide_legend(order = 1), shape = guide_legend(order = 2)) +
    scale_colour_manual(values = group_colors, name = "Age group") +
    scale_shape_manual(values = c(Female = 16, Male = 17), name = NULL) +
    labs(x = "Fat mass (kg)", y = axis_label_y, title = title,
         subtitle = sprintf("Interaction p = %s; age group at equal fat mass p = %s", fmt_p_en(p_int), fmt_p_en(p_grp))) +
    theme(plot.subtitle = element_text(size = 9))
  list(fig = g, table_out = tibble(adipokine = v, n = nrow(dd), p_interaction_fat_mass_age_group = p_int, p_group_at_equal_fat_mass = p_grp))
}
fit_mediation <- function(v, title) {
  dd <- d |> filter(!is.na(.data[[v]]), !is.na(fat_mass_kg))
  ef <- function(x) {
    ma <- lm(fat_mass_kg ~ age_group + sex, data = x)
    mb <- lm(as.formula(paste0("log(", v, ") ~ age_group + sex + fat_mass_kg")), data = x)
    b <- coef(mb)[["fat_mass_kg"]]
    unlist(lapply(c("age_group61-75", "age_group>75"), function(g) {
      a <- coef(ma)[[g]]; dir <- coef(mb)[[g]]
      setNames(c(a * b + dir, dir, a * b), paste(g, c("total", "direct", "indirect"), sep = "|"))
    }))
  }
  est <- ef(dd)
  bt <- t(replicate(NBOOT, {
    idx <- unlist(lapply(split(seq_len(nrow(dd)), dd$age_group), function(i) sample(i, length(i), replace = TRUE)))
    ef(dd[idx, ])
  }))
  table_out <- tibble(name = names(est), est = est, lo = apply(bt, 2, quantile, .025), hi = apply(bt, 2, quantile, .975),
                p_boot = apply(bt, 2, function(x) min(1, 2 * min(mean(x <= 0), mean(x >= 0))))) |>
    tidyr::separate(name, c("term", "effect"), sep = "\\|") |>
    mutate(comparison = factor(recode(term, "age_group61-75" = "61-75 vs 40-60", "age_group>75" = ">75 vs 40-60"),
                              c("61-75 vs 40-60", ">75 vs 40-60")),
           pct = (exp(est) - 1) * 100, pct_lo = (exp(lo) - 1) * 100, pct_hi = (exp(hi) - 1) * 100,
           effect = factor(effect, c("total", "direct", "indirect"),
                           c("Total effect", "Direct effect\n(at equal fat mass)", "Indirect effect")))
  g <- ggplot(table_out, aes(pct, factor(effect, rev(levels(effect))), colour = comparison)) +
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = .3) +
    geom_pointrange(aes(xmin = pct_lo, xmax = pct_hi), size = .4, linewidth = .7) +
    facet_wrap(~ comparison, ncol = 1) +
    scale_colour_manual(values = c("61-75 vs 40-60" = group_colors[["61-75"]], ">75 vs 40-60" = group_colors[[">75"]]), guide = "none") +
    labs(x = "Difference vs. 40-60 group (%), 95% bootstrap CI", y = NULL, title = title) +
    theme(panel.grid.major.y = element_line(colour = "grey92", linewidth = .3))
  list(fig = g, table_out = mutate(table_out, adipokine = v) |> select(adipokine, comparison, effect, pct, pct_lo, pct_hi, p_boot))
}
gl <- compute_fat_mass("leptin", "Leptin (ng/mL, log scale)", "A. Leptin and fat mass")
ga <- compute_fat_mass("adiponectin", "Adiponectin (ng/mL, log scale)", "C. Adiponectin and fat mass")
ml <- fit_mediation("leptin", "B. Leptin: mediation by fat mass")
ma <- fit_mediation("adiponectin", "D. Adiponectin: mediation by fat mass")
save_table(bind_rows(gl$table_out, ga$table_out), "Q1_adipokines_fat_mass_by_age_group")
save_table(bind_rows(ml$table_out, ma$table_out) |> mutate(effect = str_replace_all(effect, "\n", " ")), "Q2_mediation_leptin_adiponectin")
save_figure(ga$fig + labs(title = "Adiponectin and fat mass by age group"), "Fig6b_adiponectin_fatmass", 7, 5.2)
save_figure(ma$fig + labs(title = "Does fat mass explain the age difference in adiponectin?"), "Fig7b_mediation_adiponectin", 7, 5)
fig2_comb <- (gl$fig + ml$fig) / (ga$fig + ma$fig) +
  plot_layout(guides = "collect", widths = c(1.15, 1)) &
  theme(legend.position = "bottom", text = element_text(family = "serif", colour = "black"))
save_figure(fig2_comb, "Figure2_combined_leptin_adiponectin", 11, 9.5)

forest_lum <- filter(forest, panel == "Immune mediators (Luminex)")
fig3a <- ggplot(forest_lum, aes(ratio, reorder(item, dif_pct), colour = comparison)) +
  geom_vline(xintercept = 1, colour = "black", linewidth = .3, linetype = "dashed") +
  geom_pointrange(aes(xmin = r_inf, xmax = r_sup, shape = sig), position = position_dodge(width = .6), size = .3) +
  scale_x_continuous(trans = "log10", breaks = c(0.125, 0.25, 0.5, 1, 2, 4, 8, 16), labels = display_label_pct) +
  scale_shape_manual(values = c(`FALSE` = 1, `TRUE` = 19), limits = c("FALSE", "TRUE"), drop = FALSE,
                     labels = c("p ≥ 0.05", "p < 0.05"), name = NULL) +
  scale_colour_manual(values = c("61-75 vs 40-60" = group_colors[["61-75"]], ">75 vs 40-60" = group_colors[[">75"]]), name = NULL) +
  guides(colour = guide_legend(order = 1, nrow = 2), shape = guide_legend(order = 2, nrow = 2)) +
  labs(x = "Difference vs. 40-60 group (%, log scale)", y = NULL, title = "A. Immune mediators") +
  theme(panel.grid.major.y = element_line(colour = "grey92", linewidth = .3))
# Main and supplementary figures
FINAL_FIG_DIR <- file.path(RESULTS_DIR, "figures_final_manuscript")
dir.create(FINAL_FIG_DIR, showWarnings = FALSE)
save_final_figure <- function(p, name, w, h) ggsave(file.path(FINAL_FIG_DIR, paste0(name, ".tiff")), p, width = w, height = h,
                                            dpi = 300, bg = "white", device = "tiff", compression = "lzw")
remove_plot_text <- labs(title = NULL, subtitle = NULL, caption = NULL)
plot_theme_tag <- theme(plot.tag = element_text(face = "bold", size = 15, family = "serif", colour = "black"))
combine_plots <- function(..., ncol = NULL, nrow = NULL, widths = NULL)
  wrap_plots(..., ncol = ncol, nrow = nrow, widths = widths) + plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "A") &
  theme(legend.position = "bottom", text = element_text(family = "serif", colour = "black")) & plot_theme_tag

# Format mediator labels for publication.
format_mediator <- function(x) {
  x <- as.character(x)
  x <- sub("^(IL|CCL|CXCL)(\\d)", "\\1-\\2", sub("^IL1RA$", "IL-1RA", x))
  x <- sub("^GCSF$", "G-CSF", sub("^GMCSF$", "GM-CSF", sub("^PDGFBB$", "PDGF-BB", sub("^IFNG$", "IFN-γ", sub("^TNFA$", "TNF-α", x)))))
  sub("^(CCL|CXCL)-", "\\1", x)
}
fig3a$data <- mutate(forest_lum, item = format_mediator(item))
fig5b$data <- mutate(loadings, mediator = format_mediator(mediator))
fig5a <- fig5a + guides(colour = guide_legend(order = 1), shape = guide_legend(order = 2))
study_data_f4 <- study_data_f4 |> mutate(mediator = factor(format_mediator(mediator), unique(format_mediator(levels(mediator)))))

# Figure 1. One panel per adipokine with brackets and significance markers
adipokine_panel <- function(a, y_axis) {
  ggplot(filter(long_ad, adipokine == a), aes(age_group, value / 1000)) +
    geom_boxplot(outlier.shape = NA, width = .5, colour = "black", fill = NA, linewidth = .4) +
    geom_jitter(aes(colour = sex), width = .12, size = 1.9, alpha = .9) +
    geom_segment(data = filter(sig1, adipokine == a), aes(x = 1, xend = x2, y = y, yend = y), inherit.aes = FALSE, linewidth = .4) +
    geom_segment(data = filter(sig1, adipokine == a), aes(x = 1, xend = 1, y = y, yend = y - cell_range * .025), inherit.aes = FALSE, linewidth = .4) +
    geom_segment(data = filter(sig1, adipokine == a), aes(x = x2, xend = x2, y = y, yend = y - cell_range * .025), inherit.aes = FALSE, linewidth = .4) +
    geom_text(data = filter(sig1, adipokine == a), aes(x = (1 + x2) / 2, y = y + cell_range * .01, label = lab), inherit.aes = FALSE,
              size = 5, vjust = 0, family = "serif") +
    geom_blank(data = filter(mutate(panel_limits, y = ymax + (ymax - ymin) * .2), adipokine == a), aes(x = 1, y = y), inherit.aes = FALSE) +
    facet_wrap(~ adipokine) +
    scale_y_continuous(breaks = scales::breaks_pretty(n = 6)) +
    scale_colour_manual(values = sex_colors, name = NULL) +
    labs(x = if (a == "Adiponectin") "Age group (years)" else NULL, y = y_axis)
}
figure1_final <- combine_plots(adipokine_panel("Leptin", "ng/mL"), adipokine_panel("Adiponectin", NULL), adipokine_panel("Resistin", NULL), nrow = 1)
save_final_figure(figure1_final, "Figure1_adipokines", 8, 4.3)

# Figure 2. Fit a common fat mass slope across age groups to compare groups at equal fat mass.
# Report the interaction p value in the legend.
compute_fat_mass_additive <- function(v, axis_label_y) {
  dd <- d |> filter(!is.na(.data[[v]]), !is.na(fat_mass_kg))
  m_i <- lm(as.formula(paste0("log(", v, ") ~ fat_mass_kg * age_group + sex")), data = dd)
  m_a <- lm(as.formula(paste0("log(", v, ") ~ fat_mass_kg + age_group + sex")), data = dd)
  fx <- dd |> group_by(age_group) |> summarise(lo = min(fat_mass_kg), hi = max(fat_mass_kg))
  gr <- map_dfr(seq_len(nrow(fx)), function(i)
    tidyr::crossing(age_group = as.character(fx$age_group[i]), fat_mass_kg = seq(fx$lo[i], fx$hi[i], length.out = 60),
                    sex = factor(levels(dd$sex), levels(dd$sex)))) |> mutate(age_group = factor(age_group, levels(dd$age_group)))
  gr$pred <- predict(m_a, newdata = gr)
  gr <- gr |> group_by(age_group, fat_mass_kg) |> summarise(pred = exp(mean(pred)), .groups = "drop")
  ci <- lmtest::coefci(m_a, vcov. = sandwich::vcovHC(m_a, type = "HC3"))["fat_mass_kg", ]
  g <- ggplot(mutate(dd, sex = plot_sex(sex)), aes(fat_mass_kg, .data[[v]] / 1000)) +
    geom_point(aes(colour = age_group, shape = sex), size = 2.1, alpha = .9) +
    geom_line(data = gr, aes(y = pred / 1000, colour = age_group), linewidth = 1) +
    scale_y_log10(breaks = c(2, 3, 4, 5, 6, 8, 10, 12, 15, 20, 30)) + expand_limits(y = 3.8) +
    scale_colour_manual(values = group_colors, name = "Age group") +
    scale_shape_manual(values = c(Female = 16, Male = 17), name = NULL) +
    guides(colour = guide_legend(order = 1), shape = guide_legend(order = 2)) +
    labs(x = "Fat mass (kg)", y = axis_label_y)
  list(fig = g, table_out = tibble(adipokine = v, n = nrow(dd),
                             pct_per_kg = (exp(coef(m_a)[["fat_mass_kg"]]) - 1) * 100,
                             pct_per_kg_ci_low = (exp(ci[1]) - 1) * 100, pct_per_kg_ci_high = (exp(ci[2]) - 1) * 100,
                             p_interaction = wald_rob(m_i, grep("^fat_mass_kg:age_group", names(coef(m_i)))),
                             p_group_at_equal_fat_mass_additive = robust_group_p(m_a)))
}
gl2 <- compute_fat_mass_additive("leptin", "Leptin (ng/mL, log scale)")
ga2 <- compute_fat_mass_additive("adiponectin", "Adiponectin (ng/mL, log scale)")
save_table(bind_rows(gl2$table_out, ga2$table_out), "S1_adipokines_fat_mass_additive_model")
fig2_final <- combine_plots(gl2$fig + remove_plot_text, ml$fig + remove_plot_text + labs(x = "Difference in leptin vs. 40-60 group (%)"),
                  ga2$fig + remove_plot_text, ma$fig + remove_plot_text + labs(x = "Difference in adiponectin vs. 40-60 group (%)"),
                  ncol = 2, widths = c(1.15, 1))
save_final_figure(fig2_final, "Figure2_fatmass_adipokines", 11, 9.5)

# Figure 3. Immune mediator contrasts and the chemokine score
fig3_final <- combine_plots(fig3a + remove_plot_text, figN + remove_plot_text, nrow = 1, widths = c(1.35, 1))
save_final_figure(fig3_final, "Figure3_immune_mediators", 11, 6.5)

# Figure 4 and Figure S1. Continuous age models by outcome
panel_o <- function(pn, mid_color = FALSE) {
  filt <- function(x) filter(x, panel == pn)
  ggplot(filt(curves), aes(age)) +
    geom_vline(xintercept = 70, linetype = "dotted", colour = "grey55") +
    geom_point(data = filt(points), aes(y = y, colour = sex), size = 1.8, alpha = .85) +
    geom_ribbon(aes(ymin = lo, ymax = hi), fill = "grey70", alpha = .35) +
    geom_line(aes(y = fit), linewidth = .9, colour = "black") +
    facet_wrap(~ panel) +
    scale_colour_manual(values = sex_colors, name = NULL) +
    labs(x = if (mid_color) "Age (years)" else NULL, y = NULL)
}
fig4_final <- combine_plots(panel_o("Fat mass (kg)"), panel_o("Leptin (ng/mL)", TRUE), panel_o("Adiponectin (ng/mL)"), nrow = 1)
save_final_figure(fig4_final, "Figure4_age_continuous", 10, 4)
figS1_final <- combine_plots(panel_o("Leptin per kg fat mass (ng/mL/kg)"), panel_o("Resistin (ng/mL)", TRUE), panel_o("Chemokine score (z)"), nrow = 1)
save_final_figure(figS1_final, "FigureS1_age_continuous_other", 10, 4)

# Figure S2. Correlation coefficients and sensitivity to additional age adjustment
table_out_f_age <- map_dfr(adipo_f, function(a) map_dfr(frequently_detected, function(v)
  bind_cols(tibble(adipokine = a, mediator = nm(v)), partial(a, paste0(v, "_imp"), dl, cov = c("sex", "fat_mass_kg", "age"))))) |>
  group_by(adipokine) |> mutate(p_fdr = p.adjust(p, "BH")) |> ungroup()
save_table(left_join(table_out_f, table_out_f_age, by = c("adipokine", "mediator"), suffix = c("", "_with_age")),
          "S2_partial_correlations_with_and_without_age")
figS2_final <- ggplot(study_data_f4, aes(mediator, adipokine, fill = rho_partial)) +
  geom_tile(colour = "white", linewidth = .8) +
  geom_text(aes(label = sprintf("%.2f", rho_partial), fontface = ifelse(p < 0.05, "bold", "plain")),
            family = "serif", size = 3.3, colour = "black") +
  scale_fill_gradient2(low = purple, mid = mid_color, high = orange, midpoint = 0, limits = c(-.6, .6),
                       breaks = c(-.6, -.3, 0, .3, .6), oob = scales::squish, name = "Partial ρ") +
  scale_x_discrete(position = "top") +
  guides(fill = guide_colourbar(barwidth = unit(5, "cm"), barheight = unit(.35, "cm"), title.vjust = .8)) +
  labs(x = NULL, y = NULL) +
  theme(axis.line = element_blank(), axis.ticks = element_blank(),
        axis.text.x.top = element_text(angle = 45, hjust = 0, vjust = 0))
save_final_figure(figS2_final, "FigureS2_adipokine_mediator_correlations", 9, 3.6)

# Figure S3. Principal component scores and loadings
# Use invisible points along each arrow to keep labels clear of the arrows.
axis_label_s3 <- bind_rows(mutate(loadings, mediator = format_mediator(mediator)),
                    map_dfr(seq(0.025, 0.975, length.out = 40), function(f)
                      transmute(loadings, PC1 = PC1 * f, PC2 = PC2 * f, mediator = "")))
fig5b$layers[[4]] <- NULL
fig5b <- fig5b + ggrepel::geom_text_repel(data = axis_label_s3, aes(label = mediator), bg.colour = "white", bg.r = .15, size = 3, colour = "black",
                                          family = "serif", max.overlaps = Inf, seed = 1, box.padding = .6, point.padding = .2,
                                          force = 3, min.segment.length = 0, segment.colour = "grey80")
figS3_final <- combine_plots(fig5a + remove_plot_text, fig5b + remove_plot_text, nrow = 1)
save_final_figure(figS3_final, "FigureS3_pca", 11, 5.5)
message("Final figures saved to ", normalizePath(FINAL_FIG_DIR))
# Biogerontology figures at 600 dpi
JOURNAL_FIG_DIR <- file.path(RESULTS_DIR, "figures_biogerontology")
dir.create(JOURNAL_FIG_DIR, showWarnings = FALSE)
save_journal_figure <- function(p, name, h_mm, w_mm = 174) ggsave(file.path(JOURNAL_FIG_DIR, paste0(name, ".tiff")), p, width = w_mm, height = h_mm,
                                                       units = "mm", dpi = 600, bg = "white", device = "tiff", compression = "lzw")
plot_theme_bg <- theme(text = element_text(family = "serif", colour = "black", size = 8),
                 axis.text = element_text(family = "serif", colour = "black", size = 8),
                 axis.title = element_text(size = 8), strip.text = element_text(size = 8, colour = "black"),
                 legend.text = element_text(size = 8), legend.title = element_text(size = 8),
                 legend.position = "bottom", legend.margin = margin(0, 0, 0, 0),
                 panel.grid.major.x = element_blank(), panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
                 plot.tag = element_text(face = "bold", size = 10, family = "serif", colour = "black"))
combine_plots_bg <- function(..., ncol = NULL, nrow = NULL, widths = NULL)
  wrap_plots(..., ncol = ncol, nrow = nrow, widths = widths) + plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "a") & plot_theme_bg

# Figure 1. Adipokines by age group at a print width of 174 mm
adipokine_panel_bg <- function(a, y_axis) {
  p <- adipokine_panel(a, y_axis)
  p$layers[[6]]$aes_params$size <- 4
  p$layers[[2]]$aes_params$size <- 1.3
  p
}
bg1 <- combine_plots_bg(adipokine_panel_bg("Leptin", "ng/mL"), adipokine_panel_bg("Adiponectin", NULL), adipokine_panel_bg("Resistin", NULL), nrow = 1)
save_journal_figure(bg1, "Fig1", 80)

# Figure 2. Continuous age models
panel_o_bg <- function(pn, mid_color = FALSE) { p <- panel_o(pn, mid_color); p$layers[[2]]$aes_params$size <- 1.2; p }
bg2 <- combine_plots_bg(panel_o_bg("Fat mass (kg)"), panel_o_bg("Leptin (ng/mL)", TRUE), panel_o_bg("Adiponectin (ng/mL)"), nrow = 1)
save_journal_figure(bg2, "Fig2", 72)

# Figure 3. Fat mass and adjusted age-group differences
smaller_points <- function(p, size_value) {
  for (i in seq_along(p$layers)) {
    if (inherits(p$layers[[i]]$geom, "GeomPoint")) {
      p$layers[[i]]$aes_params$size <- size_value
    }
  }
  p
}
bg3 <- combine_plots_bg(smaller_points(gl2$fig, 1.3) + remove_plot_text,
                ml$fig + remove_plot_text + labs(x = "Difference in leptin vs. 40-60 group (%)"),
                smaller_points(ga2$fig, 1.3) + remove_plot_text,
                ma$fig + remove_plot_text + labs(x = "Difference in adiponectin vs. 40-60 group (%)"),
                ncol = 2, widths = c(1.1, 1))
save_journal_figure(bg3, "Fig3", 150)

# Figure 4. Immune mediators
figN_bg <- figN; figN_bg$layers[[2]]$aes_params$size <- 1.3; figN_bg$layers[[4]]$aes_params$size <- 2.2
bg4 <- combine_plots_bg(fig3a + remove_plot_text, figN_bg + remove_plot_text, nrow = 1, widths = c(1.35, 1))
save_journal_figure(bg4, "Fig4", 110)

# Online Resource 1. Continuous age models for additional outcomes
bgS1 <- combine_plots_bg(panel_o_bg("Leptin per kg fat mass (ng/mL/kg)"), panel_o_bg("Resistin (ng/mL)", TRUE), panel_o_bg("Chemokine score (z)"), nrow = 1)
save_journal_figure(bgS1, "Online_Resource_1", 72)

# Online Resource 2. Correlation coefficients
bgS2 <- figS2_final
bgS2$layers[[2]]$aes_params$size <- 8 / .pt
bgS2 <- bgS2 + guides(fill = guide_colourbar(barwidth = unit(3.5, "cm"), barheight = unit(.25, "cm"), title.vjust = .8)) + plot_theme_bg
save_journal_figure(bgS2, "Online_Resource_2", 72)

# Online Resource 3. Principal component analysis
fig5b_bg <- fig5b
fig5b_bg$layers[[length(fig5b_bg$layers)]]$aes_params$size <- 8 / .pt
bgS3 <- combine_plots_bg(smaller_points(fig5a, 1.5) + remove_plot_text, fig5b_bg + remove_plot_text, nrow = 1)
save_journal_figure(bgS3, "Online_Resource_3", 95)
message("Biogerontology figures saved to ", normalizePath(JOURNAL_FIG_DIR))

writeLines(capture.output(sessionInfo()), file.path(RESULTS_DIR, "sessionInfo.txt"))
