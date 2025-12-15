## 0) Packages

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(emmeans)
})

## Model for data separation
USE_FIRTH_FOR_ATTEMPT <- TRUE
if (USE_FIRTH_FOR_ATTEMPT) {
  if (!requireNamespace("logistf", quietly = TRUE)) {
    install.packages("logistf")
  }
  suppressPackageStartupMessages(library(logistf))
}

## 1) Import Excel file (3 sheets)

file_name <- "blob_metaux.xlsx"
metals <- c("Zn2+", "Cu2+", "Pb2+")

import_sheet <- function(sheet_index, metal_name) {
  df <- read_excel(file_name, sheet = sheet_index)
  df %>%
    rename(conc_raw = 1) %>%
    pivot_longer(cols = -conc_raw, names_to = "individual", values_to = "score") %>%
    mutate(metal = metal_name, conc_raw = as.character(conc_raw))
}

data_raw <- bind_rows(
  import_sheet(1, metals[1]),
  import_sheet(2, metals[2]),
  import_sheet(3, metals[3])
)


## 2) Data cleaning and recoding (removing the N/A and attributing values for each case)
data <- data_raw %>%
  mutate(
    conc_char = trimws(conc_raw),
    conc_num  = suppressWarnings(as.numeric(conc_char)),
    concentration = case_when(
      conc_char %in% c("T","t") ~ 0,
      conc_char %in% c("Concentration (mM)", "Concentration") ~ NA_real_,
      is.na(conc_char) ~ NA_real_,
      TRUE ~ conc_num
    ),
    score = trimws(gsub("[()]", "", score)),
    
    ## Keep a fixed metal order (does NOT mean "reference as control" in interpretation)
    metal = factor(metal, levels = c("Zn2+","Cu2+","Pb2+")),
    
    ## Exclude dead/contaminated blobs
    alive = if_else(score == "N/A" | is.na(score), 0L, 1L),
    
    ## Ordered behavioural score
    score_ord = case_when(
      score == "-"   ~ "-",
      score == "+"   ~ "+",
      score == "++"  ~ "++",
      score == "+++" ~ "+++",
      TRUE           ~ NA_character_
    ),
    score_ord = factor(score_ord, ordered = TRUE, levels = c("-", "+", "++", "+++")),
    
    ## Behavioural variables 
    attempt = case_when(
      alive == 1L & score_ord %in% c("+","++","+++") ~ 1L,
      alive == 1L & score_ord == "-" ~ 0L,
      TRUE ~ NA_integer_
    ),
    reach50 = case_when(
      alive == 1L & score_ord %in% c("++","+++") ~ 1L,
      alive == 1L & score_ord %in% c("-","+")   ~ 0L,
      TRUE ~ NA_integer_
    ),
    success = case_when(
      alive == 1L & score_ord == "+++" ~ 1L,
      alive == 1L & score_ord %in% c("-","+","++") ~ 0L,
      TRUE ~ NA_integer_
    ),
    
    ## Log concentration for modelling (safe for 0)
    log_conc = log10(concentration + 1e-9)
  ) %>%
  filter(!is.na(concentration), alive == 1L, !is.na(score_ord))

cat("\n=== Sample sizes by metal and concentration ===\n")
print(table(data$metal, data$concentration))

cat("\n=== Score distribution (excluding N/A) ===\n")
print(table(data$score_ord))

## For safe log-scale plotting when concentration includes 0
min_pos_conc <- min(data$concentration[data$concentration > 0], na.rm = TRUE)
zero_plot_value <- min_pos_conc / 2

## 3) Models: additive vs interaction

## --- Reach50 (GLM) ---
m_reach50_add <- glm(reach50 ~ metal + log_conc, data = data, family = binomial)
m_reach50_int <- glm(reach50 ~ metal * log_conc, data = data, family = binomial)

## --- Success (GLM) ---
m_success_add <- glm(success ~ metal + log_conc, data = data, family = binomial)
m_success_int <- glm(success ~ metal * log_conc, data = data, family = binomial)

## --- Attempt (GLM or Firth) ---
if (!USE_FIRTH_FOR_ATTEMPT) {
  m_attempt_add <- glm(attempt ~ metal + log_conc, data = data, family = binomial)
  m_attempt_int <- glm(attempt ~ metal * log_conc, data = data, family = binomial)
} else {
  ## Firth (additive + interaction)
  m_attempt_add_f <- logistf(
    attempt ~ metal + log_conc,
    data = data,
    plcontrol = logistpl.control(maxit = 5000)
  )
  m_attempt_int_f <- logistf(
    attempt ~ metal * log_conc,
    data = data,
    plcontrol = logistpl.control(maxit = 5000)
  )
}

## 4) Model comparison report 

cat("\n\n==============================\n")
cat("MODEL COMPARISON (Additive vs Interaction)\n")
cat("==============================\n")

## Reach50: LRT valid (nested GLMs)
lrt_reach50 <- anova(m_reach50_add, m_reach50_int, test = "Chisq")
cat("\n--- Reach ≥ 50% (GLM) ---\n")
cat("AIC additive     :", AIC(m_reach50_add), "\n")
cat("AIC interaction  :", AIC(m_reach50_int), "\n")
print(lrt_reach50)

## Success: LRT valid
lrt_success <- anova(m_success_add, m_success_int, test = "Chisq")
cat("\n--- Success (food reached) (GLM) ---\n")
cat("AIC additive     :", AIC(m_success_add), "\n")
cat("AIC interaction  :", AIC(m_success_int), "\n")
print(lrt_success)

## Attempt: no clean LRT with Firth; compare AIC-like not standard.
cat("\n--- Attempt ---\n")
if (!USE_FIRTH_FOR_ATTEMPT) {
  lrt_attempt <- anova(m_attempt_add, m_attempt_int, test = "Chisq")
  cat("AIC additive     :", AIC(m_attempt_add), "\n")
  cat("AIC interaction  :", AIC(m_attempt_int), "\n")
  print(lrt_attempt)
} else {
  cat("Firth logistic used for attempt (separation).\n")
  cat("No standard LRT/AIC comparison; inspect coefficients + predicted curves.\n\n")
  cat("Firth coefficients (additive):\n")
  print(coef(m_attempt_add_f))
  cat("\nFirth coefficients (interaction):\n")
  print(coef(m_attempt_int_f))
}

## Print full summaries 
cat("\n\n==============================\n")
cat("MODEL SUMMARIES\n")
cat("==============================\n")

cat("\n--- Reach ≥ 50% (interaction model) ---\n")
print(summary(m_reach50_int))

cat("\n--- Success (interaction model) ---\n")
print(summary(m_success_int))

if (!USE_FIRTH_FOR_ATTEMPT) {
  cat("\n--- Attempt (interaction model) ---\n")
  print(summary(m_attempt_int))
} else {
  cat("\n--- Attempt (Firth interaction model) ---\n")
  print(m_attempt_int_f)
}


## 5) Pairwise comparisons (Reach50, Success) at selected concentrations

report_conc <- c(0, 0.05, 0.1, 0.5, 1, 2.5, 5, 10, 25, 40, 50)
report_conc <- report_conc[report_conc >= min(data$concentration) &
                             report_conc <= max(data$concentration)]
report_logconc <- log10(report_conc + 1e-9)

cat("\n\n==============================\n")
cat("PAIRWISE METAL COMPARISONS (Tukey-adjusted)\n")
cat("==============================\n")

## With interaction, contrasts depend on concentration (so we condition on log_conc)
cat("\n--- Reach ≥ 50% (interaction model) ---\n")
emm_reach50_byc <- emmeans(m_reach50_int, ~ metal | log_conc,
                           at = list(log_conc = report_logconc))
print(pairs(emm_reach50_byc, type = "response", adjust = "tukey"))

cat("\n--- Success (interaction model) ---\n")
emm_success_byc <- emmeans(m_success_int, ~ metal | log_conc,
                           at = list(log_conc = report_logconc))
print(pairs(emm_success_byc, type = "response", adjust = "tukey"))

cat("\nNOTE: Attempt uses Firth (if enabled), so no emmeans contrasts there.\n")

## 6) Prediction grid + 95% CI (GLM)

grid <- expand.grid(
  metal = levels(data$metal),
  concentration = seq(min(data$concentration), max(data$concentration), length.out = 400)
) %>%
  mutate(
    log_conc = log10(concentration + 1e-9),
    conc_plot = if_else(concentration == 0, zero_plot_value, concentration)
  )

add_glm_ci <- function(model, grid, prefix) {
  pr <- predict(model, newdata = grid, type = "link", se.fit = TRUE)
  grid %>%
    mutate(
      !!paste0("p_", prefix) := plogis(pr$fit),
      !!paste0("low_", prefix) := plogis(pr$fit - 1.96 * pr$se.fit),
      !!paste0("high_", prefix) := plogis(pr$fit + 1.96 * pr$se.fit)
    )
}

## Use interaction models for predictions
grid <- grid %>%
  add_glm_ci(m_reach50_int, ., "reach50") %>%
  add_glm_ci(m_success_int, ., "success")

## Attempt predictions 
if (!USE_FIRTH_FOR_ATTEMPT) {
  grid <- grid %>% add_glm_ci(m_attempt_int, ., "attempt")
} else {
  X <- model.matrix(~ metal * log_conc, data = grid)
  beta <- coef(m_attempt_int_f)
  eta <- as.vector(X %*% beta)
  grid$p_attempt <- plogis(eta)
  grid$low_attempt <- NA_real_
  grid$high_attempt <- NA_real_
}


## 7) Plots (English labels)

## Attempt
plot_attempt <- ggplot(grid, aes(x = conc_plot, y = p_attempt, colour = metal)) +
  geom_line(linewidth = 1.2) +
  scale_x_log10() +
  ylim(0,1) +
  labs(
    title = "Predicted probability of attempt (metal × log_conc)",
    x = "Concentration (mM, log scale)",
    y = "P(attempt)",
    colour = "Metal"
  ) +
  theme_bw(base_size = 14)

if (!USE_FIRTH_FOR_ATTEMPT) {
  plot_attempt <- plot_attempt +
    geom_ribbon(aes(ymin = low_attempt, ymax = high_attempt, fill = metal),
                alpha = 0.15, colour = NA) +
    labs(fill = "Metal")
}

## Reach ≥ 50%
plot_reach50 <- ggplot(grid, aes(x = conc_plot, y = p_reach50, colour = metal, fill = metal)) +
  geom_ribbon(aes(ymin = low_reach50, ymax = high_reach50), alpha = 0.15, colour = NA) +
  geom_line(linewidth = 1.2) +
  scale_x_log10() +
  ylim(0,1) +
  labs(
    title = "Predicted probability of reaching ≥ 50% of the bridge (metal × log_conc)",
    x = "Concentration (mM, log scale)",
    y = "P(reach ≥ 50%)",
    colour = "Metal",
    fill = "Metal"
  ) +
  theme_bw(base_size = 14)

## Success
plot_success <- ggplot(grid, aes(x = conc_plot, y = p_success, colour = metal, fill = metal)) +
  geom_ribbon(aes(ymin = low_success, ymax = high_success), alpha = 0.15, colour = NA) +
  geom_line(linewidth = 1.2) +
  scale_x_log10() +
  ylim(0,1) +
  labs(
    title = "Predicted probability of reaching the food source (metal × log_conc)",
    x = "Concentration (mM, log scale)",
    y = "P(success)",
    colour = "Metal",
    fill = "Metal"
  ) +
  theme_bw(base_size = 14)

print(plot_attempt)
print(plot_reach50)
print(plot_success)


## 8) Summary 3-panel plot (fixed ribbon)

long_grid <- bind_rows(
  grid %>% transmute(metal, conc_plot, stage = "Attempt",
                     p = p_attempt, low = low_attempt, high = high_attempt),
  grid %>% transmute(metal, conc_plot, stage = "Progression ≥ 50%",
                     p = p_reach50, low = low_reach50, high = high_reach50),
  grid %>% transmute(metal, conc_plot, stage = "Success",
                     p = p_success, low = low_success, high = high_success)
) %>%
  mutate(stage = factor(stage, levels = c("Attempt","Progression ≥ 50%","Success")))

summary_plot <- ggplot(long_grid, aes(x = conc_plot, y = p, colour = metal)) +
  geom_line(linewidth = 1.2) +
  scale_x_log10() +
  ylim(0,1) +
  facet_wrap(~ stage, ncol = 1) +
  labs(
    title = "Blob behavioural response to metal concentration (interaction models)",
    x = "Concentration (mM, log scale)",
    y = "Predicted probability",
    colour = "Metal"
  ) +
  theme_bw(base_size = 14)

summary_plot <- summary_plot +
  geom_ribbon(
    data = long_grid %>% filter(!is.na(low) & !is.na(high)),
    aes(x = conc_plot, ymin = low, ymax = high, fill = metal),
    alpha = 0.12, colour = NA, inherit.aes = FALSE
  ) +
  labs(fill = "Metal")

print(summary_plot)


## 9) Biosensor ranges (high-confidence intervals)

threshold_attempt <- 0.20
threshold_reach50 <- 0.50
threshold_success <- 0.20

get_ranges <- function(df, crit_col) {
  df %>%
    arrange(metal, concentration) %>%
    group_by(metal) %>%
    filter(.data[[crit_col]]) %>%
    summarise(
      min_conc = min(concentration, na.rm = TRUE),
      max_conc = max(concentration, na.rm = TRUE),
      .groups = "drop"
    )
}

cat("\n\n==============================\n")
cat("BIOSENSOR RANGES (high-confidence criteria)\n")
cat("==============================\n")

if (!USE_FIRTH_FOR_ATTEMPT) {
  grid <- grid %>% mutate(bio_attempt = (high_attempt < threshold_attempt))
  cat("\n--- Attempt (upper 95% CI < threshold) ---\n")
  print(get_ranges(grid, "bio_attempt"))
} else {
  grid <- grid %>% mutate(bio_attempt = (p_attempt < threshold_attempt))
  cat("\n--- Attempt (Firth; using p only, no CI) ---\n")
  print(get_ranges(grid, "bio_attempt"))
}

grid <- grid %>% mutate(bio_reach50 = (high_reach50 < threshold_reach50))
cat("\n--- Reach ≥ 50% (upper 95% CI < threshold) ---\n")
print(get_ranges(grid, "bio_reach50"))

grid <- grid %>% mutate(bio_success = (high_success < threshold_success))
cat("\n--- Success (upper 95% CI < threshold) ---\n")
tmp <- get_ranges(grid, "bio_success")
if (nrow(tmp) == 0) {
  cat("No high-confidence biosensor range detected for success at the chosen threshold.\n")
} else {
  print(tmp)
}


## 10) Observed score heatmap

tab_scores <- data %>%
  count(metal, concentration, score_ord) %>%
  group_by(metal, concentration) %>%
  mutate(prop = n / sum(n)) %>%
  ungroup()

heatmap_plot <- ggplot(tab_scores, aes(x = factor(concentration), y = score_ord, fill = prop)) +
  geom_tile() +
  facet_wrap(~ metal) +
  scale_fill_viridis_c() +
  labs(
    title = "Observed score distribution by metal and concentration",
    x = "Concentration (mM)",
    y = "Score category",
    fill = "Proportion"
  ) +
  theme_bw(base_size = 14)

print(heatmap_plot)

