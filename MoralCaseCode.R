# =============================================================================
# PISA 2022 — The Curiosity Gap
# Analysis script accompanying the blog post.
# Author: Chris Reid (https://www.chris-reid.co.uk)
#
# Data:
#   PISA 2022 Student Questionnaire data file (CY08MSP_STU_QQQ.sav),
#   available from the OECD PISA database:
#   https://www.oecd.org/pisa/data/2022database/
#
# What this script does:
#   PART A (England only, REGION == 82611)
#     A1. Filter, clean, build ESCS quintiles labelled "Poorest"–"Wealthiest".
#     A2. Achievement (PV1 maths/reading/science) by quintile, and the
#         attainment-gap chart for poorest vs wealthiest.
#     A3. General curiosity (Q01) and school-curiosity (Q05) by quintile.
#     A4. Headline chart: poorest vs wealthiest, general vs school curiosity.
#     A5. Joint regression PV1 ~ Q01 + Q05 + ESCS (whole-England sample).
#     A6. Within-Q1 regression PV1 ~ Q05_strong + PERSEVAGR + GROSAGR + ESCS
#         and the same with single items, plus a points-and-months table.
#
#   PART B (all countries — single items, complete-case)
#     B1. Build dataset and within-country ESCS quintiles.
#     B2. Per-country table: national avg, score for strongly-agreeing
#         students on each item (overall and within Q1).
#     B3. Lift over country baselines, plus Q05-advantage vs other items.
#     B4. Visualisations of the worldwide result.
#
#   ADD-ON (country-level rankings on attainment gap and curiosity gap-of-gaps)
#     Computes two rankings across all available geographies and shows where
#     England sits on each. Defined and documented in its own header below.
#
# A note on the UK
#   Part B treats the UK as a single unit (CNT == "GBR"), pooling England,
#   Wales, Scotland and Northern Ireland. This is the conventional PISA-level
#   unit for cross-country comparison and is appropriate for the lift-over-
#   baseline analysis in B3.
#
#   The Add-on instead splits England out (REGION == 82611) and drops the
#   other three UK nations from the ranking, so that the England-specific
#   curriculum claim isn't diluted by Scotland's and Wales's different
#   systems. The two sections answer subtly different questions, so the
#   geographic unit differs by design.
#
# Methodological notes (compressed):
#   * Uses PV1 throughout (exploratory blog-level analysis). Pooled PV1–10
#     would typically give similar point estimates for descriptive work
#     like this; the difference matters more for SEs / CIs.
#   * Cross-sectional, so all associations are descriptive, not causal.
#   * Single items are noisier than multi-item scales; in places (A6) the
#     single-item and scale-based versions are reported side by side.
#   * Likert thresholding: "agrees" throughout means "agree" or "strongly
#     agree" (Q01 >= 3, Q05 >= 3 on the 1–4 scale). The headline England
#     curiosity-gap numbers depend on this choice; a strongly-agree-only
#     version moves the numbers but not the ranking.
#   * Some PISA 2022 items are matrix-sampled (a random subset of items per
#     student), which reduces available N for some item combinations.
#   * Weights are used for means; full survey-design variance estimation
#     (BRR with replicate weights) is not implemented. Treat all results as
#     descriptive — don't read any SE / p-value as a formal inferential claim.
# =============================================================================

# ---- 0. Setup ---------------------------------------------------------------

library(haven)
library(dplyr)
library(tidyr)
library(ggplot2)
library(Hmisc)   # weighted quantile/variance

# Load the PISA 2022 student file (uncomment and adjust path as needed)
# PISA_2022Stu <- read_sav("CY08MSP_STU_QQQ.sav")

# Rule of thumb for converting PISA points to schooling time
# (OECD: roughly 20 points of attainment ≈ 1 year of schooling)
PTS_PER_YEAR <- 20

# Helpers ---------------------------------------------------------------------

clean_likert <- function(x, missing_codes = c(95, 97, 98, 99)) {
  ifelse(x %in% missing_codes, NA_real_, as.numeric(x))
}

safe_wmean <- function(x, w) {
  ok <- !is.na(x) & !is.na(w)
  if (sum(ok) == 0) return(NA_real_)
  weighted.mean(x[ok], w[ok])
}

pts_to_months <- function(pts) pts / PTS_PER_YEAR * 12


# =============================================================================
# PART A — ENGLAND
# =============================================================================

# ---- A1. Filter England, clean items, build ESCS quintiles -----------------

england <- PISA_2022Stu %>%
  filter(REGION == 82611) %>%               # 82611 = Great Britain: England
  mutate(
    Q01_general = clean_likert(ST301Q01JA),  # "I am curious about many different things"
    Q05_school  = clean_likert(ST301Q05JA),  # "I love learning new things in school"
    # Single-item growth-mindset proxy (reverse-coded: original is fixed-mindset)
    GM_item     = 5 - clean_likert(ST263Q02JA),
    # Single-item perseverance (higher = finishes boring tasks)
    PERS_item   = clean_likert(ST307Q03JA),
    # Binary: strongly agrees they love learning new things in school
    Q05_strong  = case_when(
      Q05_school == 4   ~ 1L,
      Q05_school %in% 1:3 ~ 0L,
      TRUE              ~ NA_integer_
    )
  )

cat(sprintf("\nEngland total sample: %d students (unweighted)\n", nrow(england)))

# Weighted ESCS quintiles, labelled at the extremes
escs_cuts_eng <- Hmisc::wtd.quantile(
  england$ESCS, weights = england$W_FSTUWT,
  probs = seq(0, 1, 0.2), na.rm = TRUE
)
england <- england %>%
  mutate(escs_q = cut(
    ESCS, breaks = escs_cuts_eng,
    labels = c("Poorest", "Q2", "Q3", "Q4", "Wealthiest"),
    include.lowest = TRUE
  ))


# ---- A2. Achievement by quintile + attainment-gap chart --------------------

achievement_by_q <- england %>%
  filter(!is.na(escs_q)) %>%
  group_by(escs_q) %>%
  summarise(
    n         = n(),
    mean_math = weighted.mean(PV1MATH, W_FSTUWT, na.rm = TRUE),
    mean_read = weighted.mean(PV1READ, W_FSTUWT, na.rm = TRUE),
    mean_scie = weighted.mean(PV1SCIE, W_FSTUWT, na.rm = TRUE),
    .groups   = "drop"
  )

cat("\n--- A2. England achievement by ESCS quintile ---\n")
print(achievement_by_q)

# Chart: PV1 maths/reading/science for Poorest vs Wealthiest only
attainment_gap <- achievement_by_q %>%
  filter(escs_q %in% c("Poorest", "Wealthiest")) %>%
  select(escs_q, mean_math, mean_read, mean_scie) %>%
  pivot_longer(starts_with("mean_"),
               names_to = "subject", values_to = "score") %>%
  mutate(subject = recode(subject,
                          mean_math = "Maths",
                          mean_read = "Reading",
                          mean_scie = "Science"
  ))

p_attainment <- ggplot(attainment_gap,
                       aes(x = subject, y = score, fill = escs_q)) +
  geom_col(position = position_dodge(0.8), width = 0.7) +
  geom_text(aes(label = sprintf("%.0f", score)),
            position = position_dodge(0.8), vjust = -0.4) +
  scale_fill_manual(values = c("Poorest"    = "#a53a3a",
                               "Wealthiest" = "#3a6ea5")) +
  coord_cartesian(ylim = c(400, 600)) +
  labs(x = NULL, y = "PV1 score",
       fill = NULL,
       title = "The attainment gap in England",
       subtitle = "PISA 2022, England — bottom vs top ESCS quintile") +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom")
print(p_attainment)


# ---- A3. Curiosity items by quintile ---------------------------------------

items_q <- england %>%
  filter(!is.na(escs_q)) %>%
  group_by(escs_q) %>%
  summarise(
    pct_general = weighted.mean(Q01_general >= 3, W_FSTUWT, na.rm = TRUE) * 100,
    pct_school  = weighted.mean(Q05_school  >= 3, W_FSTUWT, na.rm = TRUE) * 100,
    gap_pp      = pct_general - pct_school,
    n           = n(),
    .groups = "drop"
  )

cat("\n--- A3. England curiosity items (% agree/strongly agree) by quintile ---\n")
print(items_q)


# ---- A4. Headline chart: poorest vs wealthiest on the two items ------------

p_extremes <- items_q %>%
  filter(escs_q %in% c("Poorest", "Wealthiest")) %>%
  select(escs_q, pct_general, pct_school) %>%
  pivot_longer(starts_with("pct_"), names_to = "item", values_to = "pct") %>%
  mutate(item = recode(item,
                       pct_general = "Curious in general",
                       pct_school  = "Loves learning in school"
  )) %>%
  ggplot(aes(x = item, y = pct, fill = escs_q)) +
  geom_col(position = position_dodge(0.8), width = 0.7) +
  geom_text(aes(label = sprintf("%.0f%%", pct)),
            position = position_dodge(0.8), vjust = -0.4) +
  scale_fill_manual(values = c("Poorest"    = "#a53a3a",
                               "Wealthiest" = "#3a6ea5")) +
  coord_cartesian(ylim = c(50, 100)) +
  labs(x = NULL, y = "% agreeing or strongly agreeing", fill = NULL,
       title = "The curiosity is there. School is the bottleneck.",
       subtitle = "PISA 2022, England — bottom vs top ESCS quintile") +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom")
print(p_extremes)


# ---- A5. England joint regression (all students) ---------------------------

cat("\n--- A5. England regression: PV1 ~ Q01_general + Q05_school + ESCS ---\n")
for (o in c("PV1MATH", "PV1READ", "PV1SCIE")) {
  fm <- as.formula(paste(o, "~ Q01_general + Q05_school + ESCS"))
  m  <- lm(fm, data = england, weights = W_FSTUWT)
  cat(sprintf("\n%s (n = %d)\n", o, nobs(m)))
  print(round(summary(m)$coefficients, 3))
}


# ---- A6. Within Q1 only: scale vs single-item -------------------------------

q1_eng <- england %>% filter(escs_q == "Poorest")

cat(sprintf("\nQ1 (Poorest) sample size in England: %d\n", nrow(q1_eng)))

# (i) Scale-based regression — methodologically asymmetric (Q05 single item
#     vs PERSEVAGR/GROSAGR multi-item scales) but constructs are well-measured.

cat("\n--- A6(i). Within Q1: PV1 ~ Q05_strong + PERSEVAGR + GROSAGR + ESCS ---\n")
reg_rows <- list()
for (o in c("PV1MATH", "PV1READ", "PV1SCIE")) {
  fm <- as.formula(paste(o, "~ Q05_strong + PERSEVAGR + GROSAGR + ESCS"))
  m  <- lm(fm, data = q1_eng, weights = W_FSTUWT)
  cat(sprintf("\n%s (n = %d)\n", o, nobs(m)))
  print(round(summary(m)$coefficients, 3))
  
  reg_rows[[o]] <- tibble(
    subject   = sub("PV1", "", o),
    predictor = c("Q05_strong", "PERSEVAGR", "GROSAGR", "ESCS"),
    points    = coef(m)[c("Q05_strong", "PERSEVAGR", "GROSAGR", "ESCS")]
  )
}
reg_results <- bind_rows(reg_rows) %>%
  mutate(months = round(pts_to_months(points), 1),
         points = round(points, 1))

# Easy-to-copy points + months table (one row per predictor, three subjects)
months_table <- reg_results %>%
  mutate(cell = sprintf("%+.1f pts (%+.1f mo)", points, months)) %>%
  select(predictor, subject, cell) %>%
  pivot_wider(names_from = subject, values_from = cell)

cat("\n--- A6(i)b. Points + months-of-progress table (Q1 England) ---\n")
cat("(20 PISA points ≈ 1 year of schooling, OECD rule of thumb)\n\n")
print(months_table)

# (ii) Single-item comparison (Q05 vs single-item GM and PERS), standardised.
#     Apples-to-apples but lower N due to matrix sampling on the items.

q1_eng <- q1_eng %>%
  mutate(
    Q05_z  = as.numeric(scale(Q05_school)),
    GM_z   = as.numeric(scale(GM_item)),
    PERS_z = as.numeric(scale(PERS_item))
  )

cat("\n--- A6(ii). Within Q1: standardised single items + ESCS ---\n")
for (o in c("PV1MATH", "PV1READ", "PV1SCIE")) {
  fm <- as.formula(paste(o, "~ Q05_z + GM_z + PERS_z + ESCS"))
  m  <- lm(fm, data = q1_eng, weights = W_FSTUWT)
  cat(sprintf("\n%s (n = %d)\n", o, nobs(m)))
  print(round(summary(m)$coefficients, 3))
}

cat("\nNote: single-item N is reduced by PISA 2022's matrix-sampling design\n",
    "(each student responded to a random subset of items per construct).\n")

# Free England objects before Part B
rm(q1_eng, items_q, achievement_by_q, escs_cuts_eng, reg_rows); gc()


# =============================================================================
# PART B — ALL COUNTRIES
#
# Geographic unit here: CNT (PISA's country code). The UK appears as a
# single row "GBR" pooling England, Wales, Scotland and Northern Ireland.
# This is the conventional PISA cross-country unit. The Add-on below
# separates England from the rest of the UK for a different purpose.
# =============================================================================

cat("\n\n========== PART B: WORLDWIDE ==========\n")

# ---- B1. Build dataset (single items only, complete-case) ------------------

# Filter to students with all three single items + complete PV1 + ESCS.
# Note: CNT == "GBR" pools all four UK nations (England, Wales, NI, Scotland).

gap_data <- PISA_2022Stu %>%
  filter(!is.na(CNT), !is.na(ESCS)) %>%
  mutate(
    Q05       = clean_likert(ST301Q05JA),
    GM_item   = 5 - clean_likert(ST263Q02JA),    # reverse-coded
    PERS_item = clean_likert(ST307Q03JA),
    PV1_avg   = rowMeans(cbind(PV1MATH, PV1READ, PV1SCIE), na.rm = FALSE)
  ) %>%
  filter(!is.na(Q05), !is.na(GM_item), !is.na(PERS_item), !is.na(PV1_avg))

cat(sprintf("\nB1. Worldwide complete-case sample:\n"))
cat(sprintf("    %d students across %d countries\n",
            nrow(gap_data), length(unique(gap_data$CNT))))

# Within-country ESCS quintiles
gap_data <- gap_data %>%
  group_by(CNT) %>%
  mutate(
    escs_q = cut(
      ESCS,
      breaks = Hmisc::wtd.quantile(ESCS, W_FSTUWT,
                                   probs = seq(0, 1, 0.2), na.rm = TRUE),
      labels = c("Q1", "Q2", "Q3", "Q4", "Q5"),
      include.lowest = TRUE
    )
  ) %>%
  ungroup()


# ---- B2. Per-country table: scores by item, overall and within Q1 ---------

per_country_table <- function(d) {
  tibble(
    n_total        = nrow(d),
    national_avg   = safe_wmean(d$PV1_avg, d$W_FSTUWT),
    avg_pv1_q1     = safe_wmean(d$PV1_avg[d$escs_q == "Q1"],
                                d$W_FSTUWT[d$escs_q == "Q1"]),
    
    # Strongly agree, any wealth
    n_q05_all      = sum(d$Q05 == 4, na.rm = TRUE),
    score_q05_all  = safe_wmean(d$PV1_avg[d$Q05 == 4],
                                d$W_FSTUWT[d$Q05 == 4]),
    n_gm_all       = sum(d$GM_item == 4, na.rm = TRUE),
    score_gm_all   = safe_wmean(d$PV1_avg[d$GM_item == 4],
                                d$W_FSTUWT[d$GM_item == 4]),
    n_pers_all     = sum(d$PERS_item == 5, na.rm = TRUE),
    score_pers_all = safe_wmean(d$PV1_avg[d$PERS_item == 5],
                                d$W_FSTUWT[d$PERS_item == 5]),
    
    # Strongly agree AND in Q1 (lowest wealth)
    n_q05_q1       = sum(d$Q05 == 4 & d$escs_q == "Q1", na.rm = TRUE),
    score_q05_q1   = safe_wmean(d$PV1_avg[d$Q05 == 4 & d$escs_q == "Q1"],
                                d$W_FSTUWT[d$Q05 == 4 & d$escs_q == "Q1"]),
    n_gm_q1        = sum(d$GM_item == 4 & d$escs_q == "Q1", na.rm = TRUE),
    score_gm_q1    = safe_wmean(d$PV1_avg[d$GM_item == 4 & d$escs_q == "Q1"],
                                d$W_FSTUWT[d$GM_item == 4 & d$escs_q == "Q1"]),
    n_pers_q1      = sum(d$PERS_item == 5 & d$escs_q == "Q1", na.rm = TRUE),
    score_pers_q1  = safe_wmean(d$PV1_avg[d$PERS_item == 5 & d$escs_q == "Q1"],
                                d$W_FSTUWT[d$PERS_item == 5 & d$escs_q == "Q1"])
  )
}

country_table <- gap_data %>%
  group_by(CNT) %>%
  group_modify(~ per_country_table(.x)) %>%
  ungroup()

# Filter to countries with adequate Ns in every relevant cell
MIN_N <- 30
country_table_clean <- country_table %>%
  filter(n_q05_all >= MIN_N, n_gm_all >= MIN_N, n_pers_all >= MIN_N,
         n_q05_q1  >= MIN_N, n_gm_q1  >= MIN_N, n_pers_q1  >= MIN_N)

cat(sprintf("\nB2. After MIN_N = %d filter on every relevant cell:\n", MIN_N))
cat(sprintf("    %d countries (of %d) retained\n",
            nrow(country_table_clean), nrow(country_table)))
cat(sprintf("    %d total students across the retained countries\n",
            sum(country_table_clean$n_total)))


# ---- B3. Compute lifts over country baselines and Q05 advantage ------------

country_lift <- country_table_clean %>%
  mutate(
    lift_q05_all  = score_q05_all  - national_avg,
    lift_gm_all   = score_gm_all   - national_avg,
    lift_pers_all = score_pers_all - national_avg,
    lift_q05_q1   = score_q05_q1   - avg_pv1_q1,
    lift_gm_q1    = score_gm_q1    - avg_pv1_q1,
    lift_pers_q1  = score_pers_q1  - avg_pv1_q1
  ) %>%
  rowwise() %>%
  mutate(
    q05_adv_all = lift_q05_all - mean(c(lift_gm_all, lift_pers_all), na.rm = TRUE),
    q05_adv_q1  = lift_q05_q1  - mean(c(lift_gm_q1,  lift_pers_q1),  na.rm = TRUE)
  ) %>%
  ungroup() %>%
  arrange(CNT)

cat("\n--- B3. Average lift across countries ---\n")
cat("All-wealth strongly-agree:\n")
print(country_lift %>% summarise(
  Q05  = round(mean(lift_q05_all,  na.rm = TRUE), 2),
  GM   = round(mean(lift_gm_all,   na.rm = TRUE), 2),
  PERS = round(mean(lift_pers_all, na.rm = TRUE), 2)
))
cat("\nQ1-only strongly-agree:\n")
print(country_lift %>% summarise(
  Q05  = round(mean(lift_q05_q1,  na.rm = TRUE), 2),
  GM   = round(mean(lift_gm_q1,   na.rm = TRUE), 2),
  PERS = round(mean(lift_pers_q1, na.rm = TRUE), 2)
))

cat("\nQ05 advantage vs the mean of the other two:\n")
print(country_lift %>% summarise(
  n_countries           = n(),
  q05_beats_others_all  = sum(q05_adv_all > 0, na.rm = TRUE),
  q05_beats_others_q1   = sum(q05_adv_q1  > 0, na.rm = TRUE),
  mean_q05_adv_all      = round(mean(q05_adv_all, na.rm = TRUE), 2),
  mean_q05_adv_q1       = round(mean(q05_adv_q1,  na.rm = TRUE), 2)
))


# ---- B4. Worldwide visualisations ------------------------------------------

# B4a. Average-lift bar chart, faceted by all-wealth vs Q1-only
lift_summary <- bind_rows(
  country_lift %>% summarise(
    Q05  = mean(lift_q05_all,  na.rm = TRUE),
    PERS = mean(lift_pers_all, na.rm = TRUE),
    GM   = mean(lift_gm_all,   na.rm = TRUE)
  ) %>% mutate(group = "All students"),
  country_lift %>% summarise(
    Q05  = mean(lift_q05_q1,  na.rm = TRUE),
    PERS = mean(lift_pers_q1, na.rm = TRUE),
    GM   = mean(lift_gm_q1,   na.rm = TRUE)
  ) %>% mutate(group = "Poorest students only")
) %>%
  pivot_longer(c(Q05, PERS, GM), names_to = "item", values_to = "lift") %>%
  mutate(
    item  = factor(item,
                   levels = c("Q05", "PERS", "GM"),
                   labels = c("Loves learning\nin school",
                              "Perseverance",
                              "Growth mindset")),
    group = factor(group,
                   levels = c("All students", "Poorest students only"))
  )

p_lifts <- ggplot(lift_summary, aes(x = item, y = lift, fill = item)) +
  geom_col(width = 0.7) +
  geom_hline(yintercept = 0, linewidth = 0.4) +
  geom_text(aes(label = sprintf("%+.1f pts", lift),
                vjust = ifelse(lift >= 0, -0.4, 1.2))) +
  facet_wrap(~ group) +
  scale_fill_manual(values = c("Loves learning\nin school" = "#a53a3a",
                               "Perseverance"              = "#3a6ea5",
                               "Growth mindset"            = "#3a8a3a")) +
  labs(x = NULL,
       y = "Average lift over country baseline (PISA points)",
       title = "Loving school lifts achievement most — especially for the poorest",
       subtitle = sprintf("Mean across %d countries, PISA 2022 (~20 PISA points ≈ 1 year of schooling)",
                          nrow(country_lift))) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "none",
        axis.text.x  = element_text(size = 10, lineheight = 0.9))
print(p_lifts)


# B4b. Country-level distribution of lifts for Q1 students
#       Y-axis labelled in years (20 PISA points ≈ 1 year of schooling).

lift_long_q1 <- country_lift %>%
  select(CNT, lift_q05_q1, lift_pers_q1, lift_gm_q1) %>%
  pivot_longer(-CNT, names_to = "item", values_to = "lift") %>%
  mutate(item = factor(item,
                       levels = c("lift_q05_q1", "lift_pers_q1", "lift_gm_q1"),
                       labels = c("Loves learning\nin school",
                                  "Perseverance",
                                  "Growth mindset")))

year_breaks <- seq(-60, 60, 20)
year_labels <- ifelse(year_breaks == 0, "0",
                      sprintf("%+g yr", year_breaks / PTS_PER_YEAR))

p_dist <- ggplot(lift_long_q1, aes(x = item, y = lift, fill = item)) +
  geom_hline(yintercept = 0, linewidth = 0.4, linetype = "dashed") +
  geom_boxplot(alpha = 0.6, outlier.shape = NA, width = 0.5) +
  geom_jitter(width = 0.1, alpha = 0.45, size = 1.6) +
  scale_y_continuous(breaks = year_breaks, labels = year_labels) +
  scale_fill_manual(values = c("Loves learning\nin school" = "#a53a3a",
                               "Perseverance"              = "#3a6ea5",
                               "Growth mindset"            = "#3a8a3a")) +
  labs(x = NULL,
       y = "Years of schooling equivalent",
       title = "How much each trait lifts the poorest students, by country",
       subtitle = sprintf("Each dot is one country (n = %d). PISA 2022",
                          n_distinct(lift_long_q1$CNT))) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "none",
        axis.text.x  = element_text(size = 10, lineheight = 0.9))
print(p_dist)


# ---- Key numbers summary (worldwide section) -------------------------------

bar <- paste(rep("=", 70), collapse = "")
cat("\n", bar, "\n", sep = "")
cat(" WORLDWIDE SAMPLE — KEY NUMBERS\n")
cat(bar, "\n", sep = "")
cat(sprintf(" Students with all 3 items + PV1 + ESCS:        %s\n",
            format(nrow(gap_data), big.mark = ",")))
cat(sprintf(" Countries represented in that sample:           %d\n",
            length(unique(gap_data$CNT))))
cat(sprintf(" Countries passing MIN_N >= %d cell-size filter: %d\n",
            MIN_N, nrow(country_table_clean)))
cat(sprintf(" Students within those %d countries:              %s\n",
            nrow(country_table_clean),
            format(sum(country_table_clean$n_total), big.mark = ",")))
cat(bar, "\n", sep = "")


# =============================================================================
# End of main analysis
# =============================================================================



# =============================================================================
# ADD-ON: Where does England rank on the attainment gap and curiosity gap?
#
# Two country-level rankings:
#   (a) Attainment gap:   Q5 mean PV1 − Q1 mean PV1
#                         (PV1 = simple mean of MATH/READ/SCIE)
#   (b) Curiosity gap-of-gaps:
#         Within each country, the curiosity gap = % endorsing general
#         curiosity (ST301Q01JA) − % endorsing school-curiosity (ST301Q05JA).
#         Gap-of-gaps = (curiosity gap among Q1) − (curiosity gap among Q5).
#         A larger gap-of-gaps means the poorest are losing more curiosity in
#         the system than the wealthiest are. Higher = worse.
#
# Geographic unit (DIFFERS from Part B):
#   England is included as its own row (REGION == 82611 within CNT == "GBR"),
#   separate from the rest of the UK (which is excluded entirely so it
#   doesn't double-count or dilute England with Scotland's and Wales's
#   different curricula). Part B above keeps the UK as a single GBR row;
#   the two sections answer subtly different questions.
#
# Memory note: this script selects only the 9 needed columns from
# PISA_2022Stu before doing any mutation, which avoids the vector-memory
# exhaustion that hits when mutating the full 1,300+ column student file.
# Recommended: run gc() before sourcing, or run in a fresh R session with
# only PISA_2022Stu loaded.
#
# This section duplicates the library calls and helper functions from the
# top of the file so that the Add-on can be sourced as a standalone script.
# =============================================================================

library(haven)
library(dplyr)
library(tidyr)
library(Hmisc)

# Assumes PISA_2022Stu is loaded
# PISA_2022Stu <- read_sav("CY08MSP_STU_QQQ.sav")

clean_likert <- function(x, missing_codes = c(95, 97, 98, 99)) {
  ifelse(x %in% missing_codes, NA_real_, as.numeric(x))
}

safe_wmean <- function(x, w) {
  ok <- !is.na(x) & !is.na(w)
  if (sum(ok) == 0) return(NA_real_)
  weighted.mean(x[ok], w[ok])
}

gc()  # free memory before starting


# ---- 1. Build slim dataset (9 columns only) --------------------------------

slim <- PISA_2022Stu %>%
  select(CNT, REGION, ESCS, PV1MATH, PV1READ, PV1SCIE,
         ST301Q01JA, ST301Q05JA, W_FSTUWT) %>%
  filter(!is.na(ESCS),
         !is.na(PV1MATH), !is.na(PV1READ), !is.na(PV1SCIE))

slim <- slim %>%
  mutate(
    PV1_avg = (PV1MATH + PV1READ + PV1SCIE) / 3,
    Q01     = clean_likert(ST301Q01JA),
    Q05     = clean_likert(ST301Q05JA),
    # Geographic unit:
    #   ENG  = England specifically (belt-and-braces: must be REGION 82611 AND
    #          CNT "GBR" — REGION codes are country-scoped so the CNT check is
    #          redundant on clean data, but explicit is better than implicit).
    #   NA   = any other UK row (Wales, Scotland, NI). Filtered out below so
    #          we never accidentally pool England with the other UK nations.
    #   else = the country code as given by PISA.
    geo_code = case_when(
      REGION == 82611 & CNT == "GBR" ~ "ENG",
      CNT == "GBR"                   ~ NA_character_,
      TRUE                           ~ CNT
    )
  ) %>%
  filter(!is.na(geo_code)) %>%
  # Drop the big numeric PV1 columns once PV1_avg is computed
  select(-PV1MATH, -PV1READ, -PV1SCIE, -ST301Q01JA, -ST301Q05JA, -REGION, -CNT)

gc()

cat(sprintf("\nSlim ranking dataset: %d students across %d geographies\n",
            nrow(slim), length(unique(slim$geo_code))))


# ---- 2. Within-geography ESCS quintiles ------------------------------------

slim <- slim %>%
  group_by(geo_code) %>%
  mutate(
    escs_q = cut(
      ESCS,
      breaks = Hmisc::wtd.quantile(ESCS, W_FSTUWT,
                                   probs = seq(0, 1, 0.2), na.rm = TRUE),
      labels = c("Q1", "Q2", "Q3", "Q4", "Q5"),
      include.lowest = TRUE
    )
  ) %>%
  ungroup()


# ---- 3. Per-geography Q1 and Q5 summary -----------------------------------

cell_summary <- slim %>%
  filter(escs_q %in% c("Q1", "Q5"), !is.na(escs_q)) %>%
  group_by(geo_code, escs_q) %>%
  summarise(
    n         = n(),
    mean_pv1  = safe_wmean(PV1_avg, W_FSTUWT),
    pct_q01   = weighted.mean(Q01 >= 3, W_FSTUWT, na.rm = TRUE) * 100,
    pct_q05   = weighted.mean(Q05 >= 3, W_FSTUWT, na.rm = TRUE) * 100,
    curio_gap = pct_q01 - pct_q05,
    .groups   = "drop"
  )

rm(slim); gc()  # free the big intermediate

rank_table <- cell_summary %>%
  pivot_wider(names_from = escs_q,
              values_from = c(n, mean_pv1, pct_q01, pct_q05, curio_gap)) %>%
  mutate(
    attainment_gap        = mean_pv1_Q5 - mean_pv1_Q1,
    curiosity_gap_of_gaps = curio_gap_Q1 - curio_gap_Q5
  ) %>%
  filter(!is.na(attainment_gap), !is.na(curiosity_gap_of_gaps),
         n_Q1 >= 30, n_Q5 >= 30)


# ---- 4. Compute ranks (1 = largest gap = worst) ---------------------------

rank_table <- rank_table %>%
  mutate(
    rank_attainment = rank(-attainment_gap,        ties.method = "min"),
    rank_curiosity  = rank(-curiosity_gap_of_gaps, ties.method = "min")
  )

n_geographies <- nrow(rank_table)
cat(sprintf("\nGeographies with adequate Q1 and Q5 sample sizes: %d\n",
            n_geographies))


# ---- 5. England's position --------------------------------------------------

eng_row <- rank_table %>% filter(geo_code == "ENG")

bar <- paste(rep("=", 70), collapse = "")
cat("\n", bar, "\n", sep = "")
cat(" ENGLAND'S RANK\n")
cat(bar, "\n", sep = "")
cat(sprintf(" Attainment gap:        %.1f PISA points\n",
            eng_row$attainment_gap))
cat(sprintf("   rank %d of %d (1 = largest gap)\n",
            eng_row$rank_attainment, n_geographies))
cat("\n")
cat(sprintf(" Curiosity gap-of-gaps: %.1f percentage points\n",
            eng_row$curiosity_gap_of_gaps))
cat(sprintf("   rank %d of %d (1 = largest gap)\n",
            eng_row$rank_curiosity, n_geographies))
cat(bar, "\n", sep = "")


# ---- 6. Full ranking tables -------------------------------------------------

cat("\n--- Full ranking by attainment gap (1 = largest = worst) ---\n")
print(rank_table %>%
        select(geo_code, attainment_gap, rank_attainment,
               curiosity_gap_of_gaps, rank_curiosity) %>%
        arrange(rank_attainment),
      n = Inf)

cat("\n--- Full ranking by curiosity gap-of-gaps (1 = largest = worst) ---\n")
print(rank_table %>%
        select(geo_code, curiosity_gap_of_gaps, rank_curiosity,
               attainment_gap, rank_attainment) %>%
        arrange(rank_curiosity),
      n = Inf)


# ---- 7. Visualisation: top-20 table and scatter plot -----------------------
# Requires ggrepel for non-overlapping point labels.
# If not installed:  install.packages("ggrepel")

library(ggplot2)
library(ggrepel)

# Convert geo_code from haven_labelled to plain character so it labels cleanly
rank_plot <- rank_table %>%
  mutate(geo_code = as.character(geo_code))

# Country-code → full-name lookup, taken from PISA's labelled CNT variable.
# "ENG" is one we created ourselves so it doesn't appear in the original labels.
cnt_labels <- attr(PISA_2022Stu$CNT, "labels")
if (!is.null(cnt_labels)) {
  code_to_name <- setNames(names(cnt_labels), as.character(cnt_labels))
} else {
  code_to_name <- character(0)
}
code_to_name["ENG"] <- "England"

# Top 20 on curiosity gap-of-gaps, sorted descending so the reveal is at the
# bottom of the table — England, rank 1, appears last.
top_20 <- rank_plot %>%
  arrange(rank_curiosity) %>%
  slice(1:20) %>%
  mutate(
    Country = code_to_name[as.character(geo_code)],
    Country = ifelse(is.na(Country) | Country == "",
                     as.character(geo_code), Country)
  ) %>%
  arrange(desc(rank_curiosity)) %>%
  transmute(
    Rank                      = rank_curiosity,
    Country,
    `Curiosity gap (pp)`      = round(curiosity_gap_of_gaps, 1),
    `Attainment gap (pts)`    = round(attainment_gap, 0),
    `Attainment rank (of 75)` = rank_attainment
  )

cat("\n--- TOP 20 on curiosity gap-of-gaps (descending; England at bottom) ---\n")
print(top_20, n = 20)

# Export as CSV — writes to current working directory.
csv_path <- file.path(getwd(), "curiosity_gap_top20.csv")
write.csv(top_20, csv_path, row.names = FALSE)
cat(sprintf("\nTable exported to: %s\n", csv_path))

# Categorise for the scatter plot's colour scheme
rank_plot <- rank_plot %>%
  mutate(
    category = case_when(
      geo_code == "ENG"   ~ "England",
      rank_curiosity <= 7 ~ "Top 7 on curiosity gap",
      TRUE                ~ "Other"
    )
  )

# Which countries get labelled on the chart
labels_to_show <- rank_plot %>%
  filter(geo_code == "ENG" | rank_curiosity <= 7 | rank_attainment <= 3)

p_scatter <- ggplot(rank_plot,
                    aes(x = attainment_gap, y = curiosity_gap_of_gaps)) +
  geom_hline(yintercept = 0, linewidth = 0.3, linetype = "dotted",
             colour = "grey50") +
  geom_point(aes(colour = category, size = category), alpha = 0.85) +
  geom_text_repel(
    data         = labels_to_show,
    aes(label = geo_code, colour = category),
    size         = 3.6,
    fontface     = "bold",
    box.padding  = 0.5,
    point.padding = 0.3,
    max.overlaps = Inf,
    show.legend  = FALSE,
    seed         = 42
  ) +
  scale_colour_manual(values = c(
    "England"                = "#a53a3a",
    "Top 7 on curiosity gap" = "#3a6ea5",
    "Other"                  = "grey55"
  )) +
  scale_size_manual(values = c(
    "England"                = 4.5,
    "Top 7 on curiosity gap" = 3,
    "Other"                  = 2
  )) +
  labs(
    x        = "Attainment gap: Q5 − Q1 mean PISA score (PISA points)",
    y        = "Curiosity gap-of-gaps (percentage points)",
    title    = "England: a middling attainment gap, the world's largest curiosity gap",
    subtitle = sprintf(
      "Each dot is one country/system (n = %d). PISA 2022. ~20 PISA points ≈ 1 year of schooling.",
      nrow(rank_plot)),
    colour   = NULL,
    size     = NULL
  ) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom")
print(p_scatter)


# ---- 8. Verification check ----------------


PISA_2022Stu %>%
  filter(CNT == "GBR") %>%
  count(REGION)


# =============================================================================
# End of add-on
# =============================================================================