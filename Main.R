################################################################################
## Banerjee, Duflo, Glennerster & Kinnan (2015) -- "The Miracle of Microfinance?"
## Replication of Tables 2-7, KLK indices, Hochberg corrections, LaTeX export
################################################################################

library(estimatr)
library(haven)
library(tidyverse)

end    <- read_dta("2013-0533_data_endlines1and2.dta")
census <- read_dta("2013-0533_data_census.dta")

## Area-level baseline controls, per Section 4 of the paper.
rhs <- paste(
  "treatment", "area_debt_total_base", "area_pop_base",
  "area_business_total_base", "area_exp_pc_mean_base",
  "area_literate_head_base", "area_literate_base",
  sep = " + "
)

################################################################################
## 1. Core regression helper
################################################################################

## se_type = "stata" gives Stata's CR1 cluster-robust SEs with G-1 df.
## lm_robust's default ("CR2") does NOT reproduce the paper's standard errors.
run_reg <- function(v, data, weights, compute_stats = TRUE) {
  fml <- as.formula(sprintf("%s ~ %s", v, rhs))
  mod <- lm_robust(
    fml,
    data     = data,
    weights  = weights,
    clusters = data$areaid,
    se_type  = "stata"
  )
  reg_data <- model.frame(mod)

  data.frame(
    variable = v,
    coef  = unname(mod$coefficients["treatment"]),
    se    = unname(mod$std.error["treatment"]),
    p     = unname(mod$p.value["treatment"]),
    cmean = if (compute_stats) mean(reg_data[[v]][reg_data$treatment == 0], na.rm = TRUE) else NA_real_,
    csd   = if (compute_stats) sd(reg_data[[v]][reg_data$treatment == 0],   na.rm = TRUE) else NA_real_,
    n     = nrow(reg_data),
    stringsAsFactors = FALSE
  )
}

## Simple average of control-standardised, sign-aligned z-scores (KLK 2007).
build_klk_index <- function(vars, flip_vars, data) {
  z <- sapply(vars, function(v) {
    cmean <- mean(data[[v]][data$treatment == 0], na.rm = TRUE)
    csd   <- sd(data[[v]][data$treatment == 0],   na.rm = TRUE)
    sgn   <- if (v %in% flip_vars) -1 else 1
    sgn * (data[[v]] - cmean) / csd
  })
  rowMeans(z, na.rm = TRUE)
}

################################################################################
## 2. Reconstructing credit_index_1 / credit_index_2
################################################################################

credit_components <- function(w) {
  c(paste0(c("spandana", "othermfi", "anymfi", "anybank",
             "anyinformal", "anyloan", "everlate", "mfi_loan_cycles"), "_", w),
    paste0(c("spandana_amt", "othermfi_amt", "anymfi_amt",
             "bank_amt", "informal_amt", "anyloan_amt"), "_", w))
}

for (w in c("1", "2")) {
  end[[paste0("credit_index_", w, "_recon")]] <-
    build_klk_index(credit_components(w), paste0("everlate_", w), end)
}

cor(end$credit_index_1, end$credit_index_1_recon, use = "complete.obs")
cor(end$credit_index_2, end$credit_index_2_recon, use = "complete.obs")

################################################################################
## 3. Table specifications
################################################################################

sfx <- function(v, w) paste0(v, "_", w)

table_specs <- function(w) {
  specs <- list(
    t2 = list(
      title   = "Credit",
      vars    = c(sfx(c("spandana", "othermfi", "anymfi", "anybank",
                        "anyinformal", "anyloan", "everlate", "mfi_loan_cycles"), w),
                  sfx(c("spandana_amt", "othermfi_amt", "anymfi_amt",
                        "bank_amt", "informal_amt", "anyloan_amt"), w)),
      labels  = c("Spandana", "Other MFI", "Any MFI", "Bank", "Informal", "Total",
                  "Ever late", "Loan cycles",
                  "Spandana (Rs)", "Other MFI (Rs)", "Any MFI (Rs)",
                  "Bank (Rs)", "Informal (Rs)", "Total (Rs)"),
      n_access = 8,   # rows 1-8 are the credit-access block
      n_amount = 6,   # rows 9-14 are the loan-amount block
      index   = sfx("credit_index", w)
    ),
  
    t3 = list(
      title   = "Self-employment activities (all households)",
      vars    = sfx(c("bizassets", "bizinvestment", "bizexpense", "bizprofit",
                      "any_biz", "total_biz", "any_new_biz", "biz_stop"), w),
      labels  = c("Assets (stock)", "Investment in last 12 months", "Expenses", "Profit",
                  "Has a self-employment activity", "Number of self-employment activities",
                  "Has started a business in last 12 months",
                  "Has closed a business in last 12 months"),
      index   = sfx("biz_index_all", w)
    ),
    t3b = list(
      title   = "Self-employment activities (households with old businesses)",
      vars    = sfx(c("bizassets", "bizinvestment", "bizrev", "bizexpense",
                      "bizprofit", "bizemployees"), w),
      labels  = c("Assets (stock)", "Investment in last 12 months", "Revenue",
                  "Expenses", "Profit", "Employees"),
      ## Sample: households with a business started more than a year before the
      ## survey. Not flagged directly, but recoverable as the households for which
      ## the pre-built old-business index is non-missing.
      subset  = sfx("biz_index_old", w),
      index   = sfx("biz_index_old", w)
    ),
    t4 = list(
      title   = "Income",
      vars    = sfx(c("bizprofit", "wages_nonbiz"), w),
      labels  = c("Self-employment (profit)", "Daily labor/salaried"),
      index   = sfx("income_index", w)
    ),
    t5 = list(
      title   = "Time worked by household members",
      vars    = sfx(c("hours_week", "hours_week_biz", "hours_week_outside",
                      "hours_girl1620_week", "hours_boy1620_week",
                      "hours_headspouse_week", "hours_headspouse_biz",
                      "hours_headspouse_outside"), w),
      labels  = c("All adults and teens: total", "of which: self-employment",
                  "of which: outside activities",
                  "Teens: girls", "Teens: boys",
                  "Head and spouse: total", "of which: self-employment",
                  "of which: outside activities"),
      index   = sfx("labor_index", w)
    ),
    t6 = list(
      title   = "Consumption (per capita per month)",
      vars    = c(sfx(c("total_exp_mo_pc", "durables_exp_mo_pc", "nondurable_exp_mo_pc",
                        "food_exp_mo_pc", "health_exp_mo_pc", "educ_exp_mo_pc",
                        "temptation_exp_mo_pc", "festival_exp_mo_pc"), w),
                  sfx("home_durable_index", w)),
      labels  = c("Total", "Durables", "Non-durable", "Food", "Health",
                  "Education", "Temptation goods", "Festivals", "Home durable index"),
      ## Table 6 has no separate index column: the paper attaches the Hochberg
      ## p-value to column 1 (total consumption).
      index     = sfx("total_exp_mo_pc", w),
      index_col = FALSE
    ),
    t7 = list(
      title   = "Social effects",
      vars    = sfx(c("girl515_school", "boy515_school",
                      "girl515_workhrs_pc", "boy515_workhrs_pc",
                      "girl1620_school", "boy1620_school",
                      "women_emp_index", "female_biz_new"), w),
      labels  = c("Share girls 5-15 in school", "Share boys 5-15 in school",
                  "Hours worked per girl 5-15", "Hours worked per boy 5-15",
                  "Share girls 16-20 in school", "Share boys 16-20 in school",
                  "Index of women's independence/empowerment",
                  "Number new self-employment activities managed by women"),
      index   = sfx("social_index", w)
    )
  )

  ## Table 3C (new businesses) exists for endline 1 only.
  if (w == "1") {
    specs$t3c <- list(
      title   = "Self-employment activities (households with new businesses, EL1 only)",
      vars    = sfx(c("bizassets", "bizinvestment", "bizrev", "bizexpense",
                      "bizprofit", "bizemployees"), w),
      labels  = c("Assets (stock)", "Investment in last 12 months", "Revenue",
                  "Expenses", "Profit", "Employees"),
      subset  = sfx("biz_index_new", w),
      index   = sfx("biz_index_new", w)
    )
  }
  specs
}

################################################################################
## 4. Hochberg correction ACROSS the family of table indices
##    m = 8 for endline 1, m = 7 for endline 2 (Table 3C has no EL2 counterpart).
################################################################################

family_indices <- list(
  `1` = c(t2 = "credit_index_1", t3 = "biz_index_all_1", t3b = "biz_index_old_1",
          t3c = "biz_index_new_1", t4 = "income_index_1", t5 = "labor_index_1",
          t6 = "total_exp_mo_pc_1", t7 = "social_index_1"),
  `2` = c(t2 = "credit_index_2", t3 = "biz_index_all_2", t3b = "biz_index_old_2",
          t4 = "income_index_2", t5 = "labor_index_2",
          t6 = "total_exp_mo_pc_2", t7 = "social_index_2")
)

## The published table's adjusted p-values are NOT reproduced by Hochberg's
## procedure. They equal the k-th smallest raw p-value multiplied by k -- i.e.
## the correct multiplier (m-k+1) applied to ranks sorted in decreasing rather
## than increasing order. Verified on all 15 printed
## values across both endlines; e.g. EL2 consumption prints 0.691 = 2 x 0.3455.
paper_rule <- function(p) {
  k <- rank(p, ties.method = "first")
  pmin(1, k * p)
}

hochberg_by_wave <- list()
for (w in c("1", "2")) {
  wt   <- end[[paste0("w", w)]]
  fam  <- family_indices[[w]]
  raw  <- vapply(fam, function(v) run_reg(v, end, wt, compute_stats = FALSE)$p, numeric(1))
  hochberg_by_wave[[w]] <- data.frame(
    table    = names(fam),
    index    = unname(fam),
    p_raw    = unname(raw),
    p_hoch   = unname(p.adjust(raw, method = "hochberg")),  # correct Hochberg
    p_paper  = unname(paper_rule(raw)),                     # reproduces the printed table
    stringsAsFactors = FALSE
  )
}

print(hochberg_by_wave[["1"]])
print(hochberg_by_wave[["2"]])

################################################################################
## 5. Build every table
################################################################################

build_table <- function(spec, w) {
  ## Tables 3B/3C are estimated on a restricted sample, identified by the
  ## non-missingness of the corresponding pre-built index.
  d  <- if (is.null(spec$subset)) end else end[!is.na(end[[spec$subset]]), ]
  wt <- d[[paste0("w", w)]]

  body <- bind_rows(lapply(spec$vars, run_reg, data = d, weights = wt))
  body$label <- spec$labels

  ## Some tables (Table 6) carry no separate index column -- their family
  ## member is one of the outcome columns itself, so appending it again would
  ## duplicate that column.
  if (isFALSE(spec$index_col)) {
    out <- body
  } else {
    idx <- run_reg(spec$index, d, wt, compute_stats = FALSE)
    idx$label <- "Index of dependent variables"
    idx$cmean <- 0
    out <- bind_rows(body, idx)
  }

  out$panel <- paste0("Endline ", w)
  out
}

tables <- list()
for (w in c("1", "2")) {
  specs <- table_specs(w)
  for (tn in names(specs)) {
    tables[[paste0(tn, "_", w)]] <- build_table(specs[[tn]], w)
  }
}

################################################################################
## 6. LaTeX export
################################################################################

stars <- function(p) {
  ifelse(is.na(p), "",
  ifelse(p < 0.01, "***",
  ifelse(p < 0.05, "**",
  ifelse(p < 0.10, "*", ""))))
}

fmt <- function(x, digits = 3) {
  ifelse(is.na(x), "", formatC(x, format = "f", digits = digits, big.mark = ","))
}

## Decimals scaled to magnitude.
fmt_auto <- function(x) {
  d <- ifelse(is.na(x), 0,
       ifelse(abs(x) >= 1000, 0,
       ifelse(abs(x) >= 100,  1,
       ifelse(abs(x) >= 10,   2, 3))))
  out <- mapply(function(v, dd) {
    if (is.na(v)) "" else formatC(v, format = "f", digits = dd, big.mark = ",")
  }, x, d)
  unname(out)
}

fmt_n <- function(x) ifelse(is.na(x), "", formatC(x, format = "d", big.mark = ","))

fmt_p <- function(p) ifelse(is.na(p), "", ifelse(p > 0.999, "$>$0.999", fmt(p, 3)))

escape_tex <- function(x) {
  x <- gsub("\\\\", "\\\\textbackslash{}", x)
  x <- gsub("([&%$#_{}])", "\\\\\\1", x)
  x
}

## Headers are set horizontally in fixed-width paragraph cells so multi-word
## labels wrap onto two or three lines instead of being rotated. Width shrinks
## as the column count grows.
head_width <- function(ncol) {
  if (ncol <= 4)  return("2.6cm")
  if (ncol <= 6)  return("2.1cm")
  if (ncol <= 10) return("1.7cm")
  "1.45cm"
}

head_cells <- function(labels) {
  w <- head_width(length(labels))
  sprintf("\\multicolumn{1}{>{\\centering\\arraybackslash}p{%s}}{%s}",
          w, escape_tex(labels))
}

## Wide tables are set on a rotated (landscape) page rather than being scaled
## down, so the type stays at full size. Only the narrow Income table is left
## in portrait.
tabular_open <- function(ncol) {
  c("\\footnotesize",
    "\\setlength{\\tabcolsep}{4pt}",
    sprintf("\\begin{tabular}{l*{%d}{c}}", ncol))
}

tabular_close <- function() "\\end{tabular}"

## Requires \usepackage{pdflscape} in the preamble.
wrap_landscape <- function(body, landscape = TRUE) {
  if (!landscape) return(body)
  c("\\begin{landscape}", body, "\\end{landscape}")
}

## One LaTeX table per paper table, with a panel per endline wave.
## Outcomes run across columns; each gets coefficient, SE, N and control mean.
latex_table <- function(tname, spec_label, waves = c("1", "2"), digits = 3,
                        hochberg = hochberg_by_wave, landscape = TRUE) {

  panels <- lapply(waves, function(w) {
    d  <- tables[[paste0(tname, "_", w)]]
    hp <- hochberg[[w]]$p_hoch[hochberg[[w]]$table == tname]

    coefs <- paste0(fmt_auto(d$coef), stars(d$p))
    ses   <- paste0("(", fmt_auto(d$se), ")")

    c(
      sprintf("\\multicolumn{%d}{l}{\\textit{Panel %s: Endline %s}} \\\\",
              nrow(d) + 1, ifelse(w == "1", "A", "B"), w),
      paste0(paste("Treated area", paste(coefs, collapse = " & "), sep = " & "), " \\\\"),
      paste0(" & ", paste(ses, collapse = " & "), " \\\\"),
      paste0(paste("Observations", paste(fmt_n(d$n), collapse = " & "), sep = " & "), " \\\\"),
      paste0(paste("Control mean", paste(fmt_auto(d$cmean), collapse = " & "), sep = " & "), " \\\\"),
      sprintf("\\multicolumn{%d}{l}{Hochberg-corrected $p$-value: %s} \\\\[0.5em]",
              nrow(d) + 1, if (length(hp)) fmt_p(hp) else "")
    )
  })

  labels <- tables[[paste0(tname, "_", waves[1])]]$label
  ncol   <- length(labels)

  wrap_landscape(landscape = landscape, body = c(
    "\\begin{table}[htbp]\\centering",
    sprintf("\\caption{%s}", spec_label),
    tabular_open(ncol),
    "\\toprule",
    paste0(" & ", paste(head_cells(labels), collapse = " & "), " \\\\"),
    "\\midrule",
    unlist(panels),
    "\\bottomrule",
    tabular_close(),
    paste("\\begin{minipage}{\\textwidth}\\footnotesize",
          "\\textit{Notes:} Coefficient on a treatment dummy, with area-level",
          "baseline controls. Cluster-robust standard errors (by area) in",
          "parentheses. Results weighted to account for oversampling of Spandana",
          "borrowers. The index follows Kling, Liebman and Katz (2007); its",
          "$p$-value is adjusted with Hochberg's step-up procedure across all",
          "table indices. * $p<0.10$, ** $p<0.05$, *** $p<0.01$.",
          "\\end{minipage}"),
    "\\end{table}", ""
  ))
}

## Table 2 needs its own builder: two row blocks sharing one header row, with
## the loan-amount block occupying only the first 6 outcome columns.
latex_table_t2 <- function(waves = c("1", "2"), hochberg = hochberg_by_wave,
                           landscape = TRUE) {

  headers <- c("Spandana", "Other MFI", "Any MFI", "Bank", "Informal", "Total",
               "Ever late", "Loan cycles", "Index")
  ncol    <- length(headers)          # 9 outcome columns
  total   <- ncol + 1                 # + label column

  ## one block = coef / se / N / control-mean rows, padded out to 9 columns
  block <- function(d, blank_tail = 0) {
    pad    <- rep("", blank_tail)
    coefs  <- c(paste0(fmt_auto(d$coef), stars(d$p)), pad)
    ses    <- c(paste0("(", fmt_auto(d$se), ")"), pad)
    ns     <- c(fmt_n(d$n), pad)
    cmeans <- c(fmt_auto(d$cmean), pad)
    c(
      paste0(paste("Treated area", paste(coefs,  collapse = " & "), sep = " & "), " \\\\"),
      paste0(" & ", paste(ses,    collapse = " & "), " \\\\"),
      paste0(paste("Observations", paste(ns,     collapse = " & "), sep = " & "), " \\\\"),
      paste0(paste("Control mean", paste(cmeans, collapse = " & "), sep = " & "), " \\\\")
    )
  }

  panels <- lapply(waves, function(w) {
    d  <- tables[[paste0("t2_", w)]]
    hp <- hochberg[[w]]$p_hoch[hochberg[[w]]$table == "t2"]

    access <- d[c(1:8, nrow(d)), ]   # 8 indicators + the index row
    amount <- d[9:14, ]              # 6 loan amounts, columns 1-6 only

    c(
      sprintf("\\multicolumn{%d}{l}{\\textit{Panel %s: Endline %s}} \\\\[0.3em]",
              total, ifelse(w == "1", "A", "B"), w),
      sprintf("\\multicolumn{%d}{l}{\\textit{Credit access}} \\\\", total),
      block(access, blank_tail = 0),
      sprintf("\\multicolumn{%d}{l}{\\textit{Loan amounts (in Rupees)}} \\\\", total),
      block(amount, blank_tail = 3),
      sprintf("\\multicolumn{%d}{l}{Hochberg-corrected $p$-value: %s} \\\\[0.5em]",
              total, if (length(hp)) fmt_p(hp) else "")
    )
  })

  wrap_landscape(landscape = landscape, body = c(
    "\\begin{table}[htbp]\\centering",
    "\\caption{Credit}",
    tabular_open(ncol),
    "\\toprule",
    paste0(" & ", paste(head_cells(headers), collapse = " & "), " \\\\"),
    "\\midrule",
    unlist(panels),
    "\\bottomrule",
    tabular_close(),
    paste("\\begin{minipage}{\\textwidth}\\footnotesize",
          "\\textit{Notes:} Coefficient on a treatment dummy, with area-level",
          "baseline controls. Cluster-robust standard errors (by area) in",
          "parentheses. Results weighted to account for oversampling of Spandana",
          "borrowers. Credit-access rows report the probability of holding at",
          "least one loan from the source listed; loan-amount rows report the",
          "amount, set to zero for non-borrowers. \\textit{Informal} covers",
          "moneylenders, friends and family, and goods bought on credit.",
          "Monetary amounts in 2007 Rs. The index follows Kling, Liebman and",
          "Katz (2007) over all 14 outcomes; its $p$-value is adjusted with",
          "Hochberg's step-up procedure across all table indices.",
          "* $p<0.10$, ** $p<0.05$, *** $p<0.01$.",
          "\\end{minipage}"),
    "\\end{table}", ""
  ))
}

tex <- c(
  latex_table_t2(),
  latex_table("t3", "Self-employment activities: revenues, assets and profits (all households)"),
  latex_table("t3b", "Self-employment activities: revenues, assets and profits (households with old businesses)"),
  latex_table("t3c", "Self-employment activities: revenues, assets and profits (households with new businesses, endline 1)", waves = "1"),
  latex_table("t4", "Income", landscape = FALSE),   # narrow enough for portrait
  latex_table("t5", "Time worked by household members"),
  latex_table("t6", "Consumption (per capita per month)"),
  latex_table("t7", "Social effects")
)

writeLines(tex, "tables.tex")

################################################################################
## 7. Addendum -- best-effort reconstruction of the sampling weights
##
## w1 and w2 are fully recovered: they are w scaled by a constant applied only
## to Spandana borrowers.
##   w1 = w * 0.948052 if spandana_1 == 1, else w   (matches 908/918 cases)
##   w2 = w * 0.914433 if spandana_2 == 1, else w   (matches all cases)
## The raw weight w itself is NOT recoverable from these two files -- see report.
################################################################################

end$w1_check <- ifelse(end$spandana_1 == 1, end$w * 0.948052, end$w)
end$w2_check <- ifelse(end$spandana_2 == 1, end$w * 0.914433, end$w)
mean(round(end$w1, 4) == round(end$w1_check, 4), na.rm = TRUE)
mean(round(end$w2, 4) == round(end$w2_check, 4), na.rm = TRUE)

## Attempted reconstruction of w from census sampling fractions.
end <- merge(end, census[c("hhid", "spandana_borrower")], by = "hhid", all.x = TRUE)

strata <- expand.grid(
    areaid = union(census$areaid, end$areaid),
    spandana_borrower = c(0, 1)
  ) %>%
  left_join(count(census, areaid, spandana_borrower, name = "N_stratum"),
            by = c("areaid", "spandana_borrower")) %>%
  left_join(count(end, areaid, spandana_borrower, name = "n_stratum"),
            by = c("areaid", "spandana_borrower")) %>%
  mutate(across(c(N_stratum, n_stratum), ~ replace_na(., 0))) %>%
  group_by(areaid) %>%
  mutate(
    N1 = N_stratum[spandana_borrower == 1],
    N0 = N_stratum[spandana_borrower == 0],
    n1 = n_stratum[spandana_borrower == 1],
    n0 = n_stratum[spandana_borrower == 0],
    w_calc = case_when(
      spandana_borrower == 0 ~ 1,
      N1 == 0 | n1 == 0 | N0 == 0 | n0 == 0 ~ 1,
      TRUE ~ (N1 / N0) / (n1 / n0)
    )
  ) %>%
  ungroup()

end <- merge(end, strata[c("areaid", "spandana_borrower", "w_calc")],
             by = c("areaid", "spandana_borrower"), all.x = TRUE)
end$w_calc[is.na(end$spandana_borrower)] <- 1

cor(end$w, end$w_calc, use = "complete.obs")
summary(end$w - end$w_calc)

## Sensitivity: how much do headline estimates move under alternative weights?
sens <- bind_rows(
  cbind(scheme = "published w1", run_reg("credit_index_1", end, end$w1,    FALSE)),
  cbind(scheme = "reconstructed", run_reg("credit_index_1", end, end$w_calc, FALSE)),
  cbind(scheme = "unweighted",    run_reg("credit_index_1", end, rep(1, nrow(end)), FALSE))
)
print(sens)
