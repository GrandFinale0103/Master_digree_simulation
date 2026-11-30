# =============================================================================
# 05_transposition_logit.R  (simulation1/R_thesis)
# 경계모수 전치 발생 비율 — 로지스틱 회귀 (00_functions.R 8·9절)
#
# 1) GPCM 전치               : 3원 로지스틱 회귀 (채점함수 간격 × 경계모수 간격 × 문항 심각도)
# 2) NRM 전치                : 3원 로지스틱 회귀 (같은 요인, NRM 만)
# 3) NRM 채점함수 전치로 인한 경계모수 전치 : 3원 로지스틱 회귀
#      SFREV_DENOM = "all"        : NRM 전체 반복 중 '경계모수 전치 + 채점함수 전치'가 함께 일어난 비율 (기본)
#                    "transposed" : 경계모수가 전치된 반복 중 채점함수 전치를 동반한 비율
# 4) GPCM vs NRM 전치        : GEE 로지스틱 (반복 = 군집, 개체내 요인 = 추정 모형) — Wald χ²
#
# 1)~3) 공통
#   효과 검정 = Type III 우도비(LR) χ², 효과별 의사 R² (McFadden)
#   전체 효과크기 = 전체 모형 vs 영모형 LR χ²(26), McFadden·Cox–Snell·Nagelkerke R²
#   후속분석: 삼원 → 단순주효과 + 단순상호작용 + 쌍별 비교 / 채점함수 포함 이원 → 단순주효과 / 주효과 → 사후검정
#   + ALWAYS_CELL_SME = TRUE 이면 9개 조건(경계모수 간격 × 문항 심각도)별 채점함수 간격 단순주효과·쌍별 비교를 항상 진행
#   1) 은 LOGIT_FOLLOWUP = "anova" 이면 분산분석(02번)에서 진행한 후속분석과 같은 검정, 2)·3) 은 로지스틱 결과로 판단
# 4) 전체 효과크기 = 모든 효과 Wald χ²(53) + 두 모형 응답을 독립으로 본 의사 R² (기술 지표)
#
# 출력 (R_thesis/output/)
#   tables/·figures/ gpcm_transposition_logit/, nrm_only_transposition_logit/, nrm_sfrev_transposition_logit/
#     descriptive.csv, logistic.csv (마지막 행 = 전체 모형), model_fit.csv (전체 효과크기),
#     simple_main_effects.csv, simple_interactions.csv, pairwise.csv, simple_main_effects_9cells.csv, pairwise_9cells.csv
#     simple_main_effects_3x3.png (9개 조건, χ², 문자 a·b·c), simple_interaction_*.png 등
#     descriptive_3x3.png — 조건별 비율 막대 (02번 GPCM 전치 기술 그림과 같은 형식)
#   nrm_sfrev_transposition_logit/ 에만 추가: 세 주효과(채점함수 간격·경계모수 간격·문항 심각도) 사후분석
#     posthoc_main_effects.csv (쌍별 승산비·LR χ², 요인별 교정), posthoc_main_effects.png (1×3, 문자 a·b·c)
#   tables/gpcm_transposition_logit/anova_vs_logit.csv — 분산분석 F 와 로지스틱 χ² 유의성 비교
#   tables/nrm_transposition_logit/ gee_wald.csv, model_fit.csv, simple_effects_model.csv, anova_vs_logit.csv
#   figures/nrm_transposition_logit/simple_effects_*.png — 모형 차이 막대 (0 기준)
#   summary_transposition_logit.txt
# =============================================================================

source("R_thesis/00_functions.R", encoding = "UTF-8")
if (!exists("LOGIT_FOLLOWUP")) LOGIT_FOLLOWUP <- "anova"
if (!exists("SFREV_DENOM"))    SFREV_DENOM <- "all"
message("[05] 전치 발생 비율 — 로지스틱 회귀")

g <- prepare_reps(readRDS(file.path(DATA_DIR, "gpcm_item1.rds")))
summ <- c(sprintf("전치 발생 비율 로지스틱 회귀 — α = %.2f, 교정 = %s, 셀 보정 = %g, 9개 조건 단순주효과 항상 = %s",
                  ALPHA, P_ADJUST, LOGIT_CC, isTRUE(ALWAYS_CELL_SME)),
          sprintf("GPCM 후속분석 = %s", ifelse(LOGIT_FOLLOWUP == "anova", "분산분석에서 진행한 것과 같은 검정",
                                                 "로지스틱 결과로 판단")), "")

compare_sig <- function(a_tab, l_tab) {   # a_tab: term, source, F, p / l_tab: term, chisq, p
  inner_join(a_tab, l_tab, by = "term", suffix = c("_a", "_l")) %>%
    transmute(`변동원` = source, `분산분석 F` = round(F, 2), `분산분석 p` = fmt_p(p_a), `분산분석 유의` = sig_mark(p_a),
              `로지스틱 χ²` = round(chisq, 2), `로지스틱 p` = fmt_p(p_l), `로지스틱 유의` = sig_mark(p_l),
              `판정 일치` = ifelse((p_a < ALPHA) == (p_l < ALPHA), "일치", "불일치"))
}

# =============================================================================
# 1. GPCM 전치
# =============================================================================
fit_a <- anova_fit(g, "transposed"); eff_a <- anova_effects(fit_a); fu_a <- followup_between(fit_a, eff_a)
forced <- if (LOGIT_FOLLOWUP == "anova") list(type = fu_a$type, two = fu_a$two) else NULL
r1 <- run_logit_3way(g, "transposed", "gpcm_transposition_logit", "GPCM 전치 — 로지스틱", forced = forced)
save_table(compare_sig(eff_a %>% mutate(source = vapply(term, term_label, "")) %>% select(term, source, F, p),
                       r1$eff %>% select(term, chisq, p)), "gpcm_transposition_logit", "anova_vs_logit")
summ <- c(summ, r1$summary)

if (!file.exists(file.path(DATA_DIR, "nrm_item1.rds"))) {
  message("  NRM 자료 없음 → NRM 로지스틱 건너뜀")
} else {
  n <- prepare_reps(readRDS(file.path(DATA_DIR, "nrm_item1.rds")))
  n$sf_rev <- flag_sf_rev(n)

  # ===========================================================================
  # 2. NRM 전치 (NRM 만)
  # ===========================================================================
  r2 <- run_logit_3way(n, "transposed", "nrm_only_transposition_logit", "NRM 전치 — 로지스틱")
  summ <- c(summ, r2$summary)

  # ===========================================================================
  # 3. NRM 채점함수 전치로 인한 경계모수 전치
  # ===========================================================================
  if (SFREV_DENOM == "transposed") {
    d3 <- n %>% filter(transposed == 1) %>% mutate(y_sfrev = as.numeric(sf_rev))
    t3 <- "NRM 전치 중 채점함수 전치 동반 비율 — 로지스틱"
    y3 <- "전치 중 채점함수 전치 비율(%)"
  } else {
    d3 <- n %>% mutate(y_sfrev = as.numeric(transposed == 1 & sf_rev))
    t3 <- "NRM 채점함수 전치로 인한 경계모수 전치 비율 — 로지스틱"
    y3 <- "채점함수 전치로 인한 전치 비율(%)"
  }
  r3 <- tryCatch(run_logit_3way(d3, "y_sfrev", "nrm_sfrev_transposition_logit", t3, ylab = y3,
                                main_posthoc = TRUE),   # 세 주효과 사후분석(쌍별 대비)도 진행
                 error = function(e) { message("  [오류] 채점함수 전치 분석: ", conditionMessage(e)); NULL })
  if (!is.null(r3)) summ <- c(summ, sprintf("(종속변인: %s)", ifelse(SFREV_DENOM == "transposed",
                                "경계모수 전치 반복 중 채점함수 전치 동반 여부", "전체 반복 중 경계모수 전치 + 채점함수 전치 여부")),
                              r3$summary)

  # ===========================================================================
  # 4. GPCM vs NRM 전치 — GEE 로지스틱
  # ===========================================================================
  SUB2 <- "nrm_transposition_logit"
  pairs_df <- inner_join(g %>% select(cond_code, rep_id, f_sf, f_int, f_mean, y_gpcm = transposed),
                         n %>% select(cond_code, rep_id, y_nrm = transposed), by = c("cond_code", "rep_id"))
  gc    <- gee_cells(pairs_df)
  eff_g <- gee_effects(gc)
  fit_g <- gee_model_fit(gc)
  mx    <- mixed_anova(pairs_df); fu_m <- followup_mixed(mx)
  own_highest <- highest_model_terms(eff_g$term[eff_g$part == "개체내" & eff_g$p < ALPHA])
  highest <- if (LOGIT_FOLLOWUP == "anova") fu_m$highest else own_highest
  sme_g <- followup_gee(gc, highest)

  save_table(bind_rows(
    eff_g %>% transmute(`구분` = part, `변동원` = source, `Wald χ²` = round(chisq, 2), df,
                        `유의` = sig_mark(p), p = fmt_p(p)),
    data.frame(`구분` = "전체", `변동원` = "전체 모형(모든 효과)", `Wald χ²` = round(fit_g$chisq, 2), df = fit_g$df,
               `유의` = sig_mark(fit_g$p), p = fmt_p(fit_g$p), check.names = FALSE)), SUB2, "gee_wald")
  save_table(fmt_model_fit(fit_g, "Wald χ² (의사 R² 는 독립 가정 이항 우도로 계산한 기술 지표)"), SUB2, "model_fit")
  a_tab <- mx$table %>% filter(!grepl("^error", term)) %>% select(term, source, F, p)
  save_table(compare_sig(a_tab, eff_g %>% select(term, chisq, p)), SUB2, "anova_vs_logit")
  if (!is.null(sme_g)) {
    save_table(sme_g %>% transmute(
      `효과` = ifelse(effect == "model", LAB$model,
                      paste(LAB$model, vapply(sub("^model:", "", effect), function(t) if (t == "model") "" else term_label(t), ""),
                            sep = " × ")),
      `채점함수 간격` = sf, `경계모수 간격` = int, `문항 심각도` = mean,
      `GPCM(%)` = round(100 * gpcm, 2), `NRM(%)` = round(100 * nrm, 2), `차이(NRM − GPCM, %p)` = round(100 * (nrm - gpcm), 2),
      `승산비(NRM/GPCM)` = signif(OR, 4), `OR 95% 하한` = signif(OR_lo, 4), `OR 95% 상한` = signif(OR_hi, 4),
      `Wald χ²` = round(chisq, 2), df, p = fmt_p(p), `교정 p` = fmt_p(p_adj), `유의(교정)` = sig_mark(p_adj)),
      SUB2, "simple_effects_model")
    plot_model_effects(sme_g, highest, SUB2)
  }
  pv <- function(p) ifelse(p < .001, "< .001", paste("=", fmt_p(p)))
  summ <- c(summ, sprintf("[GPCM vs NRM 전치 — GEE 로지스틱] 짝이 맞는 반복 %d개", nrow(pairs_df)),
            sprintf("    %-45s Wald χ²(%d) = %9.2f, p %s", eff_g$source, eff_g$df, eff_g$chisq, pv(eff_g$p)),
            sprintf("    %-45s Wald χ²(%d) = %9.2f, p %s | McFadden R² = %.4f, Cox–Snell R² = %.4f, Nagelkerke R² = %.4f (독립 가정 기술 지표)",
                    "전체 모형(모든 효과)", fit_g$df, fit_g$chisq, pv(fit_g$p), fit_g$mcfadden, fit_g$coxsnell, fit_g$nagelkerke),
            sprintf("    → 모형 차이 단순주효과를 본 효과: %s", if (length(highest)) paste(highest, collapse = ", ") else "없음"),
            sprintf("    (혼합분산분석 최고차 효과: %s / GEE 만으로 정하면: %s)",
                    paste(fu_m$highest, collapse = ", "), paste(own_highest, collapse = ", ")))
}

write_summary(summ, "summary_transposition_logit")
message(paste(summ, collapse = "\n"))
