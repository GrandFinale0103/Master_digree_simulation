# =============================================================================
# 02_gpcm.R  (simulation1/R_thesis)
# GPCM 추정 결과: 경계모수 전치 비율, Bias, RMSE 의 3원 분산분석과 후속분석
#
# 요인: 채점함수 간격(3) × 경계모수 간격(3) × 문항 심각도(3), 개체간, 정규분포 조건만
# 종속변인 (반복 단위)
#   전치 비율 : 전치 여부 0/1 (인접 경계모수 쌍 중 하나라도 b̂_k ≥ b̂_{k+1}) → 셀 평균 = 전치 비율
#   Bias      : b̂_k − b_k                                                   → 셀 평균 = Bias
#   RMSE      : (b̂_k − b_k)²  (00_config.R 의 RMSE_DV)                        → √셀 평균 = RMSE
# 후속분석 규칙은 00_functions.R 3절 (삼원 → 단순주효과 + 단순상호작용, 채점함수 포함 이원 → 단순주효과,
#   채점함수 주효과만 → 사후검정), 다중비교 교정 P_ADJUST (기본 Bonferroni = Dunn)
#
# 출력 (R_thesis/output/)
#   tables/gpcm_transposition/, tables/gpcm_bias_b<k>/, tables/gpcm_rmse_b<k>/
#     descriptive.csv, anova.csv, simple_main_effects.csv, simple_interactions.csv, pairwise.csv (해당할 때)
#   figures/<같은 이름>/
#     descriptive_3x3.png                 조건별 값 (행·열 패널 = 문항 심각도·경계모수 간격, x = 채점함수 간격)
#     simple_main_effects_3x3.png         삼원상호작용 유의 시: 조건별 추정값 ±95% CI, 패널마다 단순주효과 F, 문자 = 쌍별 비교
#     simple_interaction_sf_x_*_by_*.png  삼원상호작용 유의 시: 단순상호작용 그림
#     simple_main_effects_by_*.png        이원상호작용만 유의 시
#     posthoc_sf.png                      주효과만 유의 시
#   summary_gpcm.txt, tables/anova_overview_gpcm.csv
# =============================================================================

source("R_thesis/00_functions.R", encoding = "UTF-8")
message("[02] GPCM 전치·Bias·RMSE")

reps <- prepare_reps(readRDS(file.path(DATA_DIR, "gpcm_item1.rds")))
message(sprintf("  분석 반복 %d개 (수렴하고 b1~b4 가 계산된 반복)", nrow(reps)))

results <- list()
results[["trans"]] <- run_between_analysis(reps, "trans", NULL, "gpcm_transposition", "GPCM 전치 비율")
for (pm in PARAMS) {
  results[[paste0("bias_", pm)]] <- run_between_analysis(reps, "bias", pm, paste0("gpcm_bias_", pm),
                                                         paste0("GPCM Bias ", pm), ygroup = "A", yset = "gpcm")
  results[[paste0("rmse_", pm)]] <- run_between_analysis(reps, "rmse", pm, paste0("gpcm_rmse_", pm),
                                                         paste0("GPCM RMSE ", pm), ygroup = "A", yset = "gpcm")
}

overview <- bind_rows(lapply(results, `[[`, "overview")) %>%
  transmute(`분석` = analysis, `변동원` = source, df1, df2, F = round(F, 2), `유의` = sig_mark(p), p = fmt_p(p),
            `편η²` = round(peta2, 4))
save_table(overview, ".", "anova_overview_gpcm")
write_y_report(bind_rows(lapply(results, `[[`, "ycheck")), "y_axis_report_gpcm")

summ <- c(sprintf("GPCM 분석 요약 — 정규분포 27개 조건, 분석 반복 %d개, α = %.2f, 다중비교 교정 = %s, 후속분석 편η² 기준 = %g",
                  nrow(reps), ALPHA, P_ADJUST, MIN_PETA2),
          sprintf("RMSE 분산분석 종속변인: %s", ifelse(RMSE_DV == "squared", "(b̂ − b)²", "|b̂ − b|")), "",
          vapply(results, `[[`, "", "summary"))
write_summary(summ, "summary_gpcm")
message(paste(summ, collapse = "\n"))
