# =============================================================================
# 03_nrm_transposition.R  (simulation1/R_thesis)
# 경계모수 전치 비율: GPCM 과 NRM 비교 — 사원혼합분산분석
#
# 같은 응답 자료를 두 모형으로 추정했으므로 반복(응답 자료 1개)을 개체로 보고
#   개체간 요인: 채점함수 간격(3) × 경계모수 간격(3) × 문항 심각도(3)
#   개체내 요인: 추정 모형(GPCM, NRM)
#   종속변인   : 전치 여부 0/1 (셀 평균 = 전치 비율)
#   대상       : 두 모형 모두 수렴하고 b1~b4 가 계산된 반복 (짝이 맞는 반복만)
# 계산: 개체내 요인이 2수준이므로 두 모형 평균의 3원 분산분석(개체간 효과)과
#       차이 NRM − GPCM 의 3원 분산분석(모형이 들어간 효과)으로 계산 — 혼합분산분석과 F·p 동일
#
# 후속분석
#   모형이 들어간 유의한 효과 중 최고차 효과마다, 그 효과에 들어간 다른 변인들의 수준 조합별로
#   모형 차이(NRM − GPCM) 를 검정 (예: 모형 × 채점함수 × 경계모수 간격 → 9개 조합), 교정 P_ADJUST
#   모형 주효과만 유의하면 → 전체 평균에서 어느 모형의 전치가 더 많은지
#
# 채점함수 전치로 인한 경계모수 전치
#   NRM 전치 반복 중 추정된 채점함수에 전치(ak_k − ak_{k−1} ≤ 0, k ∈ SF_REV_POSITIONS)가 있는 반복의 비율
#
# 출력 (R_thesis/output/)
#   tables/nrm_transposition/
#     descriptive.csv          조건별 GPCM·NRM 전치 비율과 차이
#     mixed_anova.csv          사원혼합분산분석 표
#     simple_effects_model.csv 모형 차이 단순주효과 (해당할 때)
#     sf_reversal.csv          조건별 NRM 전치를 채점함수 전치 동반 / 없음으로 나눈 비율
#   figures/nrm_transposition/
#     comparison_3x3.png       조건별 GPCM 막대(흰색) vs NRM 막대(채점함수 전치 동반 = 검정, 없음 = 회색)
#     simple_effects_<효과>.png 모형 차이 단순주효과 그림 (GPCM 실선·NRM 점선, * = 교정 후 유의)
#   summary_nrm_transposition.txt
# =============================================================================

source("R_thesis/00_functions.R", encoding = "UTF-8")
message("[03] NRM 전치 비율 (GPCM 과 비교)")
SUB <- "nrm_transposition"

if (!file.exists(file.path(DATA_DIR, "nrm_item1.rds"))) {
  message("  NRM 자료 없음 → 건너뜀 (R/15_nrm_estimation.R, R_thesis/01_collect_data.R 먼저 실행)")
} else {

g <- prepare_reps(readRDS(file.path(DATA_DIR, "gpcm_item1.rds")))
n <- prepare_reps(readRDS(file.path(DATA_DIR, "nrm_item1.rds")))
dak <- cbind(n$ak1 - n$ak0, n$ak2 - n$ak1, n$ak3 - n$ak2, n$ak4 - n$ak3)
n$sf_rev <- apply(dak[, SF_REV_POSITIONS, drop = FALSE] <= 0, 1, any)

pairs_df <- inner_join(g %>% select(cond_code, rep_id, sf4, interval, mean, f_sf, f_int, f_mean, y_gpcm = transposed),
                       n %>% select(cond_code, rep_id, y_nrm = transposed, sf_rev),
                       by = c("cond_code", "rep_id"))
message(sprintf("  짝이 맞는 반복 %d개 (GPCM 분석 가능 %d, NRM 분석 가능 %d)", nrow(pairs_df), nrow(g), nrow(n)))

# ── 기술통계 ────────────────────────────────────────────────────────────────
desc <- pairs_df %>% group_by(f_sf, f_int, f_mean) %>%
  summarise(n = n(), gpcm = 100 * mean(y_gpcm), nrm = 100 * mean(y_nrm),
            nrm_sfrev = 100 * mean(y_nrm == 1 & sf_rev), nrm_nosfrev = 100 * mean(y_nrm == 1 & !sf_rev),
            .groups = "drop") %>%
  mutate(diff = nrm - gpcm, share_sfrev = ifelse(nrm > 0, 100 * nrm_sfrev / nrm, NA_real_))
save_table(desc %>% transmute(`채점함수 간격` = f_sf, `경계모수 간격` = f_int, `문항 심각도` = f_mean,
                              `반복 수` = n, `GPCM 전치 비율(%)` = round(gpcm, 2),
                              `NRM 전치 비율(%)` = round(nrm, 2), `차이(NRM − GPCM, %p)` = round(diff, 2)),
           SUB, "descriptive")
sfrev_tab <- bind_rows(
  desc %>% transmute(`채점함수 간격` = as.character(f_sf), `경계모수 간격` = as.character(f_int),
                     `문항 심각도` = as.character(f_mean), `반복 수` = n,
                     `NRM 전치 비율(%)` = round(nrm, 2),
                     `채점함수 전치 동반 전치(%)` = round(nrm_sfrev, 2),
                     `채점함수 전치 없는 전치(%)` = round(nrm_nosfrev, 2),
                     `전치 중 채점함수 전치 비중(%)` = round(share_sfrev, 1)),
  pairs_df %>% summarise(n = n(), nrm = 100 * mean(y_nrm), a = 100 * mean(y_nrm == 1 & sf_rev),
                         b = 100 * mean(y_nrm == 1 & !sf_rev)) %>%
    transmute(`채점함수 간격` = "전체", `경계모수 간격` = "", `문항 심각도` = "", `반복 수` = n,
              `NRM 전치 비율(%)` = round(nrm, 2), `채점함수 전치 동반 전치(%)` = round(a, 2),
              `채점함수 전치 없는 전치(%)` = round(b, 2),
              `전치 중 채점함수 전치 비중(%)` = round(100 * a / nrm, 1)))
save_table(sfrev_tab, SUB, "sf_reversal")

# ── 사원혼합분산분석 ────────────────────────────────────────────────────────
mx <- mixed_anova(pairs_df)
save_table(mx$table %>% transmute(`구분` = part, `변동원` = source, SS = round(SS, 4), df = df1,
                                  MS = round(MS, 4), F = round(F, 2), `유의` = sig_mark(p), p = fmt_p(p),
                                  `편η²` = round(peta2, 4)), SUB, "mixed_anova")
fu <- followup_mixed(mx)

# ── 그림 1: 조건별 GPCM vs NRM (NRM 은 채점함수 전치 동반 여부로 나눔) ─────
bars <- bind_rows(
  desc %>% transmute(f_sf, f_int, f_mean, part = LAB$gpcm, value = gpcm, off = -0.2),
  desc %>% transmute(f_sf, f_int, f_mean, part = LAB$sf_rev_no, value = nrm_nosfrev, off = 0.2),
  desc %>% transmute(f_sf, f_int, f_mean, part = LAB$sf_rev_yes, value = nrm_sfrev, off = 0.2)) %>%
  mutate(x = as.numeric(f_sf) + off,
         part = factor(part, levels = c(LAB$gpcm, LAB$sf_rev_no, LAB$sf_rev_yes)))
p1 <- ggplot(bars, aes(x = x, y = value, fill = part)) +
  geom_col(width = 0.38, colour = "black", linewidth = 0.3, position = position_stack(reverse = TRUE)) +
  scale_fill_manual(values = setNames(c("white", "grey65", "grey15"), levels(bars$part)), name = NULL) +
  scale_x_continuous(breaks = seq_along(SF_LEVELS), labels = SF_LEVELS) +
  scale_y_continuous(limits = c(0, max(100, max(desc$nrm, desc$gpcm))), expand = expansion(mult = c(0, 0.03))) +
  facet_3x3() + labs(x = LAB$sf, y = LAB$trans) + theme_thesis() +
  guides(fill = guide_legend(nrow = 2, byrow = TRUE))
save_fig(p1, SUB, "comparison_3x3", H_3X3 + 1)

# ── 그림 2: 모형 차이 단순주효과 ────────────────────────────────────────────
factors_of <- function(tm) if (tm == "model") character(0) else TERMS[[sub("^model:", "", tm)]]
if (!is.null(fu$sme)) {
  save_table(fu$sme %>% transmute(
    `효과` = ifelse(effect == "model", LAB$model, paste(LAB$model, vapply(sub("^model:", "", effect),
                    function(t) if (t == "model") "" else term_label(t), ""), sep = " × ")),
    `채점함수 간격` = sf, `경계모수 간격` = int, `문항 심각도` = mean,
    `GPCM(%)` = round(100 * gpcm, 2), `NRM(%)` = round(100 * nrm, 2),
    `차이(NRM − GPCM, %p)` = round(100 * diff, 2), `SE(%p)` = round(100 * se, 3), t = round(t, 2), df,
    p = fmt_p(p), `교정 p` = fmt_p(p_adj), `유의(교정)` = sig_mark(p_adj)), SUB, "simple_effects_model")

  for (tm in fu$highest) {
    fs <- factors_of(tm)
    d  <- fu$sme %>% filter(effect == tm)
    long <- bind_rows(d %>% mutate(model = LAB$gpcm, value = 100 * gpcm),
                      d %>% mutate(model = LAB$nrm,  value = 100 * nrm)) %>%
      mutate(model = factor(model, levels = c(LAB$gpcm, LAB$nrm)))
    marks <- d %>% mutate(value = 100 * pmax(gpcm, nrm), label = sig_mark(p_adj))
    ytop  <- max(100, max(long$value) + 8)
    if (!length(fs)) {
      p2 <- ggplot(long, aes(x = model, y = value, fill = model)) +
        geom_col(width = 0.5, colour = "black", linewidth = 0.3) +
        geom_text(data = marks, aes(x = 1.5, y = value, label = label), inherit.aes = FALSE,
                  vjust = -0.8, size = FONT_PT / PT, family = FONT_FAMILY) +
        scale_fill_manual(values = c("white", "grey40"), guide = "none") +
        scale_y_continuous(limits = c(0, ytop), expand = expansion(mult = c(0, 0.03))) +
        labs(x = LAB$model, y = LAB$trans) + theme_thesis()
      save_fig(p2, SUB, "simple_effects_model", 8, FIG_WIDTH_CM / 2)
      next
    }
    xv <- if ("sf" %in% fs) "sf" else fs[1]
    others <- setdiff(fs, xv)
    long[[xv]]  <- factor(long[[xv]],  levels = list(sf = SF_LEVELS, int = INT_LEVELS, mean = MEAN_LEVELS)[[xv]])
    marks[[xv]] <- factor(marks[[xv]], levels = levels(long[[xv]]))
    for (f in others) {
      long[[FACTOR_COL[[f]]]]  <- factor(long[[f]],  levels = list(int = INT_LEVELS, mean = MEAN_LEVELS, sf = SF_LEVELS)[[f]])
      marks[[FACTOR_COL[[f]]]] <- factor(marks[[f]], levels = levels(long[[FACTOR_COL[[f]]]]))
    }
    p2 <- ggplot(long, aes(x = .data[[xv]], y = value, group = model, colour = model, linetype = model, shape = model)) +
      geom_line(linewidth = 0.75) + geom_point(size = 2.3) +
      geom_text(data = marks, aes(x = .data[[xv]], y = value, label = label), inherit.aes = FALSE,
                vjust = -1, size = (FONT_PT - 1) / PT, family = FONT_FAMILY) +
      series_scales(levels(long$model), LAB$model) +
      scale_y_continuous(limits = c(0, ytop)) +
      labs(x = FACTOR_LAB[[xv]], y = LAB$trans) + theme_thesis()
    h <- 8
    if (length(others) == 1) {
      f <- others
      p2 <- p2 + facet_grid(cols = vars(.data[[FACTOR_COL[[f]]]]),
                            labeller = labeller(.cols = function(x) paste0(FACTOR_LAB[[f]], " = ", x)))
      h <- H_1X3
    } else if (length(others) == 2) {
      p2 <- p2 + facet_3x3(); h <- H_3X3
    }
    w <- if (length(others)) FIG_WIDTH_CM else FIG_WIDTH_CM * 0.6
    save_fig(p2, SUB, paste0("simple_effects_", gsub(":", "_x_", tm)), h, w)
  }
}

# ── 요약 ────────────────────────────────────────────────────────────────────
tab <- mx$table %>% filter(!grepl("^error", term))
lines <- c(sprintf("NRM 전치 비율 — 사원혼합분산분석 (짝이 맞는 반복 %d개, α = %.2f, 교정 = %s)",
                   nrow(pairs_df), ALPHA, P_ADJUST),
           sprintf("  전체 전치 비율: GPCM %.2f%%, NRM %.2f%% (NRM 전치 중 채점함수 전치 동반 %.1f%%)",
                   100 * mean(pairs_df$y_gpcm), 100 * mean(pairs_df$y_nrm),
                   100 * mean(pairs_df$y_nrm == 1 & pairs_df$sf_rev) / max(mean(pairs_df$y_nrm), 1e-12)),
           "", sprintf("  %-40s F(%d, %d) = %10.2f, p %s, 편η² = %.4f", tab$source, tab$df1,
                       ifelse(tab$part == "개체간", mx$fb$df_e, mx$fw$df_e), tab$F,
                       ifelse(tab$p < .001, "< .001", paste("=", fmt_p(tab$p))), tab$peta2), "",
           if (length(fu$highest)) sprintf("  → 모형이 들어간 최고차 유의 효과: %s — 수준 조합별 모형 차이 단순주효과 진행",
                                           paste(fu$highest, collapse = ", "))
           else "  → 모형이 들어간 유의한 효과 없음")
write_summary(lines, "summary_nrm_transposition")
message(paste(lines, collapse = "\n"))
}
